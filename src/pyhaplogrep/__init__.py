# -*- coding: utf-8 -*-
"""
pyhaplogrep — pure-Python mtDNA haplogroup classification (no Java).

A lightweight, dependency-free re-implementation of mtDNA haplogroup
assignment in the spirit of HaploGrep, driven by a PhyloTree-format
tree.xml plus per-mutation weights.

Tree: PhyloTree rCRS build 17 (phylotree-rcrs@17.2).

Assignment logic (coverage-aware, mirrors observed HaploGrep behaviour):
  A haplogroup is only "pushed down" into a deeper clade when its defining
  mutations are actually observed. Crucially, a defining mutation whose
  position is *covered* (genotyped) but whose alternative is NOT observed is
  reference-confirmed absent, and it penalises that clade (``conf``) so we do
  not drift into subclades contradicted by reference calls (this is the
  F1b1-vs-F1b1b over-call fix). Score = found / (found + extra + conf);
  variant-only input carries no coverage, so conf == 0 and behaviour is
  unchanged there. Ties broken by found desc then depth asc (at equal
  evidence take the shallower node). Deterministic ordering avoids float
  jitter from set hash order.
"""
import os
import re
import sys
import argparse
import xml.etree.ElementTree as ET

__version__ = "0.1.1"

DEFAULT_W = 1.0

# bundled data lives next to this module: <pkg>/data/
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


# --------------------------------------------------------------------------- #
# tree / weights
# --------------------------------------------------------------------------- #
def load_tree(tree_dir):
    """Parse tree.xml -> {name: {polys, path, depth, parent}}."""
    root = ET.parse(os.path.join(tree_dir, "tree.xml")).getroot()
    nodes = {}

    def walk(elem, parent, ppath, depth):
        for hg in elem.findall("haplogroup"):
            name = hg.get("name")
            polys = []
            det = hg.find("details")
            if det is not None:
                for p in det.findall("poly"):
                    if p.text and p.text.strip():
                        polys.append(p.text.strip())
            path = ppath | set(polys)
            nodes[name] = dict(polys=polys, path=path, depth=depth, parent=parent)
            walk(hg, name, path, depth + 1)

    walk(root, None, set(), 0)
    return nodes


def load_weights(tree_dir):
    """Parse weights.txt -> {mutation: weight}."""
    w = {}
    p = os.path.join(tree_dir, "weights.txt")
    if os.path.exists(p):
        with open(p) as fh:
            for ln in fh:
                c = ln.rstrip("\r\n").split("\t")
                if len(c) < 2:
                    continue
                try:
                    w[c[0]] = float(c[1])
                except ValueError:
                    pass
    return w


def pos_of(m):
    """Numeric position of a mutation string like '15261A' -> 15261."""
    mm = re.match(r"(\d+)", m)
    return int(mm.group(1)) if mm else -1


# --------------------------------------------------------------------------- #
# observation extraction (three input modes)
# --------------------------------------------------------------------------- #
def load_fasta_seq(fa):
    """Read a (possibly wrapped) FASTA into a single upper-case string."""
    seq = []
    with open(fa) as fh:
        for ln in fh:
            if ln.startswith(">"):
                continue
            seq.append(ln.strip())
    return "".join(seq).upper()


def read_gt_file(path):
    """Parse a raw 4-col chip file -> (covered positions, [(pos, GT)])."""
    cov = set()
    raw = []
    with open(path) as fh:
        for ln in fh:
            if not ln or ln[0] == "#":
                continue
            c = ln.rstrip("\r\n").split("\t")
            if len(c) < 4:
                continue
            if c[1] != "MT":
                continue
            if not c[2].isdigit():
                continue
            p = int(c[2])
            gt = c[3].strip().upper()
            # Only callable genotypes count as "covered"; --/DI/./ are no-call
            # and must NOT be treated as reference-confirmed.
            if len(gt) == 2 and all(x in "ACGT" for x in gt):
                cov.add(p)
                raw.append((p, gt))
    return cov, raw


def obs_from_gt(raw, ref):
    """Turn chip genotypes into an observed-mutation set vs rCRS ref."""
    obs = set()
    for p, gt in raw:
        if len(gt) != 2 or not all(x in "ACGT" for x in gt):
            continue
        r = ref[p - 1] if 0 < p <= len(ref) else "?"
        if gt[0] == gt[1]:
            if gt[0] != r:
                obs.add(f"{p}{gt[0]}")
        else:
            alt = set(gt) - {r}
            if alt:
                obs.add(f"{p}{sorted(alt)[0]}")
    return obs


def read_vcf(path):
    """Parse an MT VCF -> (observed mutations, covered positions).

    A full-position VCF carries 0/0 reference calls: those positions were
    genotyped and are reference (mutation definitively absent), so they are
    recorded in ``cov`` and let classify() prune contradicted subclades.
    No-call sites (./.) are not covered and are skipped entirely.
    """
    obs = set()
    cov = set()
    nocall = {".", "./.", ".|.", ""}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 10:
                continue
            if c[0] not in ("MT", "chrM", "M"):
                continue
            gt = c[9].split(":")[0]
            if gt in nocall:
                continue
            try:
                pos = int(c[1])
            except ValueError:
                continue
            cov.add(pos)
            if gt in ("0", "0/0", "0|0"):
                continue  # covered reference base -> not an observed mutation
            a0 = c[4].split(",")[0]
            if a0 in (".", "*"):
                continue
            if len(c[3]) == 1 and len(a0) == 1:
                obs.add(f"{c[1]}{a0}")
    return obs, cov


def read_fasta_variants(fa, ref):
    """Diff a consensus FASTA against rCRS -> observed-mutation set."""
    seq = load_fasta_seq(fa)
    if len(seq) != len(ref):
        sys.stderr.write(
            "WARNING: FASTA length %d != rCRS %d: indel/alignment shift "
            "possible, result may be unreliable. Prefer --chip or --vcf.\n"
            % (len(seq), len(ref))
        )
    obs = set()
    for i, ch in enumerate(seq):
        p = i + 1
        if p > len(ref):
            break
        if ch in "ACGT" and ch != ref[p - 1]:
            obs.add(f"{p}{ch}")
    return obs


# --------------------------------------------------------------------------- #
# classification
# --------------------------------------------------------------------------- #
def classify(nodes, weights, observed, covered=None):
    """Return (best, top3, private) for an observed-mutation set.

    best = (score, found, extra, name, depth)

    ``covered`` = positions that were genotyped. A defining mutation on a
    node's path whose position is covered but whose mutation is NOT observed
    is *definitively absent* (reference-confirmed) -> it penalises that node
    (``conf``), preventing descent into subclades contradicted by reference
    calls. Score = found / (found + extra + conf); with no coverage info
    (variant-only input) conf == 0 and behaviour is unchanged.
    """
    cov = covered or set()
    obs_sorted = sorted(observed)
    results = []
    for name, nd in nodes.items():
        E = nd["path"]
        found = extra = conf = 0.0
        for m in sorted(E):
            if m in observed:
                found += weights.get(m, DEFAULT_W)
            elif pos_of(m) in cov:
                conf += weights.get(m, DEFAULT_W)
        for m in obs_sorted:
            if m not in E:
                extra += weights.get(m, DEFAULT_W)
        denom = found + extra + conf
        score = found / denom if denom > 0 else 0.0
        results.append((round(score, 6), round(found, 4), round(extra, 4),
                        name, nd["depth"]))
    results.sort(key=lambda r: (-r[0], -r[1], r[4]))
    best = results[0]
    best_path = nodes[best[3]]["path"]
    priv = sorted((observed - best_path), key=pos_of)
    return best, results[:3], priv


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _resolve(given, fname):
    """Explicit path wins; otherwise fall back to bundled <pkg>/data/<fname>."""
    if given:
        return given
    cand = os.path.join(DATA_DIR, fname)
    return cand if os.path.exists(cand) else None


def build_parser():
    ap = argparse.ArgumentParser(
        prog="pyhaplogrep",
        description="Pure-Python mtDNA haplogroup classification (no Java). "
                    "Tree: PhyloTree rCRS build 17.",
        epilog="Examples:\n"
               "  pyhaplogrep --sample me --chip mychip.txt\n"
               "  pyhaplogrep --sample me --vcf sampleMT.vcf\n"
               "  pyhaplogrep --sample me --fasta consensus.fa",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--tree", default=None,
                    help="dir with tree.xml+weights.txt (default: bundled data/)")
    ap.add_argument("--sample", default=None, help="sample name for output")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--chip", help="raw chip 4-col file (rsid chr pos GT)")
    g.add_argument("--vcf", help="MT VCF (BAM mpileup)")
    g.add_argument("--fasta", help="MT consensus FASTA (must equal rCRS length)")
    ap.add_argument("--ref", default=None,
                    help="rCRS reference FASTA for --chip/--fasta "
                         "(default: bundled data/rCRS.fa)")
    ap.add_argument("--version", action="version",
                    version="pyhaplogrep %s" % __version__)
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)

    tree_dir = a.tree if a.tree else DATA_DIR
    if not os.path.isdir(tree_dir) or not os.path.exists(
            os.path.join(tree_dir, "tree.xml")):
        sys.exit("error: tree dir not found (pass --tree DIR with tree.xml)")

    nodes = load_tree(tree_dir)
    weights = load_weights(tree_dir)

    if a.chip:
        ref_p = _resolve(a.ref, "rCRS.fa")
        if not ref_p:
            sys.exit("error: --chip needs --ref (or bundled data/rCRS.fa)")
        ref = load_fasta_seq(ref_p)
        cov, raw = read_gt_file(a.chip)
        obs = obs_from_gt(raw, ref)
        src = a.chip
    elif a.fasta:
        ref_p = _resolve(a.ref, "rCRS.fa")
        if not ref_p:
            sys.exit("error: --fasta needs --ref (or bundled data/rCRS.fa)")
        ref = load_fasta_seq(ref_p)
        obs = read_fasta_variants(a.fasta, ref)
        cov = set(range(1, len(ref) + 1))  # full consensus = full coverage
        src = a.fasta
    else:
        obs, cov = read_vcf(a.vcf)
        src = a.vcf

    best, tops, priv = classify(nodes, weights, obs, cov)
    score, found, extra, name, depth = best
    samp = a.sample or os.path.basename(src or "sample")

    print("sample=%s" % samp)
    print("haplogroup=%s" % name)
    print("rank=1")
    print("quality=%.4f" % score)
    print("private=%s" % (" ".join(priv) if priv else "(none)"))
    print("found_w=%.1f extra_w=%.1f n_obs=%d" % (found, extra, len(obs)))
    print("top3=" + " | ".join("%s:%.4f" % (t[3], t[0]) for t in tops))
    print('CSV: %s,%s,1,%.4f,"%s"' % (samp, name, score, " ".join(priv)))
    return 0
