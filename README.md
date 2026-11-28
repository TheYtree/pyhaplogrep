# pyhaplogrep

**Pure-Python mtDNA haplogroup classification — no Java, no dependencies.**

`pyhaplogrep` assigns a mitochondrial DNA (mtDNA) haplogroup from a raw
genotyping chip, an MT VCF, or a consensus FASTA. It re-implements the
HaploGrep assignment approach in a single dependency-free Python module,
driven by the standard PhyloTree `tree.xml` + mutation weights.

It exists because running [HaploGrep3](https://github.com/genepi/haplogrep3)
requires a ~90 MB Java runtime. `pyhaplogrep` runs on plain Python 3 and ships
its tree data (~2 MB) inside the package.

## Install

```bash
pip install .
# or, for development:
pip install -e .
```

Only Python ≥ 3.7 and the standard library are required.

## Usage

Three input modes (choose exactly one):

```bash
# 1) Raw consumer chip — 4 columns: rsid, chr, pos, genotype  (most accurate)
pyhaplogrep --sample me --chip mychip.txt

# 2) MT VCF produced from a BAM (e.g. bwa + bcftools mpileup)
pyhaplogrep --sample me --vcf sampleMT.vcf

# 3) MT consensus FASTA (must be rCRS length, 16569 bp)
pyhaplogrep --sample me --fasta consensus.fa
```

The tree data and rCRS reference are bundled, so no extra paths are needed.
To use a different tree:

```bash
pyhaplogrep --sample me --chip mychip.txt --tree /path/to/tree_dir   # needs tree.xml (+weights.txt)
```

Run without installing: `python -m pyhaplogrep --sample me --chip mychip.txt`
(from a checkout, with `src/` on `PYTHONPATH`, or after `pip install -e .`).

## Output

Example (illustrative values, not from a real sample):

```
sample=me
haplogroup=X2c1
rank=1
quality=0.8800
private=153A 1234A
found_w=120.0 extra_w=16.0 n_obs=18
top3=X2c1:0.8800 | X2c:0.8500 | X2:0.8200
CSV: me,X2c1,1,0.8800,"153A 1234A"
```

* `haplogroup` — best assignment.
* `quality` — confidence `found_w / (found_w + extra_w)` in `[0,1]`; higher =
  the clade's defining mutations are well-covered and few off-clade mutations
  are observed. *(Note: this is a recomputed confidence, not numerically
  identical to HaploGrep's quality — it usually reads a bit lower, but ranks
  the same way.)*
* `private` — observed mutations not on the assigned clade's path, i.e.
  private/back mutations relative to the haplogroup.
* `top3` — the three best-scoring candidates.
* `CSV:` — one-line machine-readable summary.

## How it works

1. Parse `tree.xml` into nodes: each node = a haplogroup with its defining
   mutations (`<poly>`); the path to a node is the union of all ancestor
   mutations. Load per-mutation weights from `weights.txt`.
2. Turn the input into a set of **observed** mutations vs rCRS (chip genotypes
   / VCF ALT / FASTA differences).
3. For each node score `found / (found + extra)`, where `found` = weight of its
   path mutations that are observed, `extra` = weight of observed mutations
   *not* on its path.
4. Rank by score (desc), then `found` (desc), then depth (asc — at equal
   evidence prefer the shallower node, i.e. the end of the evidence). This
   avoids over-classifying into under-supported subclades.

A deeper clade is only chosen when its additional defining mutations are
actually observed; uncovered/reference mutations never push the call deeper.

## Accuracy

Validated against HaploGrep3 on a panel of 18 real consumer-chip samples
(23mofang / GeneBox, `.snp` + `.txt`):

**18/18 haplogroups identical to HaploGrep3**, with identical private
mutation sets. Results are deterministic across runs.

HaploGrep3's `quality` numbers are typically a few points higher due to a
different weighting/aggregation; the haplogroup calls themselves match.

Reproduce with `scripts/validate_vs_haplogrep.py` (edit the paths at the top).

## Data & licensing

* **Code:** MIT (see `LICENSE`).
* **Bundled data** (`src/pyhaplogrep/data/`): PhyloTree rCRS build 17,
  per-mutation weights (Soares et al. 2013 / HaploGrep3), and the rCRS
  (NC_012920.1). See `NOTICE` for full attribution and citations. The data is
  redistributed from the MIT-licensed HaploGrep3 distribution.

## Citation

If you use the tree or weights, please cite the upstream sources listed in
`NOTICE` — notably van Oven & Kayser 2009 (PhyloTree) and Soares et al. 2013
(weights). For HaploGrep itself: Kloss-Brandstätter et al. 2011.

## Limitations

* Assignment resolution is bounded by data coverage: a sparse chip cannot
  resolve deep subclades. `top3` and `quality` help judge confidence.
* `--fasta` compares position-by-position and is only reliable when the
  sequence is full rCRS length (16569). Shorter consensus sequences (e.g.
  MyHeritage 16565) trigger a warning; use `--chip` or `--vcf` instead.
* Tree is fixed at PhyloTree build 17 (`phylotree-rcrs@17.2`).
