#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Manual validation: compare pyhaplogrep against a set of known HaploGrep3
results on real chips. This needs your own data, so it is NOT part of the
unit-test suite.

1. Edit the paths below.
2. `known` is a CSV with the HaploGrep3 output, columns:
      sample, haplogroup, rank, quality, private
   (the file we read has a header row; sample is col 0).
3. Run:  python scripts/validate_vs_haplogrep.py
"""
import csv
import glob
import os
import subprocess
import sys

# ---- edit these -----------------------------------------------------------
CHIP_GLOB   = os.path.expanduser("~/chips/*.snp")   # + *.txt below
CHIP_GLOB2  = os.path.expanduser("~/chips/*.txt")
KNOWN_CSV   = os.path.expanduser("~/chips/mt.csv")  # haplogrep3 truth
REPO_ROOT   = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# --------------------------------------------------------------------------

def main():
    known = {}
    with open(KNOWN_CSV) as fh:
        for r in csv.reader(fh):
            if not r or r[0] == "sample":
                continue
            known[r[0]] = r[1]

    files = [f for f in glob.glob(CHIP_GLOB) + glob.glob(CHIP_GLOB2)
             if not f.endswith(".Y.txt")]
    match = total = 0
    print("sample,py_haplogroup,hg_haplogroup,MATCH")
    for f in sorted(files):
        bn = os.path.basename(f)
        out = subprocess.run(
            [sys.executable, "-m", "pyhaplogrep", "--sample", bn, "--chip", f],
            capture_output=True, text=True,
            cwd=REPO_ROOT, env={**os.environ, "PYTHONPATH": os.path.join(REPO_ROOT, "src")},
        ).stdout
        pyh = "?"
        for ln in out.splitlines():
            if ln.startswith("haplogroup="):
                pyh = ln.split("=", 1)[1]
        hgh = known.get(bn, "?")
        ok = (pyh == hgh)
        match += ok
        total += (bn in known)
        print(f"{bn},{pyh},{hgh},{'OK' if ok else 'DIFF'}")
    print(f"#MATCH {match}/{total}")

if __name__ == "__main__":
    main()
