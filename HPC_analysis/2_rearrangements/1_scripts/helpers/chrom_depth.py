#!/usr/bin/env python3
"""
Per-chromosome depth summary from a coverage_bins.py .all.tsv table.

Answers the question the rearrangement check cannot: whole-chromosome losses
and gains leave no junction, so nothing in a breakpoint-based analysis sees
them. Only depth does.

For each reference sequence it reports the depth relative to the genome median
and, critically, the FRACTION OF BINS AT ZERO. That distinction matters: a lost
chromosome is not uniformly low, it is mostly empty with a few repeat-driven
spikes where reads from paralogues elsewhere cross-map. A chromosome at a
uniform 0.5x is a different phenomenon (subpopulation, or mappability) from one
that is 95% empty with two spikes.

The genome median is the width-weighted median over bins not flagged N_GAP,
matching what coverage_bins.py computes internally, so ratios here are directly
comparable to the DUP/DEPTH_NO_SPAN thresholds in the flag tables.

Verdicts (ratio = chromosome median depth / genome median):
  LOST        >= --zero-frac of bins empty  -> absent; residual depth is cross-mapping
  REDUCED     ratio < --low                 -> present but under-represented
  GAIN        ratio > --high                -> extra copies
  NORMAL      otherwise

Usage:
  chrom_depth.py --all-tsv <sample>.vsREF_<ref>.bin1kb.all.tsv [--profile 20]
"""
import argparse
import gzip
import sys
from collections import defaultdict

import numpy as np


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def weighted_median(vals, wts):
    o = np.argsort(vals)
    v, w = np.asarray(vals)[o], np.asarray(wts, float)[o]
    c = np.cumsum(w)
    return float(v[np.searchsorted(c, c[-1] / 2.0)]) if len(v) else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-tsv", required=True, help="coverage_bins.py .all.tsv[.gz]")
    ap.add_argument("--median", type=float,
                    help="genome median to use; default is computed from the table")
    ap.add_argument("--zero-depth", type=float, default=1.0,
                    help="depth at or below which a bin counts as empty")
    ap.add_argument("--zero-frac", type=float, default=0.80,
                    help="fraction of empty bins that makes a chromosome LOST")
    ap.add_argument("--low", type=float, default=0.60)
    ap.add_argument("--high", type=float, default=1.60)
    ap.add_argument("--part-frac", type=float, default=0.15,
                    help="DUP-bin fraction that marks a PARTIAL_GAIN even when "
                         "the chromosome median looks normal")
    ap.add_argument("--profile", help="also print a coarse depth profile for this sequence")
    ap.add_argument("--profile-step", type=int, default=20, help="print every Nth bin")
    a = ap.parse_args()

    per = defaultdict(lambda: {"d": [], "w": [], "zero": 0, "dup": 0, "bp": 0})
    gv, gw = [], []
    with opener(a.all_tsv) as fh:
        header = fh.readline()
        if not header.startswith("chrom"):
            sys.exit("ERROR: does not look like a coverage_bins .all.tsv (no 'chrom' header)")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            c, s, e, dep, flag = f[0], int(f[1]), int(f[2]), float(f[4]), f[6]
            p = per[c]
            p["d"].append(dep); p["w"].append(e - s); p["bp"] += e - s
            if dep <= a.zero_depth:
                p["zero"] += 1
            if "DUP" in flag:
                p["dup"] += 1
            if "N_GAP" not in flag:
                gv.append(dep); gw.append(e - s)

    if not per:
        sys.exit("ERROR: no data rows")
    med = a.median if a.median else weighted_median(gv, gw)
    if med <= 0:
        sys.exit("ERROR: genome median is 0; ratios would be meaningless")
    print(f"genome median depth: {med:.2f}x   ({len(gv):,} bins, N_GAP excluded)\n")

    print(f"{'seq':<18}{'bins':>7}{'length':>12}{'mean':>9}{'median':>9}"
          f"{'ratio':>8}{'empty':>8}{'DUP':>7}  verdict")
    def key(c):
        return (0, int(c)) if c.isdigit() else (1, c)
    for c in sorted(per, key=key):
        p = per[c]
        n = len(p["d"])
        mean = float(np.mean(p["d"]))
        cmed = weighted_median(p["d"], p["w"])
        ratio = cmed / med
        zf = p["zero"] / n
        df = p["dup"] / n
        if zf >= a.zero_frac:
            v = "LOST"
        elif ratio < a.low:
            v = "REDUCED"
        elif ratio > a.high:
            v = "GAIN"
        elif df >= a.part_frac:
            # The median hides a segmental gain: a chromosome with one arm at 2x
            # still has a near-normal median, so only the DUP fraction shows it.
            # This is the derivative-chromosome signature.
            v = "PARTIAL_GAIN"
        else:
            v = "normal"
        print(f"{c:<18}{n:>7,}{p['bp']:>12,}{mean:>8.1f}x{cmed:>8.1f}x"
              f"{ratio:>7.2f}x{100*zf:>7.0f}%{100*df:>6.0f}%  {v}")

    if a.profile:
        c = a.profile
        if c not in per:
            sys.exit(f"\nERROR: {c} not in the table")
        print(f"\nprofile of {c} (every {a.profile_step} kb-bin, depth / ratio):")
        d = per[c]["d"]
        for i in range(0, len(d), a.profile_step):
            bar = "#" * min(40, int(round(20 * d[i] / med)))
            print(f"   {i * 1000:>9,}  {d[i]:7.1f}x {d[i]/med:5.2f}x  {bar}")


if __name__ == "__main__":
    main()