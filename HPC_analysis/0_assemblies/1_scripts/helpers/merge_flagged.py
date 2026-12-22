#!/usr/bin/env python3
"""
merge_flagged.py -- collapse runs of flagged bins into one region each.

coverage_bins.py emits one row per bin, so a 20 kb duplication at 10 bp bins is
2,000 identical rows. This merges adjacent bins carrying the same flag into a
single interval, which is what you want for counting events, intersecting with
annotation, or reading the output at all.

Each flag is merged independently, so a bin tagged "DUP;DEPTH_NO_SPAN" extends
both a DUP run and a DEPTH_NO_SPAN run. That matters because the two have
different extents: a duplication is a region, while a spanning drop is usually
one or two bins at its edge.

Output (TSV with a header, BED-compatible in the first three columns):
  chrom start end flag length n_bins mean_depth max_depth peak_pos

  peak_pos  midpoint of the bin with the highest depth in the region. For DUP
            that is the centre of the duplicated copy; for DEPTH_NO_SPAN and
            NO_READS it is not meaningful, so use start/end there.

Usage:
  merge_flagged.py x.bin10bp.flagged.bed --out x.bin10bp.flagged.merged.tsv
  merge_flagged.py *.flagged.bed --suffix .merged.tsv --min-len 100
  merge_flagged.py x.flagged.bed --gap 50          # bridge small interruptions
"""
import argparse
import os
import sys
from collections import defaultdict


def read_flagged(path):
    """[(chrom, start, end, flag, depth)] with multi-flag bins split out."""
    rows = []
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                sys.exit(f"ERROR: {path} line {ln}: expected at least 4 columns, got {len(f)}")
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                if ln == 1:
                    continue          # a header line
                sys.exit(f"ERROR: {path} line {ln}: non-numeric coordinates")
            depth = 0.0
            if len(f) > 4:
                try:
                    depth = float(f[4])
                except ValueError:
                    depth = 0.0
            for flag in f[3].split(";"):
                if flag:
                    rows.append((f[0], start, end, flag, depth))
    return rows


def merge(rows, gap):
    """Merge same-flag bins on the same chromosome that are within `gap` bp."""
    by_key = defaultdict(list)
    for chrom, s, e, flag, d in rows:
        by_key[(chrom, flag)].append((s, e, d))

    out = []
    for (chrom, flag), bins in by_key.items():
        bins.sort()
        cur = None
        for s, e, d in bins:
            if cur and s - cur["end"] <= gap:
                cur["end"] = max(cur["end"], e)
                cur["n"] += 1
                cur["sum"] += d * (e - s)
                cur["bp"] += e - s
                if d > cur["max"]:
                    cur["max"], cur["peak"] = d, (s + e) // 2
            else:
                if cur:
                    out.append(cur)
                cur = {"chrom": chrom, "start": s, "end": e, "flag": flag, "n": 1,
                       "sum": d * (e - s), "bp": e - s, "max": d, "peak": (s + e) // 2}
        if cur:
            out.append(cur)

    def key(r):
        c = r["chrom"]
        try:
            return (0, int(c), "", r["start"])
        except ValueError:
            return (1, 0, c, r["start"])
    out.sort(key=key)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bed", nargs="+")
    ap.add_argument("--out", help="output path (single input only)")
    ap.add_argument("--suffix", default=".merged.tsv",
                    help="replaces '.bed' when --out is absent (default: .merged.tsv)")
    ap.add_argument("--gap", type=int, default=0,
                    help="merge same-flag bins separated by at most this many bp. 0 (default) "
                         "merges only touching bins; raise it to bridge single unflagged bins "
                         "inside an otherwise continuous region")
    ap.add_argument("--min-len", type=int, default=0,
                    help="drop merged regions shorter than this (default: 0, keep all)")
    a = ap.parse_args()

    if a.out and len(a.bed) > 1:
        sys.exit("ERROR: --out takes a single input file")

    for path in a.bed:
        rows = read_flagged(path)
        regions = merge(rows, a.gap)
        kept = [r for r in regions if r["end"] - r["start"] >= a.min_len]
        out = a.out or (path[:-4] if path.endswith(".bed") else path) + a.suffix

        with open(out, "w") as fh:
            fh.write("chrom\tstart\tend\tflag\tlength\tn_bins\tmean_depth\tmax_depth\tpeak_pos\n")
            for r in kept:
                mean = r["sum"] / r["bp"] if r["bp"] else 0.0
                fh.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{r['flag']}\t"
                         f"{r['end'] - r['start']}\t{r['n']}\t{mean:.2f}\t{r['max']:.2f}\t"
                         f"{r['peak']}\n")

        per_flag = defaultdict(lambda: [0, 0])
        for r in kept:
            per_flag[r["flag"]][0] += 1
            per_flag[r["flag"]][1] += r["end"] - r["start"]
        dropped = len(regions) - len(kept)
        print(f"{os.path.basename(path)}: {len(rows):,} flagged bin-tags -> "
              f"{len(kept):,} region(s)"
              + (f" ({dropped} shorter than {a.min_len:,} bp dropped)" if dropped else ""))
        for flag in sorted(per_flag):
            n, bp = per_flag[flag]
            print(f"    {flag:<16} {n:>6} region(s)  {bp:>12,} bp")
        print(f"    -> {out}")


if __name__ == "__main__":
    main()