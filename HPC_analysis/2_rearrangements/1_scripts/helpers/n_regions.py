#!/usr/bin/env python3
"""
n_regions.py -- BED of N runs (assembly gaps) in a FASTA.

One run per line: chrom, start, end, length, 0-based half-open. Runs shorter
than --min-n are ignored, so single ambiguous bases are not reported as gaps.

These regions are the mask for every depth-based call: a scaffolding gap has no
reads by construction, so without the mask it reads as a deletion, and a bin at
a gap edge reads as a spanning drop.

Usage:
  n_regions.py genome.fa --out genome.ngaps.bed
  n_regions.py *.fa --suffix .ngaps.bed
"""
import argparse
import os
import re
import sys


def n_runs(seq, min_n):
    for m in re.finditer(r"[Nn]{%d,}" % max(1, min_n), seq):
        yield m.start(), m.end()


def iter_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", nargs="+")
    ap.add_argument("--out", help="output BED (single input only)")
    ap.add_argument("--suffix", default=".ngaps.bed",
                    help="appended to the input path when --out is absent")
    ap.add_argument("--min-n", type=int, default=10,
                    help="minimum run length to report (default: 10)")
    a = ap.parse_args()

    if a.out and len(a.fasta) > 1:
        sys.exit("ERROR: --out takes a single input file")

    for path in a.fasta:
        out = a.out or (os.path.splitext(path)[0] + a.suffix)
        n_reg = n_bp = 0
        with open(out, "w") as fh:
            for chrom, seq in iter_fasta(path):
                for s, e in n_runs(seq, a.min_n):
                    fh.write(f"{chrom}\t{s}\t{e}\t{e - s}\n")
                    n_reg += 1
                    n_bp += e - s
        print(f"{os.path.basename(path)}: {n_reg} N run(s) >= {a.min_n} bp, "
              f"{n_bp:,} bp total -> {out}")


if __name__ == "__main__":
    main()