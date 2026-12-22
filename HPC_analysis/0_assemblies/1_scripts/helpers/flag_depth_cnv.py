#!/usr/bin/env python3
"""
flag_depth_cnv.py -- call duplicated and deleted regions from a depth bedgraph.

Reads the per-bin depth track that flag_spanning_drops.py writes, divides by the
genome-wide median of that same track, and reports runs above --high (gain) or
below --low (loss). Ratios are relative to the sample's own median, so libraries
of different depth are directly comparable.

N runs in the fasta are masked (>= --min-n, padded by --n-pad): an assembly gap
or a masked reference region has no reads by construction and would otherwise be
called as a deletion. They are reported separately so the exclusion is visible.

Against a REFERENCE this calls copy-number differences between the sample and
the reference. Against the sample's OWN assembly a gain usually means a
collapsed repeat (two copies in the sample, one in the assembly) rather than a
duplication, so interpret the two targets differently.

Outputs (prefix --out)
  .cnv.bed      every called region: chrom, start, end, CLASS_ratio, mean depth
  .cnv.tsv      the same with the median, ratio, bin count and length
  .ngaps.bed    the N runs that were masked
"""
import argparse
import bisect
import re
import sys
from collections import defaultdict


def read_fasta_lengths_and_ns(path, min_n):
    """Sequence lengths and N runs, without holding every sequence at once."""
    lengths, runs = {}, defaultdict(list)
    name, pos, chunks = None, 0, []

    def flush(nm, seq):
        for m in re.finditer(r"[Nn]+", seq):
            if m.end() - m.start() >= min_n:
                runs[nm].append((m.start(), m.end()))

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    flush(name, "".join(chunks))
                    lengths[name] = pos
                name, pos, chunks = line[1:].split()[0], 0, []
            else:
                seq = line.strip()
                pos += len(seq)
                chunks.append(seq)
    if name is not None:
        flush(name, "".join(chunks))
        lengths[name] = pos
    if not lengths:
        sys.exit(f"ERROR: no sequences in {path}")
    return lengths, runs


class Mask:
    def __init__(self, runs, pad, lengths):
        self.d = {}
        for chrom, iv in runs.items():
            L = lengths.get(chrom)
            merged = []
            for s, e in sorted(iv):
                s, e = max(0, s - pad), min(e + pad, L) if L else e + pad
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.d[chrom] = ([m[0] for m in merged], [m[1] for m in merged])

    def overlaps(self, chrom, s, e):
        if chrom not in self.d:
            return False
        starts, ends = self.d[chrom]
        i = bisect.bisect_right(starts, e - 1) - 1
        return i >= 0 and ends[i] > s


def read_bedgraph(path):
    per = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 4:
                continue
            try:
                per[f[0]].append((int(f[1]), int(f[2]), float(f[3])))
            except ValueError:
                continue
    if not per:
        sys.exit(f"ERROR: no usable lines in {path}")
    for c in per:
        per[c].sort()
    return per


def weighted_median(pairs):
    pairs = sorted(pairs)
    tot = sum(w for _, w in pairs)
    acc = 0.0
    for v, w in pairs:
        acc += w
        if acc >= tot / 2:
            return v
    return 0.0


def call_runs(bg, mask, keep, merge_gap, min_len):
    """Merged runs of bins where keep(value) holds, skipping masked bins."""
    out = []
    for chrom, iv in bg.items():
        cur = None
        for s, e, v in iv:
            if mask.overlaps(chrom, s, e):
                continue                       # masked bins neither extend nor break a run
            if keep(v):
                if cur and s - cur[1] <= merge_gap:
                    cur[1] = e
                    cur[2].append((v, e - s))
                else:
                    if cur:
                        out.append((chrom, *cur))
                    cur = [s, e, [(v, e - s)]]
            elif cur and s - cur[1] >= 0:
                out.append((chrom, *cur))
                cur = None
        if cur:
            out.append((chrom, *cur))
    return [r for r in out if r[2] - r[1] >= min_len]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bedgraph", required=True, help="per-bin depth bedgraph")
    ap.add_argument("--fasta", required=True, help="the fasta the reads were mapped to")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--high", type=float, default=1.5, help="gain: depth >= this x median (default 1.5)")
    ap.add_argument("--low", type=float, default=0.5, help="loss: depth <= this x median (default 0.5)")
    ap.add_argument("--min-len", type=int, default=10000, help="minimum region length (default 10000)")
    ap.add_argument("--merge-gap", type=int, default=5000, help="merge regions closer than this (default 5000)")
    ap.add_argument("--min-n", type=int, default=10, help="N runs at least this long are masked")
    ap.add_argument("--n-pad", type=int, default=1000, help="padding around masked N runs (bp)")
    ap.add_argument("--label", default="", help="prefix for region names, e.g. the sample tag")
    a = ap.parse_args()

    lengths, nruns = read_fasta_lengths_and_ns(a.fasta, a.min_n)
    mask = Mask(nruns, a.n_pad, lengths)
    n_masked = sum(len(v) for v in nruns.values())
    bg = read_bedgraph(a.bedgraph)

    missing = [c for c in bg if c not in lengths]
    if missing:
        sys.exit(f"ERROR: bedgraph has sequences not in the fasta (wrong pairing?): {missing[:5]}")

    med = weighted_median([(v, e - s) for c, iv in bg.items() for s, e, v in iv
                           if not mask.overlaps(c, s, e)])
    if med <= 0:
        sys.exit("ERROR: genome-wide median depth is 0; is this the right bedgraph?")
    print(f"  genome-wide median depth {med:.2f} (N runs masked: {n_masked})")

    gains = call_runs(bg, mask, lambda v: v >= a.high * med, a.merge_gap, a.min_len)
    losses = call_runs(bg, mask, lambda v: v <= a.low * med, a.merge_gap, a.min_len)

    rows = []
    for cls, regs in (("DUP", gains), ("DEL", losses)):
        for chrom, s, e, vals in regs:
            tot = sum(v * w for v, w in vals)
            n = sum(w for _, w in vals)
            mean = tot / n if n else 0.0
            ratio = mean / med
            klass = cls
            if cls == "DEL" and mean == 0:
                klass = "DEL_ZERO"
            rows.append((chrom, s, e, klass, mean, ratio, len(vals)))
    rows.sort(key=lambda r: (r[0], r[1]))

    with open(f"{a.out}.cnv.bed", "w") as fh:
        for chrom, s, e, klass, mean, ratio, nbins in rows:
            name = f"{a.label + '_' if a.label else ''}{klass}_{ratio:.2f}x"
            fh.write(f"{chrom}\t{s}\t{e}\t{name}\t{mean:.1f}\n")
    with open(f"{a.out}.cnv.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\tclass\tmean_depth\tmedian_depth\tratio\tbins\tlength_bp\n")
        for chrom, s, e, klass, mean, ratio, nbins in rows:
            fh.write(f"{chrom}\t{s}\t{e}\t{klass}\t{mean:.2f}\t{med:.2f}\t{ratio:.2f}\t{nbins}\t{e - s}\n")
    with open(f"{a.out}.ngaps.bed", "w") as fh:
        for chrom, iv in nruns.items():
            for s, e in iv:
                fh.write(f"{chrom}\t{s}\t{e}\tN_{e - s}\n")

    if rows:
        print(f"  {'region':<28}{'size':>9}  {'class':<9}{'ratio':>7}  mean depth")
        for chrom, s, e, klass, mean, ratio, nbins in rows:
            print(f"  {chrom + ':' + format(s, ',') + '-' + format(e, ','):<28}"
                  f"{(e - s) / 1000:>8.0f}k  {klass:<9}{ratio:>6.2f}x  {mean:.1f}")
    else:
        print(f"  no region >= {a.high}x or <= {a.low}x median over {a.min_len:,} bp")
    print(f"  {a.out}.cnv.bed / .cnv.tsv / .ngaps.bed")


if __name__ == "__main__":
    main()