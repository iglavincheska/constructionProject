#!/usr/bin/env python3
"""
coverage_bins.py -- binned depth, spanning reads and flags from one BAM.

Replaces the per-bin BAM querying of flag_spanning_drops.py with a single pass
over the alignments, because at 10 bp bins a 40 Mb genome has 4 million bins per
mapping and per-bin queries do not finish. Everything is accumulated into
difference arrays, so the cost is O(reads + genome) regardless of bin size.

Per bin it reports
  spanning_reads      alignments covering the WHOLE bin
  mean_depth          mean per-base depth in the bin
  reads_overlapping   alignments with any overlap
  flag                see below

Flags (several are joined with ';')
  NO_READS        no alignment overlaps the bin at all
  DEPTH_NO_SPAN   depth at or above --min-depth-fraction of the genome median,
                  but not one alignment spans the bin: every read starts or ends
                  inside it, which is what a misjoin or a collapsed repeat looks
                  like. NOT raised on the first or last bin of a sequence, where
                  no read can span by construction, nor beside an N gap for the
                  same reason.
  DUP             mean depth above --dup-ratio times the genome median
  N_GAP           the bin lies in an N run (from --n-bed); no other flag is
                  raised there, since a gap has no reads by construction

The median is length-weighted across bins with sequence, N runs excluded, and
is this mapping's own median, so samples of different coverage stay comparable.

Outputs (<prefix> = --out)
  <prefix>.all.tsv[.gz]        every bin, the columns above
  <prefix>.flagged.bed         flagged bins only, as BED with the flag in col 4
  <prefix>.depth.bedgraph[.gz] chrom, start, end, mean_depth

Usage
  coverage_bins.py --bam x.bam --bin-size 1000 --out x.bin1kb \\
                   --n-bed genome.ngaps.bed
"""
import argparse
import gzip
import os
import sys

import numpy as np

try:
    import pysam
except ImportError:
    sys.exit("ERROR: pysam is required (conda install -c bioconda pysam)")


def opener(path, gz):
    return gzip.open(path + ".gz", "wt") if gz else open(path, "w")


def read_bed(path):
    """{chrom: [(start, end)]} from a BED, merged."""
    raw = {}
    if not path:
        return raw
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                raw.setdefault(f[0], []).append((int(f[1]), int(f[2])))
            except ValueError:
                continue
    out = {}
    for c, iv in raw.items():
        merged = []
        for s, e in sorted(iv):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[c] = merged
    return out


def bin_counts(starts, ends, length, bin_size):
    """Per-bin spanning, mean depth and overlapping counts for one sequence.

    starts/ends are 0-based half-open alignment intervals on this sequence.
    """
    nbins = (length + bin_size - 1) // bin_size
    edges = np.arange(0, length, bin_size, dtype=np.int64)
    width = np.diff(np.append(edges, length))

    if len(starts) == 0:
        return (np.zeros(nbins, np.int64), np.zeros(nbins, np.float64),
                np.zeros(nbins, np.int64), edges, width)

    # per-base depth, then sum within each bin
    diff = np.zeros(length + 1, np.int32)
    np.add.at(diff, starts, 1)
    np.add.at(diff, ends, -1)
    depth = np.cumsum(diff[:length], dtype=np.int64)
    bin_sum = np.add.reduceat(depth, edges)
    mean_depth = bin_sum / width

    # overlapping: bins floor(s/bin) .. floor((e-1)/bin)
    ov = np.zeros(nbins + 1, np.int32)
    np.add.at(ov, starts // bin_size, 1)
    np.add.at(ov, (ends - 1) // bin_size + 1, -1)
    overlapping = np.cumsum(ov[:nbins], dtype=np.int64)

    # spanning: bins wholly inside [s, e) -> ceil(s/bin) .. floor(e/bin)-1
    first = -(-starts // bin_size)
    last = ends // bin_size - 1
    ok = last >= first
    sp = np.zeros(nbins + 1, np.int32)
    if ok.any():
        np.add.at(sp, first[ok], 1)
        np.add.at(sp, last[ok] + 1, -1)
    spanning = np.cumsum(sp[:nbins], dtype=np.int64)

    return spanning, mean_depth, overlapping, edges, width


def weighted_median(values, weights):
    order = np.argsort(values)
    v, w = values[order], weights[order]
    c = np.cumsum(w)
    if c[-1] == 0:
        return 0.0
    return float(v[np.searchsorted(c, c[-1] / 2.0)])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--bin-size", type=int, required=True)
    ap.add_argument("--mapq", type=int, default=0)
    ap.add_argument("--n-bed", help="BED of N runs, from n_regions.py")
    ap.add_argument("--min-depth-fraction", type=float, default=0.25,
                    help="DEPTH_NO_SPAN needs at least this fraction of the genome median "
                         "(default: 0.25)")
    ap.add_argument("--dup-ratio", type=float, default=1.8,
                    help="DUP above this multiple of the genome median (default: 1.8)")
    ap.add_argument("--edge-bins", type=int, default=1,
                    help="suppress DEPTH_NO_SPAN within this many bins of a sequence end "
                         "or an N gap, where no read can span (default: 1)")
    ap.add_argument("--no-supplementary", action="store_true",
                    help="drop supplementary alignments; by default each piece of a split "
                         "read counts as its own interval, which is what makes a breakpoint "
                         "show up as a spanning drop")
    ap.add_argument("--gzip", choices=["auto", "yes", "no"], default="auto",
                    help="compress the per-bin table and bedgraph; 'auto' compresses when "
                         "--bin-size is below 1000 (default: auto)")
    a = ap.parse_args()

    gz = a.gzip == "yes" or (a.gzip == "auto" and a.bin_size < 1000)
    nbed = read_bed(a.n_bed)

    bam = pysam.AlignmentFile(a.bam, "rb")
    refs = list(zip(bam.references, bam.lengths))
    if not refs:
        sys.exit(f"ERROR: no reference sequences in {a.bam}")

    # ---- pass 1: per-sequence arrays ---------------------------------------
    per = {}
    for chrom, length in refs:
        starts, ends = [], []
        for r in bam.fetch(chrom):
            if r.is_unmapped or r.is_secondary:
                continue
            if a.no_supplementary and r.is_supplementary:
                continue
            if r.mapping_quality < a.mapq:
                continue
            s, e = r.reference_start, r.reference_end
            if e is None or e <= s:
                continue
            starts.append(s)
            ends.append(min(e, length))
        sa = np.asarray(starts, np.int64)
        ea = np.asarray(ends, np.int64)
        per[chrom] = bin_counts(sa, ea, length, a.bin_size) + (length, len(starts))

    # ---- genome median, N bins excluded -------------------------------------
    vals, wts = [], []
    for chrom, length in refs:
        spanning, mean_depth, overlapping, edges, width, _, _ = per[chrom]
        mask = np.ones(len(edges), bool)
        for s, e in nbed.get(chrom, []):
            mask[s // a.bin_size:(e - 1) // a.bin_size + 1] = False
        if mask.any():
            vals.append(mean_depth[mask])
            wts.append(width[mask])
    median = weighted_median(np.concatenate(vals), np.concatenate(wts)) if vals else 0.0
    if median <= 0:
        print(f"  [WARN] genome median depth is {median}; DUP and DEPTH_NO_SPAN "
              f"thresholds cannot be applied", file=sys.stderr)

    dup_cut = a.dup_ratio * median
    span_cut = a.min_depth_fraction * median
    print(f"  {os.path.basename(a.bam)}  bin={a.bin_size}  "
          f"median depth={median:.2f}  DUP>{dup_cut:.2f}  DEPTH_NO_SPAN>={span_cut:.2f}")

    # ---- pass 2: flags and output -------------------------------------------
    tsv_path = f"{a.out}.all.tsv"
    bg_path = f"{a.out}.depth.bedgraph"
    bed_path = f"{a.out}.flagged.bed"
    counts = {"NO_READS": 0, "DEPTH_NO_SPAN": 0, "DUP": 0, "N_GAP": 0}

    with opener(tsv_path, gz) as tsv, opener(bg_path, gz) as bg, open(bed_path, "w") as bed:
        tsv.write("chrom\tbin_start\tbin_end\tspanning_reads\tmean_depth\t"
                  "reads_overlapping\tflag\n")
        for chrom, length in refs:
            spanning, mean_depth, overlapping, edges, width, _, _ = per[chrom]
            nb = len(edges)

            is_n = np.zeros(nb, bool)
            for s, e in nbed.get(chrom, []):
                is_n[s // a.bin_size:(e - 1) // a.bin_size + 1] = True

            # bins where no read can span: sequence ends, and the edges of N gaps
            no_span_possible = is_n.copy()
            k = max(0, a.edge_bins)
            if k:
                no_span_possible[:k] = True
                no_span_possible[nb - k:] = True
                if is_n.any():
                    idx = np.flatnonzero(is_n)
                    for off in range(1, k + 1):
                        no_span_possible[np.clip(idx - off, 0, nb - 1)] = True
                        no_span_possible[np.clip(idx + off, 0, nb - 1)] = True

            f_dup = (median > 0) & (mean_depth > dup_cut) & ~is_n
            f_none = (overlapping == 0) & ~is_n
            f_nospan = ((spanning == 0) & (mean_depth >= span_cut) & (median > 0)
                        & ~no_span_possible & ~f_none)

            for i in range(nb):
                tags = []
                if is_n[i]:
                    tags.append("N_GAP")
                else:
                    if f_none[i]:
                        tags.append("NO_READS")
                    if f_nospan[i]:
                        tags.append("DEPTH_NO_SPAN")
                    if f_dup[i]:
                        tags.append("DUP")
                flag = ";".join(tags)
                s, e = int(edges[i]), int(edges[i]) + int(width[i])
                tsv.write(f"{chrom}\t{s}\t{e}\t{int(spanning[i])}\t{mean_depth[i]:.2f}\t"
                          f"{int(overlapping[i])}\t{flag}\n")
                bg.write(f"{chrom}\t{s}\t{e}\t{mean_depth[i]:.2f}\n")
                if flag:
                    bed.write(f"{chrom}\t{s}\t{e}\t{flag}\t{mean_depth[i]:.2f}\n")
                    for t in tags:
                        counts[t] += 1

    bam.close()
    suffix = ".gz" if gz else ""
    print(f"    flagged bins: " + "  ".join(f"{k}={v}" for k, v in counts.items()))
    print(f"    {tsv_path}{suffix}")
    print(f"    {bg_path}{suffix}")
    print(f"    {bed_path}")


if __name__ == "__main__":
    main()