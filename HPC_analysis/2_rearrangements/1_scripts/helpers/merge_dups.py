#!/usr/bin/env python3
"""Merge classify_dups per-bin calls into regions with base-resolution edges.

Two steps:
  1. runs of bins carrying the same label are merged, tolerating dropouts
     (a bin that fell just under threshold does not split a region)
  2. each merged region's edges are refined by walking per-base depth from
     a padded window and finding where a rolling mean crosses the threshold

Edges are coverage-derived, so they are accurate to roughly the rolling
window, not to the base. For an exact breakpoint, take the boundary of the
corresponding alignment record in the reference PAF instead.

Usage:
  merge_dups.py bins.tsv --bam self.bam --fai asm.fa.fai --baseline 34.3
"""
import argparse
import subprocess
import sys


def read_bins(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 4:
                continue
            try:
                rows.append((f[0], int(f[1]), int(f[2]), f[3]))
            except ValueError:
                continue
    return rows


def read_fai(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            f = line.split('\t')
            lengths[f[0]] = int(f[1])
    return lengths


def merge(rows, gap):
    out = []
    for c, s, e, lab in sorted(rows, key=lambda x: (x[0], x[1])):
        if out and out[-1][0] == c and out[-1][3] == lab and s - out[-1][2] <= gap:
            out[-1][2] = max(out[-1][2], e)
            out[-1][4] += 1
        else:
            out.append([c, s, e, lab, 1])
    return out


def depth_array(bam, chrom, start, end, minmq):
    """Depth at each 1-based position start..end; 0 where samtools reports none."""
    n = end - start + 1
    d = [0] * n
    p = subprocess.run(
        ["samtools", "depth", "-a", "-Q", str(minmq),
         "-r", "%s:%d-%d" % (chrom, start, end), bam],
        capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write("samtools depth failed on %s:%d-%d\n%s\n"
                         % (chrom, start, end, p.stderr.strip()))
        return None
    for line in p.stdout.splitlines():
        f = line.split('\t')
        i = int(f[1]) - start
        if 0 <= i < n:
            d[i] = int(f[2])
    return d


def rolling_mean(d, w):
    half = w // 2
    cs = [0]
    for x in d:
        cs.append(cs[-1] + x)
    out = []
    for i in range(len(d)):
        a = max(0, i - half)
        b = min(len(d), i + half + 1)
        out.append((cs[b] - cs[a]) / float(b - a))
    return out


def refine(bam, chrom, s, e, pad, thresh, win, minmq, chrom_len):
    lo = max(1, s - pad)
    hi = e + pad
    if chrom_len:
        hi = min(chrom_len, hi)
    d = depth_array(bam, chrom, lo, hi, minmq)
    if d is None:
        return None
    r = rolling_mean(d, win)
    above = [i for i, v in enumerate(r) if v >= thresh]
    if not above:
        return None
    i0, i1 = above[0], above[-1]
    span = d[i0:i1 + 1]
    mean = sum(span) / float(len(span))
    return lo + i0, lo + i1, mean


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bins')
    ap.add_argument('--bam', required=True,
                    help='self BAM (reads mapped to this assembly)')
    ap.add_argument('--fai', help='assembly .fai, to clamp refinement windows')
    ap.add_argument('--baseline', type=float, required=True,
                    help='single-copy depth in the same frame as --bam')
    ap.add_argument('--ratio', type=float, default=1.5,
                    help='edge threshold as a multiple of baseline (default 1.5)')
    ap.add_argument('--gap', type=int, default=3000,
                    help='merge bins separated by up to this many bp (default 3000)')
    ap.add_argument('--pad', type=int, default=10000,
                    help='bp searched either side when refining (default 10000)')
    ap.add_argument('--window', type=int, default=400,
                    help='rolling mean window for edge detection (default 400)')
    ap.add_argument('--minmq', type=int, default=0,
                    help='samtools depth -Q (default 0; see note below)')
    ap.add_argument('--min-length', type=int, default=0,
                    help='drop merged regions shorter than this')
    args = ap.parse_args()

    # -Q must stay 0: filtering by MAPQ inverts the signal, because a
    # duplicated region's reads are the ones that lose their MAPQ.
    if args.minmq > 0:
        sys.stderr.write("WARNING: --minmq > 0 depletes duplicated regions "
                         "rather than enriching them; edges will be wrong.\n")

    lengths = read_fai(args.fai) if args.fai else {}
    thresh = args.baseline * args.ratio

    regions = merge(read_bins(args.bins), args.gap)

    refined = []
    for c, s, e, lab, nb in regions:
        r = refine(args.bam, c, s, e, args.pad, thresh, args.window,
                   args.minmq, lengths.get(c))
        if r is None:
            refined.append([c, s, e, lab, nb, 'bins'])
        else:
            refined.append([c, r[0], r[1], lab, nb, 'depth'])

    # Refinement pads each region outward, so two runs split by a dropout
    # wider than --gap can grow into one another. Coalesce those here.
    coalesced = []
    for c, s, e, lab, nb, how in sorted(refined, key=lambda x: (x[0], x[1])):
        prev = coalesced[-1] if coalesced else None
        if prev and prev[0] == c and prev[3] == lab and s <= prev[2]:
            prev[2] = max(prev[2], e)
            prev[4] += nb
            if how != prev[5]:
                prev[5] = 'mixed'
        else:
            coalesced.append([c, s, e, lab, nb, how])

    print('\t'.join(['chrom', 'start', 'end', 'length', 'label',
                     'mean_depth', 'est_copies', 'n_bins', 'edges']))
    for c, s, e, lab, nb, how in coalesced:
        if args.min_length and (e - s) < args.min_length:
            continue
        d = depth_array(args.bam, c, s, e, args.minmq)
        mean = sum(d) / float(len(d)) if d else float('nan')
        est = mean / args.baseline if mean == mean else float('nan')
        print('%s\t%d\t%d\t%d\t%s\t%.1f\t%.2f\t%d\t%s'
              % (c, s, e, e - s, lab, mean, est, nb, how))


if __name__ == '__main__':
    main()