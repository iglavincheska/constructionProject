#!/usr/bin/env python3
"""
flag_spanning_drops.py
Genome-wide scan: flag bins with normal depth but zero spanning reads.

Outputs:
  <prefix>.flagged.bed      — regions to investigate (BED4)
  <prefix>.depth.bedgraph   — mean depth per bin (UCSC bedGraph)
  <prefix>.spanning.bedgraph — spanning read count per bin (UCSC bedGraph)
  <prefix>.all.tsv          — full table for every bin

  
First run:
minimap2 -ax map-pb data/00_genomes/post_evol_assemblies/IPO323_18C_evolved_sc_whic.fa ~/packages/TrEMOLO/IPO323/data/IPO323_dim2_18C_R2_sc.ccs.merged.fastq.gz \  | samtools sort -o IPO323_dim2_pacbio_evolved_vs_evolved.bam
samtools index IPO323_dim2_pacbio_evolved_vs_evolved.bam


Usage:
    python flag_spanning_drops.py \
        --bam pacbio_vs_evolved.bam \
        --bin-size 1000 \
        --min-depth-fraction 0.25 \
        --out genome_spanning
"""

import argparse
import pysam
import subprocess
import numpy as np
import sys
import csv
from collections import defaultdict

# ── CLI ───────────────────────────────────────────────────────────────────────
parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--bam",               required=True)
parser.add_argument("--bin-size",          type=int,   default=1000)
parser.add_argument("--min-depth-fraction",type=float, default=0.25,
                    help="Flag bin if depth > this fraction of genome median (default 0.25)")
parser.add_argument("--mapq",              type=int,   default=1)
parser.add_argument("--out",               default="genome_spanning")
parser.add_argument("--chroms",            default=None,
                    help="Comma-separated list of chroms to process (default: all)")
args = parser.parse_args()

BIN    = args.bin_size
MAPQ   = args.mapq
PREFIX = args.out

# ── Get chromosome lengths from BAM header ────────────────────────────────────
print("Reading BAM header...")
with pysam.AlignmentFile(args.bam, "rb") as bam:
    chrom_lengths = {sq["SN"]: sq["LN"] for sq in bam.header["SQ"]}

if args.chroms:
    keep = set(args.chroms.split(","))
    chrom_lengths = {k: v for k, v in chrom_lengths.items() if k in keep}

chroms = sorted(chrom_lengths.keys())
print(f"  {len(chroms)} chromosomes, total {sum(chrom_lengths.values()):,} bp")

# ── Step 1: depth per bin via samtools depth (fast) ───────────────────────────
print("Calculating depth with samtools depth...")

# samtools depth -a gives per-base depth including zero-coverage positions
depth_cmd = ["samtools", "depth", "-a", "-Q", str(MAPQ), args.bam]
proc = subprocess.Popen(depth_cmd, stdout=subprocess.PIPE, text=True)

# Accumulate depth into bins
bin_depth_sum   = defaultdict(lambda: defaultdict(float))
bin_depth_count = defaultdict(lambda: defaultdict(int))

for line in proc.stdout:
    chrom, pos, d = line.rstrip().split("\t")
    if chrom not in chrom_lengths:
        continue
    pos = int(pos) - 1   # convert to 0-based
    b   = pos // BIN
    bin_depth_sum[chrom][b]   += float(d)
    bin_depth_count[chrom][b] += 1

proc.wait()
print("  Done.")

# Compute mean depth per bin
bin_mean_depth = {}
for chrom in chroms:
    bin_mean_depth[chrom] = {}
    n_bins = chrom_lengths[chrom] // BIN + 1
    for b in range(n_bins):
        cnt = bin_depth_count[chrom].get(b, 0)
        s   = bin_depth_sum[chrom].get(b, 0.0)
        bin_mean_depth[chrom][b] = s / cnt if cnt > 0 else 0.0

# Genome-wide median depth (for threshold)
all_depths = [v for chrom in chroms
              for v in bin_mean_depth[chrom].values() if v > 0]
genome_median = float(np.median(all_depths))
depth_threshold = genome_median * args.min_depth_fraction
print(f"  Genome-wide median depth: {genome_median:.1f}x")
print(f"  Flagging threshold (>{args.min_depth_fraction:.0%} of median): >{depth_threshold:.1f}x")

# ── Step 2: spanning reads per bin via pysam ──────────────────────────────────
print("Counting spanning reads per bin...")

bin_spanning = defaultdict(lambda: defaultdict(int))
bin_overlap  = defaultdict(lambda: defaultdict(int))

with pysam.AlignmentFile(args.bam, "rb") as bam:
    for chrom in chroms:
        chrom_len = chrom_lengths[chrom]
        n_bins    = chrom_len // BIN + 1
        sys.stdout.write(f"  {chrom} ({chrom_len:,} bp, {n_bins} bins)...\r")
        sys.stdout.flush()

        for b in range(n_bins):
            bstart = b * BIN
            bend   = min(bstart + BIN, chrom_len)

            for read in bam.fetch(chrom, bstart, bend):
                if (read.is_unmapped or read.is_secondary
                        or read.is_supplementary
                        or read.mapping_quality < MAPQ):
                    continue
                rstart = read.reference_start
                rend   = read.reference_end
                bin_overlap[chrom][b] += 1
                if rstart < bstart and rend > bend:
                    bin_spanning[chrom][b] += 1

print(f"\n  Done.")

# ── Step 3: write outputs ─────────────────────────────────────────────────────
print("Writing output files...")

tsv_path      = f"{PREFIX}.all.tsv"
flag_bed_path = f"{PREFIX}.flagged.bed"
dep_bg_path   = f"{PREFIX}.depth.bedgraph"
span_bg_path  = f"{PREFIX}.spanning.bedgraph"

flagged_regions = []   # (chrom, start, end, reason)

with open(tsv_path, "w", newline="") as ft, \
     open(dep_bg_path, "w") as fd, \
     open(span_bg_path, "w") as fs:

    # bedGraph headers
    fd.write('track type=bedGraph name="mean_depth" visibility=full color=70,130,180\n')
    fs.write('track type=bedGraph name="spanning_reads" visibility=full color=220,80,50\n')

    writer = csv.writer(ft, delimiter="\t")
    writer.writerow(["chrom","bin_start","bin_end",
                     "spanning_reads","mean_depth","reads_overlapping","flag"])

    for chrom in chroms:
        chrom_len = chrom_lengths[chrom]
        n_bins    = chrom_len // BIN + 1

        for b in range(n_bins):
            bstart = b * BIN
            bend   = min(bstart + BIN, chrom_len)
            depth  = bin_mean_depth[chrom].get(b, 0.0)
            span   = bin_spanning[chrom].get(b, 0)
            over   = bin_overlap[chrom].get(b, 0)

            # Flag: has coverage but zero spanning reads
            flag = ""
            if span == 0 and depth >= depth_threshold:
                flag = "DEPTH_NO_SPAN"
                flagged_regions.append((chrom, bstart, bend, flag, depth, over))

            writer.writerow([chrom, bstart, bend, span,
                             f"{depth:.2f}", over, flag])

            # bedGraphs
            fd.write(f"{chrom}\t{bstart}\t{bend}\t{depth:.2f}\n")
            fs.write(f"{chrom}\t{bstart}\t{bend}\t{span}\n")

# ── Step 4: merge adjacent flagged bins → BED ─────────────────────────────────
def merge_flagged(regions):
    """Merge adjacent/overlapping flagged bins on the same chrom."""
    if not regions:
        return []
    regions = sorted(regions, key=lambda x: (x[0], x[1]))
    merged  = []
    cur_chr, cur_s, cur_e, cur_flag, cur_max_dep, cur_max_ov = regions[0]
    for chrom, s, e, flag, depth, over in regions[1:]:
        if chrom == cur_chr and s <= cur_e:
            cur_e      = max(cur_e, e)
            cur_max_dep = max(cur_max_dep, depth)
            cur_max_ov  = max(cur_max_ov, over)
        else:
            merged.append((cur_chr, cur_s, cur_e, cur_flag, cur_max_dep, cur_max_ov))
            cur_chr, cur_s, cur_e = chrom, s, e
            cur_max_dep, cur_max_ov = depth, over
    merged.append((cur_chr, cur_s, cur_e, cur_flag, cur_max_dep, cur_max_ov))
    return merged

merged = merge_flagged(flagged_regions)

with open(flag_bed_path, "w") as fb:
    fb.write('track name="spanning_drops" description="Depth OK, spanning=0" '
             'itemRgb="On"\n')
    for chrom, s, e, flag, depth, over in merged:
        size   = e - s
        # colour by size: small (1-2 bins) = orange, larger = red
        colour = "255,140,0" if size <= BIN * 2 else "220,20,60"
        fb.write(f"{chrom}\t{s}\t{e}\t{flag}|dep={depth:.0f}x|ov={over}\t"
                 f"0\t.\t{s}\t{e}\t{colour}\n")

# ── Summary ───────────────────────────────────────────────────────────────────
print(f"\n=== Summary ===")
print(f"Total flagged bins (raw)   : {len(flagged_regions)}")
print(f"Merged flagged regions     : {len(merged)}")
print(f"\nTop flagged regions by depth:")
print(f"{'chrom':<30} {'start':>10} {'end':>10} {'size_kb':>8} {'depth':>8} {'overlap':>8}")
for chrom, s, e, flag, depth, over in sorted(merged, key=lambda x: -x[4])[:20]:
    print(f"{chrom:<30} {s:>10,} {e:>10,} {(e-s)//1000:>7}kb {depth:>8.1f} {over:>8}")

print(f"\nOutputs:")
print(f"  {tsv_path}")
print(f"  {flag_bed_path}     ← load in IGV/genome browser")
print(f"  {dep_bg_path}")
print(f"  {span_bg_path}")