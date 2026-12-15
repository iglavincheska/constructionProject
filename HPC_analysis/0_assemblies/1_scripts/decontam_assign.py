#!/usr/bin/env python3
"""
decontam_assign.py <target.sam.txt> <contam.sam.txt> <keep.txt> <assignments.tsv.gz> <summary.tsv> <sample>
                   [--min-mapq 20] [--margin 10] [--hist hist.tsv]
Competitive-mapping decontamination (stringent version of remove_crossconta_26B.sh).
Inputs: primary alignments only ('samtools view -F 2308 | cut -f1-6,12-': name flag chrom pos mapq cigar tags) of the
same reads to the TARGET (own strain) and to the CONTAMINANT (IPO323). Works for pbmm2 or minimap2 -a output
(both write NM). Per read and reference:
    penalty = NM + soft/hard-clipped bases   (clipped bases count as mismatches, so a partial alignment cannot win
                                             just because it is shorter - the flaw of comparing NM alone)
Classes:
    keep_target_only   aligned to target (MAPQ >= min-mapq), no contaminant alignment
    keep               target MAPQ >= min-mapq and penalty_contam - penalty_target >= margin
    contaminant        penalty_target - penalty_contam >= margin
    ambiguous          |difference| < margin  (e.g. sequence identical in both strains)  -> REMOVED
    low_mapq           target MAPQ < min-mapq                                            -> REMOVED
    no_target_aln      not aligned to target                                             -> REMOVED
Only keep* reads are retained. --hist writes the distribution of the difference (expected bimodal: own reads at
large positive values, IPO323 reads at large negative values) to check the margin.
"""
import sys, re, gzip, argparse, collections
ap = argparse.ArgumentParser()
for x in ("target", "contam", "keep", "assign", "summary", "sample"):
    ap.add_argument(x)
ap.add_argument("--min-mapq", type=int, default=20)
ap.add_argument("--margin", type=int, default=10)
ap.add_argument("--hist", help="histogram of penalty_contam - penalty_target (reads aligned to both, target MAPQ ok)")
a = ap.parse_args()
CLIP = re.compile(r"(\d+)[SH]")

def load(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            nm = None
            for tag in f[6:]:
                if tag.startswith("NM:i:"):
                    nm = int(tag[5:]); break
            if nm is None:
                sys.exit(f"ERROR: no NM tag in {path}")
            if f[0] in d:
                sys.exit(f"ERROR: read {f[0]} has >1 primary alignment in {path} (duplicate read names?)")
            d[f[0]] = (nm + sum(int(c) for c in CLIP.findall(f[5])), int(f[4]))
    return d

t, c = load(a.target), load(a.contam)
n = collections.Counter()
h = collections.Counter()
EDGES = [-1000, -200, -100, -50, -20, -10, -5, 0, 5, 10, 20, 50, 100, 200, 1000]
def bin_of(d):
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        if lo <= d < hi:
            return f"[{lo},{hi})"
    return "<-1000" if d < EDGES[0] else ">=1000"
with open(a.keep, "w") as keep, gzip.open(a.assign, "wt") as out:
    out.write("read\tpenalty_target\tmapq_target\tpenalty_contam\tclass\n")
    for r in set(t) | set(c):
        pt, mq = t.get(r, (None, None)); pc = c.get(r, (None, None))[0]
        if pt is None:
            cl = "no_target_aln"
        elif mq < a.min_mapq:
            cl = "low_mapq"
        elif pc is None:
            cl = "keep_target_only"
        else:
            d = pc - pt                       # > 0: read fits its own strain better than IPO323
            h[bin_of(d)] += 1
            cl = "keep" if d >= a.margin else ("contaminant" if d <= -a.margin else "ambiguous")
        n[cl] += 1
        out.write(f"{r}\t{pt}\t{mq}\t{pc}\t{cl}\n")
        if cl.startswith("keep"):
            keep.write(r + "\n")
tot = sum(n.values()); kept = n["keep"] + n["keep_target_only"]
cls = ["keep", "keep_target_only", "contaminant", "ambiguous", "low_mapq", "no_target_aln"]
with open(a.summary, "w") as fh:
    fh.write("\t".join(["sample", "reads_aligned_any", "reads_kept", "pct_kept", "pct_contaminant"] + cls) + "\n")
    fh.write("\t".join(map(str, [a.sample, tot, kept, round(100 * kept / max(tot, 1), 2),
                                 round(100 * n["contaminant"] / max(tot, 1), 2)] + [n[k] for k in cls])) + "\n")
if a.hist:
    order = (["<-1000"] + [f"[{lo},{hi})" for lo, hi in zip(EDGES[:-1], EDGES[1:])] + [">=1000"])
    with open(a.hist, "w") as fh:
        fh.write("penalty_contam_minus_target\treads\n")
        fh.writelines(f"{b}\t{h[b]}\n" for b in order)
    print(open(a.hist).read())
print(open(a.summary).read())
