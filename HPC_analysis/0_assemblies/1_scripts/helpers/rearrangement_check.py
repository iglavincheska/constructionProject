#!/usr/bin/env python3
"""
rearrangement_check.py -- rearrangements between a reference and a new
assembly, checked against HiFi spanning-read evidence.

Inputs
  --paf           minimap2 -cx asm5 alignment, query = new assembly, target = reference
  --ref-fa / --new-fa
  --ref-span / --ref-depth   bedgraphs of the sample's reads mapped to the REFERENCE
  --new-span / --new-depth   bedgraphs of the sample's reads mapped to the NEW assembly

What it does
  Junctions are called from consecutive alignment blocks along each new
  scaffold. Between blocks a and b:
     INTERCHROM  a and b on different reference chromosomes (fusion in new assembly)
     INVERSION   same chromosome, strand flips
     DEL / INS   same chromosome and strand, reference gap and new gap differ by > --sv-min
     BACKJUMP    same chromosome and strand, b starts > --sv-min before a ends on the
                 reference (duplication / transposition)

  1-2  each junction's two REFERENCE breakpoints (posA, posB) are checked in the
       sample-vs-reference spanning bedgraph: 0 spanning reads in +-window
       -> CONFIRMED (the reference adjacency is absent in the sample); >0 -> FLAG.
       BACKJUMP (duplication): one copy keeps the reference adjacency, so spanning
       reads are expected; instead the mean depth over the duplicated reference
       stretch must be >= --high-depth x genome-wide median (CONFIRMED), else FLAG.
       INS: the reference adjacency stays intact; only the new side is tested.
  3-4  each junction's position in the NEW assembly is checked in the
       sample-vs-new spanning bedgraph: >0 spanning reads -> CONFIRMED (reads run
       continuously through the join); 0 -> FLAG.
  5    every run of 0-spanning bins in the new assembly is reported (BED).
  6    every run of bins with depth > --high-depth x genome-wide median (BED).

  Reference breakpoints within --ref-end-margin of a chromosome end get
  CHROM_END: an end-to-end fusion breaks no reference adjacency, so there is
  nothing to test there; it does not count as flagged.

  N runs (>= --min-n) in either genome are masked (+- --n-pad). A breakpoint in a
  masked region gets status MASKED_NGAP and is never counted as flagged. On the
  NEW side this marks a join made across a scaffolding gap: there is no read
  evidence for it by construction, so check it with Hi-C, not reads.

Outputs (prefix --out)
  .rearrangements.vcf   BND pairs in REFERENCE coordinates, new-assembly position
                        and all check results in INFO, verdict in FILTER
  .junctions.tsv        one row per junction, both coordinate systems
  .junctions_new.bed    junctions in NEW coordinates
  .new_zero_span.bed    step 5
  .new_high_depth.bed   step 6
  .ngaps_ref.bed / .ngaps_new.bed   masked N runs
"""
import argparse
import bisect
import os
import re
import sys
from collections import defaultdict


# ----------------------------------------------------------------- inputs ----
def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    if not seqs:
        sys.exit(f"ERROR: no sequences in {path}")
    return seqs


def n_runs(seqs, min_len):
    runs = defaultdict(list)
    for chrom, s in seqs.items():
        for m in re.finditer(r"[Nn]+", s):
            if m.end() - m.start() >= min_len:
                runs[chrom].append((m.start(), m.end()))
    return runs


class Intervals:
    """Sorted, non-overlapping intervals per chromosome; fast overlap test."""
    def __init__(self, runs, pad=0, lengths=None):
        self.d = {}
        for chrom, iv in runs.items():
            L = lengths.get(chrom) if lengths else None
            merged = []
            for s, e in sorted(iv):
                s, e = max(0, s - pad), e + pad
                if L is not None:
                    e = min(e, L)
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

    def items(self):
        for chrom, (starts, ends) in self.d.items():
            for s, e in zip(starts, ends):
                yield chrom, s, e


class BedGraph:
    """Bedgraph track. Positions not covered by any interval count as 0."""
    def __init__(self, path):
        raw = defaultdict(list)
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 4:
                    sys.exit(f"ERROR: {path}: expected 4+ tab-separated columns, got: {line.strip()}")
                raw[f[0]].append((int(f[1]), int(f[2]), float(f[3])))
        if not raw:
            sys.exit(f"ERROR: {path} is empty")
        self.d = {}
        for chrom, iv in raw.items():
            iv.sort()
            self.d[chrom] = ([x[0] for x in iv], [x[1] for x in iv], [x[2] for x in iv])

    def segments(self, chrom, s, e):
        """Yield (seg_start, seg_end, value) tiling [s, e), gaps as value 0."""
        if chrom not in self.d:
            yield (s, e, 0.0)
            return
        starts, ends, vals = self.d[chrom]
        i = max(0, bisect.bisect_right(starts, s) - 1)
        pos = s
        while i < len(starts) and starts[i] < e:
            a, b, v = max(starts[i], s), min(ends[i], e), vals[i]
            if b > pos:
                if a > pos:
                    yield (pos, a, 0.0)
                yield (max(a, pos), b, v)
                pos = b
            i += 1
        if pos < e:
            yield (pos, e, 0.0)

    def stats(self, chrom, s, e):
        """(min, length-weighted mean) over [s, e)."""
        if e <= s:
            return 0.0, 0.0
        mn, tot = None, 0.0
        for a, b, v in self.segments(chrom, s, e):
            mn = v if mn is None else min(mn, v)
            tot += v * (b - a)
        return (mn or 0.0), tot / (e - s)


def read_paf(path, min_block, min_mapq):
    blocks = defaultdict(list)
    n_all = n_kept = 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            n_all += 1
            tags = dict(t.split(":", 1) for t in f[12:] if t.count(":") >= 2)
            if tags.get("tp", "A:P")[-1] not in "PI":
                continue
            q, qlen, qs, qe, strand, t, tlen, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8])
            if qe - qs < min_block or int(f[11]) < min_mapq:
                continue
            n_kept += 1
            blocks[q].append(dict(q=q, qs=qs, qe=qe, strand=strand, t=t, ts=ts, te=te))
    print(f"PAF: {n_all} alignments, {n_kept} blocks >= {min_block} bp and MAPQ >= {min_mapq}")
    return blocks


# -------------------------------------------------------------- junctions ----
def drop_contained(bl, frac=0.8):
    """Sort by query start; drop blocks mostly inside an already-kept block (repeats)."""
    kept = []
    for b in sorted(bl, key=lambda x: (x["qs"], -(x["qe"] - x["qs"]))):
        if kept:
            p = kept[-1]
            ov = min(p["qe"], b["qe"]) - max(p["qs"], b["qs"])
            if ov > frac * (b["qe"] - b["qs"]):
                continue
        kept.append(b)
    return kept


def classify(a, b, sv_min):
    qgap = b["qs"] - a["qe"]
    if a["t"] != b["t"]:
        return "INTERCHROM"
    if a["strand"] != b["strand"]:
        return "INVERSION"
    rgap = (b["ts"] - a["te"]) if a["strand"] == "+" else (a["ts"] - b["te"])
    if rgap < -sv_min:
        return "BACKJUMP"
    if rgap - qgap > sv_min:
        return "DEL"
    if qgap - rgap > sv_min:
        return "INS"
    return None


def ref_breakpoints(a, b):
    """1-based reference breakpoint positions and the side the kept sequence lies on.
    posA: last aligned ref base of block a, in the direction the new scaffold runs.
    posB: first aligned ref base of block b, in that direction."""
    if a["strand"] == "+":
        posA, sideA = a["te"], "left"      # ref sequence to the left of posA is kept
    else:
        posA, sideA = a["ts"] + 1, "right"
    if b["strand"] == "+":
        posB, sideB = b["ts"] + 1, "right"  # ref sequence to the right of posB follows
    else:
        posB, sideB = b["te"], "left"
    return posA, sideA, posB, sideB


def bnd_alts(refA, chrA, posA, sideA, refB, chrB, posB, sideB):
    """VCF 4.2 breakend ALTs for the record at A and its mate at B."""
    pB, pA = f"{chrB}:{posB}", f"{chrA}:{posA}"
    if sideA == "left" and sideB == "right":
        return f"{refA}[{pB}[", f"]{pA}]{refB}"
    if sideA == "left" and sideB == "left":
        return f"{refA}]{pB}]", f"{refB}]{pA}]"
    if sideA == "right" and sideB == "left":
        return f"]{pB}]{refA}", f"{refB}[{pA}["
    return f"[{pB}[{refA}", f"[{pA}[{refB}"      # right, right


# ------------------------------------------------------------------ checks ----
def check_ref(span, depth, mask, chrom, pos, window, L, end_margin):
    # Within end_margin of a chromosome end there is no reference adjacency to
    # break (end-to-end fusion, or blocks stopping in telomeric repeats).
    if pos - 1 < end_margin or L - pos < end_margin:
        return "CHROM_END", None, None
    s, e = max(0, pos - 1 - window), min(L, pos + window)
    if mask.overlaps(chrom, s, e):
        return "MASKED_NGAP", None, None
    mn, _ = span.stats(chrom, s, e)
    _, dmean = depth.stats(chrom, s, e)
    if dmean == 0:
        return "NOCOV", mn, dmean
    return ("CONFIRMED" if mn == 0 else "FLAG"), mn, dmean


def check_new(span, depth, mask, chrom, qa, qb, window, L):
    s, e = max(0, min(qa, qb) - window), min(L, max(qa, qb) + window)
    if mask.overlaps(chrom, s, e):
        return "MASKED_NGAP", None, None
    mn, _ = span.stats(chrom, s, e)
    _, dmean = depth.stats(chrom, s, e)
    return ("CONFIRMED" if mn > 0 else "FLAG"), mn, dmean


def runs_where(track, chrom, L, pred, step):
    """Merged [s, e) runs where pred(value) holds, walking the track at `step` resolution."""
    out, cur = [], None
    for a, b, v in track.segments(chrom, 0, L):
        if pred(v):
            if cur and a <= cur[1]:
                cur[1] = b
            else:
                if cur:
                    out.append(cur)
                cur = [a, b]
        elif cur and a - cur[1] >= step:
            out.append(cur)
            cur = None
    if cur:
        out.append(cur)
    return out


def weighted_median(pairs):
    pairs = sorted(pairs)
    tot = sum(w for _, w in pairs)
    acc = 0
    for v, w in pairs:
        acc += w
        if acc >= tot / 2:
            return v
    return 0.0


def genome_median(track, lens, mask):
    """Length-weighted median depth over all non-masked positions."""
    pairs = []
    for c, L in lens.items():
        for s, e, v in track.segments(c, 0, L):
            if not mask.overlaps(c, s, e):
                pairs.append((v, e - s))
    return weighted_median(pairs) if pairs else 0.0


def masked_mean(track, mask, chrom, s, e):
    """Mean depth over [s, e) ignoring masked (N) positions; None if all masked."""
    tot = n = 0
    for a, b, v in track.segments(chrom, s, e):
        if mask.overlaps(chrom, a, b):
            continue
        tot += v * (b - a)
        n += b - a
    return (tot / n, n) if n else (None, 0)


def fmt(x):
    if x is None:
        return "NA"
    return f"{x:.2f}".rstrip("0").rstrip(".") if isinstance(x, float) else str(x)


# -------------------------------------------------------------------- main ----
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True)
    ap.add_argument("--ref-fa", required=True)
    ap.add_argument("--new-fa", required=True)
    ap.add_argument("--ref-span", required=True)
    ap.add_argument("--ref-depth", required=True)
    ap.add_argument("--new-span", required=True)
    ap.add_argument("--new-depth", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--min-block", type=int, default=10000, help="min alignment block length (bp)")
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--sv-min", type=int, default=10000, help="min size for DEL/INS/BACKJUMP junctions (bp)")
    ap.add_argument("--window", type=int, default=2000, help="+- window around a breakpoint (bp)")
    ap.add_argument("--min-n", type=int, default=10, help="min N-run length to mask")
    ap.add_argument("--n-pad", type=int, default=5000, help="padding around N runs (bp)")
    ap.add_argument("--end-margin", type=int, default=5000, help="ignore 0-span bins this close to scaffold ends (bp)")
    ap.add_argument("--ref-end-margin", type=int, default=20000,
                    help="reference breakpoints this close to a chromosome end get CHROM_END (bp)")
    ap.add_argument("--high-depth", type=float, default=1.5, help="flag depth > this x genome-wide median")
    ap.add_argument("--bin", type=int, default=1000, help="bin size of the bedgraphs (merging gap)")
    a = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    ref, new = read_fasta(a.ref_fa), read_fasta(a.new_fa)
    rlen = {k: len(v) for k, v in ref.items()}
    nlen = {k: len(v) for k, v in new.items()}
    ref_n, new_n = n_runs(ref, a.min_n), n_runs(new, a.min_n)
    ref_mask = Intervals(ref_n, a.n_pad, rlen)
    new_mask = Intervals(new_n, a.n_pad, nlen)
    print(f"N runs >= {a.min_n} bp: reference {sum(map(len, ref_n.values()))}, new {sum(map(len, new_n.values()))}")

    with open(f"{a.out}.ngaps_ref.bed", "w") as fh:
        for c in ref:
            for s, e in ref_n.get(c, []):
                fh.write(f"{c}\t{s}\t{e}\tN_{e - s}\n")
    with open(f"{a.out}.ngaps_new.bed", "w") as fh:
        for c in new:
            for s, e in new_n.get(c, []):
                fh.write(f"{c}\t{s}\t{e}\tN_{e - s}\n")

    rspan, rdep = BedGraph(a.ref_span), BedGraph(a.ref_depth)
    nspan, ndep = BedGraph(a.new_span), BedGraph(a.new_depth)
    ref_med = genome_median(rdep, rlen, ref_mask)
    print(f"Reference-mapping genome-wide median depth: {ref_med:.2f}")

    for name, track, lens in (("ref-span", rspan, rlen), ("new-span", nspan, nlen)):
        missing = [c for c in track.d if c not in lens]
        if missing:
            sys.exit(f"ERROR: {name} has chromosomes not in its fasta (wrong pairing?): {missing[:5]}")

    # ---- junctions -----------------------------------------------------------
    blocks = read_paf(a.paf, a.min_block, a.min_mapq)
    junctions = []
    for q in new:
        bl = drop_contained(blocks.get(q, []))
        for x, y in zip(bl, bl[1:]):
            jt = classify(x, y, a.sv_min)
            if jt is None:
                continue
            posA, sideA, posB, sideB = ref_breakpoints(x, y)
            qa, qb = sorted((x["qe"], y["qs"]))
            stN, spN, dpN = check_new(nspan, ndep, new_mask, q, qa, qb, a.window, nlen[q])
            dup_len = dup_depth = dup_ratio = None
            if jt == "BACKJUMP":
                # A duplication keeps the reference adjacency in one copy, so reads
                # spanning the reference breakpoint are expected. Evidence on the
                # reference is extra depth over the duplicated stretch instead.
                ds, de = min(posA, posB) - 1, max(posA, posB)
                dup_len = de - ds
                dup_depth, n_ok = masked_mean(rdep, ref_mask, x["t"], ds, de)
                if dup_depth is None:
                    st = "MASKED_NGAP"
                else:
                    dup_ratio = dup_depth / ref_med if ref_med else 0.0
                    st = "CONFIRMED" if dup_ratio >= a.high_depth else "FLAG"
                stA = stB = st
                spA = spB = None
                dpA = dpB = dup_depth
            elif jt == "INS":
                # Inserted sequence in the new assembly: the reference adjacency stays
                # intact in the sample, so only the new-assembly side is tested.
                stA = stB = "NOT_TESTED"
                spA = spB = dpA = dpB = None
            else:
                stA, spA, dpA = check_ref(rspan, rdep, ref_mask, x["t"], posA, a.window, rlen[x["t"]], a.ref_end_margin)
                stB, spB, dpB = check_ref(rspan, rdep, ref_mask, y["t"], posB, a.window, rlen[y["t"]], a.ref_end_margin)
            flags = []
            if jt == "BACKJUMP" and stA == "FLAG":
                flags.append("REF_NO_DEPTH_GAIN")
            elif "FLAG" in (stA, stB):
                flags.append("REF_SPANNED")
            if "NOCOV" in (stA, stB):
                flags.append("REF_NOCOV")
            if stN == "FLAG":
                flags.append("NEW_UNSPANNED")
            if flags:
                filt = ";".join(flags)
            elif "MASKED_NGAP" in (stA, stB, stN):
                filt = "MASKED_NGAP"
            else:
                filt = "PASS"
            junctions.append(dict(
                id=f"J{len(junctions) + 1:03d}", type=jt, new_chrom=q, new_start=qa, new_end=qb,
                chrA=x["t"], posA=posA, sideA=sideA, strandA=x["strand"],
                chrB=y["t"], posB=posB, sideB=sideB, strandB=y["strand"],
                stA=stA, spA=spA, dpA=dpA, stB=stB, spB=spB, dpB=dpB,
                stN=stN, spN=spN, dpN=dpN, dup_len=dup_len, dup_depth=dup_depth, dup_ratio=dup_ratio,
                filter=filt))

    # ---- junction table + new-coordinate BED ---------------------------------
    cols = ["id", "type", "filter", "new_chrom", "new_start", "new_end",
            "chrA", "posA", "strandA", "stA", "spA", "dpA",
            "chrB", "posB", "strandB", "stB", "spB", "dpB",
            "stN", "spN", "dpN", "dup_len", "dup_depth", "dup_ratio"]
    head = ["junction", "type", "verdict", "new_chrom", "new_start", "new_end",
            "ref_chrA", "ref_posA", "strandA", "ref_statusA", "ref_spanA", "ref_depthA",
            "ref_chrB", "ref_posB", "strandB", "ref_statusB", "ref_spanB", "ref_depthB",
            "new_status", "new_span", "new_depth", "ref_dup_len", "ref_dup_depth", "ref_dup_ratio"]
    with open(f"{a.out}.junctions.tsv", "w") as fh:
        fh.write("\t".join(head) + "\n")
        for j in junctions:
            fh.write("\t".join(fmt(j[c]) for c in cols) + "\n")
    with open(f"{a.out}.junctions_new.bed", "w") as fh:
        for j in junctions:
            fh.write(f"{j['new_chrom']}\t{j['new_start']}\t{max(j['new_end'], j['new_start'] + 1)}\t"
                     f"{j['id']}_{j['type']}_{j['chrA']}-{j['chrB']}_{j['filter']}\n")

    # ---- VCF (reference coordinates) ------------------------------------------
    recs = []
    for j in junctions:
        rA, rB = ref[j["chrA"]][j["posA"] - 1].upper(), ref[j["chrB"]][j["posB"] - 1].upper()
        altA, altB = bnd_alts(rA, j["chrA"], j["posA"], j["sideA"], rB, j["chrB"], j["posB"], j["sideB"])
        info_common = (f"SVTYPE=BND;JTYPE={j['type']};NEW_CHROM={j['new_chrom']};"
                       f"NEW_START={j['new_start'] + 1};NEW_END={max(j['new_end'], j['new_start'] + 1)};"
                       f"NEW_STATUS={j['stN']};NEW_SPAN={fmt(j['spN'])}")
        if j["type"] == "BACKJUMP":
            info_common += (f";DUP_LEN={fmt(j['dup_len'])};DUP_DEPTH={fmt(j['dup_depth'])}"
                            f";DUP_RATIO={fmt(j['dup_ratio'])};REF_MEDIAN_DEPTH={fmt(ref_med)}")
        recs.append((j["chrA"], j["posA"], f"{j['id']}_A", rA, altA, j["filter"],
                     f"{info_common};MATEID={j['id']}_B;REF_STATUS={j['stA']};REF_SPAN={fmt(j['spA'])};REF_DEPTH={fmt(j['dpA'])}"))
        recs.append((j["chrB"], j["posB"], f"{j['id']}_B", rB, altB, j["filter"],
                     f"{info_common};MATEID={j['id']}_A;REF_STATUS={j['stB']};REF_SPAN={fmt(j['spB'])};REF_DEPTH={fmt(j['dpB'])}"))
    order = {c: i for i, c in enumerate(ref)}
    recs.sort(key=lambda r: (order[r[0]], r[1]))
    with open(f"{a.out}.rearrangements.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=rearrangement_check.py sample={a.sample}\n")
        fh.write(f"##reference={a.ref_fa}\n##new_assembly={a.new_fa}\n")
        for c in ref:
            fh.write(f"##contig=<ID={c},length={rlen[c]}>\n")
        for k, d in (("SVTYPE", "Type of structural variant"),
                     ("JTYPE", "Junction class: INTERCHROM, INVERSION, DEL, INS, BACKJUMP"),
                     ("MATEID", "ID of the mate breakend"),
                     ("NEW_CHROM", "New-assembly scaffold carrying the junction"),
                     ("NEW_START", "Junction start in the new assembly (1-based)"),
                     ("NEW_END", "Junction end in the new assembly (1-based)"),
                     ("NEW_STATUS", "Reads vs new assembly: CONFIRMED (spanned), FLAG (0 spanning), MASKED_NGAP"),
                     ("REF_STATUS", "Reads vs reference: CONFIRMED (0 spanning; BACKJUMP: depth gain), FLAG, NOCOV, MASKED_NGAP, CHROM_END (no adjacency to test), NOT_TESTED (INS)")):
            fh.write(f'##INFO=<ID={k},Number=1,Type=String,Description="{d}">\n')
        for k, d in (("NEW_SPAN", "Min spanning reads across the junction in the new assembly"),
                     ("REF_SPAN", "Min spanning reads at this breakend in the reference"),
                     ("REF_DEPTH", "Mean depth at this breakend in the reference"),
                     ("DUP_LEN", "BACKJUMP: length of the duplicated reference stretch"),
                     ("DUP_DEPTH", "BACKJUMP: mean depth over the duplicated reference stretch"),
                     ("DUP_RATIO", "BACKJUMP: DUP_DEPTH / genome-wide median depth (reference mapping)"),
                     ("REF_MEDIAN_DEPTH", "Genome-wide median depth of the reference mapping")):
            fh.write(f'##INFO=<ID={k},Number=1,Type=String,Description="{d}">\n')
        for k, d in (("PASS", "All breakends confirmed"),
                     ("REF_SPANNED", "Sample reads span the reference adjacency: rearrangement not supported"),
                     ("REF_NOCOV", "No sample reads at a reference breakend"),
                     ("NEW_UNSPANNED", "No reads span the join in the new assembly"),
                     ("REF_NO_DEPTH_GAIN", "BACKJUMP: depth over the duplicated reference stretch below --high-depth x median"),
                     ("MASKED_NGAP", "A breakend lies in/near an N run; not testable with reads")):
            fh.write(f'##FILTER=<ID={k},Description="{d}">\n')
        fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in recs:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t.\t{r[5]}\t{r[6]}\n")

    # ---- step 5: 0-spanning runs in the new assembly ----------------------------
    n_zero = 0
    with open(f"{a.out}.new_zero_span.bed", "w") as fh:
        for c in new:
            L = nlen[c]
            for s, e in runs_where(nspan, c, L, lambda v: v == 0, a.bin):
                s2, e2 = max(s, a.end_margin), min(e, L - a.end_margin)
                if e2 <= s2 or new_mask.overlaps(c, s2, e2):
                    continue
                _, dm = ndep.stats(c, s2, e2)
                fh.write(f"{c}\t{s2}\t{e2}\t{'ZERO_DEPTH' if dm == 0 else 'NO_SPAN'}\t{dm:.1f}\n")
                n_zero += 1

    # ---- step 6: high-depth runs ------------------------------------------------
    pairs = []
    for c in new:
        for s, e, v in ndep.segments(c, 0, nlen[c]):
            if not new_mask.overlaps(c, s, e):
                pairs.append((v, e - s))
    med = weighted_median(pairs)
    thr = a.high_depth * med
    n_high = 0
    with open(f"{a.out}.new_high_depth.bed", "w") as fh:
        fh.write(f"#genome-wide median depth {med:.2f}; threshold {thr:.2f} ({a.high_depth}x)\n")
        for c in new:
            for s, e in runs_where(ndep, c, nlen[c], lambda v: v > thr, a.bin):
                _, dm = ndep.stats(c, s, e)
                fh.write(f"{c}\t{s}\t{e}\tHIGH_DEPTH\t{dm:.1f}\t{dm / med if med else 0:.2f}x\n")
                n_high += 1

    # ---- summary ------------------------------------------------------------------
    by = defaultdict(int)
    for j in junctions:
        by[(j["type"], j["filter"])] += 1
    print(f"\n{a.sample}: {len(junctions)} junctions")
    for (t, f), n in sorted(by.items()):
        print(f"  {t:<11} {f:<28} {n}")
    print(f"  0-spanning runs in new assembly (outside N/ends): {n_zero}")
    print(f"  high-depth runs (> {thr:.1f}, median {med:.1f}): {n_high}")
    print(f"Outputs: {a.out}.*")


if __name__ == "__main__":
    main()