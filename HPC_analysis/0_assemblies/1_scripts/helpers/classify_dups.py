#!/usr/bin/env python3
"""
classify_dups.py -- call and quantify collapsed vs expanded duplications.

Two read mappings answer different questions, and in the SELF mapping the two
flags mean opposite things:

  self DUP        2x depth on the sample's own assembly: the genome has two
                  copies and the assembly has one. COLLAPSED.
  self NO_READS   no read maps uniquely: two near-identical copies ARE both in
                  the assembly, so every read is MAPQ 0 and is filtered.
                  EXPANDED.
  ref DUP         2x depth on the reference: the sample has more copies than
                  the reference, however its own assembly represents them.

Crossing them gives the classes below. "CNV" means a gain over the reference;
"SAME_CN" means the copy number matches the reference and only the assembly's
representation differs, which is an assembly property and not biology.

  COLLAPSED_CNV     self DUP + ref DUP
  COLLAPSED_SAME_CN self DUP only
  EXPANDED_CNV      self NO_READS + ref DUP
  EXPANDED_SAME_CN  self NO_READS only
  DIVERGED_CNV      ref DUP with neither self signal: the copies differ enough
                    that reads map uniquely, so the assembly resolves them and
                    they are still countable
  UNPROJECTED       a self region no alignment block covers - sequence the
                    reference does not have (novel insertion, accessory region)

Quantification. With --ref-median, each ref-mapping region gets an estimated
copy number: depth / median, i.e. 2.0 for a duplication, 3.0 for a triplication.
For a COLLAPSED region that is the number of genomic copies collapsed onto one
in the assembly; for an EXPANDED one it is the number of copies the assembly
should contain.

Self regions are in ASSEMBLY coordinates and ref regions in REFERENCE
coordinates, so self regions are projected through the CIGAR of the
assembly-to-reference alignment first. A region crossing two blocks projects to
one interval per block, which is what a chimeric scaffold needs.

--ref-collapsed takes the loci where the REFERENCE itself is collapsed (the
parent's own self-mapping DUPs). A gain there is inherited by every sample
mapped to that reference, so those rows are marked INHERITED and kept out of
the BED files.

Outputs
  <prefix>.dup_classification.tsv   every region, class, size, copy number
  <prefix>.collapsed.ref.bed        collapsed loci, REFERENCE coordinates
  <prefix>.collapsed.asm.bed        the same loci in ASSEMBLY coordinates
  <prefix>.expanded.asm.bed         expanded loci in ASSEMBLY coordinates -
                                    the mask for short-read work
  <prefix>.resolved_dup.bed         DIVERGED_CNV gains, reference coordinates

Usage
  classify_dups.py --self-flags S.self.bin1kb.flagged.merged.tsv \\
                   --ref-flags  S.vsREF.bin1kb.flagged.merged.tsv \\
                   --paf S.asm_vs_ref.paf --out S \\
                   --ref-median 32.78 [--ref-collapsed parent_collapsed.bed]
"""
import argparse
import gzip
import os
import re
import sys
from collections import defaultdict


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def chrom_key(c):
    m = re.match(r"^(?:chr[_-]?)?(\d+)(.*)$", str(c), re.I)
    return (0, int(m.group(1)), m.group(2)) if m else (1, 0, str(c).lower())


# ─── inputs ───────────────────────────────────────────────────────────────────

def read_flags(path, want):
    """Regions carrying flag `want`, from merge_flagged.py output or a raw BED."""
    out = []
    with op(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or not f[1].lstrip("-").isdigit():
                continue
            if want not in f[3].split(";"):
                continue
            depth = 0.0
            for col in (6, 4):
                if len(f) > col:
                    try:
                        depth = float(f[col]); break
                    except ValueError:
                        continue
            out.append({"chrom": f[0], "start": int(f[1]), "end": int(f[2]),
                        "depth": depth, "flag": want})
    out.sort(key=lambda r: (chrom_key(r["chrom"]), r["start"]))
    return out


def read_bed(path):
    raw = defaultdict(list)
    if not path:
        return {}
    with op(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                raw[f[0]].append((int(f[1]), int(f[2])))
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


def read_paf(path, min_block):
    blocks = defaultdict(list)
    seen = False
    with op(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12 or c[5] == "*" or int(c[10]) < min_block:
                continue
            cg = next((x[5:] for x in c[12:] if x.startswith("cg:Z:")), None)
            if cg is None:
                continue
            seen = True
            blocks[c[0]].append({"qs": int(c[2]), "qe": int(c[3]), "strand": c[4],
                                 "t": c[5], "ts": int(c[7]), "te": int(c[8]), "cg": cg})
    if not seen:
        sys.exit(f"ERROR: {path} has no CIGAR (cg:Z) records. Align with 'minimap2 -cx asm5'.")
    for v in blocks.values():
        v.sort(key=lambda b: b["qs"])
    return blocks


# ─── projection: assembly coordinates -> reference coordinates ────────────────

def query_to_ref(b, qpos):
    want = (qpos - b["qs"]) if b["strand"] == "+" else (b["qe"] - 1 - qpos)
    if want < 0:
        return None
    q = t = 0
    for n, o in re.findall(r"(\d+)([MIDNSHP=X])", b["cg"]):
        n = int(n)
        if o in "M=X":
            if q + n > want:
                return b["ts"] + t + (want - q)
            q += n
            t += n
        elif o in "DN":
            t += n
        elif o in "IS":
            if q + n > want:
                return b["ts"] + t
            q += n
    return None


def project(region, blocks):
    out = []
    for b in blocks:
        lo, hi = max(region["start"], b["qs"]), min(region["end"], b["qe"])
        if hi <= lo:
            continue
        r1, r2 = query_to_ref(b, lo), query_to_ref(b, hi - 1)
        if r1 is None or r2 is None:
            continue
        a, z = sorted((r1, r2))
        out.append({"chrom": b["t"], "start": a, "end": z + 1,
                    "asm_chrom": region["chrom"], "asm_start": region["start"],
                    "asm_end": region["end"], "depth": region["depth"],
                    "flag": region["flag"]})
    return out


def overlaps(chrom, start, end, by_chrom, slop):
    return [r for r in by_chrom.get(chrom, ())
            if r["start"] - slop < end and start - slop < r["end"]]


def in_bed(chrom, start, end, bed):
    return any(s < end and start < e for s, e in bed.get(chrom, ()))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-flags", required=True, help="the sample's .self.* flags")
    ap.add_argument("--ref-flags", required=True, help="the sample's .vsREF_* flags")
    ap.add_argument("--paf", required=True,
                    help="assembly vs reference, from 'minimap2 -cx asm5' (CIGAR needed)")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--ref-median", type=float,
                    help="genome median depth of the REF mapping, as coverage_bins.py printed "
                         "it. Enables the copy-number estimate")
    ap.add_argument("--ref-collapsed", metavar="BED",
                    help="loci where the REFERENCE is collapsed (the parent's self-mapping DUPs). "
                         "Matching rows are marked INHERITED and kept out of the BED files")
    ap.add_argument("--slop", type=int, default=2000,
                    help="match distance for projected regions (default: 2000, wider than an "
                         "exact comparison because projection runs through indels)")
    ap.add_argument("--min-block", type=int, default=1000)
    ap.add_argument("--min-len", type=int, default=0,
                    help="ignore flag regions shorter than this (default: 0)")
    a = ap.parse_args()

    keep = lambda rs: [r for r in rs if r["end"] - r["start"] >= a.min_len]
    self_dup = keep(read_flags(a.self_flags, "DUP"))
    self_none = keep(read_flags(a.self_flags, "NO_READS"))
    ref_dup = keep(read_flags(a.ref_flags, "DUP"))
    blocks = read_paf(a.paf, a.min_block)
    refcol = read_bed(a.ref_collapsed)

    print(f"  self DUP      : {len(self_dup):>4}  (collapsed in this assembly)")
    print(f"  self NO_READS : {len(self_none):>4}  (expanded in this assembly)")
    print(f"  ref  DUP      : {len(ref_dup):>4}  (gain over the reference)")
    if a.ref_median:
        print(f"  ref median    : {a.ref_median:.2f}x")
    if refcol:
        print(f"  reference-collapsed mask: {sum(len(v) for v in refcol.values())} region(s)")

    ref_by = defaultdict(list)
    for r in ref_dup:
        ref_by[r["chrom"]].append(r)

    def cn(depth):
        if not a.ref_median or a.ref_median <= 0:
            return "-"
        return f"{depth / a.ref_median:.2f}"

    rows, matched_ref, unprojected = [], set(), 0

    for region, kind in [(r, "COLLAPSED") for r in self_dup] + \
                        [(r, "EXPANDED") for r in self_none]:
        proj = project(region, blocks.get(region["chrom"], []))
        if not proj:
            unprojected += 1
            rows.append({"cls": "UNPROJECTED", "asm_chrom": region["chrom"],
                         "asm_start": region["start"], "asm_end": region["end"],
                         "ref_chrom": "-", "ref_start": "-", "ref_end": "-",
                         "length": region["end"] - region["start"],
                         "self_depth": f"{region['depth']:.2f}", "ref_depth": "-",
                         "copies": "-",
                         "note": f"self {region['flag']}; no alignment block covers it"})
            continue
        for p in proj:
            hits = overlaps(p["chrom"], p["start"], p["end"], ref_by, a.slop)
            for h in hits:
                matched_ref.add(id(h))
            cls = f"{kind}_CNV" if hits else f"{kind}_SAME_CN"
            rd = max((h["depth"] for h in hits), default=None)
            rows.append({"cls": cls, "asm_chrom": p["asm_chrom"],
                         "asm_start": p["asm_start"], "asm_end": p["asm_end"],
                         "ref_chrom": p["chrom"], "ref_start": p["start"],
                         "ref_end": p["end"], "length": p["end"] - p["start"],
                         "self_depth": f"{p['depth']:.2f}",
                         "ref_depth": f"{rd:.2f}" if rd is not None else "-",
                         "copies": cn(rd) if rd is not None else "-",
                         "note": "INHERITED from the reference"
                                 if in_bed(p["chrom"], p["start"], p["end"], refcol) else ""})

    for r in ref_dup:
        if id(r) in matched_ref:
            continue
        rows.append({"cls": "DIVERGED_CNV", "asm_chrom": "-", "asm_start": "-",
                     "asm_end": "-", "ref_chrom": r["chrom"], "ref_start": r["start"],
                     "ref_end": r["end"], "length": r["end"] - r["start"],
                     "self_depth": "-", "ref_depth": f"{r['depth']:.2f}",
                     "copies": cn(r["depth"]),
                     "note": "INHERITED from the reference"
                             if in_bed(r["chrom"], r["start"], r["end"], refcol) else ""})

    rows.sort(key=lambda x: (chrom_key(x["ref_chrom"]),
                             x["ref_start"] if isinstance(x["ref_start"], int) else 0))

    cols = ["cls", "asm_chrom", "asm_start", "asm_end", "ref_chrom", "ref_start",
            "ref_end", "length", "self_depth", "ref_depth", "copies", "note"]
    head = ["class", "asm_chrom", "asm_start", "asm_end", "ref_chrom", "ref_start",
            "ref_end", "length", "self_depth", "ref_depth", "est_copy_number", "note"]
    tsv = f"{a.out}.dup_classification.tsv"
    with open(tsv, "w") as fh:
        fh.write("\t".join(head) + "\n")
        for x in rows:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")

    def write_bed(path, picks, coords):
        n = bp = 0
        with open(path, "w") as fh:
            for x in picks:
                c, s, e = x[f"{coords}_chrom"], x[f"{coords}_start"], x[f"{coords}_end"]
                if c == "-" or s == "-":
                    continue
                fh.write(f"{c}\t{s}\t{e}\t{x['cls']}\t{x['copies']}\n")
                n += 1
                bp += e - s
        return n, bp

    live = [x for x in rows if "INHERITED" not in x["note"]]
    collapsed = [x for x in live if x["cls"].startswith("COLLAPSED")]
    expanded = [x for x in live if x["cls"].startswith("EXPANDED")]
    diverged = [x for x in live if x["cls"] == "DIVERGED_CNV"]

    n1, bp1 = write_bed(f"{a.out}.collapsed.ref.bed", collapsed, "ref")
    n2, _ = write_bed(f"{a.out}.collapsed.asm.bed", collapsed, "asm")
    n3, bp3 = write_bed(f"{a.out}.expanded.asm.bed", expanded, "asm")
    n4, bp4 = write_bed(f"{a.out}.resolved_dup.bed", diverged, "ref")

    counts, bps = defaultdict(int), defaultdict(int)
    inherited = 0
    for x in rows:
        counts[x["cls"]] += 1
        bps[x["cls"]] += x["length"]
        inherited += "INHERITED" in x["note"]

    print(f"\n    {'class':<20} {'n':>4} {'bp':>12}")
    for c in ("COLLAPSED_CNV", "EXPANDED_CNV", "COLLAPSED_SAME_CN",
              "EXPANDED_SAME_CN", "DIVERGED_CNV", "UNPROJECTED"):
        if counts[c]:
            print(f"    {c:<20} {counts[c]:>4} {bps[c]:>12,}")
    total = sum(bps[c] for c in counts if c != "UNPROJECTED")
    print(f"    {'TOTAL duplicated':<20} {'':>4} {total:>12,}")
    if inherited:
        print(f"    ({inherited} row(s) INHERITED from the reference, excluded from the BEDs)")
    if unprojected:
        print(f"  [WARN] {unprojected} self region(s) could not be projected", file=sys.stderr)

    print(f"\n  {tsv}")
    print(f"  {a.out}.collapsed.ref.bed    ({n1} region(s), {bp1:,} bp)")
    print(f"  {a.out}.collapsed.asm.bed    ({n2} region(s))")
    print(f"  {a.out}.expanded.asm.bed     ({n3} region(s), {bp3:,} bp)  <- short-read mask")
    print(f"  {a.out}.resolved_dup.bed     ({n4} region(s), {bp4:,} bp)")


if __name__ == "__main__":
    main()