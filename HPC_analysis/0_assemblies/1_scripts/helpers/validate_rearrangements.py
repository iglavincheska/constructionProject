#!/usr/bin/env python3
"""
validate_rearrangements.py -- do the assemblies carry the right joins?

Three views of the same genome have to agree if a rearrangement is real AND
correctly assembled:

  ref flags    reads -> reference. A DEPTH_NO_SPAN means no read spans this
               reference position: the sample's genome is not contiguous here.
               That is the read-level evidence FOR a rearrangement.
  VCF          assembly -> reference. A BND (or INV) at the same place means
               the assembly represents that junction.
  self flags   reads -> the sample's own assembly. If the assembly put the
               junction in the right place, reads DO span it, so there should
               be NO DEPTH_NO_SPAN there. A drop in the self mapping means the
               assembly's own join is not supported by its own reads.

So the expected signature of a correctly assembled rearrangement is

    ref DEPTH_NO_SPAN  +  BND in the VCF  +  no self DEPTH_NO_SPAN

and every departure from it is a specific, named problem:

  CONFIRMED            all three agree - the join is real and correctly placed
  JOIN_NOT_SPANNED     ref drop + BND, but the self mapping also drops: the
                       assembly made the join and its own reads do not cross it
  NO_BND               ref drop, no SV call: the reads see a breakpoint the
                       assembly does not represent
  NO_BND_AND_BREAK     ref drop, no SV call, and the self mapping drops too
  MATCHED_OTHER_SVTYPE ref drop matched only by an INS/DEL/DUP, not a junction -
                       usually a large indel breaking spanning, not a rearrangement
  BND_NOT_SUPPORTED    a BND with no ref drop: the assembly claims a junction
                       the reads do not support at that reference position
  UNEXPECTED_BREAK     a self-mapping drop that no ref drop explains - a misjoin
                       candidate inside the assembly, found nowhere else

Self flags are in ASSEMBLY coordinates and everything else is in REFERENCE
coordinates, so self regions are projected through the CIGAR of the
assembly-to-reference alignment before being compared.

Duplications are out of scope here: use classify_dups.py for those.

Usage
  validate_rearrangements.py --self-flags S.self.bin1kb.flagged.merged.tsv \\
      --ref-flags S.vsREF.bin1kb.flagged.merged.tsv \\
      --vcf S.sv.vcf --paf S.asm_vs_ref.paf --out S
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
            out.append({"chrom": f[0], "start": int(f[1]), "end": int(f[2]), "depth": depth})
    out.sort(key=lambda r: (chrom_key(r["chrom"]), r["start"]))
    return out


def read_vcf(path):
    out = []
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 8:
                continue
            chrom, pos, vid, info = c[0], int(c[1]), c[2], c[7]
            kv = {}
            for item in info.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    kv[k] = v
            svtype = kv.get("SVTYPE", "").upper().strip("<>")
            if not svtype:
                continue
            try:
                end = int(kv["END"])
            except (KeyError, ValueError):
                end = pos
            try:
                svlen = abs(int(kv["SVLEN"].split(",")[0]))
            except (KeyError, ValueError):
                svlen = max(0, end - pos)
            mate = ""
            m = re.search(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]", c[4])
            if m:
                mate = f"{m.group(1)}:{int(m.group(2)):,}"
            out.append({"id": vid if vid != "." else f"{chrom}:{pos}",
                        "chrom": chrom, "start": pos - 1, "end": max(end, pos),
                        "svtype": svtype, "svlen": svlen, "mate": mate})
    out.sort(key=lambda v: (chrom_key(v["chrom"]), v["start"]))
    return out


def read_paf(path, min_block):
    blocks = defaultdict(list)
    seen_cigar = False
    with op(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12 or c[5] == "*" or int(c[10]) < min_block:
                continue
            cg = next((x[5:] for x in c[12:] if x.startswith("cg:Z:")), None)
            if cg is None:
                continue
            seen_cigar = True
            blocks[c[0]].append({"qs": int(c[2]), "qe": int(c[3]), "strand": c[4],
                                 "t": c[5], "ts": int(c[7]), "te": int(c[8]), "cg": cg})
    if not seen_cigar:
        sys.exit(f"ERROR: {path} has no CIGAR (cg:Z) records. Align with 'minimap2 -cx asm5'.")
    for v in blocks.values():
        v.sort(key=lambda b: b["qs"])
    return blocks


# ─── projection ───────────────────────────────────────────────────────────────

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
                    "asm_end": region["end"], "depth": region["depth"]})
    return out


def near(a, b, slop):
    return a["start"] - slop < b["end"] and b["start"] - slop < a["end"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-flags", required=True)
    ap.add_argument("--ref-flags", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--paf", required=True, help="assembly vs reference, minimap2 -cx asm5")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--flag", default="DEPTH_NO_SPAN",
                    help="which flag marks a breakpoint (default: DEPTH_NO_SPAN)")
    ap.add_argument("--sv-types", default="BND,INV",
                    help="SV types that count as a junction (default: BND,INV). Other types "
                         "found nearby are still reported, as MATCHED_OTHER_SVTYPE")
    ap.add_argument("--slop", type=int, default=2000,
                    help="match distance in bp (default: 2000)")
    ap.add_argument("--self-slop", type=int, default=5000,
                    help="match distance for PROJECTED self regions, which are less precise "
                         "because projection runs through indels (default: 5000)")
    ap.add_argument("--min-block", type=int, default=1000)
    a = ap.parse_args()

    junction_types = {t.strip().upper() for t in a.sv_types.split(",") if t.strip()}

    ref_f = read_flags(a.ref_flags, a.flag)
    self_f = read_flags(a.self_flags, a.flag)
    svs = read_vcf(a.vcf)
    blocks = read_paf(a.paf, a.min_block)

    # self regions, projected into reference coordinates
    self_proj, unprojected = [], []
    for r in self_f:
        p = project(r, blocks.get(r["chrom"], []))
        if p:
            self_proj.extend(p)
        else:
            unprojected.append(r)

    print(f"  ref  {a.flag}: {len(ref_f)}")
    print(f"  self {a.flag}: {len(self_f)}  ({len(self_proj)} projected"
          + (f", {len(unprojected)} unprojectable" if unprojected else "") + ")")
    print(f"  SV records  : {len(svs)}  (junction types: {','.join(sorted(junction_types))})")

    by_sv = defaultdict(list)
    for v in svs:
        by_sv[v["chrom"]].append(v)
    by_self = defaultdict(list)
    for p in self_proj:
        by_self[p["chrom"]].append(p)

    rows = []
    used_sv, used_self = set(), set()

    # ---- every ref breakpoint ----------------------------------------------
    for r in ref_f:
        hits = [v for v in by_sv.get(r["chrom"], ()) if near(r, v, a.slop)]
        junc = [v for v in hits if v["svtype"] in junction_types]
        drops = [p for p in by_self.get(r["chrom"], ()) if near(r, p, a.self_slop)]
        for v in hits:
            used_sv.add(v["id"])
        for p in drops:
            used_self.add(id(p))

        if junc and not drops:
            verdict = "CONFIRMED"
        elif junc and drops:
            verdict = "JOIN_NOT_SPANNED"
        elif hits and not junc:
            verdict = "MATCHED_OTHER_SVTYPE"
        elif drops:
            verdict = "NO_BND_AND_BREAK"
        else:
            verdict = "NO_BND"

        rows.append({
            "verdict": verdict, "ref_chrom": r["chrom"], "ref_start": r["start"],
            "ref_end": r["end"], "ref_depth": f"{r['depth']:.2f}",
            "sv_ids": ",".join(v["id"] for v in hits) or "-",
            "sv_types": ",".join(sorted({v["svtype"] for v in hits})) or "-",
            "sv_mates": ",".join(v["mate"] for v in hits if v["mate"]) or "-",
            "self_drop": "yes" if drops else "no",
            "self_locus": ",".join(f"{p['asm_chrom']}:{p['asm_start']:,}" for p in drops) or "-",
            "self_depth": (f"{max(p['depth'] for p in drops):.2f}" if drops else "-"),
        })

    # ---- junction calls with no read support -------------------------------
    for v in svs:
        if v["id"] in used_sv or v["svtype"] not in junction_types:
            continue
        rows.append({
            "verdict": "BND_NOT_SUPPORTED", "ref_chrom": v["chrom"],
            "ref_start": v["start"], "ref_end": v["end"], "ref_depth": "-",
            "sv_ids": v["id"], "sv_types": v["svtype"], "sv_mates": v["mate"] or "-",
            "self_drop": "-", "self_locus": "-", "self_depth": "-",
        })

    # ---- self breaks nothing else explains ---------------------------------
    for p in self_proj:
        if id(p) in used_self:
            continue
        rows.append({
            "verdict": "UNEXPECTED_BREAK", "ref_chrom": p["chrom"],
            "ref_start": p["start"], "ref_end": p["end"], "ref_depth": "-",
            "sv_ids": "-", "sv_types": "-", "sv_mates": "-",
            "self_drop": "yes",
            "self_locus": f"{p['asm_chrom']}:{p['asm_start']:,}-{p['asm_end']:,}",
            "self_depth": f"{p['depth']:.2f}",
        })
    for r in unprojected:
        rows.append({
            "verdict": "UNEXPECTED_BREAK", "ref_chrom": "-", "ref_start": "-",
            "ref_end": "-", "ref_depth": "-", "sv_ids": "-", "sv_types": "-",
            "sv_mates": "-", "self_drop": "yes",
            "self_locus": f"{r['chrom']}:{r['start']:,}-{r['end']:,} (no alignment)",
            "self_depth": f"{r['depth']:.2f}",
        })

    order = ["CONFIRMED", "JOIN_NOT_SPANNED", "NO_BND", "NO_BND_AND_BREAK",
             "MATCHED_OTHER_SVTYPE", "BND_NOT_SUPPORTED", "UNEXPECTED_BREAK"]
    rows.sort(key=lambda x: (order.index(x["verdict"]) if x["verdict"] in order else 99,
                             chrom_key(x["ref_chrom"]),
                             x["ref_start"] if isinstance(x["ref_start"], int) else 0))

    cols = ["verdict", "ref_chrom", "ref_start", "ref_end", "ref_depth",
            "sv_ids", "sv_types", "sv_mates", "self_drop", "self_locus", "self_depth"]
    out = f"{a.out}.rearrangement_check.tsv"
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rows:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")

    counts = defaultdict(int)
    for x in rows:
        counts[x["verdict"]] += 1
    print()
    for v in order:
        if counts[v]:
            mark = "  OK" if v == "CONFIRMED" else "  <-- look at these"
            print(f"    {v:<22} {counts[v]:>4}{mark}")
    print(f"\n  {out}")
    if counts["CONFIRMED"] and len(rows) == counts["CONFIRMED"]:
        print("  Every rearrangement is supported by reads and correctly assembled.")


if __name__ == "__main__":
    main()