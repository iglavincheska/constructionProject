#!/usr/bin/env python3
"""
Annotate BND_NOT_SUPPORTED rows so each can be accepted or discarded on
evidence rather than on inspection.

For every unsupported junction it answers the three questions that decide it:

  1. How far is each side from its chromosome's end?
     A junction whose end sits within --edge of a terminus is the established
     artefact pattern: subtelomeric repeat produces a tiny alignment block at a
     chromosome boundary, and svim-asm reports a junction that no read spans.

  2. Does a single query scaffold align to BOTH sides?
     This is the one that matters. A real translocation must exist as
     contiguous assembled sequence: one scaffold carrying a LONG block on each
     side, and the two blocks adjacent in scaffold coordinates. Short blocks
     do not count - subtelomeric repeat aligns an accessory chromosome's end
     to internal loci all over the genome - and neither do blocks that sit far
     apart in the scaffold, which are two separate alignments, not a join.

  3. Does either side fall in an annotated repeat?
     With --te-bed, each side is intersected with the TE annotation. A junction
     whose two ends sit in copies of the SAME family is the classic spurious
     junction: an alignment block jumping between dispersed copies. It is also
     how a real TE-mediated rearrangement would look, so this names the
     mechanism, it does not settle whether the join is real - questions 1 and 2
     do that.

  4. Is either side mitochondrial?
     mt-to-chromosome junctions are contaminating mt tails on a contig, fixed
     by the rebuild plan, not findings in their own right.

Rows are paired up: the table reports each junction twice, once per side, so
the output is one line per junction rather than two.

Verdicts:
  MT_TAIL            mt sequence sits adjacent to chromosomal sequence in a
                     scaffold -> a rebuild plan should trim it
  MT_ALIGN_ONLY      an mt junction with no assembled support -> NUMT or
                     alignment artefact; NOT grounds for a plan edit
  DISCARD_TERMINUS   an end at a chromosome boundary, no spanning scaffold
  INSPECT_CHIMERA    a scaffold DOES span both sides -> look at it
  INTERNAL_NO_SPAN   both sides internal, no spanning scaffold, no read support

Usage:
  annotate_unsupported.py --check  <sample>.rearrangement_check.tsv \\
                          --paf    <sample>.vsREF_<ref>.paf \\
                          --fai    <reference>.fa.fai \\
                          [--te-bed TEs.gff] [--edge 2000] [--slop 5000]
                          [--out annotated.tsv]
"""
import argparse
import re
import sys
from collections import defaultdict

MATE = re.compile(r'([A-Za-z0-9_.\-|]+):(\d{1,3}(?:,\d{3})*|\d+)(?=,[A-Za-z0-9_.\-|]+:|$)')
MT_NAMES = {"mt", "chrmt", "mito", "mitochondrion", "m"}


def parse_mates(field):
    if not field or field == "-":
        return []
    return [(c, int(p.replace(",", ""))) for c, p in MATE.findall(field)]


def is_mt(name):
    return name.lower().lstrip("chr").lower() in MT_NAMES or name.lower() in MT_NAMES


def read_fai(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 2:
                lengths[f[0]] = int(f[1])
    return lengths


def read_te(path):
    """chrom -> [(start, end, name)]. Accepts BED or GFF3."""
    feats = defaultdict(list)
    if not path:
        return feats
    gff = path.lower().endswith((".gff", ".gff3", ".gtf"))
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if gff:
                if len(f) < 9:
                    continue
                attrs = f[8]
                # Priority matters: an alternation would match whichever key
                # comes FIRST in the string, and ID= usually precedes Name=,
                # which yields "rep1" instead of the family. Try in order.
                name = None
                for pat in (r'(?:^|;)\s*Name=([^;]+)',
                            r'(?:^|;)\s*[Ff]amily=([^;]+)',
                            r'(?:^|;)\s*Target=([^\s;]+)',
                            r'(?:^|;)\s*Classification=([^;]+)',
                            r'(?:^|;)\s*ID=([^;]+)',
                            r'(?:gene_id|transcript_id)\s+"([^"]+)"'):
                    m = re.search(pat, attrs)
                    if m:
                        name = m.group(1).strip()
                        break
                if not name:
                    name = f[2]
                # GFF is 1-based inclusive; BED is 0-based half-open
                # f[2] is the RepeatMasker class (LINE/I-Jockey, LTR/Gypsy...):
                # carried for readability; families are matched on the id alone.
                feats[f[0]].append((int(f[3]) - 1, int(f[4]), name, f[2]))
            else:
                if len(f) < 3:
                    continue
                name = f[3] if len(f) > 3 else "repeat"
                feats[f[0]].append((int(f[1]), int(f[2]), name, ""))
    return feats


def te_at(feats, chrom, pos, slop):
    """-> [(family, class)] overlapping chrom:pos, one entry per family."""
    hits = {}
    for s, e, n, cls in feats.get(chrom, []):
        if s - slop <= pos <= e + slop:
            hits.setdefault(n, cls)
    return sorted(hits.items())


def fmt_te(hits):
    return ",".join(f"{n}[{c}]" if c else n for n, c in hits) or "-"


def read_paf(path):
    """query -> [(ref, ref_start, ref_end, q_start, q_end)]."""
    blocks = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            blocks[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[2]), int(f[3])))
    return blocks


def reaches(blocks, chrom, pos, slop, min_block):
    """Scaffolds with a SUBSTANTIAL block covering chrom:pos (+/- slop).

    The minimum length is the point. Subtelomeric repeat produces short
    alignment blocks of an accessory chromosome's end against an internal
    locus elsewhere, and counting those made every terminus junction look
    like a chimera. A real join is carried by a long block on both sides.
    """
    hits = {}
    for q, bs in blocks.items():
        best = None
        for c, s, e, qs, qe in bs:
            if c != chrom or not (s - slop <= pos <= e + slop):
                continue
            if (e - s) < min_block:
                continue
            if best is None or (e - s) > (best[1] - best[0]):
                best = (s, e, qs, qe)
        if best:
            hits[q] = best
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", required=True, help="<sample>.rearrangement_check.tsv")
    ap.add_argument("--paf", required=True, help="assembly vs reference, with CIGAR")
    ap.add_argument("--fai", required=True, help="reference .fa.fai")
    ap.add_argument("--edge", type=int, default=2000,
                    help="distance from a chromosome end counted as terminal")
    ap.add_argument("--slop", type=int, default=5000,
                    help="tolerance when asking whether a scaffold reaches a locus")
    ap.add_argument("--min-block", type=int, default=2000,
                    help="shortest alignment block that counts as real support "
                         "for a scaffold reaching a locus; below this it is "
                         "repeat noise")
    ap.add_argument("--query-gap", type=int, default=20000,
                    help="largest gap, in scaffold coordinates, between the two "
                         "blocks for them to count as an actual join")
    ap.add_argument("--te-bed", help="TE annotation: BED or GFF3. Each side is "
                    "intersected with it and the family named.")
    ap.add_argument("--te-slop", type=int, default=200,
                    help="window around each side when intersecting the TE annotation")
    ap.add_argument("--out", default="-")
    a = ap.parse_args()

    lengths = read_fai(a.fai)
    blocks = read_paf(a.paf)
    tes = read_te(a.te_bed)
    if not blocks:
        sys.exit(f"ERROR: no alignment blocks in {a.paf}")

    rows = []
    with open(a.check) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header) or f[0] != "BND_NOT_SUPPORTED":
                continue
            rows.append(f)
    if not rows:
        print("no BND_NOT_SUPPORTED rows in this sample", file=sys.stderr)

    # Pair the two reports of one junction: side A's locus is side B's mate.
    seen, junctions = set(), []
    for f in rows:
        chrom, start = f[1], int(f[2])
        for mc, mp in parse_mates(f[7]):
            key = tuple(sorted([(chrom, start // 1000), (mc, mp // 1000)]))
            if key in seen:
                continue
            seen.add(key)
            junctions.append((chrom, start, mc, mp, f[5]))

    out = sys.stdout if a.out == "-" else open(a.out, "w")
    cols = ["verdict", "side_a", "side_b", "a_to_end", "b_to_end",
            "a_terminal", "b_terminal", "spanning_scaffolds"]
    if a.te_bed:
        cols += ["a_repeat", "b_repeat", "shared_family"]
    cols += ["sv_ids", "note"]
    print("\t".join(cols), file=out)

    for chrom, pos, mc, mp, sv in sorted(junctions):
        la, lb = lengths.get(chrom), lengths.get(mc)
        da = min(pos, la - pos) if la else None
        db = min(mp, lb - mp) if lb else None
        ta = da is not None and da <= a.edge
        tb = db is not None and db <= a.edge

        ha = reaches(blocks, chrom, pos, a.slop, a.min_block)
        hb = reaches(blocks, mc, mp, a.slop, a.min_block)
        span = set(ha) & set(hb)
        # A chimeric join also has its two blocks ADJACENT in the scaffold:
        # the junction is where one ends and the other begins. Blocks far
        # apart in query coordinates are two separate alignments of the same
        # scaffold, not a join.
        adjacent, detail = set(), []
        for q in sorted(span):
            qa, qb = ha[q], hb[q]
            gap = max(qa[2], qb[2]) - min(qa[3], qb[3])
            detail.append(f"{q}(blocks {qa[1]-qa[0]}/{qb[1]-qb[0]}bp, query gap {gap})")
            if gap <= a.query_gap:
                adjacent.add(q)

        if is_mt(chrom) or is_mt(mc):
            # A BND is not evidence for an mt tail, and BND_NOT_SUPPORTED is
            # not evidence against one: an mt tail appended to a contig end
            # breaks no reference continuity, so no read-depth flag can see it.
            # Only the assembly can answer it - does a scaffold actually carry
            # mt sequence next to chromosomal sequence?
            if adjacent:
                verdict = "MT_TAIL"
                note = ("mt sequence IS adjacent to chromosomal sequence in the "
                        "assembly: " + "; ".join(detail) + " - a rebuild plan "
                        "should trim it")
            else:
                verdict = "MT_ALIGN_ONLY"
                note = ("mt junction with no assembled support: no scaffold "
                        "carries mt and chromosomal sequence adjacently. Likely "
                        "a NUMT or an alignment artefact; check the contig "
                        "itself before editing any plan")
                if span:
                    note += f" (short or distant blocks only: {'; '.join(detail)})"
        elif adjacent:
            verdict = "INSPECT_CHIMERA"
            note = ("scaffold(s) join both loci: " + "; ".join(detail))
        elif ta or tb:
            verdict = "DISCARD_TERMINUS"
            side, d = (chrom, da) if ta else (mc, db)
            note = f"{side} is {d} bp from its end and no scaffold joins both; subtelomeric repeat"
            if span:
                note += f" (short or distant blocks only: {'; '.join(detail)})"
        else:
            verdict = "INTERNAL_NO_SPAN"
            note = "both sides internal but no scaffold joins them; check read support directly"
            if span:
                note += f" (short/distant blocks only: {'; '.join(detail)})"

        fields = [
            verdict, f"{chrom}:{pos}", f"{mc}:{mp}",
            str(da) if da is not None else "NA",
            str(db) if db is not None else "NA",
            "yes" if ta else "no", "yes" if tb else "no",
            ",".join(sorted(span)) if span else "-",
        ]
        if a.te_bed:
            ra = te_at(tes, chrom, pos, a.te_slop)
            rb = te_at(tes, mc, mp, a.te_slop)
            shared = sorted({n for n, _ in ra} & {n for n, _ in rb})
            cls = dict(ra); cls.update(rb)
            fields += [fmt_te(ra), fmt_te(rb),
                       ",".join(f"{n}[{cls[n]}]" if cls.get(n) else n
                                for n in shared) or "-"]
            if shared and verdict != "INSPECT_CHIMERA":
                note += f"; both ends in {','.join(shared)} - alignment can jump between copies"
            elif shared:
                note += f"; both ends in {','.join(shared)} - TE-mediated join, verify the scaffold"
        fields += [sv, note]
        print("\t".join(fields), file=out)

    if out is not sys.stdout:
        out.close()
        print(f"wrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()