#!/usr/bin/env python3
"""
orient_and_rename_scaffolds.py

Aligns post-evolution scaffolds to a reference genome using minimap2 (asm5),
reports best reference hits for scaffolds below the length cutoff, determines
global scaffold orientation via
Theil-Sen synteny regression (robust to internal inversions and translocated
segments), and renames scaffolds to match reference chromosome names.

Key design:
  Orientation is determined by the SLOPE of (ref_mid, query_mid) across all
  alignment blocks, using the Theil-Sen median estimator.  In PAF, query
  coordinates are always reported in forward-strand space, so:
    - A forward scaffold has positive slope (ref increases → query increases)
    - A reverse-complement scaffold has negative slope
    - An inversion is a local sign reversal that does NOT flip the median
    - A translocated segment aligns to a different chromosome and is excluded
      from the regression automatically (it doesn't appear in the subset for
      the assigned chromosome), so it is carried through in the sequence intact

Naming:
  A scaffold is named after what it actually contains, never by elimination.
  A second piece of an already-named chromosome becomes "7b", "7c", ... rather
  than taking an unrelated free slot, and reference chromosomes that no
  scaffold aligns to are listed at the end as candidate losses.

Chimeric scaffolds:
  A scaffold built from pieces of more than one reference chromosome is named
  after every component that holds at least --chimeric-frac of its aligned
  bases (and --chimeric-min-bp), joined in the order they appear in the OUTPUT
  sequence: a scaffold reading chr11 then chr2 becomes "11_2". This keeps
  translocations visible instead of forcing one chromosome name onto them.
  A component must also align at --chimeric-min-identity (default 95%) and must
  not sit on scaffold sequence a larger component already covers
  (--chimeric-max-overlap), so repeat families shared between chromosomes -
  subtelomeres above all - do not turn a clean chromosome into a false chimera.
  Chromosomes ruled out by those two filters are listed in the [7] notes.

Output:
  Scaffolds assigned to a reference chromosome named in --exclude-ref (default
  "mt") are reported but not written to the main FASTA, so the mitochondrion
  does not end up in a nuclear assembly. --excluded-fasta keeps them in a file
  of their own.

Short scaffolds:
  With --annot, the reference regions each short scaffold aligns to are
  intersected with annotation BEDs (centromeres, TEs, genes), so a dropped
  scaffold can be called centromeric, TE-derived, genic or unannotated.

  Scaffolds below --min-len are not renamed or written to the main output, but
  they ARE aligned (the whole query is aligned, not just the kept subset) and
  their best reference hits are reported and written to a TSV. Use this to see
  whether a short scaffold is a fragment of a chromosome, an rDNA or TE repeat
  (many hits, low identity, scattered), or contamination (no hit at all).

Dependencies: minimap2

Usage:
    python orient_and_rename_scaffolds.py \\
        --query   /path/to/post_evol.fa \\
        --ref     /path/to/reference.fa \\
        --out     /path/to/output.fa \\
        [--prefix /path/to/alignment]   # saves .paf here
        [--threads 8]
        [--min-len 50000]
"""

import argparse
import bisect
import subprocess
import sys
import os
import statistics
from collections import defaultdict


# ─── FASTA helpers ─────────────────────────────────────────────────────────────

def read_fasta(path):
    seqs, order = {}, []
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
                order.append(name)
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs, order


def revcomp(seq):
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(comp)[::-1]


def write_fasta(path, records, line_width=60):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), line_width):
                fh.write(seq[i : i + line_width] + "\n")


# ─── Length filter ─────────────────────────────────────────────────────────────

def filter_by_length(seqs, order, min_len):
    kept    = [(n, seqs[n]) for n in order if len(seqs[n]) >= min_len]
    dropped = [n for n in order if len(seqs[n]) < min_len]
    return kept, dropped


# ─── minimap2 ─────────────────────────────────────────────────────────────────

def run_minimap2(ref, query_fa, paf_out, threads):
    cmd = [
        "minimap2",
        "-c",                 # base-level alignment: exact match counts, so the
        "-x", "asm5",         # per-component identity filter is trustworthy
        "-t", str(threads),
        ref,
        query_fa,
    ]
    print(f"[minimap2] {' '.join(cmd)}", flush=True)
    with open(paf_out, "w") as fh:
        result = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE)
    stderr = result.stderr.decode()
    if result.returncode != 0:
        sys.exit(f"minimap2 failed:\n{stderr}")
    # Count output lines as a quick sanity check
    with open(paf_out) as fh:
        n_lines = sum(1 for _ in fh)
    if n_lines == 0:
        print(f"[WARN] minimap2 produced an empty PAF. minimap2 stderr:\n{stderr}",
              flush=True)
        sys.exit("Empty PAF — check that --ref and --query paths are correct and "
                 "that the assemblies are not too divergent for asm5.")
    print(f"[minimap2] PAF written to {paf_out} ({n_lines} alignment lines)",
          flush=True)


# ─── PAF parsing ──────────────────────────────────────────────────────────────

def parse_paf(paf_file):
    """
    Returns:
        hits : dict  qname -> list of dicts
                     {tname, strand, ref_mid, qry_mid, alen, mapq}
    Unmapped scaffolds are detected afterwards by comparing hits keys against
    the kept scaffold list (no reliance on --paf-no-hit records).
    """
    hits = defaultdict(list)

    with open(paf_file) as fh:
        for line in fh:
            cols = line.rstrip().split("\t")
            if len(cols) < 12:
                continue

            qname  = cols[0]
            qstart = int(cols[2])
            qend   = int(cols[3])
            strand = cols[4]
            tname  = cols[5]
            tstart = int(cols[7])
            tend   = int(cols[8])
            nmatch = int(cols[9])
            alen   = int(cols[10])
            mapq   = int(cols[11])

            if tname == "*":
                continue

            hits[qname].append({
                "tname":     tname,
                "strand":    strand,
                "ref_mid":   (tstart + tend) / 2.0,
                "qry_mid":   (qstart + qend) / 2.0,
                "qry_start": qstart,
                "qry_end":   qend,
                "ref_start": tstart,
                "ref_end":   tend,
                "alen":      alen,
                "nmatch":    nmatch,
                "mapq":      mapq,
            })

    return hits


# ─── Theil-Sen slope ──────────────────────────────────────────────────────────

def theil_sen_slope(xs, ys):
    """
    Median of all pairwise slopes — robust to outliers (inversions, translocated
    blocks on the same chromosome).  O(n²) but n is typically ≤ a few hundred
    alignment blocks per scaffold.
    """
    slopes = []
    for i in range(len(xs)):
        for j in range(i + 1, len(xs)):
            dx = xs[j] - xs[i]
            if dx != 0:
                slopes.append((ys[j] - ys[i]) / dx)
    return statistics.median(slopes) if slopes else 0.0


# ─── Per-target orientation ────────────────────────────────────────────────────

def orientation_for_target(hit_list, tname):
    """
    Determine scaffold orientation relative to a specific target chromosome.

    Multiple blocks: use Theil-Sen median slope of (ref_mid, qry_mid).
      Positive slope → forward (+); negative → reverse complement (-).

    Single block: fall back to the PAF strand field directly.
      (Can't compute a slope with one point, and single-block scaffolds are
      often simple whole-chromosome alignments that are genuinely on '-'.)
    """
    subset = [h for h in hit_list if h["tname"] == tname]
    if not subset:
        return "+"
    if len(subset) == 1:
        return subset[0]["strand"]   # trust the PAF strand for single blocks
    slope = theil_sen_slope(
        [h["ref_mid"] for h in subset],
        [h["qry_mid"] for h in subset],
    )
    return "+" if slope >= 0 else "-"


# ─── Greedy bipartite assignment ───────────────────────────────────────────────

def assign_scaffolds(hits, ref_order):
    """
    Assigns each scaffold to exactly one reference chromosome so that every
    scaffold and every reference chromosome appears at most once.

    Pass 1 — greedy by aligned bases:
      Build all (scaffold, ref_chr, alen) candidates, sort by alen descending,
      assign scaffold→chr if neither is already claimed.  This naturally handles
      chimeric scaffolds: a scaffold whose primary chr is already taken falls
      through to its next-best chr on a later iteration.

    Pass 2 — fallback for still-unassigned scaffolds:
      Any scaffold not yet assigned gets the highest-alen unclaimed reference
      chromosome.  This covers the case where a scaffold's best AND second-best
      chromosomes are both taken (e.g. scaffold_10 whose chr2 and chr10 slots
      are both claimed, leaving chr11 as the only remaining slot).  The
      assignment is flagged as a fallback so the user can see it.
    """
    # Build candidate list: one row per (scaffold, target) pair
    candidates = []
    scaffold_targets = defaultdict(dict)   # qname → {tname: alen}

    for qname, hit_list in hits.items():
        target_alen = defaultdict(int)
        for h in hit_list:
            target_alen[h["tname"]] += h["alen"]
        for tname, alen in target_alen.items():
            scaffold_targets[qname][tname] = alen
            candidates.append((qname, tname, alen))

    candidates.sort(key=lambda x: x[2], reverse=True)

    claimed_scaffolds = set()
    claimed_targets   = set()
    assignments       = {}

    # Pass 1
    for qname, tname, alen in candidates:
        if qname in claimed_scaffolds or tname in claimed_targets:
            continue
        total = sum(scaffold_targets[qname].values())
        frac_other = (total - alen) / total if total else 0
        assignments[qname] = {
            "target":      tname,
            "orientation": orientation_for_target(hits[qname], tname),
            "alen":        alen,
            "frac_other":  frac_other,
            "fallback":    False,
        }
        claimed_scaffolds.add(qname)
        claimed_targets.add(tname)

    # Pass 2 — fallback
    unassigned_scaffolds = [q for q in hits if q not in claimed_scaffolds]
    unclaimed_ref        = [c for c in ref_order if c not in claimed_targets]

    for qname in unassigned_scaffolds:
        if not unclaimed_ref:
            break
        # Prefer an unclaimed chr this scaffold actually aligns to
        aligned_unclaimed = [
            (c, scaffold_targets[qname].get(c, 0))
            for c in unclaimed_ref
            if scaffold_targets[qname].get(c, 0) > 0
        ]
        if aligned_unclaimed:
            tname, alen = max(aligned_unclaimed, key=lambda x: x[1])
        else:
            # No alignment to any unclaimed chr — take the first unclaimed by ref order
            tname, alen = unclaimed_ref[0], 0

        total = sum(scaffold_targets[qname].values())
        frac_other = (total - alen) / total if total else 1.0
        assignments[qname] = {
            "target":      tname,
            "orientation": orientation_for_target(hits[qname], tname) if alen > 0 else "+",
            "alen":        alen,
            "frac_other":  frac_other,
            "fallback":    True,
        }
        claimed_targets.add(tname)
        unclaimed_ref.remove(tname)

    truly_unassigned = [q for q in hits if q not in assignments]
    return assignments, truly_unassigned


# ─── Identity ──────────────────────────────────────────────────────────────────

def identity_of(hit_list, tname=None):
    """Percent identity over the alignment blocks: matching bases / block length.

    Weighted by block length, so one long block dominates a scatter of short
    ones. With minimap2 -x asm5 (no -c) the match count is approximate; run with
    -c for exact figures. Returns None when there is nothing to measure.
    """
    num = den = 0
    for h in hit_list:
        if tname is not None and h["tname"] != tname:
            continue
        num += h["nmatch"]
        den += h["alen"]
    return (100.0 * num / den) if den else None


def fmt_id(v):
    return "     -" if v is None else f"{v:6.2f}"


# ─── Composite names for chimeric scaffolds ────────────────────────────────────

def span_overlap(a, b):
    """Total overlap in bp between two merged interval lists."""
    tot = 0
    for s1, e1 in a:
        for s2, e2 in b:
            tot += max(0, min(e1, e2) - max(s1, s2))
    return tot


def scaffold_components(hit_list, min_frac, min_bp, min_identity=0.0,
                        max_overlap=1.0):
    """Chromosomes a scaffold is really made of, in the order they appear along it.

    Returns (comps, rejected):
      comps    : [(tname, aligned_bp, median_query_pos)] sorted by query position
      rejected : [(tname, aligned_bp, identity, reason)] for chromosomes that
                 cleared the size thresholds but were ruled out anyway, so the
                 report can say why a chromosome is not in the name.

    Four filters, in order:
      min_frac / min_bp  size: a component must be a real part of the scaffold.
      min_identity       sequence-level: within one strain a true component
                         aligns at near-100% identity. Subtelomeric and other
                         repeat families match several chromosomes at 80-96%,
                         and length alone cannot tell them apart - a repeat
                         block can easily exceed min_bp.
      max_overlap        positional: if a chromosome's hits cover scaffold
                         sequence that a larger component already covers, the
                         same bases are matching two places, which is a repeat,
                         not a second chromosome in the scaffold.
    """
    per = defaultdict(lambda: {"alen": 0, "nmatch": 0, "qmids": [], "spans": []})
    for h in hit_list:
        d = per[h["tname"]]
        d["alen"]   += h["alen"]
        d["nmatch"] += h["nmatch"]
        d["qmids"].append(h["qry_mid"])
        d["spans"].append([h.get("qry_start", h["qry_mid"]),
                           h.get("qry_end",   h["qry_mid"])])
    total = sum(d["alen"] for d in per.values())

    cand, rejected = [], []
    for t, d in per.items():
        if not total or d["alen"] < min_frac * total or d["alen"] < min_bp:
            continue                      # below the size thresholds: not reported
        ident = 100.0 * d["nmatch"] / d["alen"] if d["alen"] else 0.0
        if ident < min_identity:
            rejected.append((t, d["alen"], ident,
                             f"identity below {min_identity:g}% (repeat match, "
                             f"not scaffold content)"))
            continue
        cand.append({"t": t, "alen": d["alen"], "ident": ident,
                     "qmid": statistics.median(d["qmids"]),
                     "span": merge_intervals(d["spans"])})

    cand.sort(key=lambda c: -c["alen"])   # largest component defines the scaffold
    keep = []
    for c in cand:
        clen = sum(e - s for s, e in c["span"])
        ov = sum(span_overlap(c["span"], k["span"]) for k in keep)
        if keep and clen and ov / clen > max_overlap:
            rejected.append((c["t"], c["alen"], c["ident"],
                             f"{100.0 * ov / clen:.0f}% of its scaffold span is "
                             f"already covered by {keep[0]['t']}"))
            continue
        keep.append(c)

    comps = [(c["t"], c["alen"], c["qmid"]) for c in keep]
    comps.sort(key=lambda c: c[2])
    rejected.sort(key=lambda r: -r[1])
    return comps, rejected


def composite_name(comps, orientation, sep="_"):
    """Component names in the order they appear in the OUTPUT sequence.

    The output is reverse-complemented when orientation is '-', which reverses
    the order the components are read in, so the name follows the sequence as
    written rather than the original scaffold.
    """
    ordered = comps if orientation == "+" else list(reversed(comps))
    return sep.join(c[0] for c in ordered)


def unique_name(name, taken):
    if name not in taken:
        return name
    for suffix in "bcdefghijk":
        cand = f"{name}{suffix}"
        if cand not in taken:
            return cand
    i = 2
    while f"{name}_{i}" in taken:
        i += 1
    return f"{name}_{i}"


# ─── Annotation overlap ────────────────────────────────────────────────────────

def norm_chrom(c):
    """chr_1 / chr1 / Chr1 / 1 all compare equal."""
    c = c.strip()
    low = c.lower()
    for pre in ("chromosome_", "chromosome", "chr_", "chr"):
        if low.startswith(pre):
            return low[len(pre):].lstrip("_")
    return low


def merge_intervals(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def read_bed(path):
    """BED -> {normalised chrom: merged [start, end) list}. Track/browser lines skipped."""
    raw = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                raw[norm_chrom(f[0])].append((int(f[1]), int(f[2])))
            except ValueError:
                continue          # header line
    return {c: merge_intervals(v) for c, v in raw.items()}


class Annotation:
    def __init__(self, name, path):
        self.name = name
        self.path = path
        self.by_chrom = read_bed(path)
        self.starts = {c: [x[0] for x in iv] for c, iv in self.by_chrom.items()}
        self.total = sum(e - s for iv in self.by_chrom.values() for s, e in iv)
        self.n = sum(len(iv) for iv in self.by_chrom.values())

    def overlap_bp(self, chrom, s, e):
        c = norm_chrom(chrom)
        iv = self.by_chrom.get(c)
        if not iv:
            return 0
        starts = self.starts[c]
        i = max(0, bisect.bisect_right(starts, s) - 1)
        tot = 0
        while i < len(iv) and iv[i][0] < e:
            tot += max(0, min(iv[i][1], e) - max(iv[i][0], s))
            i += 1
        return tot


def classify(pcts, thresholds):
    """First category (in thresholds order) whose percentage clears its cutoff."""
    for name, cut in thresholds:
        if pcts.get(name, 0) >= cut:
            return name
    return "unannotated"


# ─── Dropped-scaffold report ───────────────────────────────────────────────────

def summarise_hits(hit_list, qlen):
    """Per target chromosome: aligned bases, span, strand, % of scaffold."""
    per = defaultdict(lambda: {"alen": 0, "nmatch": 0, "blocks": 0, "qmin": None,
                               "qmax": None, "tmin": None, "tmax": None,
                               "plus": 0, "minus": 0, "mapq": []})
    for h in hit_list:
        d = per[h["tname"]]
        d["alen"] += h["alen"]
        d["nmatch"] += h["nmatch"]
        d["blocks"] += 1
        d["mapq"].append(h["mapq"])
        if h["strand"] == "+":
            d["plus"] += h["alen"]
        else:
            d["minus"] += h["alen"]
        for key, val in (("qmin", h["qry_mid"]), ("qmax", h["qry_mid"]),
                         ("tmin", h["ref_start"]), ("tmax", h["ref_end"])):
            cur = d[key]
            if cur is None:
                d[key] = val
            elif key.endswith("min"):
                d[key] = min(cur, val)
            else:
                d[key] = max(cur, val)
    rows = []
    for tname, d in per.items():
        rows.append({
            "tname": tname,
            "alen": d["alen"],
            "blocks": d["blocks"],
            "pct_of_scaffold": 100.0 * d["alen"] / qlen if qlen else 0.0,
            "strand": "+" if d["plus"] >= d["minus"] else "-",
            "ref_from": int(d["tmin"]) + 1,       # 1-based, inclusive
            "ref_to": int(d["tmax"]),
            "mapq_med": statistics.median(d["mapq"]) if d["mapq"] else 0,
            "identity": (100.0 * d["nmatch"] / d["alen"]) if d["alen"] else None,
        })
    rows.sort(key=lambda r: r["alen"], reverse=True)
    return rows


def aligned_ref_intervals(hit_list):
    """Merged reference intervals a scaffold actually aligns to, per chromosome."""
    per = defaultdict(list)
    for h in hit_list:
        per[h["tname"]].append((h["ref_start"], h["ref_end"]))
    return {c: merge_intervals(v) for c, v in per.items()}


def annotate_scaffold(hit_list, annots, thresholds):
    """Share of a scaffold's aligned reference sequence covered by each annotation."""
    iv = aligned_ref_intervals(hit_list)
    total = sum(e - s for v in iv.values() for s, e in v)
    bps, pcts = {}, {}
    for a in annots:
        bp = sum(a.overlap_bp(c, s, e) for c, v in iv.items() for s, e in v)
        bps[a.name] = bp
        pcts[a.name] = 100.0 * bp / total if total else 0.0
    return total, bps, pcts, classify(pcts, thresholds)


def report_dropped(dropped, seqs, hits, top_n, tsv_path, annots=(), thresholds=()):
    """Print and write best reference hits for scaffolds below --min-len."""
    print(f"\n[7b] Best reference hits for the {len(dropped)} scaffold(s) below the length cutoff:")
    if not dropped:
        print("     (none)")
    print(f"     {'Scaffold':<25} {'Length':>10}  {'Best chr':<10} {'Aligned':>10} "
          f"{'%Scaf':>7} {'%Ident':>7} {'Str':>4} {'MAPQ':>5}  Ref span / note")
    print(f"     {'-'*25} {'-'*10}  {'-'*10} {'-'*10} {'-'*7} {'-'*7} {'-'*4} {'-'*5}  ---------------")

    rows_out = []
    for qname in dropped:
        qlen = len(seqs[qname])
        rows = summarise_hits(hits.get(qname, []), qlen)
        if not rows:
            print(f"     {qname:<25} {qlen:>10,}  {'-':<10} {'-':>10} {'-':>7} {'-':>7} "
                  f"{'-':>4} {'-':>5}  "
                  f"NO HIT (contamination, novel sequence, or too divergent for asm5)")
            rows_out.append([qname, qlen, "-", 0, 0.0, "-", "-", "-", "no_hit", 0,
                             0, {}, {}, "no_hit", None])
            continue
        aln_bp, bps, pcts, verdict = annotate_scaffold(hits.get(qname, []), annots, thresholds)
        for rank, r in enumerate(rows[:top_n]):
            note = ""
            if rank == 0:
                total = sum(x["alen"] for x in rows)
                if len(rows) > 1 and r["alen"] / total < 0.8:
                    note = f"spread over {len(rows)} chromosomes"
                if r["pct_of_scaffold"] < 30:
                    note = (note + "; " if note else "") + "little of the scaffold aligns"
            print(f"     {qname if rank == 0 else '':<25} {format(qlen, ',') if rank == 0 else '':>10}"
                  f"  {r['tname']:<10} {r['alen']:>10,} "
                  f"{r['pct_of_scaffold']:>6.1f}% {fmt_id(r['identity'])}% "
                  f"{r['strand']:>4} {r['mapq_med']:>5.0f}  "
                  f"{r['ref_from']:,}-{r['ref_to']:,}"
                  f"{' blocks=' + str(r['blocks']) if r['blocks'] > 1 else ''}"
                  f"{'  <-- ' + note if note else ''}")
            rows_out.append([qname, qlen, r["tname"], r["alen"], r["pct_of_scaffold"],
                             r["strand"], r["ref_from"], r["ref_to"], "hit", r["blocks"],
                             aln_bp, bps, pcts, verdict, r["identity"]])
        if annots:
            detail = "  ".join(f"{a.name} {pcts[a.name]:.0f}%" for a in annots)
            print(f"     {'':<25} {'':>10}  {'content:':<10} {detail}   -> {verdict}")

    names = [a.name for a in annots]
    with open(tsv_path, "w") as fh:
        head = ["scaffold", "scaffold_len", "rank", "ref_chrom", "aligned_bp",
                "pct_of_scaffold", "pct_identity", "strand", "ref_from", "ref_to",
                "status", "blocks"]
        if annots:
            head += ["aligned_ref_bp"] + [f"{n}_bp" for n in names] + [f"{n}_pct" for n in names] + ["content"]
        fh.write("\t".join(head) + "\n")
        rank_of = defaultdict(int)
        for r in rows_out:
            rank_of[r[0]] += 1
            cells = [r[0], r[1], rank_of[r[0]], r[2], r[3], f"{r[4]:.1f}",
                     "NA" if r[14] is None else f"{r[14]:.2f}",
                     r[5], r[6], r[7], r[8], r[9]]
            if annots:
                cells.append(r[10])
                cells += [r[11].get(n, 0) for n in names]
                cells += [f"{r[12].get(n, 0):.1f}" for n in names]
                cells.append(r[13])
            fh.write("\t".join(str(c) for c in cells) + "\n")
    print(f"     Written to {tsv_path}")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--query",   required=True, help="Post-evolution assembly FASTA")
    ap.add_argument("--ref",     required=True, help="Reference genome FASTA")
    ap.add_argument("--out",     required=True, help="Output FASTA path")
    ap.add_argument("--prefix",  default=None,
                    help="Prefix/path for alignment PAF (default: <out>.paf)")
    ap.add_argument("--paf",     default=None,
                    help="Use an existing PAF file — skips minimap2 entirely")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--min-len", type=int, default=100_000,
                    help="Min scaffold length to keep in bp (default: 100000)")
    ap.add_argument("--dropped-tsv", default=None,
                    help="Best reference hits for scaffolds below --min-len "
                         "(default: <out>.dropped_hits.tsv)")
    ap.add_argument("--dropped-fasta", default=None,
                    help="Also write the dropped scaffolds (original names/orientation) here")
    ap.add_argument("--dropped-top", type=int, default=3,
                    help="Reference hits to report per dropped scaffold (default: 3)")
    ap.add_argument("--annot", action="append", default=[], metavar="NAME=FILE.bed",
                    help="Reference annotation BED to intersect the dropped scaffolds' "
                         "aligned regions with; repeatable, e.g. "
                         "--annot centromere=IPO323_centromeres.bed --annot TE=IPO323.TE_2023.bed "
                         "--annot gene=IPO323.genesOnly.bed")
    ap.add_argument("--exclude-ref", default="mt", metavar="NAMES",
                    help="Comma-separated reference chromosome names NOT to write to the output "
                         "(default: mt). Scaffolds assigned to them are still reported, and can be "
                         "written separately with --excluded-fasta. Pass '' to write everything.")
    ap.add_argument("--excluded-fasta", default=None,
                    help="Write the excluded scaffolds (e.g. the mitochondrion) to this FASTA, "
                         "renamed as usual")
    ap.add_argument("--chimeric-frac", type=float, default=0.05, metavar="FRAC",
                    help="A chromosome counts as a component of a chimeric scaffold when it holds "
                         "at least this fraction of the scaffold's aligned bases (default: 0.05). "
                         "Chimeric scaffolds are named after all their components, in the order "
                         "they appear in the output sequence, e.g. 11_2")
    ap.add_argument("--chimeric-min-bp", type=int, default=20_000, metavar="BP",
                    help="A component must also hold at least this many aligned bases "
                         "(default: 20000), so repeat hits do not enter the name")
    ap.add_argument("--chimeric-min-identity", type=float, default=95.0, metavar="PCT",
                    help="A component must also align at least this %% identity (default: 95). "
                         "Within one strain a real component is near 100%%; subtelomeric and "
                         "other repeat families match several chromosomes at 80-96%% and would "
                         "otherwise enter the name, since a repeat block can exceed "
                         "--chimeric-min-bp. Set 0 to disable")
    ap.add_argument("--chimeric-max-overlap", type=float, default=0.5, metavar="FRAC",
                    help="Drop a component when more than this fraction of its scaffold span is "
                         "already covered by a larger component (default: 0.5) - the same bases "
                         "matching two chromosomes is a repeat, not a fusion. Set 1 to disable")
    ap.add_argument("--chimeric-sep", default="_", help="Separator in composite names (default: _)")
    ap.add_argument("--annot-threshold", action="append", default=[], metavar="NAME=PCT",
                    help="Percentage of the aligned region needed to call that content "
                         "(default: centromere=50, TE=50, gene=25; order of --annot decides priority)")
    args = ap.parse_args()

    # --paf overrides --prefix; if neither given, derive from --out
    if args.paf:
        paf_path = args.paf
    elif args.prefix:
        paf_path = args.prefix
    else:
        paf_path = os.path.splitext(args.out)[0] + ".paf"

    if os.path.abspath(args.out) == os.path.abspath(args.query):
        sys.exit(f"ERROR: --out is the same file as --query ({args.query}).\n"
                 "       That would overwrite the input assembly; give --out a different name.")

    dropped_tsv = args.dropped_tsv or (os.path.splitext(args.out)[0] + ".dropped_hits.tsv")
    excluded_ref = {x.strip().lower() for x in args.exclude_ref.split(",") if x.strip()}

    # ── 1. Read query ──────────────────────────────────────────────────────
    print(f"\n[1] Reading query: {args.query}", flush=True)
    seqs, order = read_fasta(args.query)
    print(f"    {len(seqs)} sequences", flush=True)

    # ── 2. Filter < min_len ────────────────────────────────────────────────
    print(f"\n[2] Filtering scaffolds < {args.min_len:,} bp ...", flush=True)
    kept, dropped = filter_by_length(seqs, order, args.min_len)
    if dropped:
        print(f"    Dropped {len(dropped)}: {dropped}")
    print(f"    Retained {len(kept)}", flush=True)
    if not kept:
        sys.exit("No scaffolds passed the length filter.")

    # ── 3. Align (or reuse existing PAF) ──────────────────────────────────
    if args.paf:
        print(f"\n[3] Using existing PAF: {paf_path}", flush=True)
        if args.chimeric_min_identity > 0:
            with open(paf_path) as _fh:
                _first = _fh.readline()
            if "cg:Z:" not in _first:
                print(f"    [WARN] This PAF has no CIGAR (cg:Z), so it was made without "
                      f"minimap2 -c and its match counts are approximate. "
                      f"--chimeric-min-identity {args.chimeric_min_identity:g} is being "
                      f"applied to approximate identities and may keep or drop a component "
                      f"wrongly. Re-run without --paf, or realign with -c.", flush=True)
        print("    NOTE: hits for short scaffolds are only reported if this PAF was made\n"
              "          from the full query (this script aligns everything; an older PAF\n"
              "          from the filtered subset will show them as NO HIT).", flush=True)
    else:
        # Align the WHOLE query: the short scaffolds are excluded from naming and
        # from the output, but their reference hits are reported below.
        print(f"\n[3] Aligning with minimap2 (all {len(seqs)} scaffolds) ...", flush=True)
        run_minimap2(args.ref, args.query, paf_path, args.threads)

    # ── 4. Parse PAF ──────────────────────────────────────────────────────
    print(f"\n[4] Parsing PAF ...", flush=True)
    with open(paf_path) as _fh:
        _n = sum(1 for _ in _fh)
    if _n == 0:
        sys.exit(
            f"ERROR: PAF file is empty: {paf_path}\n"
            "If using --paf, check that the alignment was actually generated.\n"
            "Re-run without --paf to let the script run minimap2 fresh."
        )
    print(f"    PAF has {_n} lines", flush=True)
    hits = parse_paf(paf_path)
    kept_names = {n for n, _ in kept}
    unmapped   = [q for q in kept_names if q not in hits]
    print(f"    Alignments found for {len(hits)} scaffold(s)", flush=True)

    # ── 5. Read reference chromosome order ────────────────────────────────
    print(f"\n[5] Reading reference chromosome order from {args.ref} ...", flush=True)
    _, ref_order = read_fasta(args.ref)
    print(f"    {len(ref_order)} reference chromosomes", flush=True)

    # ── 6. Greedy bipartite assignment + orientation ───────────────────────
    print(f"\n[6] Assigning scaffolds to chromosomes (greedy + fallback) ...",
          flush=True)

    # Only consider scaffolds that passed the length filter
    kept_hits = {q: v for q, v in hits.items() if q in {n for n, _ in kept}}
    assignments, truly_unassigned = assign_scaffolds(kept_hits, ref_order)

    # Output name per scaffold: the assigned chromosome, or all components joined
    # in sequence order when the scaffold is chimeric. Orientation and output
    # ordering still follow the primary (largest) target.
    for qname, info in assignments.items():
        comps, rejected = scaffold_components(kept_hits.get(qname, []),
                                             args.chimeric_frac,
                                             args.chimeric_min_bp,
                                             args.chimeric_min_identity,
                                             args.chimeric_max_overlap)
        info["components"] = comps
        info["rejected_components"] = rejected
        info["alen_total"] = sum(h["alen"] for h in kept_hits.get(qname, []))

    # Largest first, so the biggest piece of a chromosome keeps the plain name and
    # a smaller second piece becomes e.g. "7b" instead of taking an unrelated slot.
    taken = set()
    for qname, info in sorted(assignments.items(),
                              key=lambda kv: -sum(a for _, a, _ in kv[1]["components"])
                              if kv[1]["components"] else 1):
        comps = info["components"]
        if len(comps) >= 2:
            base = composite_name(comps, info["orientation"], args.chimeric_sep)
        elif len(comps) == 1:
            base = comps[0][0]          # name from what it actually contains
        else:
            base = info["target"]       # nothing above threshold: fall back to the assignment
        info["name"] = unique_name(base, taken)
        info["renamed"] = (len(comps) >= 1 and base != info["target"])
        # What --exclude-ref is tested against: the chromosome the scaffold really
        # contains. Testing the assigned slot instead would drop a scaffold that
        # merely inherited an unused name such as "mt" by elimination.
        info["excl_key"] = comps[0][0] if len(comps) == 1 else (
            "" if len(comps) >= 2 else info["target"])
        taken.add(info["name"])

    all_unmapped = unmapped + truly_unassigned
    if all_unmapped:
        print(f"    [WARN] No assignment for {len(all_unmapped)} scaffold(s): "
              f"{all_unmapped}")

    # ── 7. Report mapping table ────────────────────────────────────────────
    def sort_key(item):
        _, info = item
        try:    return (0, int(info["target"]))
        except: return (1, info["target"])

    print(f"\n[7] Scaffold → chromosome mapping:")
    print(f"    {'Scaffold':<25} {'Name':<14} {'Orient':<8} "
          f"{'Alen (bp)':>12}  {'%Unused':>7}  {'%Ident':>7}  Notes")
    print(f"    {'-'*25} {'-'*14} {'-'*8} {'-'*12}  {'-'*7}  {'-'*7}  -----")

    for qname, info in sorted(assignments.items(), key=sort_key):
        comps = info.get("components", [])
        flags = []
        # For a chimeric scaffold the greedy per-chromosome figures are misleading
        # (the fallback case reports 0 bp), so report the components instead.
        alen_shown, other_shown = info["alen"], info["frac_other"]
        if comps:
            comp_bp = sum(a for _, a, _ in comps)
            tot_bp = info.get("alen_total", comp_bp)
            alen_shown = comp_bp
            other_shown = max(0.0, 1 - comp_bp / tot_bp) if tot_bp else 0.0
        if len(comps) >= 2:
            flags.append("chimeric: " + " + ".join(
                f"{t} ({a:,} bp, {fmt_id(identity_of(kept_hits.get(qname, []), t)).strip()}%)"
                for t, a, _ in
                (comps if info["orientation"] == "+" else list(reversed(comps)))))
        elif comps and other_shown > args.chimeric_frac:
            flags.append("mixed, one component above threshold")
        for t, a, ident, why in info.get("rejected_components", []):
            flags.append(f"not a component: {t} ({a:,} bp, {ident:.2f}%) - {why}")
        if info.get("renamed") and len(comps) < 2:
            flags.append(f"named from content; the assignment had given it the unused "
                         f"{info['target']} slot")
        elif not comps:
            flags.append("no component above threshold; name from the assignment only")
        elif info["fallback"] and len(comps) < 2:
            flags.append("fallback name")
        if info["excl_key"].lower() in excluded_ref:
            flags.append("EXCLUDED from output")
        ident = identity_of(kept_hits.get(qname, []),
                            comps[0][0] if len(comps) == 1 else None)
        print(
            f"    {qname:<25} {info['name']:<14} {info['orientation']:<8} "
            f"{alen_shown:>12,}  {other_shown*100:>6.1f}%  {fmt_id(ident)}%  {', '.join(flags)}"
        )

    # ── 7b. Dropped scaffolds: best reference hits + annotation content ────
    annots = []
    for spec in args.annot:
        if "=" not in spec:
            sys.exit(f"ERROR: --annot must be NAME=FILE.bed, got: {spec}")
        name, path = spec.split("=", 1)
        if not os.path.exists(path):
            sys.exit(f"ERROR: annotation file not found: {path}")
        a = Annotation(name, path)
        annots.append(a)
        print(f"    annotation {name:<12} {a.n:>7,} features, {a.total:>12,} bp  ({path})")

    if annots:
        ref_names = {norm_chrom(c) for c in ref_order}
        for a in annots:
            shared = ref_names & set(a.by_chrom)
            if not shared:
                sys.exit(f"ERROR: no chromosome name in {a.path} matches the reference "
                         f"(bed: {sorted(a.by_chrom)[:5]} ... reference: {sorted(ref_names)[:5]})")
            missing = sorted(set(a.by_chrom) - ref_names)
            if missing:
                print(f"    [WARN] {a.name}: {len(missing)} chromosome(s) not in the reference, "
                      f"ignored: {missing[:5]}")

    defaults = {"centromere": 50.0, "te": 50.0, "gene": 25.0}
    cuts = {}
    for spec in args.annot_threshold:
        if "=" not in spec:
            sys.exit(f"ERROR: --annot-threshold must be NAME=PCT, got: {spec}")
        k, v = spec.split("=", 1)
        cuts[k] = float(v)
    thresholds = [(a.name, cuts.get(a.name, defaults.get(a.name.lower(), 50.0))) for a in annots]

    report_dropped(dropped, seqs, hits, args.dropped_top, dropped_tsv, annots, thresholds)

    if args.dropped_fasta and dropped:
        write_fasta(args.dropped_fasta, [(n, seqs[n]) for n in dropped])
        print(f"     Dropped scaffold sequences written to {args.dropped_fasta}")

    # ── 8. Write output ────────────────────────────────────────────────────
    print(f"\n[8] Writing output: {args.out}", flush=True)
    kept_dict   = dict(kept)
    out_records = []

    excluded_records = []

    for qname, info in sorted(assignments.items(), key=sort_key):
        seq = kept_dict[qname]
        if info["orientation"] == "-":
            seq = revcomp(seq)
        if info["excl_key"].lower() in excluded_ref:
            excluded_records.append((info["name"], seq))
            print(f"    Excluded {qname} -> {info['name']} ({len(seq):,} bp)", flush=True)
            continue
        out_records.append((info["name"], seq))

    write_fasta(args.out, out_records)

    if excluded_ref and not excluded_records:
        print(f"    (nothing assigned to {', '.join(sorted(excluded_ref))}; "
              f"nothing excluded)", flush=True)
    if args.excluded_fasta and excluded_records:
        write_fasta(args.excluded_fasta, excluded_records)
        print(f"    Excluded sequence(s) written to {args.excluded_fasta}", flush=True)

    # ── Summary ──────────────────────────────────────────────────────────
    n_chimeric  = sum(1 for i in assignments.values() if len(i.get("components", [])) >= 2)
    n_fallback  = sum(1 for i in assignments.values()
                      if i["fallback"] and len(i.get("components", [])) < 2)

    print(f"\n{'='*60}")
    print(f"Done.")
    print(f"  Input scaffolds       : {len(seqs)}")
    print(f"  After length filter   : {len(kept)}")
    print(f"  Unassigned            : {len(all_unmapped)}")
    print(f"  Written to output     : {len(out_records)} chromosome(s)")
    if excluded_ref:
        print(f"  Excluded by name      : {len(excluded_records)}  "
              f"({', '.join(sorted(excluded_ref))})")
    print(f"    of which chimeric   : {n_chimeric}  (named after all components, in sequence order)")
    n_renamed = sum(1 for i in assignments.values() if i.get("renamed") and len(i["components"]) < 2)
    print(f"    renamed from content: {n_renamed}  (assigned chromosome had no alignment)")
    print(f"  Output FASTA          : {args.out}")
    print(f"  Alignment PAF         : {paf_path}")
    print(f"  Dropped-scaffold hits : {dropped_tsv}  ({len(dropped)} scaffold(s))")
    represented = {t for i in assignments.values() for t, _, _ in i["components"]}
    absent = [c for c in ref_order if c not in represented and c.lower() not in excluded_ref]
    if absent:
        print(f"  No scaffold aligns to : {', '.join(absent)}")

    print(f"\nRun 'samtools faidx {args.out}' to index.")
    if absent:
        print(
            f"\nReference chromosome(s) with no scaffold: {', '.join(absent)}.\n"
            f"No sequence in this assembly aligns to them above the component threshold.\n"
            f"For accessory chromosomes this is a candidate chromosome loss; confirm with\n"
            f"read depth against the reference before treating it as biology."
        )



if __name__ == "__main__":
    main()