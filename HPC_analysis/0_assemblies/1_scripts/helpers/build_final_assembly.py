#!/usr/bin/env python3
"""
build_final_assembly.py - apply a curation edit list and emit AGP 2.1 + FASTA.

Scaffolds named in the edit list are used ONLY as the list specifies: a
scaffold split across two objects, or trimmed, contributes just the pieces
given.  Scaffolds listed under DROP are excluded.  Every other scaffold is
emitted whole, assigned to the reference chromosome it mostly aligns to and
oriented by that chromosome's majority strand; if it has no alignment it
becomes an unplaced object.

Nothing is silently lost: the script reports bases in, bases out, bases
dropped and bases trimmed, and they must reconcile.

Edit list format (TSV or whitespace, '#' comments). Four record types:

  PART    <object>  <part>  <scaffold>  <start>  <end>  <orient>
  GAP     <object>  <part>  <length>    <type>   <linkage>  <evidence>
  RENAME  <scaffold>  <new_name>  [<orient>]
  DROP    <scaffold>

  start/end are 1-based inclusive, in the scaffold's own coordinates.
  orient is + or -; '-' reverse-complements that piece.
  Parts are emitted in <part> order within each object.

  RENAME keeps a scaffold whole and gives the object the name you choose,
  instead of the chromosome the PAF would have picked. Use it for sequences
  whose identity you know and the alignment does not - rDNA arrays, the
  mitochondrion, anything that would otherwise be filed under whichever
  chromosome its repeats happen to match. With <orient> omitted the
  orientation comes from the PAF, or '+' when the scaffold has no alignment.

Usage:
  build_final_assembly.py --asm a.fa --paf asm_vs_ref.paf --edits edits.tsv \\
      --out-fa final.fa --out-agp final.agp
"""

import argparse
import statistics
import sys
from collections import defaultdict

COMP = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv',
                     'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, order, name, buf = {}, [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = line[1:].split()[0]
                order.append(name)
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = ''.join(buf)
    return seqs, order


def write_fasta(path, records, width=60):
    with open(path, 'w') as fh:
        for name, seq in records:
            fh.write(f'>{name}\n')
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + '\n')


def read_edits(path):
    parts = defaultdict(list)   # object -> [(part_no, scaffold, s, e, orient)]
    gaps = defaultdict(list)    # object -> [(part_no, length, type, linkage, evid)]
    renames = []                # [(scaffold, new_name, orient or None)]
    drop = set()
    used = set()
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            line = line.split('#', 1)[0].strip()
            if not line:
                continue
            f = line.split()
            kind = f[0].upper()
            try:
                if kind == 'PART':
                    _, obj, pn, scaf, s, e, orient = f[:7]
                    if orient not in ('+', '-'):
                        raise ValueError(f'orientation must be + or -, got {orient}')
                    parts[obj].append((int(pn), scaf, int(s), int(e), orient))
                    used.add(scaf)
                elif kind == 'GAP':
                    _, obj, pn, length, gtype, linkage, evid = f[:7]
                    gaps[obj].append((int(pn), int(length), gtype, linkage, evid))
                elif kind == 'RENAME':
                    scaf, newname = f[1], f[2]
                    orient = f[3] if len(f) > 3 else None
                    if orient is not None and orient not in ('+', '-'):
                        raise ValueError(f'orientation must be + or -, got {orient}')
                    renames.append((scaf, newname, orient))
                    used.add(scaf)
                elif kind == 'DROP':
                    drop.add(f[1])
                else:
                    raise ValueError(f'unknown record type {kind}')
            except (ValueError, IndexError) as exc:
                sys.exit(f'{path}:{ln}: {exc}\n  {line}')

    clash = {n for _, n, _ in renames} & set(parts)
    if clash:
        sys.exit(f'{path}: RENAME target(s) also built by PART: {", ".join(sorted(clash))}')
    seen = set()
    for _, n, _ in renames:
        if n in seen:
            sys.exit(f'{path}: two RENAME records use the name {n}')
        seen.add(n)
    return parts, gaps, drop, used, renames


def load_hits(path, min_block):
    """scaffold -> list of primary alignment blocks."""
    hits = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 12 or int(f[10]) < min_block:
                continue
            tags = {t.split(':', 2)[0]: t.split(':', 2)[2]
                    for t in f[12:] if t.count(':') >= 2}
            if tags.get('tp') not in (None, 'P'):
                continue
            qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
            hits[f[0]].append({
                'qs': qs, 'qe': qe, 'strand': f[4], 't': f[5],
                'ts': ts, 'te': te, 'nmatch': int(f[9]), 'blocklen': int(f[10]),
                'qmid': (qs + qe) / 2.0, 'tmid': (ts + te) / 2.0,
            })
    return hits


def merge_iv(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def span_overlap(a, b):
    tot = 0
    for s1, e1 in a:
        for s2, e2 in b:
            tot += max(0, min(e1, e2) - max(s1, s2))
    return tot


def theil_sen_slope(xs, ys):
    """Median pairwise slope - robust to inversions and translocated blocks."""
    slopes = []
    for i in range(len(xs)):
        for j in range(i + 1, len(xs)):
            dx = xs[j] - xs[i]
            if dx:
                slopes.append((ys[j] - ys[i]) / dx)
    return statistics.median(slopes) if slopes else 0.0


def orientation_for(hit_list, tname):
    sub = [h for h in hit_list if h['t'] == tname]
    if not sub:
        return '+'
    if len(sub) == 1:
        return sub[0]['strand']
    slope = theil_sen_slope([h['tmid'] for h in sub], [h['qmid'] for h in sub])
    return '+' if slope >= 0 else '-'


def components(hit_list, min_frac, min_bp, min_identity, max_overlap):
    """Chromosomes a scaffold is really made of, in query order.

    Four filters, as in orient_and_rename_scaffolds.py:
      min_frac / min_bp   size: a component must be a real part of the scaffold
      min_identity        within one strain a true component is near 100%;
                          subtelomeric and other repeat families match several
                          chromosomes at 80-96% and a repeat block can easily
                          exceed min_bp, so length alone cannot separate them
      max_overlap         positional: if a chromosome's hits cover scaffold
                          sequence a larger component already covers, the same
                          bases match two places - a repeat, not a second
                          chromosome in the scaffold
    """
    per = defaultdict(lambda: {'alen': 0, 'nmatch': 0, 'qmids': [], 'spans': []})
    for h in hit_list:
        d = per[h['t']]
        d['alen'] += h['blocklen']
        d['nmatch'] += h['nmatch']
        d['qmids'].append(h['qmid'])
        d['spans'].append((h['qs'], h['qe']))
    total = sum(d['alen'] for d in per.values())

    cand = []
    for t, d in per.items():
        if not total or d['alen'] < min_frac * total or d['alen'] < min_bp:
            continue
        ident = 100.0 * d['nmatch'] / d['alen'] if d['alen'] else 0.0
        if ident < min_identity:
            continue
        cand.append({'t': t, 'alen': d['alen'], 'ident': ident,
                     'qmid': statistics.median(d['qmids']),
                     'span': merge_iv(d['spans'])})

    cand.sort(key=lambda c: -c['alen'])
    keep = []
    for c in cand:
        clen = sum(e - s for s, e in c['span'])
        ov = sum(span_overlap(c['span'], k['span']) for k in keep)
        if keep and clen and ov / clen > max_overlap:
            continue
        keep.append(c)
    keep.sort(key=lambda c: c['qmid'])
    return keep


def unique_name(name, taken, style='letter'):
    """Disambiguate a repeated name.

    Chromosome names take letter suffixes (7, 7b, 7c) so a second piece of a
    chromosome reads as such. 'unplaced' takes numbers, because 'unplacedb'
    reads as nonsense.
    """
    if name not in taken:
        return name
    if style == 'letter':
        for suffix in 'bcdefghijk':
            if f'{name}{suffix}' not in taken:
                return f'{name}{suffix}'
    i = 2
    while f'{name}_{i}' in taken:
        i += 1
    return f'{name}_{i}'


def sort_key(name):
    try:
        return (0, int(name), '')
    except ValueError:
        return (1, 0, name)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--asm', required=True)
    ap.add_argument('--paf', required=True)
    ap.add_argument('--edits', required=True)
    ap.add_argument('--out-fa', required=True)
    ap.add_argument('--out-agp', required=True)
    ap.add_argument('--min-block', type=int, default=5000)
    ap.add_argument('--unplaced-prefix', default='unplaced')
    ap.add_argument('--chimeric-frac', type=float, default=0.05,
                    help='a chromosome counts as a component when it holds at '
                         'least this fraction of the aligned bases (default 0.05)')
    ap.add_argument('--chimeric-min-bp', type=int, default=20000,
                    help='and at least this many aligned bases (default 20000)')
    ap.add_argument('--chimeric-min-identity', type=float, default=95.0,
                    help='and aligns at least this %% identity (default 95), so '
                         'repeat families matching several chromosomes at 80-96%% '
                         'do not enter the name. 0 disables')
    ap.add_argument('--chimeric-max-overlap', type=float, default=0.5,
                    help='drop a component when more than this fraction of its '
                         'scaffold span is already covered by a larger one '
                         '(default 0.5). 1 disables')
    ap.add_argument('--chimeric-sep', default='_')
    ap.add_argument('--order', choices=('size', 'name'), default='size',
                    help='object order in the FASTA and AGP: size (largest '
                         'first, the default) or name')
    ap.add_argument('--sample', default='')
    a = ap.parse_args()

    seqs, order = read_fasta(a.asm)
    if not seqs:
        sys.exit(f'no sequences read from {a.asm}')
    bases_in = sum(len(s) for s in seqs.values())

    parts, gaps, drop, used, renames = read_edits(a.edits)
    for scaf in sorted(used | drop):
        if scaf not in seqs:
            sys.exit(f'edit list names {scaf}, which is not in {a.asm}')

    hits = load_hits(a.paf, a.min_block)
    assign = {}
    for scaf, hl in hits.items():
        comps = components(hl, a.chimeric_frac, a.chimeric_min_bp,
                           a.chimeric_min_identity, a.chimeric_max_overlap)
        if not comps:
            continue
        primary = max(comps, key=lambda c: c['alen'])
        orient = orientation_for(hl, primary['t'])
        # Components in the order they appear in the OUTPUT sequence: a '-'
        # scaffold is reverse-complemented, which reverses the reading order.
        ordered = comps if orient == '+' else list(reversed(comps))
        base = a.chimeric_sep.join(c['t'] for c in ordered)
        assign[scaf] = (base, orient, sum(c['alen'] for c in comps), comps)

    # A RENAME is a whole-scaffold PART under a name you chose, so it folds
    # into the same machinery and the same base accounting.
    for scaf, newname, orient in renames:
        if orient is None:
            orient = assign[scaf][1] if scaf in assign else '+'
        parts[newname].append((1, scaf, 1, len(seqs[scaf]), orient))

    # objects built from the edit list, plus one per untouched scaffold
    objects = defaultdict(list)     # object -> [(part_no, kind, payload)]
    for obj, rows in parts.items():
        for pn, scaf, s, e, orient in rows:
            objects[obj].append((pn, 'W', (scaf, s, e, orient)))
    for obj, rows in gaps.items():
        for pn, length, gtype, linkage, evid in rows:
            objects[obj].append((pn, 'U', (length, gtype, linkage, evid)))

    taken = set(objects)
    auto = []
    # Claim chromosome names by aligned bases, not FASTA order, so a big
    # chromosome scaffold cannot lose its name to a small duplicate copy
    # that happens to be listed first.
    # Largest first, so the biggest piece of a chromosome keeps the plain name
    # and a smaller second piece becomes 7b rather than taking a free slot.
    remaining = [s for s in order if s not in used and s not in drop]
    remaining.sort(key=lambda s: -assign.get(s, ('', '+', 0))[2])
    for scaf in remaining:
        if scaf in assign:
            base, orient, _, comps = assign[scaf]
            name = unique_name(base, taken)
            note = ''
            if len(comps) >= 2:
                shown = comps if orient == '+' else list(reversed(comps))
                note = 'chimeric: ' + ' + '.join(
                    f"{c['t']} ({c['alen']:,} bp, {c['ident']:.2f}%)" for c in shown)
        else:
            orient = '+'
            if scaf in hits:
                # It aligned; no component cleared the filters. Name the filter
                # that rejected it, not just the set of filters.
                per, pnm = defaultdict(int), defaultdict(int)
                for h in hits[scaf]:
                    per[h['t']] += h['blocklen']
                    pnm[h['t']] += h['nmatch']
                bt = max(per, key=per.get)
                total = sum(per.values())
                ident = 100.0 * pnm[bt] / per[bt] if per[bt] else 0.0
                why = []
                if per[bt] < a.chimeric_min_bp:
                    why.append(f'below min-bp {a.chimeric_min_bp:,}')
                if ident < a.chimeric_min_identity:
                    why.append(f'identity below {a.chimeric_min_identity:g}%')
                if total and per[bt] < a.chimeric_frac * total:
                    why.append(f'below min-frac {a.chimeric_frac:g}')
                note = (f'aligns {per[bt]:,} bp to {bt} at {ident:.2f}% - rejected: '
                        + ('; '.join(why) if why else 'overlaps a larger component'))
            else:
                note = 'no alignment at all'
            name = unique_name(a.unplaced_prefix, taken, style='number')
        taken.add(name)
        objects[name].append((1, 'W', (scaf, 1, len(seqs[scaf]), orient)))
        auto.append((scaf, name, orient, note))

    def object_length(rows):
        total = 0
        for _, kind, payload in rows:
            if kind == 'W':
                total += payload[2] - payload[1] + 1
            else:
                total += payload[0]
        return total

    obj_len = {o: object_length(r) for o, r in objects.items()}
    if a.order == 'size':
        # sort_key breaks ties so the order is deterministic across runs
        obj_order = sorted(objects, key=lambda o: (-obj_len[o], sort_key(o)))
    else:
        obj_order = sorted(objects, key=sort_key)

    records, agp = [], []
    bases_out = 0
    for obj in obj_order:
        rows = sorted(objects[obj], key=lambda r: r[0])
        pos, pn, chunks = 1, 0, []
        for _, kind, payload in rows:
            pn += 1
            if kind == 'W':
                scaf, s, e, orient = payload
                if s < 1 or e > len(seqs[scaf]) or s > e:
                    sys.exit(f'{obj} part {pn}: {scaf}:{s}-{e} outside '
                             f'1-{len(seqs[scaf])}')
                piece = seqs[scaf][s - 1:e]
                if orient == '-':
                    piece = revcomp(piece)
                chunks.append(piece)
                agp.append([obj, pos, pos + len(piece) - 1, pn, 'W',
                            scaf, s, e, orient])
                pos += len(piece)
            else:
                length, gtype, linkage, evid = payload
                chunks.append('N' * length)
                agp.append([obj, pos, pos + length - 1, pn, 'U',
                            length, gtype, linkage, evid])
                pos += length
        seq = ''.join(chunks)
        records.append((obj, seq))
        bases_out += len(seq)

    write_fasta(a.out_fa, records)
    with open(a.out_agp, 'w') as fh:
        fh.write('##agp-version 2.1\n')
        if a.sample:
            fh.write(f'# ASSEMBLY: {a.sample}\n')
        fh.write(f'# SOURCE: {a.asm}\n')
        fh.write(f'# EDITS: {a.edits}\n')
        fh.write('# object\tobj_beg\tobj_end\tpart\ttype\t'
                 'comp_id/gap_len\tcomp_beg/gap_type\tcomp_end/linkage\t'
                 'orient/evidence\n')
        for row in agp:
            fh.write('\t'.join(map(str, row)) + '\n')

    dropped = sum(len(seqs[s]) for s in drop)
    kept_from_edited = sum(e - s + 1 for rows in parts.values()
                           for _, _, s, e, _ in rows)
    total_edited = sum(len(seqs[s]) for s in used)
    trimmed = total_edited - kept_from_edited
    gap_bp = sum(g[1] for rows in gaps.values() for g in rows)

    print(f'sequences in   : {len(seqs):>6}   {bases_in:>14,} bp')
    print(f'objects out    : {len(records):>6}   {bases_out:>14,} bp')
    print(f'  dropped      : {len(drop):>6}   {dropped:>14,} bp'
          + (f'  ({", ".join(sorted(drop))})' if drop else ''))
    print(f'  trimmed off  : {"":>6}   {trimmed:>14,} bp  '
          f'(from {len(used)} edited scaffold(s))')
    print(f'  gap N added  : {"":>6}   {gap_bp:>14,} bp')
    expect = bases_in - dropped - trimmed + gap_bp
    status = 'OK' if expect == bases_out else 'MISMATCH'
    print(f'  reconciles   : {expect:>14,} bp  -> {status}')
    if expect != bases_out:
        print('ERROR: base accounting does not reconcile', file=sys.stderr)
        return 1

    if auto:
        print()
        print(f'derived from the PAF ({len(auto)} scaffold(s) not in the edit list):')
        for scaf, name, orient, note in auto:
            print(f'  {scaf:<14} -> {name:<16} {orient}  {len(seqs[scaf]):>12,} bp'
                  + (f'   {note}' if note else ''))

    print()
    print(f'  -> {a.out_fa}')
    print(f'  -> {a.out_agp}')
    return 0


if __name__ == '__main__':
    sys.exit(main())