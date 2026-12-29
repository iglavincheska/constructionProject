#!/usr/bin/env python3
"""
call_segdups.py - call segmental duplications from assembly-to-reference
alignment structure rather than from read depth.

Depth flags say where mapping FAILS; the alignment says what is DUPLICATED.
The two disagree in a specific, predictable way around a tandem junction: a
read spanning copy A's end into copy B's start is unique in the genome, so it
maps at high MAPQ and the NO_READS flag lifts for roughly two read lengths.
A depth-derived caller reads that island of uniqueness as a "linker" between
two separate duplications.  It is not one - it is the middle of a single
tandem unit.

Method
------
  1. chain colinear alignment blocks into segments (one segment = one
     contiguous, same-strand correspondence between scaffold and chromosome)
  2. for each reference chromosome, count how many distinct segments cover
     each base
  3. any run with multiplicity >= 2 is duplicated; its extent is the
     duplication, and the contributing segments say how it is arranged

This detects RESOLVED duplications, where more than one copy is present in
the assembly.  A COLLAPSED duplication has only one copy assembled, so it has
multiplicity 1 here and is invisible to this method - pass --ref-flags to
have those listed alongside, labelled by their evidence.

Usage:
  call_segdups.py asm_vs_ref.paf --out-prefix SAMPLE [--ref-flags flags.bed]
"""

import argparse
import sys
from collections import defaultdict


def load_paf(path, min_block, primary_only=True):
    segs = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 12:
                continue
            tags = {}
            for t in f[12:]:
                p = t.split(':', 2)
                if len(p) == 3:
                    tags[p[0]] = p[2]
            if primary_only and tags.get('tp') not in (None, 'P'):
                continue
            if int(f[10]) < min_block:
                continue
            segs.append({
                'q': f[0], 'qs': int(f[2]), 'qe': int(f[3]), 'strand': f[4],
                't': f[5], 'ts': int(f[7]), 'te': int(f[8]),
                'nmatch': int(f[9]), 'blocklen': int(f[10]),
            })
    return segs


def chain(segs, max_gap, max_overlap):
    """Merge colinear, same-strand, adjacent blocks into segments.

    Critically this must NOT chain across a tandem junction, where the target
    jumps backwards by the length of the duplicated unit.  Requiring the
    target gap to stay within [-max_overlap, max_gap] in the strand's
    direction is what prevents that.
    """
    out = []
    by_group = defaultdict(list)
    for s in segs:
        by_group[(s['q'], s['t'], s['strand'])].append(s)

    for _, group in by_group.items():
        group.sort(key=lambda s: s['qs'])
        cur = dict(group[0])
        for s in group[1:]:
            qgap = s['qs'] - cur['qe']
            if s['strand'] == '+':
                tgap = s['ts'] - cur['te']
            else:
                tgap = cur['ts'] - s['te']
            ok = (-max_overlap <= qgap <= max_gap) and (-max_overlap <= tgap <= max_gap)
            if ok:
                cur['qe'] = max(cur['qe'], s['qe'])
                cur['ts'] = min(cur['ts'], s['ts'])
                cur['te'] = max(cur['te'], s['te'])
                cur['nmatch'] += s['nmatch']
                cur['blocklen'] += s['blocklen']
            else:
                out.append(cur)
                cur = dict(s)
        out.append(cur)
    return out


def tile_query(rows, max_overlap_frac=0.5):
    """Assign each part of the assembly to at most one reference location.

    minimap2 --secondary=no suppresses a block that is inconsistent with a
    scaffold's dominant chain even when its query interval overlaps nothing
    else, which silently hides exactly the displaced and small duplicated
    segments this tool exists to find.  So secondaries are kept, and instead
    each stretch of query is claimed once, best alignment first.

    Different query intervals may still map to the same target - that is what
    a duplication is - but one stretch of assembly cannot be counted twice,
    which is what keeps repeat families from inflating the multiplicity.
    """
    kept = []
    by_q = defaultdict(list)
    for r in rows:
        by_q[r['q']].append(r)
    for _, group in by_q.items():
        group.sort(key=lambda r: -r['nmatch'])
        claimed = []
        for r in group:
            qlen = r['qe'] - r['qs']
            if qlen <= 0:
                continue
            ov = 0
            for s, e in claimed:
                lo, hi = max(s, r['qs']), min(e, r['qe'])
                if hi > lo:
                    ov += hi - lo
            if ov / qlen > max_overlap_frac:
                continue
            claimed.append((r['qs'], r['qe']))
            kept.append(r)
    return kept


def multiplicity_runs(segs, min_mult=2):
    """Maximal reference runs covered by >= min_mult distinct segments."""
    by_t = defaultdict(list)
    for s in segs:
        by_t[s['t']].append(s)

    runs = []
    for t, group in by_t.items():
        events = []
        for s in group:
            events.append((s['ts'], 1))
            events.append((s['te'], -1))
        events.sort()
        depth = 0
        start = None
        i = 0
        while i < len(events):
            pos = events[i][0]
            while i < len(events) and events[i][0] == pos:
                depth += events[i][1]
                i += 1
            if depth >= min_mult and start is None:
                start = pos
            elif depth < min_mult and start is not None:
                runs.append({'t': t, 'ts': start, 'te': pos})
                start = None
    return runs


def describe(run, segs, tandem_gap):
    """Classify a duplicated run by where its contributing segments sit."""
    contrib = [s for s in segs
               if s['t'] == run['t'] and s['ts'] < run['te'] and s['te'] > run['ts']]
    contrib.sort(key=(lambda s: (s['q'], s['qs'])))

    scaffolds = sorted({s['q'] for s in contrib})
    info = {
        'copies': len(contrib),
        'scaffolds': scaffolds,
        'arrangement': 'dispersed_interscaffold',
        'junction': '-',
        'linker': '-',
        'intervals': ','.join(f"{s['q']}:{s['qs']}-{s['qe']}" for s in contrib),
        'strands': ''.join(sorted({s['strand'] for s in contrib})),
    }

    if len(scaffolds) == 1 and len(contrib) >= 2:
        gaps = []
        for a, b in zip(contrib, contrib[1:]):
            gaps.append(b['qs'] - a['qe'])
        if all(g <= tandem_gap for g in gaps):
            info['arrangement'] = 'tandem'
            info['junction'] = ','.join(
                f"{a['q']}:{a['qe']}" for a in contrib[:-1])
            info['linker'] = ','.join(str(max(0, g)) for g in gaps)
        else:
            info['arrangement'] = 'dispersed_intrascaffold'
    return info


def read_bed(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(('#', 'track', 'browser')):
                continue
            f = line.split()
            if len(f) >= 3:
                try:
                    out.append((f[0], int(f[1]), int(f[2]),
                                f[3] if len(f) > 3 else ''))
                except ValueError:
                    continue
    return out


def merge_bed(iv, slop=0):
    by_c = defaultdict(list)
    for c, s, e, name in iv:
        by_c[c].append((s, e, name))
    out = []
    for c, rows in by_c.items():
        rows.sort()
        cs, ce, names = rows[0][0], rows[0][1], {rows[0][2]}
        for s, e, name in rows[1:]:
            if s <= ce + slop:
                ce = max(ce, e)
                names.add(name)
            else:
                out.append((c, cs, ce, ','.join(sorted(n for n in names if n))))
                cs, ce, names = s, e, {name}
        out.append((c, cs, ce, ','.join(sorted(n for n in names if n))))
    return sorted(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paf')
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--min-block', type=int, default=2000,
                    help='ignore alignment blocks shorter than this (default 2000)')
    ap.add_argument('--max-chain-gap', type=int, default=50000,
                    help='chain blocks separated by at most this, in both query '
                         'and target (default 50000)')
    ap.add_argument('--max-chain-overlap', type=int, default=5000,
                    help='tolerate this much backward overlap when chaining '
                         '(default 5000)')
    ap.add_argument('--min-dup', type=int, default=1000,
                    help='report duplications of at least this size (default 1000)')
    ap.add_argument('--tandem-gap', type=int, default=50000,
                    help='copies within this distance on one scaffold are called '
                         'tandem (default 50000)')
    ap.add_argument('--ref-flags',
                    help='BED of reference-space DUP flags, listed as collapsed '
                         'candidates (different evidence, labelled as such)')
    ap.add_argument('--primary-only', action='store_true',
                    help='use only primary alignments. NOT the default: '
                         'minimap2 suppresses blocks inconsistent with a '
                         "scaffold's dominant chain, hiding small displaced "
                         'and duplicated segments. Secondaries are kept and '
                         'resolved by query tiling instead.')
    ap.add_argument('--max-query-overlap', type=float, default=0.5,
                    help='when tiling, reject an alignment whose query interval '
                         'is already claimed by more than this fraction '
                         '(default 0.5)')
    a = ap.parse_args()

    raw = load_paf(a.paf, a.min_block, primary_only=a.primary_only)
    if not raw:
        print('no usable alignment blocks in the PAF', file=sys.stderr)
        return 1
    tiled = tile_query(raw, a.max_query_overlap)
    segs = chain(tiled, a.max_chain_gap, a.max_chain_overlap)

    print(f'alignment blocks  : {len(raw):,}')
    print(f'after query tiling: {len(tiled):,}')
    print(f'chained segments  : {len(segs):,}')

    runs = [r for r in multiplicity_runs(segs)
            if r['te'] - r['ts'] >= a.min_dup]
    runs.sort(key=lambda r: (r['t'], r['ts']))

    tsv = f'{a.out_prefix}.segdups.tsv'
    bed = f'{a.out_prefix}.segdups.bed'
    cols = ['chrom', 'ref_start', 'ref_end', 'size', 'copies', 'arrangement',
            'junction', 'linker_bp', 'strands', 'assembly_intervals']
    with open(tsv, 'w') as out, open(bed, 'w') as bo:
        out.write('\t'.join(cols) + '\n')
        for r in runs:
            d = describe(r, segs, a.tandem_gap)
            row = [r['t'], r['ts'], r['te'], r['te'] - r['ts'], d['copies'],
                   d['arrangement'], d['junction'], d['linker'], d['strands'],
                   d['intervals']]
            out.write('\t'.join(map(str, row)) + '\n')
            bo.write(f"{r['t']}\t{r['ts']}\t{r['te']}\t"
                     f"{d['arrangement']}_x{d['copies']}\n")

    print(f'resolved duplications: {len(runs)}'
          f'  ({sum(r["te"] - r["ts"] for r in runs):,} bp of reference)')
    if runs:
        print()
        print(f'  {"chrom":<8} {"reference span":<26} {"size":>10} {"cp":>3}  '
              f'{"arrangement":<24} {"linker":>8}')
        for r in runs:
            d = describe(r, segs, a.tandem_gap)
            span = f"{r['ts']:,}-{r['te']:,}"
            print(f"  {r['t']:<8} {span:<26} {r['te'] - r['ts']:>10,} "
                  f"{d['copies']:>3}  {d['arrangement']:<24} {d['linker']:>8}")

    if a.ref_flags:
        flags = merge_bed(read_bed(a.ref_flags))
        dup_iv = [(r['t'], r['ts'], r['te']) for r in runs]
        collapsed = []
        for c, s, e, name in flags:
            if e - s < a.min_dup:
                continue
            if any(c == dc and s < de and e > ds for dc, ds, de in dup_iv):
                continue        # already explained as resolved
            collapsed.append((c, s, e, name))
        cf = f'{a.out_prefix}.collapsed_candidates.bed'
        with open(cf, 'w') as out:
            for c, s, e, name in collapsed:
                out.write(f'{c}\t{s}\t{e}\tcollapsed_candidate\n')
        print()
        print(f'collapsed candidates (depth evidence, one copy assembled): '
              f'{len(collapsed)}'
              f'  ({sum(e - s for _, s, e, _ in collapsed):,} bp)')
        print(f'  -> {cf}')

    print()
    print(f'  -> {tsv}')
    print(f'  -> {bed}')
    return 0


if __name__ == '__main__':
    sys.exit(main())