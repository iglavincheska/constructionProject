#!/usr/bin/env python3
"""
call_rearrangements.py - every structural rearrangement in one reviewable list.

Reads an assembly-vs-reference PAF, chains colinear blocks into segments, and
classifies each transition between adjacent segments along a scaffold. What
the assembly does at a junction IS the rearrangement:

  TRANSLOCATION  adjacent segments sit on different chromosomes
  INVERSION      same chromosome, the strand flips
  TANDEM_DUP     same chromosome and strand, the target jumps backwards into
                 territory the previous segment already covered
  DELETION       same chromosome and strand, the target jumps forwards past
                 reference sequence nothing covers
  LOSS           a whole reference chromosome with no assembly coverage
  GAP            a reference interval no segment covers (assembly-side gap)

Each row carries the breakpoint coordinates and the sizes, so a reviewer can
go straight to the junction. Nothing here is a judgement about whether an
event is real - that needs read support, and the review column says which
events are large enough to be worth the look.

With --parent, events also present in the parent are marked inherited, so the
review list is only what actually changed.

Each event stays ONE row - an inversion is not two, a tandem duplication is
not also two translocations. The breakpoints that need read support are
emitted separately with --breakpoints, one row per coordinate to test, keyed
by event_id. That keeps the event list countable and the validation list
complete, which the same table cannot do at once.

The PAF must be the sample as query and its own parent as target
(minimap2 parent.fa sample.fa), so 'self' coordinates are in the sample's
assembly and 'parent' coordinates are in the parent's.

Usage:
  call_rearrangements.py asm_vs_ref.paf --sample NAME [--min-size 20000]
      [--parent parent.events.tsv] [--out events.tsv]
      [--breakpoints events.bp.tsv]
"""

import argparse
import sys
from collections import defaultdict


def load_paf(path, min_block):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 12 or int(f[10]) < min_block:
                continue
            rows.append({
                'q': f[0], 'qlen': int(f[1]), 'qs': int(f[2]), 'qe': int(f[3]),
                'strand': f[4], 't': f[5], 'tlen': int(f[6]),
                'ts': int(f[7]), 'te': int(f[8]),
                'nmatch': int(f[9]), 'blocklen': int(f[10]),
            })
    return rows


def tile_query(rows, max_overlap_frac=0.5):
    """Claim each stretch of query once, best alignment first."""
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
            ov = sum(max(0, min(e, r['qe']) - max(s, r['qs'])) for s, e in claimed)
            if ov / qlen > max_overlap_frac:
                continue
            claimed.append((r['qs'], r['qe']))
            kept.append(r)
    return kept


def chain(segs, max_gap, max_overlap):
    out = []
    by_group = defaultdict(list)
    for s in segs:
        by_group[(s['q'], s['t'], s['strand'])].append(s)
    for _, group in by_group.items():
        group.sort(key=lambda s: s['qs'])
        cur = dict(group[0])
        for s in group[1:]:
            qgap = s['qs'] - cur['qe']
            tgap = (s['ts'] - cur['te']) if s['strand'] == '+' else (cur['ts'] - s['te'])
            if -max_overlap <= qgap <= max_gap and -max_overlap <= tgap <= max_gap:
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


def seg_len(s):
    return s['te'] - s['ts']


def classify(a, b):
    """Classify the transition from segment a to segment b along one scaffold.

    Returns (type, size, note) or None when the pair is colinear.
    For '-' segments the reference runs backwards as the query advances, so
    the leading edge of a is ts, not te.
    """
    if a['t'] != b['t']:
        size = min(seg_len(a), seg_len(b))
        return ('TRANSLOCATION', size,
                f"{a['t']} -> {b['t']}")

    if a['strand'] != b['strand']:
        size = min(seg_len(a), seg_len(b))
        return ('INVERSION', size,
                f"strand {a['strand']} -> {b['strand']}")

    # same chromosome, same strand: compare where the reference continues
    if a['strand'] == '+':
        a_end, b_start = a['te'], b['ts']
        forward = b_start - a_end
    else:
        a_end, b_start = a['ts'], b['te']
        forward = a_end - b_start

    if forward < 0:
        # the target went backwards: the two segments cover the same reference
        overlap = -forward
        return ('TANDEM_DUP', overlap,
                f"target jumps back {overlap:,} bp")
    if forward > 0:
        return ('DELETION', forward,
                f"{forward:,} bp of reference not covered")
    return None


def breakpoints(a, b):
    """Reference coordinates either side of the junction."""
    pa = a['te'] if a['strand'] == '+' else a['ts']
    pb = b['ts'] if b['strand'] == '+' else b['te']
    return pa, pb


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paf')
    ap.add_argument('--sample', required=True)
    ap.add_argument('--min-size', type=int, default=20000,
                    help='events at least this large are flagged for review '
                         '(default 20000)')
    ap.add_argument('--report-min', type=int, default=1000,
                    help='events smaller than this are not reported at all '
                         '(default 1000)')
    ap.add_argument('--min-block', type=int, default=2000)
    ap.add_argument('--max-chain-gap', type=int, default=50000)
    ap.add_argument('--max-chain-overlap', type=int, default=5000)
    ap.add_argument('--parent', help='a parent events.tsv; matching events are '
                                     'marked inherited rather than novel')
    ap.add_argument('--slop', type=int, default=20000,
                    help='how close two breakpoints must be to count as the '
                         'same event when comparing to the parent (default 20000)')
    ap.add_argument('--out')
    ap.add_argument('--breakpoints', help='write one row per coordinate that '
                    'needs read support, keyed by event_id')
    a = ap.parse_args()

    raw = load_paf(a.paf, a.min_block)
    if not raw:
        print('no usable alignment blocks', file=sys.stderr)
        return 1
    segs = chain(tile_query(raw), a.max_chain_gap, a.max_chain_overlap)

    events = []

    # --- transitions along each scaffold -------------------------------
    by_q = defaultdict(list)
    for s in segs:
        by_q[s['q']].append(s)
    for q, group in by_q.items():
        group.sort(key=lambda s: s['qs'])
        trans = []
        for i, (x, y) in enumerate(zip(group, group[1:])):
            res = classify(x, y)
            if res:
                trans.append((i, x, y, res))

        # An inversion shows up twice - entering it and leaving it - but it is
        # one event with two breakpoints. Pair consecutive INVERSION
        # transitions on the same chromosome and emit one row.
        skip = set()
        for j in range(len(trans) - 1):
            i1, x1, y1, (k1, _, _) = trans[j]
            i2, x2, y2, (k2, _, _) = trans[j + 1]
            if (k1 == 'INVERSION' and k2 == 'INVERSION'
                    and x1['t'] == y2['t'] and i2 == i1 + 1
                    and x1['strand'] == y2['strand']):
                skip.add(j + 1)
                p1, _ = breakpoints(x1, y1)
                _, p2 = breakpoints(x2, y2)
                size = abs(p2 - p1)
                if size >= a.report_min:
                    events.append({
                        'type': 'INVERSION', 'size': size,
                        'chrom_a': x1['t'], 'pos_a': min(p1, p2),
                        'chrom_b': y2['t'], 'pos_b': max(p1, p2),
                        'scaffold': q, 'q_pos': y1['qs'],
                        'strands': f"{x1['strand']}{y1['strand']}{y2['strand']}",
                        'note': f'inverted segment, both breakpoints',
                        # an inversion has two junctions in the assembly; both
                        # need read support, so keep both query positions
                        'self_pos': [y1['qs'], y2['qs']],
                    })
                skip.add(j)

        for j, (i, x, y, (kind, size, note)) in enumerate(trans):
            if j in skip or size < a.report_min:
                continue
            pa, pb = breakpoints(x, y)
            events.append({
                'type': kind, 'size': size,
                'chrom_a': x['t'], 'pos_a': pa,
                'chrom_b': y['t'], 'pos_b': pb,
                'scaffold': q, 'q_pos': y['qs'],
                'strands': f"{x['strand']}{y['strand']}",
                'note': note,
                'self_pos': [y['qs']],
            })

    # --- reference territory with no assembly coverage -----------------
    cov = defaultdict(list)
    tlen = {}
    for s in segs:
        cov[s['t']].append((s['ts'], s['te']))
        tlen[s['t']] = s['tlen']
    # A DELETION already names the reference it skips; reporting the same
    # interval again as a GAP double-counts it.
    deleted = defaultdict(list)
    for ev in events:
        if ev['type'] == 'DELETION':
            deleted[ev['chrom_a']].append((min(ev['pos_a'], ev['pos_b']),
                                           max(ev['pos_a'], ev['pos_b'])))

    def already_deleted(t, s, e):
        for ds, de in deleted.get(t, []):
            ov = min(e, de) - max(s, ds)
            if ov > 0 and ov >= 0.8 * (e - s):
                return True
        return False

    for t, iv in cov.items():
        merged = merge_iv(iv)
        prev = 0
        for s, e in merged:
            if s - prev >= a.report_min and not already_deleted(t, prev, s):
                events.append({
                    'type': ('TERMINAL_GAP' if prev == 0 else 'GAP'),
                    'size': s - prev,
                    'chrom_a': t, 'pos_a': prev, 'chrom_b': t, 'pos_b': s,
                    'scaffold': '-', 'q_pos': '-', 'strands': '-',
                    'note': 'no assembly coverage',
                })
            prev = max(prev, e)
        if tlen[t] - prev >= a.report_min:
            events.append({
                'type': 'TERMINAL_GAP', 'size': tlen[t] - prev,
                'chrom_a': t, 'pos_a': prev, 'chrom_b': t, 'pos_b': tlen[t],
                'scaffold': '-', 'q_pos': '-', 'strands': '-',
                'note': 'no assembly coverage (chromosome end)',
            })

    # --- whole chromosomes with nothing aligned ------------------------
    # Only chromosomes the PAF mentions are known, so this catches a
    # chromosome present in the header set but with every block filtered out.
    all_t = {r['t'] for r in raw}
    for t in sorted(all_t - set(cov)):
        events.append({
            'type': 'LOSS', 'size': 0,
            'chrom_a': t, 'pos_a': 0, 'chrom_b': t, 'pos_b': 0,
            'scaffold': '-', 'q_pos': '-', 'strands': '-',
            'note': 'no segment survived chaining',
        })

    # --- parent comparison ---------------------------------------------
    parent = []
    if a.parent:
        with open(a.parent) as fh:
            hdr = fh.readline().rstrip('\n').split('\t')
            ix = {k: i for i, k in enumerate(hdr)}
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) < len(hdr):
                    continue
                try:
                    parent.append((f[ix['type']], f[ix['chrom_a']],
                                   int(f[ix['pos_a']]), f[ix['chrom_b']],
                                   int(f[ix['pos_b']])))
                except (KeyError, ValueError):
                    continue

    def origin_of(ev):
        if not a.parent:
            return '-'
        for k, ca, pa, cb, pb in parent:
            if (k == ev['type'] and ca == ev['chrom_a'] and cb == ev['chrom_b']
                    and abs(pa - ev['pos_a']) <= a.slop
                    and abs(pb - ev['pos_b']) <= a.slop):
                return 'inherited'
        return 'novel'

    events.sort(key=lambda e: (-e['size'], str(e['chrom_a'])))

    cols = ['event_id', 'sample', 'type', 'size', 'chrom_a', 'pos_a',
            'chrom_b', 'pos_b', 'scaffold', 'q_pos', 'strands', 'origin',
            'review', 'note']
    out = open(a.out, 'w') if a.out else None
    if out:
        out.write('\t'.join(cols) + '\n')

    n_review = 0
    counts = defaultdict(int)
    print(f'{"type":<14} {"size":>12}  {"breakpoint":<34} {"origin":<10} review')
    print('-' * 92)
    for n, ev in enumerate(events, 1):
        ev['sample'] = a.sample
        ev['event_id'] = f'{a.sample}_ev{n:04d}'
        ev['origin'] = origin_of(ev)
        # terminal gaps are missing telomeres, not rearrangements
        ev['review'] = ('YES' if ev['size'] >= a.min_size
                        and ev['type'] != 'TERMINAL_GAP' else '')
        if ev['review'] and ev['origin'] != 'inherited':
            n_review += 1
        counts[ev['type']] += 1
        bp = f"{ev['chrom_a']}:{ev['pos_a']:,} / {ev['chrom_b']}:{ev['pos_b']:,}"
        print(f"{ev['type']:<14} {ev['size']:>12,}  {bp:<34} "
              f"{ev['origin']:<10} {ev['review']}")
        if out:
            out.write('\t'.join(str(ev[c]) for c in cols) + '\n')
    if out:
        out.close()

    # One row per coordinate to test. 'self' rows are positions in the
    # sample's own assembly (test with the sample's reads mapped to it);
    # 'parent' rows are positions in the parent assembly (test with the
    # parent's reads, to show whether the locus was continuous before).
    if a.breakpoints:
        bcols = ['event_id', 'sample', 'type', 'space', 'seq', 'pos', 'role']
        with open(a.breakpoints, 'w') as bf:
            bf.write('\t'.join(bcols) + '\n')
            n_bp = 0
            for ev in events:
                if ev['type'] in ('GAP', 'TERMINAL_GAP', 'LOSS'):
                    continue   # no junction exists to span
                rows = []
                for k, sp in enumerate(ev.get('self_pos') or [], 1):
                    rows.append((ev['scaffold'], sp, f'junction_{k}'))
                for seq, pos, role in rows:
                    bf.write('\t'.join(str(x) for x in [
                        ev['event_id'], a.sample, ev['type'], 'self',
                        seq, pos, role]) + '\n')
                    n_bp += 1
                for seq, pos, role in ((ev['chrom_a'], ev['pos_a'], 'side_a'),
                                       (ev['chrom_b'], ev['pos_b'], 'side_b')):
                    bf.write('\t'.join(str(x) for x in [
                        ev['event_id'], a.sample, ev['type'], 'parent',
                        seq, pos, role]) + '\n')
                    n_bp += 1
        print(f'  -> {a.breakpoints}  ({n_bp} coordinates to test)')

    print()
    print(f'{len(events)} event(s): '
          + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())))
    print(f'{n_review} need manual review '
          f'(>= {a.min_size:,} bp' + (', excluding inherited' if a.parent else '') + ')')
    if a.out:
        print(f'  -> {a.out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())