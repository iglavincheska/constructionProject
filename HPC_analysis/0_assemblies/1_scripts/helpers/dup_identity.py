#!/usr/bin/env python3
"""
dup_identity.py - how distinguishable are two assembled copies of a duplication?

Reads a PAF produced with `minimap2 -cx asm5 --cs` aligning copy B (query) to
copy A (target), and reports:

  * aligned fraction and identity between the two copies
  * every difference between them, with its position in copy A
  * the fraction of the duplication from which a read of length L would
    overlap at least one difference, i.e. how much of it can be assigned
    to one copy rather than the other

The last number is the one that decides whether per-copy signal is
obtainable at all.  A duplication with no differences is not merely "safe to
collapse": its copies cannot be separated by any read, so there is no
per-copy signal to lose.  A duplication with differences every few hundred bp
is largely assignable, and collapsing it discards information you could have
had.

Usage:
  dup_identity.py pair.paf [--read-lengths 100,150,250] [--sites sites.tsv]
"""

import argparse
import re
import sys

CS_TOKEN = re.compile(r'(:[0-9]+|\*[acgtn][acgtn]|\+[acgtn]+|-[acgtn]+|~[acgtn]{2}[0-9]+[acgtn]{2})')


def parse_cs(cs, t_start):
    """Walk a cs string, yielding (target_pos, kind, detail) for each difference.

    Target position is 0-based in target coordinates.  Returns the list of
    differences and the number of identical bases, so identity can be derived
    without trusting the NM tag.
    """
    diffs = []
    matched = 0
    t = t_start
    for tok in CS_TOKEN.findall(cs):
        op = tok[0]
        if op == ':':
            n = int(tok[1:])
            matched += n
            t += n
        elif op == '*':
            diffs.append((t, 'SNV', tok[1:].upper()))
            t += 1
        elif op == '+':
            # insertion in query: no target bases consumed
            diffs.append((t, 'INS', f'{len(tok) - 1}bp'))
        elif op == '-':
            n = len(tok) - 1
            diffs.append((t, 'DEL', f'{n}bp'))
            t += n
        elif op == '~':
            # intron-like gap (shouldn't appear in asm5, but consume it)
            n = int(re.sub(r'[acgtn]', '', tok[1:]))
            diffs.append((t, 'GAP', f'{n}bp'))
            t += n
    return diffs, matched


def merge(iv):
    """Merge a list of (start, end) half-open intervals."""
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


def assignable_fraction(sites, tlen, readlen):
    """Fraction of valid read start positions from which a read of readlen
    overlaps at least one site.

    A read starting at s covers [s, s+readlen).  It overlaps site p when
    p - readlen < s <= p, i.e. s in [p - readlen + 1, p].
    """
    n_starts = tlen - readlen + 1
    if n_starts <= 0:
        return float('nan'), 0
    windows = [(max(0, p - readlen + 1), min(n_starts, p + 1)) for p in sites]
    windows = [(s, e) for s, e in windows if e > s]
    covered = sum(e - s for s, e in merge(windows))
    return covered / n_starts, covered


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paf')
    ap.add_argument('--read-lengths', default='100,150,250',
                    help='comma-separated read lengths to model (default 100,150,250)')
    ap.add_argument('--sites', help='write the difference positions to this TSV')
    ap.add_argument('--max-list', type=int, default=25,
                    help='how many differences to print (default 25)')
    a = ap.parse_args()

    rows = []
    with open(a.paf) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 12:
                continue
            tags = {t.split(':', 2)[0]: t.split(':', 2)[2] for t in f[12:] if t.count(':') >= 2}
            rows.append({
                'qname': f[0], 'qlen': int(f[1]), 'qs': int(f[2]), 'qe': int(f[3]),
                'strand': f[4],
                'tname': f[5], 'tlen': int(f[6]), 'ts': int(f[7]), 'te': int(f[8]),
                'nmatch': int(f[9]), 'blocklen': int(f[10]), 'mapq': int(f[11]),
                'cs': tags.get('cs'), 'nm': tags.get('NM'), 'tp': tags.get('tp'),
            })

    if not rows:
        print('no alignment between the two copies', file=sys.stderr)
        print('  -> they are not detectably homologous at asm5; treat them as',
              file=sys.stderr)
        print('     distinct sequence and do not collapse.', file=sys.stderr)
        return 1

    prim = [r for r in rows if r.get('tp') != 'S'] or rows
    prim.sort(key=lambda r: -r['blocklen'])

    tlen = prim[0]['tlen']
    qlen = prim[0]['qlen']
    print(f'copy A (target): {prim[0]["tname"]}  {tlen:,} bp')
    print(f'copy B (query) : {prim[0]["qname"]}  {qlen:,} bp')
    print(f'alignment blocks: {len(prim)}')
    print()

    total_block = sum(r['blocklen'] for r in prim)
    total_match = sum(r['nmatch'] for r in prim)
    t_cov = sum(e - s for s, e in merge([(r['ts'], r['te']) for r in prim]))
    q_cov = sum(e - s for s, e in merge([(r['qs'], r['qe']) for r in prim]))

    print(f'  copy A covered : {t_cov:,} / {tlen:,} bp  ({100 * t_cov / tlen:.2f}%)')
    print(f'  copy B covered : {q_cov:,} / {qlen:,} bp  ({100 * q_cov / qlen:.2f}%)')
    print(f'  identity       : {100 * total_match / total_block:.4f}%'
          f'  ({total_match:,} / {total_block:,} aligned bp)')
    strands = {r['strand'] for r in prim}
    print(f'  strand(s)      : {",".join(sorted(strands))}'
          f'{"   <- inverted copy" if strands == {"-"} else ""}')
    print()

    if any(r['cs'] is None for r in prim):
        print('no cs tag - rerun minimap2 with --cs to enumerate differences',
              file=sys.stderr)
        return 1

    diffs = []
    for r in prim:
        d, _ = parse_cs(r['cs'], r['ts'])
        diffs.extend(d)
    diffs.sort()

    kinds = {}
    for _, k, _ in diffs:
        kinds[k] = kinds.get(k, 0) + 1
    print(f'differences between the copies: {len(diffs)}'
          + (f'   ({", ".join(f"{v} {k}" for k, v in sorted(kinds.items()))})' if diffs else ''))

    if not diffs:
        print()
        print('  The copies are identical over the aligned region.  No read of any')
        print('  length can be assigned to one copy rather than the other, so there')
        print('  is no per-copy signal to lose by collapsing - but see the junction')
        print('  test for what collapsing would create.')
    else:
        unaligned = (tlen - t_cov) + (qlen - q_cov)
        spacing = t_cov / len(diffs)
        print(f'  mean spacing   : {spacing:,.0f} bp between differences')
        if unaligned:
            print(f'  unaligned      : {unaligned:,} bp total, copy-specific sequence'
                  f' (diagnostic by definition)')
        print()
        for p, k, det in diffs[:a.max_list]:
            print(f'    copy A {p:>10,}  {k:<4} {det}')
        if len(diffs) > a.max_list:
            print(f'    ... and {len(diffs) - a.max_list:,} more')

    print()
    print('  assignable by read length (fraction of the duplication from which a')
    print('  read overlaps >=1 difference, so maps to one copy uniquely):')
    sites = [p for p, _, _ in diffs]
    for L in [int(x) for x in a.read_lengths.split(',') if x.strip()]:
        frac, cov = assignable_fraction(sites, tlen, L)
        bar = '#' * int(round(frac * 40)) if frac == frac else ''
        print(f'    {L:>5} bp : {100 * frac:6.2f}%  {bar}')

    if a.sites:
        with open(a.sites, 'w') as out:
            out.write('copyA_pos\tkind\tdetail\n')
            for p, k, det in diffs:
                out.write(f'{p}\t{k}\t{det}\n')
        print()
        print(f'  difference positions written to {a.sites}')

    return 0


if __name__ == '__main__':
    sys.exit(main())