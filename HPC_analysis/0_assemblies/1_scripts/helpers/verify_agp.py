#!/usr/bin/env python3
"""
verify_agp.py - prove a FASTA actually matches its AGP.

For every W row, checks that the object's sequence over [obj_beg, obj_end]
is exactly the component's [comp_beg, comp_end], reverse-complemented when
the orientation is '-'. For every U row, checks the span is really N.

This catches the failure an aligner would miss: a piece recorded as '-' but
emitted forward still aligns to the reference, just inverted, and a careless
eye reads the AGP as authoritative. Here the AGP is the claim and the
sequence is the evidence.

Usage:
  verify_agp.py --agp final.agp --final final.fa --source scaffolds.fa
"""

import argparse
import sys

COMP = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv',
                     'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--agp', required=True)
    ap.add_argument('--final', required=True)
    ap.add_argument('--source', required=True)
    a = ap.parse_args()

    final = read_fasta(a.final)
    src = read_fasta(a.source)
    if not final or not src:
        sys.exit('could not read one of the FASTAs')

    n_w = n_u = 0
    rc_applied = 0
    bad = []
    covered = {}

    with open(a.agp) as fh:
        for ln, line in enumerate(fh, 1):
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 5:
                continue
            obj, beg, end, _, kind = f[0], int(f[1]), int(f[2]), f[3], f[4]
            if obj not in final:
                bad.append(f'{a.agp}:{ln}: object {obj} not in the FASTA')
                continue
            got = final[obj][beg - 1:end]
            covered[obj] = max(covered.get(obj, 0), end)

            if kind == 'W':
                n_w += 1
                comp, cbeg, cend, orient = f[5], int(f[6]), int(f[7]), f[8]
                if comp not in src:
                    bad.append(f'{a.agp}:{ln}: component {comp} not in the source')
                    continue
                want = src[comp][cbeg - 1:cend]
                if orient == '-':
                    want = revcomp(want)
                    rc_applied += 1
                if got != want:
                    if len(got) != len(want):
                        bad.append(f'{a.agp}:{ln}: {obj}:{beg}-{end} is '
                                   f'{len(got)} bp, {comp}:{cbeg}-{cend} is '
                                   f'{len(want)} bp')
                    elif orient == '-' and got == src[comp][cbeg - 1:cend]:
                        bad.append(f'{a.agp}:{ln}: {obj}:{beg}-{end} holds '
                                   f'{comp} FORWARD but the AGP says "-" '
                                   f'(reverse complement was not applied)')
                    elif orient == '+' and got == revcomp(src[comp][cbeg - 1:cend]):
                        bad.append(f'{a.agp}:{ln}: {obj}:{beg}-{end} holds '
                                   f'{comp} REVERSED but the AGP says "+"')
                    else:
                        i = next((k for k in range(len(got)) if got[k] != want[k]), 0)
                        bad.append(f'{a.agp}:{ln}: {obj}:{beg}-{end} differs from '
                                   f'{comp}:{cbeg}-{cend}{" (rc)" if orient == "-" else ""} '
                                   f'from offset {i}')
            elif kind == 'U' or kind == 'N':
                n_u += 1
                if set(got.upper()) - {'N'}:
                    bad.append(f'{a.agp}:{ln}: {obj}:{beg}-{end} is a gap row but '
                               f'the sequence is not all N')

    for obj, seq in final.items():
        if obj not in covered:
            bad.append(f'{obj} is in the FASTA but has no AGP row')
        elif covered[obj] != len(seq):
            bad.append(f'{obj}: AGP covers {covered[obj]:,} bp, FASTA holds '
                       f'{len(seq):,} bp')

    print(f'W rows checked      : {n_w:>6}')
    print(f'  reverse-complement: {rc_applied:>6}  (orientation "-" applied)')
    print(f'U rows checked      : {n_u:>6}')
    print(f'objects             : {len(final):>6}')
    if bad:
        print()
        print(f'FAILURES: {len(bad)}')
        for b in bad[:40]:
            print(f'  {b}')
        if len(bad) > 40:
            print(f'  ... and {len(bad) - 40} more')
        return 1
    print()
    print('every AGP row matches the sequence, orientations included')
    return 0


if __name__ == '__main__':
    sys.exit(main())