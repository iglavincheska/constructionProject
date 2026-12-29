#!/usr/bin/env python3
"""
hic_contact.py - Hi-C support for a rearrangement breakpoint pair.

A real rearrangement joins two loci that were far apart, so the contact map
shows a block of contacts between them that ordinary folding cannot explain.
An assembly join does not: the DNA was never adjacent, so the contacts are
whatever two random loci at that separation give.

For each breakpoint pair this reports

  observed    mean contacts per bin pair between the two breakpoint windows
  expected    the same quantity for randomly placed window pairs matched on
              separation (same chromosome) or on chromosome pair (different
              chromosomes). Sampled, not modelled, so it needs no assumption
              about the decay curve, which is wrong for small fungal
              chromosomes anyway.
  enrichment  observed / expected

Expected is sampled, so it carries noise: with --samples 50 an enrichment
below about 2 is not worth interpreting. The point is to separate 20x from
1x, not to measure precisely.

Takes a .cool/.mcool (cooler) or .h5 (HiCMatrix). Reads raw counts, not
balanced values: balancing sets unmappable bins to NaN, and a breakpoint
inside a repeat is exactly where that happens.

Usage:
  hic_contact.py MATRIX --pairs pairs.tsv [--window 20000] [--samples 50]
      [--out contacts.tsv]

pairs.tsv needs columns: event_id, chrom_a, pos_a, chrom_b, pos_b
(the events.tsv from call_rearrangements.py already has them).
"""

import argparse
import random
import sys


# --------------------------------------------------------------- loaders
class CoolerMatrix:
    kind = 'cooler'

    def __init__(self, path):
        import cooler
        self.c = cooler.Cooler(path)
        self.chromsizes = dict(self.c.chromsizes)
        self.binsize = self.c.binsize

    def region_sum(self, ca, sa, ea, cb, sb, eb):
        """Sum of counts and number of bin pairs between two regions."""
        m = self.c.matrix(balance=False, sparse=True).fetch(
            (ca, sa, ea), (cb, sb, eb))
        n = m.shape[0] * m.shape[1]
        if n == 0:
            return None
        return float(m.sum()), n


class H5Matrix:
    kind = 'h5'

    def __init__(self, path):
        from hicmatrix import HiCMatrix
        self.h = HiCMatrix.hiCMatrix(path)
        self.chromsizes = {c: e for c, (s, e) in
                           zip(self.h.chrBinBoundaries.keys(),
                               [(0, 0)] * len(self.h.chrBinBoundaries))}
        # chromosome lengths from the bin table (cut_intervals)
        sizes = {}
        for chrom, start, end, _ in self.h.cut_intervals:
            sizes[chrom] = max(sizes.get(chrom, 0), end)
        self.chromsizes = sizes
        iv = self.h.cut_intervals
        self.binsize = (iv[0][2] - iv[0][1]) if iv else None

    def _bin_range(self, chrom, start, end):
        idx = [i for i, (c, s, e, _) in enumerate(self.h.cut_intervals)
               if c == chrom and e > start and s < end]
        return idx

    def region_sum(self, ca, sa, ea, cb, sb, eb):
        ia = self._bin_range(ca, sa, ea)
        ib = self._bin_range(cb, sb, eb)
        if not ia or not ib:
            return None
        sub = self.h.matrix[ia, :][:, ib]
        return float(sub.sum()), len(ia) * len(ib)


def load_matrix(path):
    err = []
    if path.endswith(('.cool', '.mcool')):
        try:
            return CoolerMatrix(path)
        except Exception as exc:                      # noqa: BLE001
            err.append(f'cooler: {exc}')
    if path.endswith(('.h5', '.hdf5')):
        try:
            return H5Matrix(path)
        except Exception as exc:                      # noqa: BLE001
            err.append(f'HiCMatrix: {exc}')
    # last resort: try both regardless of extension
    for cls in (CoolerMatrix, H5Matrix):
        try:
            return cls(path)
        except Exception as exc:                      # noqa: BLE001
            err.append(f'{cls.__name__}: {exc}')
    sys.exit('ERROR: could not open ' + path + '\n  ' + '\n  '.join(err)
             + '\n  cooler reads .cool/.mcool; HiCMatrix reads .h5.'
             '\n  Convert with: hicConvertFormat -m in.h5 -o out.cool '
             '--inputFormat h5 --outputFormat cool')


# --------------------------------------------------------------- sampling
def sampled_expected(mat, ca, cb, sep, window, n_samples, rng):
    """Mean contacts per bin pair for randomly placed, matched window pairs."""
    la = mat.chromsizes.get(ca)
    lb = mat.chromsizes.get(cb)
    if not la or not lb:
        return None, 0
    tot_sum, tot_pairs, used = 0.0, 0, 0
    tries = 0
    while used < n_samples and tries < n_samples * 20:
        tries += 1
        if ca == cb:
            # same chromosome: keep the separation, move the pair
            if la < sep + 2 * window:
                return None, 0
            a = rng.randint(window, la - sep - window)
            b = a + sep
        else:
            a = rng.randint(window, max(window + 1, la - window))
            b = rng.randint(window, max(window + 1, lb - window))
        got = mat.region_sum(ca, a - window, a + window,
                             cb, b - window, b + window)
        if got is None:
            continue
        s, n = got
        tot_sum += s
        tot_pairs += n
        used += 1
    if tot_pairs == 0:
        return None, used
    return tot_sum / tot_pairs, used


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('matrix')
    ap.add_argument('--pairs', required=True,
                    help='TSV with event_id, chrom_a, pos_a, chrom_b, pos_b')
    ap.add_argument('--window', type=int, default=20000,
                    help='bp either side of each breakpoint (default 20000)')
    ap.add_argument('--samples', type=int, default=50,
                    help='random window pairs for the expected value '
                         '(default 50)')
    ap.add_argument('--min-enrichment', type=float, default=2.0,
                    help='at or above this, the pair is called supported '
                         '(default 2.0)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out')
    a = ap.parse_args()

    mat = load_matrix(a.matrix)
    rng = random.Random(a.seed)
    print(f'matrix: {a.matrix}  [{mat.kind}, bin size {mat.binsize}, '
          f'{len(mat.chromsizes)} sequences]')
    if mat.binsize and a.window < mat.binsize:
        print(f'WARNING: window {a.window} is smaller than one bin '
              f'({mat.binsize}) - widen it or the submatrix is a single cell',
              file=sys.stderr)

    rows = []
    with open(a.pairs) as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        ix = {k: i for i, k in enumerate(hdr)}
        need = ['chrom_a', 'pos_a', 'chrom_b', 'pos_b']
        for k in need:
            if k not in ix:
                sys.exit(f'ERROR: {a.pairs} has no {k!r} column')
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < len(hdr):
                continue
            try:
                rows.append({
                    'event_id': f[ix['event_id']] if 'event_id' in ix else '-',
                    'type': f[ix['type']] if 'type' in ix else '-',
                    'review': f[ix['review']] if 'review' in ix else '',
                    'ca': f[ix['chrom_a']], 'pa': int(f[ix['pos_a']]),
                    'cb': f[ix['chrom_b']], 'pb': int(f[ix['pos_b']]),
                })
            except ValueError:
                continue

    cols = ['event_id', 'type', 'chrom_a', 'pos_a', 'chrom_b', 'pos_b',
            'observed', 'expected', 'n_samples', 'enrichment', 'hic']
    out = open(a.out, 'w') if a.out else None
    if out:
        out.write('\t'.join(cols) + '\n')

    print()
    print(f'{"event":<28} {"type":<14} {"observed":>10} {"expected":>10} '
          f'{"enrich":>8}  verdict')
    print('-' * 86)
    n_sup = 0
    for r in rows:
        w = a.window
        got = mat.region_sum(r['ca'], r['pa'] - w, r['pa'] + w,
                             r['cb'], r['pb'] - w, r['pb'] + w)
        if got is None:
            obs, verdict, exp, used, enr = None, 'off_matrix', None, 0, None
        else:
            s, n = got
            obs = s / n if n else 0.0
            sep = abs(r['pb'] - r['pa']) if r['ca'] == r['cb'] else 0
            exp, used = sampled_expected(mat, r['ca'], r['cb'], sep, w,
                                         a.samples, rng)
            if exp is None or exp == 0:
                enr = None
                verdict = 'no_expected'
            else:
                enr = obs / exp
                verdict = ('supported' if enr >= a.min_enrichment
                           else 'not_supported')
                if verdict == 'supported':
                    n_sup += 1
        print(f"{r['event_id']:<28} {r['type']:<14} "
              f"{'-' if obs is None else f'{obs:10.3f}'} "
              f"{'-' if exp is None else f'{exp:10.3f}'} "
              f"{'-' if enr is None else f'{enr:8.1f}'}  {verdict}")
        if out:
            out.write('\t'.join(str(x) for x in [
                r['event_id'], r['type'], r['ca'], r['pa'], r['cb'], r['pb'],
                '-' if obs is None else f'{obs:.6f}',
                '-' if exp is None else f'{exp:.6f}',
                used,
                '-' if enr is None else f'{enr:.3f}',
                verdict]) + '\n')
    if out:
        out.close()

    print()
    print(f'{len(rows)} pair(s), {n_sup} with enrichment '
          f'>= {a.min_enrichment}')
    print('expected is sampled: treat an enrichment under ~2 as inconclusive, '
          'not as evidence against.')
    if a.out:
        print(f'  -> {a.out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())