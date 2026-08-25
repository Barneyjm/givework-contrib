"""Merge chunk partials from moments.py into cumulative moments M_n(X) on the shared log-grid.

All chunks must share (tmin, tmax, nbins). Output: t = right bin edge (=log X sample), and
M[n] = (cumulative sum_{bins<=this} S_n) / (cumulative prime count). Saved to --out.npz.
"""
import argparse
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('chunks', nargs='+')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    edges = None
    Ssum = None
    csum = None
    for f in args.chunks:
        d = np.load(f)
        if edges is None:
            edges = d['edges']
            Ssum = np.zeros_like(d['S'])
            csum = np.zeros_like(d['cnt'])
        else:
            if not np.allclose(edges, d['edges']):
                raise SystemExit('grid mismatch in ' + f)
        Ssum += d['S']
        csum += d['cnt']

    # cumulative over bins (increasing X)
    Scum = np.cumsum(Ssum, axis=0)
    ccum = np.cumsum(csum).astype(np.float64)
    ccum[ccum == 0] = np.nan
    M = Scum / ccum[:, None]              # M[bin, n-1] = M_n(X = exp(right edge))
    t = edges[1:]
    np.savez(args.out, t=t, M=M, cnt_cum=np.cumsum(csum))
    print('wrote', args.out, 'total primes:', int(np.nansum(csum)))


if __name__ == '__main__':
    main()
