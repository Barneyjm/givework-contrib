"""Chunkable Chebyshev-moment computation for E = 11a1.

Processes the good primes in a slice [plo, phi) and emits, per uniform log-bin of t = log p,
the PARTIAL sums S_n = sum U_n(cos theta_p) (n=1..NMAX) and the prime count. merge.py accumulates
these across chunks into cumulative M_n(X). Designed so a sandbox chunk == one prime slice.

a_p via PARI ellap (cypari2). cos theta_p = a_p / (2 sqrt p) in [-1,1] for good p (Hasse).
U_n via Chebyshev-U recurrence (no trig): U_0=1, U_1=2x, U_{n+1}=2x U_n - U_{n-1}.
Skip the bad prime 11.
"""
import argparse
import numpy as np

NMAX = 6
BAD = {11}
CURVE = [0, -1, 1, -10, -20]   # 11a1 ellinit coefficients


def segmented_primes(plo, phi, seg=1 << 22):
    """Yield primes in [plo, phi) in increasing order via a segmented sieve (numpy)."""
    import math
    limit = int(math.isqrt(phi - 1)) + 1
    base = np.ones(limit + 1, dtype=bool)
    base[:2] = False
    for i in range(2, int(math.isqrt(limit)) + 1):
        if base[i]:
            base[i * i::i] = False
    base_primes = np.nonzero(base)[0]
    lo = max(plo, 2)
    while lo < phi:
        hi = min(lo + seg, phi)
        sieve = np.ones(hi - lo, dtype=bool)
        if lo == 0:
            sieve[0:2] = False
        for p in base_primes:
            if p * p >= hi:
                break
            start = max(p * p, ((lo + p - 1) // p) * p)
            sieve[start - lo::p] = False
        for p in np.nonzero(sieve)[0]:
            yield int(lo + p)
        lo = hi


def u_values(x, nmax):
    """Return [U_1(x),...,U_nmax(x)] via recurrence."""
    um1, u = 1.0, 2.0 * x   # U_0, U_1
    out = [u]
    for _ in range(2, nmax + 1):
        um1, u = u, 2.0 * x * u - um1
        out.append(u)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--plo', type=int, default=2)
    ap.add_argument('--phi', type=int, required=True)
    ap.add_argument('--tmax', type=float, required=True, help='max t = log(phi) for the global bin grid')
    ap.add_argument('--tmin', type=float, default=0.0)
    ap.add_argument('--nbins', type=int, default=4000)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    import cypari2
    pari = cypari2.Pari()
    E = pari.ellinit(CURVE)

    nb = args.nbins
    edges = np.linspace(args.tmin, args.tmax, nb + 1)
    S = np.zeros((nb, NMAX), dtype=np.float64)   # per-bin partial sums of U_n
    cnt = np.zeros(nb, dtype=np.int64)           # per-bin good-prime counts

    import math
    for p in segmented_primes(args.plo, args.phi):
        if p in BAD:
            continue
        apval = int(pari.ellap(E, p))
        x = apval / (2.0 * math.sqrt(p))
        if x > 1.0:
            x = 1.0
        elif x < -1.0:
            x = -1.0
        t = math.log(p)
        b = int((t - args.tmin) / (args.tmax - args.tmin) * nb)
        if b < 0 or b >= nb:
            continue
        us = u_values(x, NMAX)
        for n in range(NMAX):
            S[b, n] += us[n]
        cnt[b] += 1

    np.savez(args.out, edges=edges, S=S, cnt=cnt,
             plo=args.plo, phi=args.phi, nmax=NMAX)
    print('wrote', args.out, 'primes counted:', int(cnt.sum()))


if __name__ == '__main__':
    main()
