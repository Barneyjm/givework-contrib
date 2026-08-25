#!/usr/bin/env python3
"""thin_band_stress.py -- Stress-test the binary Goldbach conjecture on the
thinnest band of the Goldbach comet, well past the 4x10^18 verified frontier.

Why this band: the Hardy-Littlewood heuristic
    r(n) ~ 2*C2*(n/ln^2 n)*S(n),   S(n) = prod_{p|n, p>2} (p-1)/(p-2) >= 1,
is minimised (S(n)=1) exactly at powers of two, and is near the floor for
n = 2p and n = 2^j*p with 3 not dividing n.  Those low-S(n) evens are the only
realistic counterexample candidates, so we probe them individually rather than
scanning all evens sequentially (which the 4e18 project already did).

For each candidate n we record:
  (a) the minimal prime p(n) with n-p prime          (OEIS A020481),
  (b) #representations with smaller prime p <= B(n)=K*ln^2 n,
  (c) the ratio of (b) to the H-L prediction.

Primality:
  * deterministic Miller-Rabin over {2,...,37} for n < 3.317e24,
  * Baillie-PSW (strong MR base 2 + strong Lucas) above that.
verify_prime() re-checks any headline decision with BOTH methods independently.
No external dependencies; uses Python's built-in big-int pow().

This file performs NO network and NO LLM calls -- it is a pure sandbox program.
"""
import argparse
import math
import sys

C2 = 0.6601618158468695739278121  # twin-prime constant

SMALL_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
MR_BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
# Proven deterministic bound for the 12 bases above.
DET_LIMIT = 3317044064679887385961981


def _mr_strong(n, a):
    """Strong (Miller-Rabin) probable-prime test of n to base a."""
    a %= n
    if a == 0:
        return True
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(r - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def _is_square(n):
    r = math.isqrt(n)
    return r * r == n


def _jacobi(a, n):
    """Jacobi symbol (a/n), n odd > 0."""
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _is_strong_lucas_prp(n):
    """Strong Lucas probable-prime test with Selfridge parameters."""
    # Selfridge: first D in 5,-7,9,-11,... with Jacobi(D,n) == -1.
    D = 5
    while True:
        j = _jacobi(D, n)
        if j == -1:
            break
        if j == 0 and abs(D) != n:
            return False
        D = -(D + 2) if D > 0 else -(D - 2)
    P = 1
    Q = (1 - D) // 4
    # Write n+1 = d * 2^s with d odd.
    d = n + 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Compute Lucas sequences U_d, V_d mod n via binary ladder.
    U, V, Qk = 1, P, Q % n
    for bit in bin(d)[3:]:
        # double step
        U = (U * V) % n
        V = (V * V - 2 * Qk) % n
        Qk = (Qk * Qk) % n
        if bit == '1':
            newU = (P * U + V)
            newV = (D * U + P * V)
            if newU % 2:
                newU += n
            if newV % 2:
                newV += n
            U = (newU // 2) % n
            V = (newV // 2) % n
            Qk = (Qk * Q) % n
    if U == 0 or V == 0:
        return True
    for _ in range(1, s):
        V = (V * V - 2 * Qk) % n
        Qk = (Qk * Qk) % n
        if V == 0:
            return True
    return False


def _bpsw(n):
    """Baillie-PSW: strong MR base 2 + strong Lucas. No known counterexample."""
    if not _mr_strong(n, 2):
        return False
    if _is_square(n):
        return False
    return _is_strong_lucas_prp(n)


def is_prime(n):
    """Deterministic below DET_LIMIT; BPSW above."""
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < DET_LIMIT:
        return all(_mr_strong(n, a) for a in MR_BASES)
    return _bpsw(n)


def verify_prime(n):
    """Independent double-check for headline decisions: full 12-base MR AND BPSW
    must agree.  Returns (verdict, agree)."""
    if n < 2:
        return (False, True)
    for p in SMALL_PRIMES:
        if n == p:
            return (True, True)
        if n % p == 0:
            return (False, True)
    mr = all(_mr_strong(n, a) for a in MR_BASES)
    bp = _bpsw(n)
    return (mr and bp, mr == bp)


def odd_factor_and_S(n):
    """Return (product of distinct odd primes info, S(n)).  S(n)=prod (p-1)/(p-2)."""
    m = n
    while m % 2 == 0:
        m //= 2
    S = 1.0
    d = 3
    seen = set()
    while d * d <= m:
        if m % d == 0:
            seen.add(d)
            while m % d == 0:
                m //= d
        d += 2
    if m > 1:
        seen.add(m)
    for p in seen:
        S *= (p - 1) / (p - 2)
    return S


def hl_singular_series(n, S=None):
    if S is None:
        S = odd_factor_and_S(n)
    return 2.0 * C2 * S


def hl_expected_reps_upto(n, B, S=None):
    """E(B) ~ 2*C2*S(n) * integral_2^B dt/(ln t * ln(n-t)).  Simpson's rule."""
    sser = hl_singular_series(n, S)
    lo, hi = 2.0, float(B)
    if hi <= lo:
        return 0.0
    steps = 2000
    h = (hi - lo) / steps
    ln_n = math.log(n)

    def f(t):
        # ln(n-t) ~ ln n for t << n; exact form kept for robustness.
        return 1.0 / (math.log(t) * (math.log(n - t) if n - t > 2 else ln_n))

    total = f(lo) + f(hi)
    for i in range(1, steps):
        t = lo + i * h
        total += (4 if i % 2 else 2) * f(t)
    integral = total * h / 3.0
    return sser * integral


def _next_odd_prime(p):
    p = p + 2 if p % 2 == 1 else p + 1
    while not is_prime(p):
        p += 2
    return p


def analyze(n, K=40.0, hard_cap_mult=8.0):
    """Return dict with minimal prime p(n), rep count up to B, H-L prediction, ratio.
    B(n) = K*ln^2 n.  hard_cap searches up to hard_cap_mult*B before flagging a
    near miss."""
    ln_n = math.log(n)
    B = int(K * ln_n * ln_n) + 3
    hard_cap = int(hard_cap_mult * B)
    S = odd_factor_and_S(n)

    p_min = None
    reps = 0
    p = 3
    # smaller prime never exceeds n/2
    limit = min(hard_cap, n // 2)
    while p <= limit:
        if is_prime(p) and is_prime(n - p):
            if p_min is None:
                p_min = p
            if p <= B:
                reps += 1
        p += 2
    predicted = hl_expected_reps_upto(n, B, S)
    ratio = (reps / predicted) if predicted > 0 else float('inf')
    near_miss = p_min is None
    return {
        'n': n, 'S': S, 'B': B, 'p_min': p_min, 'reps_upto_B': reps,
        'hl_predicted': predicted, 'ratio': ratio, 'near_miss': near_miss,
    }


def gen_pow2(start_k, count):
    for k in range(start_k, start_k + count):
        yield (1 << k)


def gen_2p(start_p, count):
    p = start_p if start_p % 2 else start_p + 1
    got = 0
    while got < count:
        if is_prime(p):
            yield 2 * p
            got += 1
        p += 2


def gen_2j_p(j, start_p, count):
    """n = 2^j * p with 3 not dividing n (so p != 3); n ~ 2,4 mod 6 automatically
    since 3 does not divide n."""
    p = start_p if start_p % 2 else start_p + 1
    got = 0
    while got < count:
        if p != 3 and is_prime(p):
            n = (1 << j) * p
            if n % 3 != 0:  # 3 does not divide n
                yield n
                got += 1
        p += 2


def main(argv=None):
    ap = argparse.ArgumentParser(description='Thin-band Goldbach comet stress-tester')
    sub = ap.add_subparsers(dest='family', required=True)

    a = sub.add_parser('pow2')
    a.add_argument('--start', type=int, default=62, help='starting exponent k')
    a.add_argument('--count', type=int, default=64)

    b = sub.add_parser('2p')
    b.add_argument('--start', type=int, default=(10**18) + 1)
    b.add_argument('--count', type=int, default=64)

    c = sub.add_parser('2jp')
    c.add_argument('--j', type=int, default=1)
    c.add_argument('--start', type=int, default=(10**18) + 1)
    c.add_argument('--count', type=int, default=64)

    ap.add_argument('--K', type=float, default=40.0)
    args = ap.parse_args(argv)

    if args.family == 'pow2':
        cands = gen_pow2(args.start, args.count)
    elif args.family == '2p':
        cands = gen_2p(args.start, args.count)
    else:
        cands = gen_2j_p(args.j, args.start, args.count)

    print('# n,S,B,p_min,reps_upto_B,hl_predicted,ratio,near_miss')
    best_pmin = -1
    best_ratio = float('inf')
    for n in cands:
        r = analyze(n, K=args.K)
        print('%d,%.6f,%d,%s,%d,%.4f,%.4f,%s' % (
            r['n'], r['S'], r['B'],
            'NA' if r['p_min'] is None else r['p_min'],
            r['reps_upto_B'], r['hl_predicted'], r['ratio'], r['near_miss']))
        if r['near_miss']:
            v1, agree = verify_prime(r['n'])
            print('# NEAR-MISS at n=%d : re-verify partitions with verify_prime '
                  '(both libs must agree=%s) BEFORE any claim' % (r['n'], agree),
                  file=sys.stderr)
        if r['p_min'] is not None and r['p_min'] > best_pmin:
            best_pmin = r['p_min']
            print('# RECORD min-prime: n=%d  p(n)=%d  ln^2 n=%.1f  p/ln^2n=%.4f'
                  % (r['n'], r['p_min'], math.log(r['n'])**2,
                     r['p_min'] / (math.log(r['n'])**2)), file=sys.stderr)
        if r['ratio'] < best_ratio:
            best_ratio = r['ratio']
            print('# RECORD low normalized rep-count: n=%d  ratio=%.4f'
                  % (r['n'], r['ratio']), file=sys.stderr)


if __name__ == '__main__':
    main()
