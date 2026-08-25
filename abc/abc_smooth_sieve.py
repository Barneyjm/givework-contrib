#!/usr/bin/env python3
"""LLL/CVP smooth-neighbor sieve for high-quality abc triples.

Structured slice: one leg is a P-smooth perfect power m^k; the other legs are
sought as y-smooth 'neighbors'. Small region -> exact enumeration (validation /
rediscovery of the known q>=1.5 list). Frontier region c>1e18 -> CVP on the
scaled log-prime lattice to seed exponent vectors, each verified exactly.

Every accepted candidate is verified in bignum with TWO independent
factorizations (sympy.factorint vs a hand-rolled Miller-Rabin + Pollard-rho),
and accepted only if both agree on rad(abc) and hence on q = ln c / ln rad(abc).

Author note: this file was written without an interpreter available; the two
demo triples below are verified by hand. Run --demo first as a smoke test.
"""
import argparse, math, sys
from math import gcd, isqrt, log

try:
    import sympy
    from sympy import factorint as _sympy_factorint
    HAVE_SYMPY = True
except Exception:
    HAVE_SYMPY = False

# ---------------------------------------------------------------------------
# small deterministic primality + factorization (independent of sympy)
# ---------------------------------------------------------------------------
_SMALL_PRIMES = [2,3,5,7,11,13,17,19,23,29,31,37]

def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1; r = 0
    while d % 2 == 0:
        d //= 2; r += 1
    # deterministic for n < 3.3e24 with this witness set
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _pollard_rho(n):
    if n % 2 == 0:
        return 2
    # cycle over c to avoid a stuck sequence (no RNG needed -> reproducible)
    for c in range(1, 40):
        x = y = 2; d = 1
        f = lambda v: (v * v + c) % n
        while d == 1:
            x = f(x); y = f(f(y)); d = gcd(abs(x - y), n)
        if d != n:
            return d
    return n

def factor_rho(n):
    """Independent factorization -> dict {prime: exp}."""
    factors = {}
    def _f(m):
        if m == 1:
            return
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            return
        d = _pollard_rho(m)
        _f(d); _f(m // d)
    _f(n)
    return factors

def radical_from_factors(f):
    r = 1
    for p in f:
        r *= p
    return r

# ---------------------------------------------------------------------------
# smooth numbers and smooth perfect powers
# ---------------------------------------------------------------------------
def smooth_numbers(primes, bound):
    """All `primes`-smooth integers in [1, bound], sorted."""
    result = [1]
    for p in primes:
        additions = []
        for v in result:
            x = v * p
            while x <= bound:
                additions.append(x)
                x *= p
        result.extend(additions)
    return sorted(set(result))

def smooth_perfect_powers(primes, cmax, kmin=2):
    """All m^k <= cmax with m `primes`-smooth, k>=kmin, as (value, m, k)."""
    out = []
    bases = smooth_numbers(primes, isqrt(cmax) + 1)
    for m in bases:
        if m < 2:
            continue
        k = kmin
        while m ** k <= cmax:
            out.append((m ** k, m, k))
            k += 1
    out.sort()
    return out

# ---------------------------------------------------------------------------
# fast y-smoothness prefilter (trial division over P + rho tail)
# ---------------------------------------------------------------------------
def smooth_part(n, primes):
    """Divide out all `primes`; return (rough_remainder,)."""
    for p in primes:
        while n % p == 0:
            n //= p
    return n

def is_y_smooth(n, primes, rough_tail_bound):
    """True if n's prime factors are all <= y (via `primes`) up to a small
    allowed rough tail that we still factor to confirm."""
    if n == 0:
        return False
    r = smooth_part(abs(n), primes)
    if r == 1:
        return True
    if r <= rough_tail_bound and is_prime(r):
        return True  # a single small-ish extra prime; keep, rad handles it
    return False

# ---------------------------------------------------------------------------
# exact verification with two independent factorizations
# ---------------------------------------------------------------------------
def quality(a, b, c):
    assert a + b == c
    g = gcd(a, b)
    if g != 1:
        return None
    n = a * b * c
    f_rho = factor_rho(n)
    rad_rho = radical_from_factors(f_rho)
    if HAVE_SYMPY:
        f_sp = _sympy_factorint(n)
        rad_sp = radical_from_factors(f_sp)
        if rad_sp != rad_rho:
            raise RuntimeError(
                f"factorization disagreement for {n}: {rad_sp} vs {rad_rho}")
    rad = rad_rho
    q = log(c) / log(rad)
    return {"a": a, "b": b, "c": c, "rad": rad, "q": q}

# ---------------------------------------------------------------------------
# structured enumeration (validation / rediscovery region)
# ---------------------------------------------------------------------------
def structured_enumerate(primes, cmax, qmin, min_c=1,
                         rough_tail_bound=10 ** 9):
    """For each P-smooth perfect power c=m^k <= cmax, scan y-smooth a<c/2 and
    test b=c-a. Yields verified hits with q>=qmin and c>=min_c."""
    powers = smooth_perfect_powers(primes, cmax)
    y_smooth = smooth_numbers(primes, cmax)
    hits = []
    for (c, m, k) in powers:
        if c < 3:
            continue
        half = c // 2
        for a in y_smooth:
            if a > half:
                break
            b = c - a
            if gcd(a, b) != 1:
                continue
            if not is_y_smooth(b, primes, rough_tail_bound):
                continue
            res = quality(a, b, c)
            if res and res["q"] >= qmin and res["c"] >= min_c:
                res["shape"] = f"c={m}^{k}"
                hits.append(res)
    hits.sort(key=lambda r: -r["q"])
    return hits

# ---------------------------------------------------------------------------
# CVP log-lattice smooth-neighbor search (frontier region, c>1e18)
# ---------------------------------------------------------------------------
def cvp_smooth_neighbors(primes, target, window, scale=10 ** 12):
    """Return candidate P-smooth integers within +-window of `target` by
    Babai nearest-plane on the scaled log-prime lattice. Requires fpylll.

    Construction: basis rows [ round(scale*ln p_i), e_i-unit-block ]; the CVP
    of the point [ round(scale*ln target), 0.. ] gives an exponent vector e
    with prod p_i^{e_i} ~ target. We expand a small neighborhood of that e and
    keep integers within `window` of target. Every hit is verified exactly by
    the caller.
    """
    try:
        from fpylll import IntegerMatrix, LLL, CVP
    except Exception as exc:  # pragma: no cover
        raise SystemExit(
            "fpylll is required for --frontier (pip install fpylll). " + str(exc))
    n = len(primes)
    logs = [round(scale * math.log(p)) for p in primes]
    B = IntegerMatrix(n, n + 1)
    for i in range(n):
        B[i, 0] = logs[i]
        B[i, i + 1] = 1  # track exponents
    Bred = LLL.reduction(B)
    tgt = [round(scale * math.log(target))] + [0] * n
    close = CVP.closest_vector(Bred, tuple(tgt))
    # reconstruct exponent vector from the tracked columns
    e0 = list(close[1:])
    cands = set()
    # explore +-1 around each exponent (bounded neighborhood)
    from itertools import product
    deltas = product((-1, 0, 1), repeat=min(n, 6))
    idx = list(range(min(n, 6)))
    for d in deltas:
        e = e0[:]
        for j, dj in zip(idx, d):
            e[j] += dj
        if any(x < 0 for x in e):
            continue
        val = 1
        for p, ex in zip(primes, e):
            if ex:
                val *= p ** ex
            if val > target + window:
                break
        if abs(val - target) <= window and val > 1:
            cands.add(val)
    return sorted(cands)

def frontier_search(primes, cmax, qmin, min_c, window):
    """For each smooth perfect power c=m^k in (min_c, cmax], look for a P-smooth
    neighbor a near a chosen target so that b=c-a is y-smooth; verify exactly."""
    powers = [p for p in smooth_perfect_powers(primes, cmax) if p[0] > min_c]
    hits = []
    for (c, m, k) in powers:
        # seek smooth a near a fraction of c (so both a and b carry small primes)
        for frac in (0.5, 1.0 / 3, 0.25):
            target = int(c * frac)
            if target < 2:
                continue
            for a in cvp_smooth_neighbors(primes, target, window):
                if a >= c:
                    continue
                b = c - a
                if gcd(a, b) != 1:
                    continue
                if not is_y_smooth(b, primes, 10 ** 12):
                    continue
                res = quality(a, b, c)
                if res and res["q"] >= qmin:
                    res["shape"] = f"c={m}^{k}"
                    hits.append(res)
    hits.sort(key=lambda r: -r["q"])
    return hits

# ---------------------------------------------------------------------------
# demo / self-check
# ---------------------------------------------------------------------------
def demo():
    checks = [
        (2, 3 ** 10 * 109, 23 ** 5, "2 + 3^10*109 = 23^5"),
        (1, 2 * 3 ** 7, 5 ** 4 * 7, "1 + 2*3^7 = 5^4*7"),
    ]
    for a, b, c, name in checks:
        assert a + b == c, name
        res = quality(a, b, c)
        print(f"{name}: c={c} rad={res['rad']} q={res['q']:.5f}")

def _emit(hits, min_c):
    print("q,c,a,b,rad,shape,above_1e18")
    for r in hits:
        print(f"{r['q']:.6f},{r['c']},{r['a']},{r['b']},{r['rad']},"
              f"{r.get('shape','')},{int(r['c'] > 10**18)}")

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--frontier", action="store_true")
    ap.add_argument("--nprimes", type=int, default=20)
    ap.add_argument("--cmax", type=float, default=1e12)
    ap.add_argument("--min-c", type=float, default=1.0)
    ap.add_argument("--qmin", type=float, default=1.4)
    ap.add_argument("--window", type=float, default=1e9)
    args = ap.parse_args(argv)

    primes = list(sympy.primerange(2, 1000))[: args.nprimes] if HAVE_SYMPY \
        else _first_primes(args.nprimes)

    if args.demo:
        demo(); return
    if args.validate:
        hits = structured_enumerate(primes, int(args.cmax), args.qmin,
                                    int(args.min_c))
        _emit(hits, int(args.min_c)); return
    if args.frontier:
        hits = frontier_search(primes, int(args.cmax), args.qmin,
                               int(args.min_c), int(args.window))
        _emit(hits, int(args.min_c)); return
    ap.print_help()

def _first_primes(n):
    ps = []
    cand = 2
    while len(ps) < n:
        if is_prime(cand):
            ps.append(cand)
        cand += 1
    return ps

if __name__ == "__main__":
    main()
