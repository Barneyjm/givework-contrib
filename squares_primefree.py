#!/usr/bin/env python3
"""
squares_primefree.py -- Jacobsthal-at-squares with a quadratic-residue twist.

(1) RECORD HUNT for alpha(n) = (least prime > n^2) - n^2, the length of the
    composite run starting at n^2+1. Tabulates records and a QR-covering score
    Q(n) separating the Cramer-random explanation (records sit at maximal
    post-square prime gaps) from an algebraic one (Q spikes because -k is a QR
    mod many small primes p at once, so many small primes divide some n^2+k).

(2) CONSTRUCTION of an explicit n forcing n^2+1,...,n^2+K all composite via CRT,
    exploiting  p | n^2+k  <=>  k = -n^2 (mod p),  solvable in n only when -k is a
    quadratic residue (or 0) mod p. Each covered offset is certified composite by
    an EXPLICIT small prime factor (no probable-prime gaps). The naive
    n = 2 (mod primorial(K+4)) construction needs ZERO primality tests.

Requires sympy (Miller-Rabin fallback provided).
"""
from math import isqrt, log, gcd
try:
    from sympy import isprime, nextprime, primerange, sqrt_mod
    HAVE_SYMPY = True
except Exception:
    HAVE_SYMPY = False


def _mr(n, bases):
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_prime(n):
    if HAVE_SYMPY:
        return bool(isprime(n))
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    return _mr(n, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37))


def next_prime(n):
    if HAVE_SYMPY:
        return int(nextprime(n))
    m = n + 1
    while not is_prime(m):
        m += 1
    return m


_SP_CACHE = {}


def _small_primes(bound):
    if bound not in _SP_CACHE:
        if HAVE_SYMPY:
            _SP_CACHE[bound] = list(primerange(2, bound + 1))
        else:
            sieve = [True] * (bound + 1)
            sieve[0:2] = [False, False]
            for i in range(2, isqrt(bound) + 1):
                if sieve[i]:
                    sieve[i * i::i] = [False] * len(sieve[i * i::i])
            _SP_CACHE[bound] = [i for i, b in enumerate(sieve) if b]
    return _SP_CACHE[bound]


def alpha(n):
    s = n * n
    return next_prime(s) - s


def qr_cover_score(n, prime_bound):
    """Fraction of offsets k in [1,2n] hit by some small prime p<=prime_bound with
    p | n^2+k (equivalently -k is a QR mod p). Large => algebraic, non-Cramer."""
    hits = 0
    sp = _small_primes(prime_bound)
    for k in range(1, 2 * n + 1):
        v = n * n + k
        if any(v % p == 0 and v != p for p in sp):
            hits += 1
    return hits / (2 * n)


def record_hunt(N, prime_bound=30, verify=True):
    records, best = [], -1
    for n in range(1, N + 1):
        a = alpha(n)
        if a > best:
            best = a
            rec = {"n": n, "alpha": a, "alpha_norm": a / (2 * n + 1)}
            if prime_bound:
                rec["Q"] = qr_cover_score(n, prime_bound)
            if verify:
                s = n * n
                assert is_prime(s + a), "claimed least prime is not prime"
                assert all(not is_prime(s + j) for j in range(1, a)), \
                    "a prime lurks inside the claimed composite run"
            records.append(rec)
    return records


def _crt(residues):
    x, M = 0, 1
    for a, m in residues:
        assert gcd(M, m) == 1, "moduli not coprime"
        inv = pow(M % m, -1, m)
        t = (a - x) * inv % m
        x = (x + M * t) % (M * m)
        M *= m
    return x % M, M


def naive_construction(K):
    """n = 2 (mod primorial(K+4)); n^2+k certified composite by spf(k+4). No primality tests."""
    primes = _small_primes(K + 4)
    M = 1
    for p in primes:
        M *= p
    n = 2
    while n * n + 1 <= (K + 4):
        n += M
    cert = {}
    for k in range(1, K + 1):
        p = min(pp for pp in primes if (k + 4) % pp == 0)
        assert (n * n + k) % p == 0
        cert[k] = p
    return n, M, cert


def greedy_construction(K, max_prime=None):
    """QR-aware greedy CRT covering; verified by explicit factor of every n^2+k."""
    if not HAVE_SYMPY:
        raise RuntimeError("greedy_construction needs sympy.sqrt_mod")
    if max_prime is None:
        max_prime = 4 * (K + 4)
    pool = _small_primes(max_prime)
    used, constraints, residue_of, covers, assignment = set(), [], {}, {}, {}

    def covered(k):
        for p, rs in covers.items():
            if k in rs:
                return p
        return None

    for k in range(1, K + 1):
        c = covered(k)
        if c is not None:
            assignment[k] = c
            continue
        placed = False
        for p in pool:
            if p in used:
                continue
            r = sqrt_mod(-k, p)          # exists iff -k is a QR (or 0) mod p
            if r is None:
                continue
            used.add(p)
            residue_of[p] = int(r) % p
            constraints.append((int(r) % p, p))
            covers[p] = set(j for j in range(1, K + 1)
                            if (residue_of[p] ** 2 + j) % p == 0)
            assignment[k] = p
            placed = True
            break
        if not placed:
            raise RuntimeError(f"no QR-usable prime <= {max_prime} for offset {k}")

    n0, M = _crt(constraints)
    n = n0 if n0 > K + max(residue_of) else n0 + M
    cert = {}
    for k in range(1, K + 1):
        p = next((q for q in used if (n * n + k) % q == 0 and n * n + k != q), None)
        assert p is not None, f"offset {k} NOT actually covered -- invalid"
        cert[k] = p
    return n, M, assignment, cert


def summarize_scaling(cases):
    print(f"{'K':>6} {'log n':>12} {'K/log n':>10} {'K/(2n)':>14} {'jacobsthal~':>12}")
    for K, n in cases:
        ln = log(n)
        base = ln * log(ln) if ln > 1 else float('nan')
        print(f"{K:>6} {ln:>12.3f} {K/ln:>10.3f} {K/(2*n):>14.3e} {base:>12.3f}")


if __name__ == "__main__":
    print("=== naive construction, K=10 (zero primality tests) ===")
    n, M, cert = naive_construction(10)
    print("n =", n, " modulus =", M)
    for k in sorted(cert):
        print(f"  n^2+{k:>2} divisible by {cert[k]}  (composite: n^2+{k} > {cert[k]})")

    print("\n=== QR-aware greedy construction ===")
    try:
        cases = []
        for K in (10, 20, 40, 60):
            n, M, asg, cert = greedy_construction(K)
            cases.append((K, n))
            print(f"K={K:>3}  n has {len(str(n))} digits  log n={log(n):.2f}  "
                  f"distinct primes used={len(set(cert.values()))}")
        summarize_scaling(cases)
    except RuntimeError as e:
        print("greedy needs sympy:", e)

    print("\n=== record hunt (small demo; raise N, run chunked on donated CPU) ===")
    for r in record_hunt(2000, prime_bound=30):
        print(r)
