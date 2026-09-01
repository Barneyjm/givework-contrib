#!/usr/bin/env python3
"""
legendre_williamson_mine.py

Mine the catalog of KNOWN Legendre pairs and Williamson/Goethals-Seidel/T-sequence
quads for a learned necessary invariant, with a supervised separation pass (using
proven Williamson non-existence orders as the negative class) and an unsupervised
motif pass on the existence side.

DESIGN NOTES
------------
* All ACCEPTANCE-critical checks use exact integer arithmetic:
  - periodic autocorrelation PA(k) is computed over Python ints (no floats);
  - the Legendre-pair test PA_a(k)+PA_b(k) == -2 for all k!=0 is exact;
  - the Hadamard check H @ H.T == n*I is exact (pure int).
* Floats appear ONLY in descriptive features (merit factor). They never gate
  acceptance of a candidate seed.
* The CATALOG is intentionally a small, clearly-marked stub. Populating it with
  real published solutions is a separate data-gathering subtask. Do NOT trust
  invented sequences.

This file was authored but NOT executed in the run that produced it.
"""

from __future__ import annotations
import itertools
import math
from dataclasses import dataclass, field
from typing import Dict, List, Sequence, Tuple

# ---------------------------------------------------------------------------
# Exact-integer core (acceptance-critical)
# ---------------------------------------------------------------------------

def periodic_autocorr(seq: Sequence[int]) -> List[int]:
    """Exact periodic autocorrelation PA(k) = sum_i s_i * s_{i+k mod L}."""
    L = len(seq)
    return [sum(seq[i] * seq[(i + k) % L] for i in range(L)) for k in range(L)]


def is_legendre_pair(a: Sequence[int], b: Sequence[int]) -> bool:
    """Exact: equal odd length, entries +/-1, PA_a(k)+PA_b(k) == -2 for all k!=0."""
    if len(a) != len(b) or len(a) % 2 == 0:
        return False
    if any(x not in (-1, 1) for x in a) or any(x not in (-1, 1) for x in b):
        return False
    pa, pb = periodic_autocorr(a), periodic_autocorr(b)
    L = len(a)
    return all(pa[k] + pb[k] == -2 for k in range(1, L))


def circulant(first_col: Sequence[int]) -> List[List[int]]:
    n = len(first_col)
    return [[first_col[(i - j) % n] for j in range(n)] for i in range(n)]


def check_williamson(a, b, c, d) -> bool:
    """Exact: symmetric circulant +/-1 order n with A^2+B^2+C^2+D^2 = 4nI."""
    n = len(a)
    seqs = (a, b, c, d)
    if any(len(s) != n for s in seqs):
        return False
    if any(x not in (-1, 1) for s in seqs for x in s):
        return False
    for s in seqs:
        if any(s[k] != s[(n - k) % n] for k in range(1, n)):
            return False
    mats = [circulant(s) for s in seqs]
    M = [[0] * n for _ in range(n)]
    for A in mats:
        AA = [[sum(A[i][t] * A[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(n):
                M[i][j] += AA[i][j]
    return all(M[i][j] == (4 * n if i == j else 0) for i in range(n) for j in range(n))


# ---------------------------------------------------------------------------
# Number theory helpers
# ---------------------------------------------------------------------------

def prime_factorization(n: int) -> Dict[int, int]:
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def units_mod(n: int) -> List[int]:
    return [x for x in range(1, n) if math.gcd(x, n) == 1]


def multiplier_stabilizer(seq: Sequence[int]) -> List[int]:
    """Subgroup of (Z/L)* mapping the SET of +1 positions to itself (i -> t*i mod L)."""
    L = len(seq)
    ones = frozenset(i for i, v in enumerate(seq) if v == 1)
    keep = []
    for t in units_mod(L):
        if frozenset((t * i) % L for i in ones) == ones:
            keep.append(t)
    return keep


def orbit_signature(seq: Sequence[int], group: Sequence[int]) -> Tuple[int, ...]:
    L = len(seq)
    seen, sizes = set(), []
    for i in range(L):
        if i in seen:
            continue
        orb = {(t * i) % L for t in group}
        seen |= orb
        sizes.append(len(orb))
    return tuple(sorted(sizes))


def compress(seq: Sequence[int], m: int) -> List[int]:
    """Compression mod m: d-fold sum, d=L/m (Djokovic-Kotsireas). Requires m | L."""
    L = len(seq)
    assert L % m == 0
    d = L // m
    return [sum(seq[j * m + r] for j in range(d)) for r in range(m)]


def merit_factor(seq: Sequence[int]) -> float:
    """Descriptive only (float). MF = L^2 / (2 * sum_{k>=1} PA(k)^2)."""
    pa = periodic_autocorr(seq)
    L = len(seq)
    denom = 2 * sum(pa[k] ** 2 for k in range(1, L))
    return (L * L / denom) if denom else float("inf")


def four_odd_squares_ok(n: int) -> bool:
    """Necessary Williamson row-sum condition: 4n = sum of four odd squares.
    PROVEN VACUOUS: always satisfiable for odd n (4n === 4 mod 8). Kept for auditing."""
    target = 4 * n
    odds = [k * k for k in range(1, int(math.isqrt(target)) + 1, 2)]
    for combo in itertools.combinations_with_replacement(odds, 4):
        if sum(combo) == target:
            return True
    return False


# ---------------------------------------------------------------------------
# Feature vector
# ---------------------------------------------------------------------------

@dataclass
class Solution:
    family: str
    label: str
    length: int
    exists: bool
    seqs: List[List[int]] = field(default_factory=list)


def feature_vector(sol: Solution) -> Dict[str, object]:
    L = sol.length
    fac = prime_factorization(L)
    feats: Dict[str, object] = {
        "family": sol.family,
        "length": L,
        "exists": sol.exists,
        "n_prime_factors": len(fac),
        "is_prime": len(fac) == 1 and next(iter(fac.values())) == 1,
        "length_mod_4": L % 4,
        "length_mod_8": L % 8,
        "num_divisors": math.prod(e + 1 for e in fac.values()),
        "four_odd_squares_ok": four_odd_squares_ok(L) if sol.family != "legendre" else None,
    }
    if sol.seqs:
        s0 = sol.seqs[0]
        stab = multiplier_stabilizer(s0)
        feats["row_sums"] = [sum(s) for s in sol.seqs]
        feats["mult_stab_order"] = len(stab)
        feats["orbit_sig"] = orbit_signature(s0, stab)
        feats["merit_factors"] = [round(merit_factor(s), 6) for s in sol.seqs]
        feats["compressions"] = {
            p ** e: compress(s0, p ** e)
            for p, emax in fac.items() for e in range(1, emax + 1)
            if L % (p ** e) == 0 and (p ** e) < L
        }
    return feats


# ---------------------------------------------------------------------------
# Catalog (STUB - populate from published solutions before mining)
# ---------------------------------------------------------------------------

WILLIAMSON_NONEXIST = [35, 47, 53, 59]  # literature: exhaustive-search non-existence

def build_catalog() -> List[Solution]:
    catalog: List[Solution] = []
    for n in WILLIAMSON_NONEXIST:
        catalog.append(Solution("williamson", f"W{n}-none", n, exists=False))
    # TODO: load real published positive sequences, e.g.
    #   catalog.append(Solution("williamson", "W3", 3, True, seqs=[...4 gen seqs...]))
    #   catalog.append(Solution("legendre", "LP7", 7, True, seqs=[a, b]))
    return catalog


# ---------------------------------------------------------------------------
# Mining passes (scaffold)
# ---------------------------------------------------------------------------

def supervised_pass(feats: List[Dict[str, object]]):
    """Fit shallow decision tree / sparse logit / symbolic regression separating
    exists vs proven-non-exists within a family; return closed-form predicate,
    held-out false-negative rate, and target verdict. Needs sklearn at runtime."""
    raise NotImplementedError("populate catalog + install sklearn, then fit")


def motif_pass(feats: List[Dict[str, object]]):
    """Cluster compressed kernels under the multiplier action; extract recurring
    short block; tile/twist at target length to emit candidate seeds."""
    raise NotImplementedError("populate catalog, then cluster compressed kernels")


def verify_seed_legendre(a: Sequence[int], b: Sequence[int]) -> bool:
    return is_legendre_pair(a, b)


if __name__ == "__main__":
    cat = build_catalog()
    table = [feature_vector(s) for s in cat]
    print(f"catalog rows: {len(cat)}  (positives need populating)")
    for n in WILLIAMSON_NONEXIST + [167]:
        print(f"4*{n}={4*n}: 4-odd-squares representable? {four_odd_squares_ok(n)} "
              f"(4n mod 8 = {4 * n % 8})")
