#!/usr/bin/env python3
"""Anti-Gilbreath sequences and a prime-gap predicate.

Sequence a_1=2, a_i odd for i>=2. Absolute-difference triangle:
    d^{(1)}_i = |a_{i+1}-a_i| (the gaps),  d^{(k+1)}_i = |d^{(k)}_{i+1}-d^{(k)}_i|.
Leading entry L_k = d^{(k)}_1. Gilbreath (for primes): every L_k = 1.

Proved facts this module lets you check:
  T1 parity: L_k odd, all other entries even  => L_k in {1,3,5,...}.
  T2 recursion: L_{k+1} = |d^{(k)}_2 - 1|; fail at k+1  <=>  d^{(k)}_2 >= 4.
  T3 reduction: c_k := d^{(k)}_2 = leading entry of the triangle of (g_2,g_3,...).
       Front holds forever  <=>  g_2 = 2  AND  h-triangle leading <=1 forever,
       where h_i = (a_{i+2}-a_{i+1})/2.
  T4 corollary: gaps subset {2,4} (h in {1,2}) with g_2=2 => never fails.
       A failure needs a gap >= 6 somewhere.

Nothing here has been executed by the author (no interpreter available in that
environment); this is a reviewable program, not a report of results.
"""
from __future__ import annotations
from typing import List, Optional, Tuple


# ---------------------------------------------------------------- triangles
def build_triangle(seq: List[int]) -> List[List[int]]:
    """Full absolute-difference triangle. Row 0 is the sequence itself."""
    rows = [list(seq)]
    while len(rows[-1]) > 1:
        r = rows[-1]
        rows.append([abs(r[i + 1] - r[i]) for i in range(len(r) - 1)])
    return rows


def leading_entries(seq: List[int]) -> List[int]:
    """Leading entry L_k of each difference row (k>=1), i.e. rows[1:][*][0]."""
    return [row[0] for row in build_triangle(seq)[1:]]


def first_failure_depth(seq: List[int]) -> Optional[int]:
    """Smallest k with L_k != 1 (1-indexed over difference rows), else None.
    This is the INDEPENDENT verifier: it rebuilds the whole triangle."""
    for k, L in enumerate(leading_entries(seq), start=1):
        if L != 1:
            return k
    return None


def seq_from_gaps(gaps: List[int], a1: int = 2) -> List[int]:
    seq = [a1]
    for g in gaps:
        seq.append(seq[-1] + g)
    return seq


# ---------------------------------------------------------------- T3 reduction
def reduced_leading(gaps: List[int]) -> List[int]:
    """Leading entries c_k of the triangle of the EVEN-gap tail (g_2,g_3,...).
    By T3 these equal d^{(k)}_2 of the original triangle. Failure of the
    original front <=> some c_k >= 4 (given g_1 handled separately)."""
    tail = gaps[1:]
    return leading_entries(tail) if len(tail) >= 2 else []


def front_fails_via_reduction(gaps: List[int]) -> Optional[int]:
    """Return the row index (in the original triangle) of first front failure
    using the T3 shortcut, or None. Row-2 guard: g_2 != 2 fails at row 2."""
    if len(gaps) >= 2 and gaps[1] >= 4:
        return 2
    for k, c in enumerate(reduced_leading(gaps), start=1):
        if c >= 4:
            return k + 1  # c_k drives L_{k+1}
    return None


# ---------------------------------------------------------------- DFS search
def dfs_search(alphabet: Tuple[int, ...] = (2, 4, 6),
               max_len: int = 22,
               avg_cap: float = 3.0,
               require_g2: int = 2) -> List[dict]:
    """Branch-and-bound over gap words 1, g_2, g_3, ... with g_i in `alphabet`.
    Objective: maximise failure DEPTH (deep, not fast) subject to a slowly
    growing / small-average constraint (running average gap <= avg_cap).

    Returns a list of {gaps, seq, depth} for the deepest failures found,
    each re-verified by the independent full triangle build.
    """
    best: List[dict] = []
    best_depth = 0

    def prime_like(gaps: List[int]) -> bool:
        # small average and monotone-ish (no gap smaller than start after growth)
        s = sum(gaps)
        return s / len(gaps) <= avg_cap

    def rec(gaps: List[int]) -> None:
        nonlocal best, best_depth
        if len(gaps) >= 2:
            depth = first_failure_depth(seq_from_gaps(gaps))
            if depth is not None:
                # verify via both methods; they must agree
                assert depth == front_fails_via_reduction(gaps), (gaps, depth)
                if prime_like(gaps):
                    if depth > best_depth:
                        best_depth = depth
                        best = []
                    if depth == best_depth:
                        best.append({"gaps": list(gaps),
                                     "seq": seq_from_gaps(gaps),
                                     "depth": depth})
                return  # front already broken; stop extending this branch
        if len(gaps) >= max_len:
            return
        for g in alphabet:
            gaps.append(g)
            if prime_like(gaps):
                rec(gaps)
            gaps.pop()

    rec([1])
    return best


# ---------------------------------------------------------------- primes
def primes_upto(n: int) -> List[int]:
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def prime_gaps(n: int) -> List[int]:
    ps = primes_upto(n)
    return [ps[i + 1] - ps[i] for i in range(len(ps) - 1)]


def test_primes(n: int = 2_000_000, cols: int = 400) -> dict:
    """Scan prime gaps up to n. Report:
      - front_break: first row where L_k != 1 (should be None if Gilbreath holds),
        computed on the first `cols` triangle columns (front only needs a band).
      - has_local_seed: does |g_{i+1}-g_i| >= 4 ever occur? (level-1 P word).
      - max_reduced_c: largest c_k = d^{(k)}_2 observed (>=4 would be a failure).
    Uses a band of width `cols` so memory stays O(cols^2).
    """
    ps = primes_upto(n)
    gaps = [ps[i + 1] - ps[i] for i in range(len(ps) - 1)]
    # front band: only the leading `cols` columns affect the first `cols` L_k.
    band = gaps[:cols]
    front = leading_entries([ps[0]] + [ps[0] + s for s in _prefix(band)]) if band else []
    L = leading_entries(seq_from_gaps(band))
    break_at = next((k for k, v in enumerate(L, 1) if v != 1), None)
    local_seed = any(abs(gaps[i + 1] - gaps[i]) >= 4 for i in range(len(gaps) - 1))
    red = reduced_leading(band)
    return {"n": n, "num_primes": len(ps), "cols": cols,
            "front_break_row": break_at,
            "has_local_seed_|dg|>=4": local_seed,
            "max_reduced_c_k": max(red) if red else None}


def _prefix(xs: List[int]) -> List[int]:
    out, s = [], 0
    for x in xs:
        s += x
        out.append(s)
    return out


# ---------------------------------------------------------------- self-test
def _selftest() -> None:
    assert first_failure_depth([2, 3, 7]) == 2
    assert leading_entries([2, 3, 5, 7, 13]) == [1, 1, 1, 3]
    assert first_failure_depth(seq_from_gaps([1, 2, 2, 6])) == 4
    # depth t+2 family
    for t in range(0, 8):
        g = [1] + [2] * t + [6]
        assert first_failure_depth(seq_from_gaps(g)) == t + 2, (t, g)
    # cushion: 6 flanked by 4s never fails
    assert first_failure_depth([2, 3, 5, 9, 15, 19, 21]) is None
    # T4: gaps subset {2,4} with g_2=2 never fails
    assert first_failure_depth(seq_from_gaps([1] + [2, 4, 2, 4, 2, 4, 4, 2])) is None
    # reduction agrees with direct build on random-ish words
    for g in ([1, 2, 2, 6], [1, 2, 6, 2], [1, 6], [1, 2, 4, 6, 4, 2]):
        assert first_failure_depth(seq_from_gaps(g)) == front_fails_via_reduction(g)
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
    print("deepest {2,4,6} prime-like failures:")
    for rec in dfs_search()[:10]:
        print("  depth", rec["depth"], "gaps", rec["gaps"])
    print("prime scan:", test_primes())
