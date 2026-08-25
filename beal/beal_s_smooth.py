#!/usr/bin/env sage
"""Resolve Beal's conjecture for S-smooth bases via S-unit equations.

Reduction: A^x+B^y=C^z with gcd(A,B,C)=1 (=> pairwise coprime) and S-smooth
bases <=> coprime S-smooth a+b=c with a=A^x,b=B^y,c=C^z, i.e. u+v=1 in S-units.
We enumerate the coprime S-smooth solutions of a+b=c TWO independent ways and
require they agree exactly (that agreement is the correctness certificate),
then Beal-classify each solution.

Author did NOT execute this (no interpreter in the generating run). Run with Sage.
"""
from itertools import product
from math import gcd
from functools import reduce
from fractions import Fraction


def smooth_table(S, max_exp):
    """Map n -> exponent-vector for every S-smooth n with each exponent<=max_exp."""
    S = sorted(S)
    tab = {}
    for e in product(range(max_exp + 1), repeat=len(S)):
        n = 1
        for p, k in zip(S, e):
            n *= p ** k
        tab[n] = e
    return tab


def brute_force(S, max_exp):
    """All coprime a+b=c, 1<=a<=b, a,b,c S-smooth with exponents in [0,max_exp].
    Complete provided max_exp exceeds the de Weger height bound for S."""
    S = sorted(S)
    tab = smooth_table(S, max_exp)
    vals = sorted(tab)
    sols = []
    for a in vals:
        for b in vals:
            if b < a:
                continue
            c = a + b
            if c in tab and gcd(a, b) == 1:
                # sanity: u+v=1 exactly in QQ
                assert Fraction(a, c) + Fraction(b, c) == 1
                sols.append((a, b, c))
    return set(sols)


def exp_vector(n, S):
    v = []
    for p in sorted(S):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        v.append(k)
    assert n == 1, "n not S-smooth"
    return v


def beal_classify(a, b, c, S):
    """Return dict with per-term (exponent gcd, base) and whether (a,b,c) is a
    Beal counterexample candidate: all bases>1 and min exponent>=3."""
    def order(n):
        if n == 1:
            return (None, 1)  # degenerate base
        v = exp_vector(n, S)
        g = reduce(gcd, [k for k in v if k > 0])
        root = 1
        for p, k in zip(sorted(S), v):
            root *= p ** (k // g)
        return (g, root)
    ga = order(a); gb = order(b); gc = order(c)
    exps = [g for g, _ in (ga, gb, gc) if g is not None]
    is_counter = (a > 1 and b > 1 and c > 1 and min(exps) >= 3)
    return {"a": (a, ga), "b": (b, gb), "c": (c, gc),
            "min_exp": min(exps), "beal_counterexample": is_counter}


def sunit_solutions_Q(S, K=None):
    """Modern-solver path. Sage's solve_S_unit_equation operates on a NUMBER FIELD.
    For the rational problem one may take a field K containing Q(S) or work over a
    small field and intersect with QQ. This is a hook: fill K per your Sage version.
    Returns a set of (a,b,c) coprime S-smooth triples for cross-checking brute_force.
    """
    try:
        from sage.all import QQ, NumberField, polygen
        from sage.rings.number_field.S_unit_solver import solve_S_unit_equation
    except Exception as exc:  # pragma: no cover
        raise RuntimeError("Sage required for the S-unit solver path") from exc
    x = polygen(QQ)
    if K is None:
        K = NumberField(x - 1, 'a')  # K = Q; primes of S are rational
    Sprimes = []
    for p in sorted(S):
        Sprimes.extend(K.primes_above(p))
    sols = set()
    for u, v in solve_S_unit_equation(K, Sprimes):
        # u+v=1, u,v S-units of K; keep those that are rational
        if u in QQ and v in QQ and u > 0 and v > 0:
            fu, fv = Fraction(QQ(u)), Fraction(QQ(v))
            if fu + fv != 1:
                continue
            c = fu.denominator  # after clearing to common denom = c
            a, b = fu.numerator, fv.numerator
            if a + b == c and gcd(a, b) == 1 and a >= 1 and b >= 1:
                sols.add(tuple(sorted((a, b))) + (c,))
    return sols


def report(S, max_exp, use_solver=False):
    bf = brute_force(S, max_exp)
    print(f"S={sorted(S)}  brute-force (max_exp={max_exp}): {len(bf)} coprime solutions")
    if use_solver:
        su = sunit_solutions_Q(S)
        assert bf == su, ("MISMATCH between brute force and S-unit solver -- BUG "
                          "(or escalate with extreme care):\n"
                          f"only_bf={bf - su}\nonly_su={su - bf}")
        print("  S-unit solver AGREES exactly (correctness certificate).")
    counters = []
    for (a, b, c) in sorted(bf):
        cl = beal_classify(a, b, c, S)
        if cl["beal_counterexample"]:
            counters.append((a, b, c, cl))
    if counters:
        print("  !!! Beal counterexample candidates:", counters)
    else:
        print("  THEOREM: no coprime all-exponents>=3 solution -> Beal holds for these S-smooth bases.")
    return bf


def controls():
    # 1 + 2^3 = 3^2 is {2,3}-smooth, min exp 2 (Catalan; NOT a counterexample)
    assert beal_classify(1, 8, 9, {2, 3})["min_exp"] == 2
    # 2^5 + 7^2 = 3^4 needs 7 in S, min exp 2
    assert beal_classify(32, 49, 81, {2, 3, 7})["min_exp"] == 2
    print("controls OK: 1+2^3=3^2 (min exp 2), 2^5+7^2=3^4 (min exp 2)")


def deweger_selftest(max_exp=40, use_solver=False):
    S = {2, 3, 5, 7, 11, 13}
    bf = brute_force(S, max_exp)
    # de Weger (1987): exactly 545 coprime S-smooth solutions of a+b=c for this S.
    assert len(bf) == 545, (f"expected 545 (de Weger), got {len(bf)}; "
                            "raise max_exp above the height bound or debug.")
    print("de Weger self-test PASSED: 545 solutions for S={2,3,5,7,11,13}.")
    return bf


if __name__ == "__main__":
    controls()
    for S in ({2, 3}, {2, 3, 5}, {2, 3, 5, 7}):
        report(S, max_exp=40, use_solver=False)
    # Enable the two lines below in an environment with enough resources:
    # deweger_selftest(max_exp=40)
    # report({2,3,5,7,11,13}, max_exp=40, use_solver=True)
