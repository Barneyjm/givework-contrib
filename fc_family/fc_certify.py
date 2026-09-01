"""Exact-rational certificate checker for FC-families (Frankl's union-closed conjecture).

Ground set is [n] = {0,...,n-1}. A family F of subsets is union-closed (UC) if it is closed
under pairwise union. Element x is abundant in F if it lies in >= |F|/2 members.

A (UC) family A is an FC-family (relative to ground set [n]) if EVERY UC family F with
A subseteq F subseteq 2^[n] has an abundant element.

CERTIFICATE THEOREM (proved in README.md, sufficiency direction of Poonen 1992):
let w be a rational probability weight on [n] (w_x >= 0, sum w_x = 1), w(B)=sum_{x in B} w_x,
delta_w(B) = 1 - 2 w(B). If
    D(w) := max over UC families F with A subseteq F subseteq 2^[n] of sum_{B in F} delta_w(B)
satisfies D(w) <= 0, then A is an FC-family.

This module computes D(w) EXACTLY (Fraction arithmetic) via a max-extension oracle, so
feasibility is a rigorous rational witness, never a float.

The author did NOT execute this file (no interpreter available at authoring time); run it to
obtain results.
"""
from fractions import Fraction
from itertools import combinations


def fs(it):
    return frozenset(it)


def wset(S, w):
    """w(S) = sum of weights of elements of S, exact Fraction."""
    total = Fraction(0)
    for x in S:
        total += w[x]
    return total


def delta(S, w):
    """delta_w(S) = 1 - 2 w(S), exact Fraction."""
    return Fraction(1) - 2 * wset(S, w)


def union_closure(gens):
    """Smallest union-closed family containing the given generator sets."""
    fam = set(fs(g) for g in gens)
    frontier = list(fam)
    while frontier:
        new = []
        items = list(fam)
        for a in frontier:
            for b in items:
                u = a | b
                if u not in fam:
                    fam.add(u)
                    new.append(u)
        frontier = new
    return fam


def _closure_with_extra(base_family, extra):
    """Return closure(base_family ∪ {extra}) given base_family is already UC."""
    fam = set(base_family)
    if extra in fam:
        return fam
    fam.add(extra)
    frontier = [extra]
    while frontier:
        nf = []
        items = list(fam)
        for a in frontier:
            for b in items:
                u = a | b
                if u not in fam:
                    fam.add(u)
                    nf.append(u)
        frontier = nf
    return fam


def family_surplus(family, w):
    s = Fraction(0)
    for B in family:
        s += delta(B, w)
    return s


def max_extension_surplus(A, w, n, verbose=False):
    """Compute D(w) EXACTLY and return (D, witness_family).

    A: iterable of subsets (each an iterable of ints in range(n)). Assumed union-closed;
       if not, its closure is used (any UC F ⊇ A contains ⟨A⟩ anyway).
    w: dict x -> Fraction, a probability weight on range(n) (sum == 1 checked).

    Optimum family is closure(A ∪ G) for some subset G of the light sets
    L = {B ⊆ [n] : delta_w(B) > 0, B ∉ A}; a heavy join-irreducible member of any UC family
    can be dropped (staying UC) to strictly increase the surplus, so heavy members are only
    ever present as forced unions of light generators / A-members. Branch and bound over L
    with admissible bound 'current + sum of positive delta over undecided lights'.
    """
    assert sum(w.values()) == 1, "w must be a probability weight summing to exactly 1"
    ground = list(range(n))
    A0 = union_closure([fs(a) for a in A])
    base_surplus = family_surplus(A0, w)

    # enumerate all subsets of the ground set; collect light ones not already in A0
    all_subsets = []
    for r in range(0, n + 1):
        for c in combinations(ground, r):
            all_subsets.append(fs(c))
    light = [S for S in all_subsets if S not in A0 and delta(S, w) > 0]
    # sort by descending delta so the bound bites early
    light.sort(key=lambda S: -delta(S, w))
    pos_deltas = [delta(S, w) for S in light]
    suffix_pos = [Fraction(0)] * (len(light) + 1)
    for i in range(len(light) - 1, -1, -1):
        suffix_pos[i] = suffix_pos[i + 1] + pos_deltas[i]

    best = {"val": base_surplus, "fam": A0}

    def recurse(idx, fam, val):
        if val > best["val"]:
            best["val"] = val
            best["fam"] = fam
        if idx >= len(light):
            return
        # admissible upper bound: adding all remaining lights raises surplus by at most
        # the sum of their (positive) deltas; forced unions only lower it.
        if val + suffix_pos[idx] <= best["val"]:
            return
        # branch: exclude light[idx]
        recurse(idx + 1, fam, val)
        # branch: include light[idx] (and close)
        S = light[idx]
        if S in fam:
            recurse(idx + 1, fam, val)
        else:
            fam2 = _closure_with_extra(fam, S)
            val2 = family_surplus(fam2, w)
            recurse(idx + 1, fam2, val2)

    recurse(0, A0, base_surplus)
    if verbose:
        print("D(w) =", best["val"], " (<=0 certifies FC)" )
    return best["val"], best["fam"]


def is_certified_fc(A, w, n, verbose=False):
    """Return True iff w rigorously certifies that A is an FC-family (D(w) <= 0)."""
    D, witness = max_extension_surplus(A, w, n, verbose=verbose)
    return D <= 0


def verify_certificate_report(A, w, n):
    """Human-readable exact report: prints each member's weight and the max-extension surplus."""
    A0 = union_closure([fs(a) for a in A])
    print("ground set n =", n)
    print("weight w =", {k: str(v) for k, v in w.items()}, "  (sum =", sum(w.values()), ")")
    print("union-closure of A has", len(A0), "members:")
    for B in sorted(A0, key=lambda s: (len(s), sorted(s))):
        print("   ", sorted(B), " w=", wset(B, w), " delta=", delta(B, w))
    D, wit = max_extension_surplus(A, w, n, verbose=False)
    print("D(w) = max over UC extensions of sum(1-2w(B)) =", D)
    print("CERTIFIED FC" if D <= 0 else "NOT certified by this w (D>0)")
    return D


if __name__ == "__main__":
    # tiny self-test: a family containing a singleton {0} is trivially FC via w = point mass e_0.
    # For F ⊇ {{0}}, every member either contains 0 or not; but with w=e_0, w(B)=1 if 0∈B else 0.
    # A single point mass is the extreme case; run verify to see D(w).
    n = 2
    A = [[0]]
    w = {0: Fraction(1), 1: Fraction(0)}
    verify_certificate_report(A, w, n)
