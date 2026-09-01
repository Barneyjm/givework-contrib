#!/usr/bin/env python3
"""Search G-invariant union-closed families on [n] for transitive G and report
mean set size vs n/2.

Reduction: for a union-closed family invariant under a group G transitive on its
support [n], every element has equal abundance d = (sum_S |S|)/n = |F|*mean/n, so
Frankl (some element in >= |F|/2 sets) <=> mean set size >= n/2. A single invariant
family with mean < n/2 would DISPROVE Frankl -- flagged for independent re-check.

This is a TARGETED heuristic search (closures of <=K orbit generators + random
seeds), not a full 2^(2^n) enumeration. It aims at the sparse, low-mean region
where any violation would live, and records the tightest families found.
"""
from itertools import combinations
from fractions import Fraction
from collections import deque
import random


def cyclic_gens(n):
    return [tuple((i + 1) % n for i in range(n))]


def dihedral_gens(n):
    shift = tuple((i + 1) % n for i in range(n))
    refl = tuple((-i) % n for i in range(n))
    return [shift, refl]


def apply_perm(p, mask, n):
    out = 0
    for i in range(n):
        if (mask >> i) & 1:
            out |= 1 << p[i]
    return out


def group_closure(gens, n):
    idn = tuple(range(n))
    seen = {idn}
    dq = deque([idn])

    def comp(a, b):  # a after b
        return tuple(a[b[i]] for i in range(n))

    while dq:
        cur = dq.popleft()
        for g in gens:
            nxt = comp(g, cur)
            if nxt not in seen:
                seen.add(nxt)
                dq.append(nxt)
    return list(seen)


def orbit_of(mask, group, n):
    return frozenset(apply_perm(p, mask, n) for p in group)


def all_orbit_reps(group, n):
    seen = set()
    reps = []
    for mask in range(1 << n):
        if mask in seen:
            continue
        orb = orbit_of(mask, group, n)
        seen |= set(orb)
        reps.append(min(orb))
    return reps


def union_close(masks):
    fam = set(m for m in masks if m != 0)
    frontier = list(fam)
    while frontier:
        cur = frontier.pop()
        for other in list(fam):
            u = cur | other
            if u not in fam:
                fam.add(u)
                frontier.append(u)
    return fam


def popcount(x):
    return bin(x).count('1')


def mean_size(fam):
    if not fam:
        return Fraction(0)
    return Fraction(sum(popcount(s) for s in fam), len(fam))


def search(n, group, K=3, random_seeds=5000, include_empty=True, seed=0):
    rng = random.Random(seed)
    reps = all_orbit_reps(group, n)
    full = (1 << n) - 1
    best = None
    hits = []

    def consider(gen_masks):
        nonlocal best
        fam = union_close(gen_masks)
        support = 0
        for s in fam:
            support |= s
        if support != full:
            return  # reduction requires support == [n]
        if include_empty:
            fam.add(0)
        m = mean_size(fam)
        if best is None or m < best[0]:
            best = (m, sorted(fam))
        if 2 * sum(popcount(s) for s in fam) < n * len(fam):
            hits.append((m, sorted(fam)))

    for k in range(1, K + 1):
        for combo in combinations(reps, k):
            gen = []
            for rep in combo:
                gen.extend(orbit_of(rep, group, n))
            consider(gen)

    for _ in range(random_seeds):
        k = rng.randint(1, min(len(reps), 6))
        combo = rng.sample(reps, k)
        gen = []
        for rep in combo:
            gen.extend(orbit_of(rep, group, n))
        consider(gen)

    return best, hits


def main():
    for n in range(2, 11):
        for name, gens in [('C', cyclic_gens(n)), ('D', dihedral_gens(n))]:
            group = group_closure(gens, n)
            best, hits = search(n, group, K=3, random_seeds=5000, seed=n)
            bmean = best[0] if best else None
            print(f'n={n:2d} {name}{n}: |G|={len(group):3d} '
                  f'min_mean_found={bmean} (n/2={Fraction(n, 2)}) '
                  f'hits(mean<n/2)={len(hits)}')
            if hits:
                print('  !!! POTENTIAL FRANKL COUNTEREXAMPLE -- verify independently'
                      ' (re-close under unions, re-check G-invariance, recount abundances):')
                m, fam = hits[0]
                print('    mean=', m, ' family(masks)=', fam)


if __name__ == '__main__':
    main()
