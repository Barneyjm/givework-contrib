#!/usr/bin/env python3
"""Verify admissibility and difference-set cardinality for weak-Polignac candidate tuples.

H = (h_1 < ... < h_k) is *admissible* iff for every prime p the residues {h_i mod p}
do NOT cover all of Z/pZ.  Only primes p <= k can possibly be covered (k points cannot
occupy p > k residue classes).  Positive difference set S(H) = { h_j - h_i : i < j }.

Facts checked:
  * admissibility mod 2 forces one parity => every element of S(H) is even;
  * |S(H)| >= k-1, equality iff H is an arithmetic progression (cardinality minimum).

Reduction: DHL[k,2] + pigeonhole over the finite set S(H) => some fixed d in S(H) is a
difference of two primes infinitely often, i.e. a weak Polignac number.
"""

from itertools import combinations


def primes_upto(n):
    if n < 2:
        return []
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i in range(2, n + 1) if sieve[i]]


def is_admissible(H):
    H = sorted(H)
    k = len(H)
    # A prime p can only be covered if p <= number of points; check all p <= max(H, k).
    for p in primes_upto(max(H[-1], k)):
        residues = {h % p for h in H}
        if len(residues) == p:  # covers all of Z/p -> inadmissible
            missing = sorted(set(range(p)) - residues)
            return False, p, missing
    return True, None, None


def difference_set(H):
    return sorted({b - a for a, b in combinations(sorted(H), 2)})


def report(name, H):
    ok, badp, _ = is_admissible(H)
    S = difference_set(H)
    k = len(H)
    all_even = all(d % 2 == 0 for d in S)
    is_ap = len(S) == k - 1
    head = H if k <= 8 else str(H[:4])[:-1] + ', ...]'
    print(name)
    print('  H (k=%d) = %s' % (k, head))
    print('  admissible = %s%s' % (ok, '' if ok else ' (Z/%d covered)' % badp))
    print('  |S(H)| = %d   (lower bound k-1 = %d)' % (len(S), k - 1))
    shownS = S if len(S) <= 10 else str(S[:4])[:-1] + ', ..., ' + str(S[-2:])[1:]
    print('  S(H) = %s' % (shownS,))
    print('  all differences even = %s' % all_even)
    print('  arithmetic progression (|S|=k-1, cardinality-minimal) = %s' % is_ap)
    print()


if __name__ == '__main__':
    primorial_47 = 1
    for p in primes_upto(50):
        primorial_47 *= p
    print('primorial 47# =', primorial_47)
    print('49 * 47#      =', 49 * primorial_47)
    print()

    report('GEH  k=3  {0,6,12}  -> {6,12} (size 2, optimal)', [0, 6, 12])
    report('naive k=3  {0,2,6}   -> {2,4,6} (size 3)', [0, 2, 6])
    report('EH   k=5  AP {0,30,60,90,120} -> size 4', [0, 30, 60, 90, 120])
    report('EH   k=4  {0,2,6,12} (diameter-12 witness)', [0, 2, 6, 12])
    report('UNCOND k=50 AP g=47#  -> |S|=49', [i * primorial_47 for i in range(50)])
