#!/usr/bin/env python3
"""
beal_local_atlas.py

Local (congruence) obstruction atlas for Beal / Fermat-Catalan signatures
    A^x + B^y = C^z ,   gcd(A,B,C) = 1   (equivalently pairwise coprime).

For each signature (x,y,z) and modulus m (prime p or prime power p^k) classify
the local behaviour at m as:

    none   : solvable with A,B,C all coprime to p.
    weak   : NOT unit-solvable, but solvable allowing ONE base divisible by p
             ==> forces p | ABC (a divisibility constraint, NOT a kill: the
             Hasse principle fails, real solutions with p|C can still exist).
    strong : NOT solvable even allowing one base divisible by p ==> a real
             pairwise-coprime solution would need TWO bases divisible by p,
             contradiction ==> the signature has NO coprime solution (kill).

Two INDEPENDENT paths compute the classification and are cross-checked:
  (1) power-set derivation  (S_x,S_y,S_z = unit e-th powers)
  (2) direct brute force over all residue triples (a,b,c) mod m.

Main theorem this script verifies empirically (proved structurally in the
write-up): NO SIGNATURE ADMITS A STRONG OBSTRUCTION AT ANY MODULUS, because the
summand-zero regime A==0, B==C==1 always gives 0 + 1 == 1 (mod m), a valid
single-zero local solution with pairwise-coprime bases.
"""

from math import gcd


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0:2] = [False, False]
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i in range(2, n + 1) if sieve[i]]


def moduli_upto(bound):
    """Yield (m, p) for m = p^k <= bound, p prime, k >= 1."""
    out = []
    for p in primes_upto(bound):
        m, k = p, 1
        while m <= bound:
            out.append((m, p))
            m *= p
            k += 1
    out.sort()
    return out


def unit_powers(e, m):
    """S_e: e-th powers of units mod m (bases coprime to m)."""
    return {pow(b, e, m) for b in range(m) if gcd(b, m) == 1}


def pdiv_powers(e, m, p):
    """e-th powers of bases divisible by p (valuation-aware; includes 0)."""
    return {pow(b, e, m) for b in range(m) if b % p == 0}


def solvable(SU, SV, SW, m):
    W = set(SW)
    for u in SU:
        for v in SV:
            if (u + v) % m in W:
                return True
    return False


def classify_powerset(x, y, z, m, p):
    Ux, Uy, Uz = unit_powers(x, m), unit_powers(y, m), unit_powers(z, m)
    if solvable(Ux, Uy, Uz, m):
        return 'none'
    Zx = pdiv_powers(x, m, p)
    Zy = pdiv_powers(y, m, p)
    Zz = pdiv_powers(z, m, p)
    A0 = solvable(Zx, Uy, Uz, m)   # p | A
    B0 = solvable(Ux, Zy, Uz, m)   # p | B
    C0 = solvable(Ux, Uy, Zz, m)   # p | C
    if A0 or B0 or C0:
        return 'weak'
    return 'strong'


def classify_bruteforce(x, y, z, m, p):
    """Independent path: iterate bases directly; enforce >=2 not divisible by p."""
    px = [pow(a, x, m) for a in range(m)]
    py = [pow(b, y, m) for b in range(m)]
    pz = [pow(c, z, m) for c in range(m)]
    div = [1 if a % p == 0 else 0 for a in range(m)]
    zset = {}
    for c in range(m):
        zset.setdefault(pz[c], []).append(c)
    found_units = False
    found_onezero = False
    for a in range(m):
        for b in range(m):
            if div[a] and div[b]:
                continue  # two summands divisible by p: violates coprimality
            s = (px[a] + py[b]) % m
            for c in zset.get(s, ()):
                ndiv = div[a] + div[b] + div[c]
                if ndiv >= 2:
                    continue
                if ndiv == 0:
                    found_units = True
                else:
                    found_onezero = True
            if found_units:
                break
        if found_units:
            break
    if found_units:
        return 'none'
    if found_onezero:
        return 'weak'
    return 'strong'


def weil_bound(x, y, z):
    """Conservative completeness bound: beyond this prime, always unit-solvable.
    #sols(u+v=w in S_x x S_y x S_z) = (p-1)^2/(d_x d_y d_z) + O(d_x d_y d_z sqrt p),
    positive once p^(1/2) >~ d_x d_y d_z; d_e | e so (x*y*z)^2 is uniform-safe."""
    return (x * y * z) ** 2


def build_atlas(lo=3, hi=20, brute_limit=120, search_cap=500):
    atlas = {}
    strong_hits = []
    mismatches = []
    for x in range(lo, hi + 1):
        for y in range(x, hi + 1):        # x<=y<=z: classification is symmetric
            for z in range(y, hi + 1):
                forced = {}
                bound = max(search_cap, min(weil_bound(x, y, z), 5000))
                for (m, p) in moduli_upto(bound):
                    cls = classify_powerset(x, y, z, m, p)
                    if m <= brute_limit:
                        bf = classify_bruteforce(x, y, z, m, p)
                        if bf != cls:
                            mismatches.append(((x, y, z), m, cls, bf))
                    if cls == 'weak':
                        forced[m] = 'weak'
                    elif cls == 'strong':
                        forced[m] = 'strong'
                        strong_hits.append(((x, y, z), m))
                if forced:
                    atlas[(x, y, z)] = forced
    return atlas, strong_hits, mismatches


def main():
    atlas, strong_hits, mismatches = build_atlas()
    print('=== Beal local divisibility atlas (signature -> forced moduli) ===')
    for sig in sorted(atlas):
        print(sig, '->', dict(sorted(atlas[sig].items())))
    print()
    print('cross-check mismatches (power-set vs brute force):', len(mismatches))
    for mm in mismatches:
        print('  MISMATCH', mm)
    print('STRONG obstructions found:', len(strong_hits))
    for s in strong_hits:
        print('  STRONG', s)
    assert not mismatches, 'independent paths disagree!'
    assert not strong_hits, 'theorem violated: a strong obstruction appeared!'
    print('OK: two paths agree; strong-obstruction count is 0 (theorem holds).')


if __name__ == '__main__':
    main()
