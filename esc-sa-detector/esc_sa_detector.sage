#!/usr/bin/env sage
# -*- coding: python -*-
r"""
esc_sa_detector.sage
====================
Computational detector for a *beyond-algebraic* (transcendental) failure of strong
approximation on the Erdos-Straus (ESC) affine cubic surfaces

        U_n :  4 x y z = n (xy + yz + zx)      in  A^3,

whose positive-integer points are exactly the solutions of  4/n = 1/x + 1/y + 1/z.

Ground truth used (NOT re-derived here) -- Bright & Loughran,
"Brauer-Manin obstruction for Erdos-Straus surfaces", Bull. LMS 52 (2020),
arXiv:1908.02526:
  * Thm 1.1 : there is NO Brauer-Manin obstruction to EXISTENCE of natural solutions.
  * Thm 1.2 / Cor 1.3 : there IS an algebraic Brauer-Manin obstruction to STRONG
    APPROXIMATION.  For odd n and any natural solution u = (u1,u2,u3),
        prod_{p | n} ( -u1/u3 , -u2/u3 )_p  =  -1        (Hilbert symbols).
    For n = p prime this is a single Hilbert symbol at p, forced to equal -1.

Goal: for primes p in the six "hard" residue classes mod 840
({1,121,169,289,361,529}, squares coprime to 840 -- a Mordell covering-system
phenomenon, SEPARATE from the Brauer obstruction) plus an "easy" control class,
enumerate ALL positive solutions, then compare the empirical image of the global
solution set in U_p(Z/ell^k) against the uniform measure on the algebraically
allowed local set.  A stable deficit strictly INSIDE the algebraically-allowed set,
uniform across many p of a hard class but absent for the control, would be evidence
of a beyond-algebraic obstruction.  A clean null result supports "the algebraic
Brauer group is the whole story".

Run:   sage esc_sa_detector.sage            # runs the built-in self-tests

HONESTY: the enumeration, exact verifier, Thm-1.2 null-check, the empirical local
image and the brute-force smooth-point count are complete and directly testable.
The *Brauer-local restriction* of the smooth set (function `algebraically_allowed`)
is deliberately scaffolded: reducing BL Thm 1.2's global Hilbert-symbol identity to a
constraint on a single ell-adic component requires plugging the explicit quaternion
algebra class A from the paper and evaluating inv_ell(A(x)).  That step is marked
TODO(review) and must be filled from BL section 4 before the "algebraically-allowed"
comparison is trusted; until then `analyze` compares against the full smooth set and
reports it as such (brauer_restricted=False).
"""

from sage.all import (gcd, is_prime, hilbert_symbol, Integer, prime_divisors,
                      primes, Zmod, RealField)


# --------------------------------------------------------------------------
# 1.  Exhaustive enumeration of positive-integer solutions of 4/n = 1/x+1/y+1/z
# --------------------------------------------------------------------------
def esc_solutions(n):
    r"""
    Return the sorted list of all UNORDERED solutions (x,y,z) with 0<x<=y<=z and
        4/n = 1/x + 1/y + 1/z.
    The set is finite because the smallest denominator satisfies n/4 < x <= 3n/4.
    All arithmetic is exact integer arithmetic.
    """
    n = Integer(n)
    sols = []
    xlow = n // 4 + 1                 # x > n/4
    xhigh = (3 * n) // 4              # x <= 3n/4
    for x in range(int(xlow), int(xhigh) + 1):
        x = Integer(x)
        num = 4 * x - n              # r = 4/n - 1/x = (4x-n)/(n x)
        if num <= 0:
            continue
        den = n * x
        g = gcd(num, den)
        a = num // g                # r = a/b in lowest terms
        b = den // g
        # 1/y + 1/z = a/b, with x <= y <= z  =>  b/a < y <= 2b/a
        ylow = max(x, b // a + 1)
        yhigh = (2 * b) // a
        for y in range(int(ylow), int(yhigh) + 1):
            y = Integer(y)
            znum = a * y - b        # 1/z = a/b - 1/y = (a y - b)/(b y)
            if znum <= 0:
                continue
            zden = b * y
            if zden % znum == 0:
                z = zden // znum
                if z >= y:
                    sols.append((x, y, z))
    return sorted(sols)


def verify_exact(n, sol):
    """Exact integer sanity check: n*(xy+yz+zx) == 4*x*y*z."""
    x, y, z = sol
    return n * (x * y + y * z + z * x) == 4 * x * y * z


# --------------------------------------------------------------------------
# 2.  Theorem 1.2 null-check (a proven identity: any violation is an enum bug)
# --------------------------------------------------------------------------
def thm12_product(n, sol):
    r"""
    Compute  prod_{p | n} ( -u1/u3 , -u2/u3 )_p  for a solution u=(u1,u2,u3).
    By square-invariance of the Hilbert symbol this equals
        prod_{p|n} ( -u1*u3 , -u2*u3 )_p ,
    which avoids rationals.  For ODD n and a genuine natural solution BL Thm 1.2
    guarantees the result is -1.
    """
    x, y, z = sol
    prod = 1
    for p in prime_divisors(Integer(n)):
        prod *= hilbert_symbol(-x * z, -y * z, p)
    return prod


def null_check_thm12(n):
    """Return (num_solutions, all_satisfy_thm12) for ODD n."""
    assert Integer(n) % 2 == 1, "Thm 1.2 identity as stated is for odd n"
    sols = esc_solutions(n)
    ok = all(verify_exact(n, s) for s in sols)
    thm = all(thm12_product(n, s) == -1 for s in sols) if sols else True
    return len(sols), (ok and thm)


# --------------------------------------------------------------------------
# 3.  Local images and smooth local points in U_n(Z/ell^k)
# --------------------------------------------------------------------------
def _s3_orbit(t):
    x, y, z = t
    return {(x, y, z), (x, z, y), (y, x, z), (y, z, x), (z, x, y), (z, y, x)}


def local_image(n, sols, ell, k):
    r"""
    Image in U_n(Z/ell^k) of the FULL S_3-orbit of the global solution set.
    Returns a dict {point : multiplicity}.
    """
    m = Integer(ell) ** k
    hist = {}
    for s in sols:
        for o in _s3_orbit(s):
            pt = tuple(int(c % m) for c in o)
            hist[pt] = hist.get(pt, 0) + 1
    return hist


def smooth_local_points(n, ell, k):
    r"""
    Brute-force enumerate U_n(Z/ell^k) = { (x,y,z) : 4xyz = n(xy+yz+zx) mod ell^k },
    and return the subset that is SMOOTH mod ell, i.e. the gradient of
        F = 4xyz - n(xy+yz+zx)
    is nonzero modulo ell.  dF/dx = 4yz - n(y+z), etc.
    Cost is (ell^k)^3 -- keep ell^k small (<= 25) for p up to ~10^6 panels.
    """
    n = Integer(n)
    m = Integer(ell) ** k
    R = range(int(m))
    pts = []
    for x in R:
        for y in R:
            for z in R:
                if (4 * x * y * z - n * (x * y + y * z + z * x)) % m == 0:
                    dx = (4 * y * z - n * (y + z)) % ell
                    dy = (4 * x * z - n * (x + z)) % ell
                    dz = (4 * x * y - n * (x + y)) % ell
                    if dx != 0 or dy != 0 or dz != 0:
                        pts.append((x, y, z))
    return set(pts)


def algebraically_allowed(n, ell, k):
    r"""
    TODO(review):  the algebraically-ALLOWED local set = smooth points of
    U_n(Z/ell^k) intersected with the Brauer constraint of BL Thm 1.2 localized at
    the ell-adic component.  Filling this requires the explicit quaternion algebra
    class A of BL section 4 and its local invariant inv_ell(A(x)) in (1/2)Z/Z; a
    local point is allowed iff it extends to an adelic point whose invariants sum to
    zero given the forced value at the places p | n.

    Until A is plugged in, we return the full smooth set and let `analyze` report
    that it is comparing against the smooth set (a superset of the true allowed set).
    """
    return smooth_local_points(n, ell, k), False  # (set, brauer_restricted?)


# --------------------------------------------------------------------------
# 4.  Analysis harness: per-class equidistribution / deficiency with error bars
# --------------------------------------------------------------------------
HARD_CLASSES = [1, 121, 169, 289, 361, 529]   # squares coprime to 840 (Mordell)
CONTROL_CLASS = 11                             # an "easy" class mod 840 (control)
MODULUS_840 = 840


def _wilson(k, N, z=1.96):
    """Wilson score interval for a proportion k/N."""
    if N == 0:
        return (0.0, 0.0)
    RF = RealField(53)
    p = RF(k) / RF(N)
    zz = RF(z)
    denom = 1 + zz * zz / N
    centre = (p + zz * zz / (2 * N)) / denom
    half = (zz / denom) * ((p * (1 - p) / N + zz * zz / (4 * N * N)).sqrt())
    return (float(centre - half), float(centre + half))


def analyze(class_mod840, pmax, panel, pmin=5):
    r"""
    For every prime p <= pmax with p % 840 == class_mod840 (and p not equal to the
    panel primes), enumerate solutions, run the Thm-1.2 null-check, and for each
    (ell,k) in `panel` accumulate how the empirical local image covers the
    algebraically-allowed set.  Returns a per-(ell,k) summary dict.

    `panel` is a list of (ell, k) pairs, e.g. [(2,2),(2,3),(3,1),(3,2),(5,1)].
    """
    report = {}
    for (ell, k) in panel:
        report[(ell, k)] = {
            "allowed_size_by_p": {},
            "hit_size_by_p": {},
            "brauer_restricted": None,
            "null_check_failures": [],
        }
    for p in primes(pmin, pmax + 1):
        if p % MODULUS_840 != class_mod840:
            continue
        sols = esc_solutions(p)
        if not all(verify_exact(p, s) for s in sols):
            for key in report:
                report[key]["null_check_failures"].append((int(p), "exact"))
            continue
        if p % 2 == 1 and not all(thm12_product(p, s) == -1 for s in sols):
            for key in report:
                report[key]["null_check_failures"].append((int(p), "thm12"))
        for (ell, k) in panel:
            if p == ell:
                continue
            allowed, restricted = algebraically_allowed(p, ell, k)
            report[(ell, k)]["brauer_restricted"] = restricted
            img = set(local_image(p, sols, ell, k).keys())
            hit = img & allowed
            report[(ell, k)]["allowed_size_by_p"][int(p)] = len(allowed)
            report[(ell, k)]["hit_size_by_p"][int(p)] = len(hit)
    summary = {}
    for (ell, k), rep in report.items():
        tot_allowed = sum(rep["allowed_size_by_p"].values())
        tot_hit = sum(rep["hit_size_by_p"].values())
        lo, hi = _wilson(tot_hit, tot_allowed)
        summary[(ell, k)] = {
            "num_primes": len(rep["allowed_size_by_p"]),
            "coverage": (float(tot_hit) / tot_allowed) if tot_allowed else None,
            "wilson95": (lo, hi),
            "brauer_restricted": rep["brauer_restricted"],
            "null_check_failures": rep["null_check_failures"],
        }
    return summary


# --------------------------------------------------------------------------
# 5.  Self-tests (run when executed directly)
# --------------------------------------------------------------------------
def _selftests():
    # (a) known ESC solution: 4/5 = 1/2 + 1/4 + 1/20 -> (2,4,20)
    s5 = esc_solutions(5)
    assert (2, 4, 20) in s5, s5
    for s in s5:
        assert verify_exact(5, s)
    # (b) Thm 1.2 null-check on a batch of small odd primes
    for p in [5, 7, 11, 13, 101, 1009]:
        npos, ok = null_check_thm12(p)
        assert ok, ("Thm 1.2 null-check FAILED at p=%d (=> enumeration bug)" % p)
        assert npos > 0, p
    # (c) smooth local point brute force runs and is nonempty for a small modulus
    sm = smooth_local_points(5, 2, 2)
    assert len(sm) > 0
    # (d) local image lands inside the solution variety mod ell^k
    sols = esc_solutions(101)
    img = local_image(101, sols, 3, 1)
    m = 3
    for (x, y, z) in img:
        assert (4 * x * y * z - 101 * (x * y + y * z + z * x)) % m == 0
    print("ALL SELF-TESTS PASSED")


if __name__ == "__main__":
    _selftests()
    panel = [(2, 2), (3, 1), (5, 1)]
    print("control class %d:" % CONTROL_CLASS,
          analyze(CONTROL_CLASS, 20000, panel))
    for c in HARD_CLASSES:
        print("hard class %d:" % c, analyze(c, 20000, panel))
