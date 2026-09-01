"""Guess-and-verify search for a certifying weight w for a family A.

Strategy (constraint generation): the exact feasibility problem 'find a probability weight w
with D(w) <= 0' is a semi-infinite LP (one constraint sum_{B in F}(1-2 w(B)) <= 0 per
union-closed extension F). We approximate it with a growing finite subset of extensions:
  1. start with the constraint set S = {closure(A)};
  2. solve the LP  find w>=0, sum w = 1, s.t. for all F in S: sum_{B in F} 2 w(B) >= |F|
     using a FLOAT solver (scipy.linprog) merely to PROPOSE a candidate w;
  3. rationalize the candidate (Fraction.limit_denominator) to a probability weight w_Q;
  4. call fc_certify.max_extension_surplus(A, w_Q, n) -- the EXACT oracle -- to (a) decide if
     w_Q already certifies (D<=0, DONE, rigorous), or (b) return the worst extension F*,
     which is added to S as a new cut; go to 2.
Feasibility is ONLY ever claimed from the exact Fraction check in step 4; floats are used
solely to guide the search. If scipy is unavailable, a coarse rational grid over w is tried
instead and each grid point is exactly verified.

The author did NOT execute this file. Run it to obtain results.
"""
from fractions import Fraction
try:
    from .fc_certify import max_extension_surplus, union_closure, wset, fs
except ImportError:  # allow running as a script
    from fc_certify import max_extension_surplus, union_closure, wset, fs

from itertools import product


def _try_scipy(A, n, cut_families):
    """Propose a float w satisfying the current cuts; return list-of-floats or None."""
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception:
        return None
    # variables w_0..w_{n-1} >= 0, sum = 1.
    # cut for family F: sum_{B in F} sum_{x in B} 2 w_x >= |F|  ->  -A_ub w <= -b.
    A_ub, b_ub = [], []
    for F in cut_families:
        coeff = [0.0] * n
        for B in F:
            for x in B:
                coeff[x] += 2.0
        A_ub.append([-c for c in coeff])
        b_ub.append(-float(len(F)))
    A_eq = [[1.0] * n]
    b_eq = [1.0]
    res = linprog(c=[0.0] * n, A_ub=A_ub or None, b_ub=b_ub or None,
                  A_eq=A_eq, b_eq=b_eq, bounds=[(0, 1)] * n, method="highs")
    if not res.success:
        return None
    return list(res.x)


def _rationalize(xs, max_den=60):
    q = [Fraction(x).limit_denominator(max_den) for x in xs]
    # clip negatives and renormalize to a probability weight exactly
    q = [max(v, Fraction(0)) for v in q]
    s = sum(q)
    if s == 0:
        q = [Fraction(1, len(q))] * len(q)
        s = Fraction(1)
    q = [v / s for v in q]
    # fix rounding so the sum is exactly 1
    diff = Fraction(1) - sum(q)
    q[0] += diff
    return {i: q[i] for i in range(len(q))}


def search_certificate(A, n, max_iters=40, max_den=60):
    """Return (w_dict, D) if a rigorous rational certificate is found, else (None, best_D)."""
    A0 = union_closure([fs(a) for a in A])
    cuts = [A0]
    best = None
    for _ in range(max_iters):
        xs = _try_scipy(A, n, cuts)
        if xs is None:
            # fallback: coarse rational grid over the simplex (small n only)
            found = _grid_fallback(A, n, max_den=6)
            return found
        w = _rationalize(xs, max_den=max_den)
        D, Fstar = max_extension_surplus(A, w, n)
        if D <= 0:
            return w, D  # RIGOROUS certificate (exact arithmetic)
        if best is None or D < best[1]:
            best = (w, D)
        # add the worst extension as a new cut and iterate
        if Fstar not in cuts:
            cuts.append(Fstar)
        else:
            # stuck on same cut; perturb denominator
            max_den += 12
    return None, (best[1] if best else None)


def _grid_fallback(A, n, max_den=6):
    """Exhaustively try rational weights with denominator max_den over the simplex; exact-verify."""
    parts = range(0, max_den + 1)
    best = None
    for combo in product(parts, repeat=n):
        if sum(combo) != max_den:
            continue
        w = {i: Fraction(combo[i], max_den) for i in range(n)}
        D, _ = max_extension_surplus(A, w, n)
        if D <= 0:
            return w, D
        if best is None or D < best[1]:
            best = (w, D)
    return None, (best[1] if best else None)


if __name__ == "__main__":
    # Search for a certificate for a family with a 2-element member; expect success.
    A = [[0, 1]]
    n = 3
    w, D = search_certificate(A, n)
    print("result:", w, " D=", D)
