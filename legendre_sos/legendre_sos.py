#!/usr/bin/env python3
"""
Moment / sum-of-squares (SoS) infeasibility pipeline for compressed Legendre pairs.

A Legendre pair (LP) of length L is a, b in {+-1}^L with
    PA_a(k) + PA_b(k) = -2   for k = 1..L-1,   PA_x(k) = sum_i x_i x_{i+k mod L}.
Equivalently  |ahat(j)|^2 + |bhat(j)|^2 = 2L+2  for every nonzero frequency j.
For L = 333 this yields a Hadamard matrix of order 668 (smallest unknown order).

This module:
  1. Implements the classical periodic COMPRESSION maps (proved in the writeup)
     sending length-L=d*e sequences to length-d integer sequences preserving the
     flat-spectrum equalities at compatible frequencies.
  2. Builds the compressed real-algebraic feasibility system as polynomial equalities.
  3. Assembles a degree-t moment (Lasserre) relaxation as an SDP (via cvxpy).
  4. If the SDP is infeasible, the dual is rationalized and EXACTLY verified with
     sympy:  -1 = sum_i lambda_i h_i + sigma (sigma SoS), over QQ -- so the result
     never depends on solver floats.
  5. Provides two-sided validation harnesses.

HONESTY: the author could not execute this file. The compression maps and the exact
verifier are believed correct; the SDP builder is structurally complete but untested.
Any 'infeasible' claim is valid ONLY AFTER verify_certificate() returns True on QQ.

Deps: numpy, sympy, cvxpy (+ an SDP solver: SCS ok, MOSEK better).
"""

from itertools import product as iproduct
import numpy as np
import sympy as sp

try:
    import cvxpy as cp
except Exception:  # cvxpy optional for the exact-verify path
    cp = None


# ------------------------------------------------------------------ #
# 1. Compression maps
# ------------------------------------------------------------------ #
def compress(x, d):
    """Periodic compression of length-L x to length d (d | L).
    x^(d)_r = sum_s x_{r+s*d}. Theorem: xhat^(d)(j) = xhat(e*j), e=L/d."""
    L = len(x)
    assert L % d == 0
    e = L // d
    return [int(sum(x[r + s * d] for s in range(e))) for r in range(d)]


def periodic_autocorr(x, k):
    L = len(x)
    return sum(x[i] * x[(i + k) % L] for i in range(L))


def is_legendre_pair(a, b):
    L = len(a)
    return all(periodic_autocorr(a, k) + periodic_autocorr(b, k) == -2
               for k in range(1, L))


def compressed_target_constant(L, d):
    """PA_u(k)+PA_v(k) for the length-d compressed pair, k!=0.  = -2L/d."""
    assert (2 * L) % d == 0
    return -(2 * L) // d


def compressed_norm_constant(L, d):
    """sum u_r^2 + sum v_r^2 = (2 + (2L+2)(d-1))/d."""
    val = 2 + (2 * L + 2) * (d - 1)
    assert val % d == 0
    return val // d


def compressed_alphabet(L, d):
    """Entry values of a compressed coordinate: sums of e=L/d terms of +-1."""
    e = L // d
    return list(range(-e, e + 1, 2))


# ------------------------------------------------------------------ #
# 2. Polynomial feasibility model (compressed)
# ------------------------------------------------------------------ #
def build_polynomial_system(L, d, symmetry=None):
    """Return (variables, equalities) for the compressed length-d system;
    each equality h means h == 0. `symmetry`: r -> orbit representative to fold an
    H-invariant subclass (identifies u_r across an orbit of H <= (Z/dZ)*)."""
    tgt = compressed_target_constant(L, d)
    nrm = compressed_norm_constant(L, d)
    D = compressed_alphabet(L, d)

    rep = {r: (symmetry(r) if symmetry else r) for r in range(d)}
    reps = sorted(set(rep.values()))
    ua = {r: sp.Symbol(f"u{rep[r]}") for r in range(d)}
    va = {r: sp.Symbol(f"v{rep[r]}") for r in range(d)}
    variables = ([sp.Symbol(f"u{r}") for r in reps]
                 + [sp.Symbol(f"v{r}") for r in reps])

    eqs = []
    for r in reps:
        eqs.append(sp.prod([sp.Symbol(f"u{r}") - c for c in D]))
        eqs.append(sp.prod([sp.Symbol(f"v{r}") - c for c in D]))
    for k in range(1, d // 2 + 1):
        expr = sum(ua[i] * ua[(i + k) % d] + va[i] * va[(i + k) % d]
                   for i in range(d))
        eqs.append(sp.expand(expr - tgt))
    eqs.append(sp.expand(sum(ua[r] ** 2 for r in range(d))
                         + sum(va[r] ** 2 for r in range(d)) - nrm))
    eqs.append(sp.expand((sum(ua[r] for r in range(d))) ** 2 - 1))
    eqs.append(sp.expand((sum(va[r] for r in range(d))) ** 2 - 1))
    return variables, [sp.expand(e) for e in eqs]


# ------------------------------------------------------------------ #
# 3. Moment (Lasserre) relaxation, degree t -> SDP
# ------------------------------------------------------------------ #
def monomials_up_to(variables, t):
    n = len(variables)
    return [d for d in iproduct(range(t + 1), repeat=n) if sum(d) <= t]


def _mono_mul(a, b):
    return tuple(x + y for x, y in zip(a, b))


def build_moment_sdp(variables, equalities, t):
    """Degree-2t moment relaxation. Decision var: symmetric moment matrix M over
    degree-<=t monomials, moment-consistent (M[a,b] depends only on a+b), with
    localizing equalities <h*alpha^2>=0 for deg(h)+2deg(alpha)<=2t.
    Returns (problem, y, M) or None if cvxpy missing."""
    if cp is None:
        return None
    mons = monomials_up_to(variables, t)
    N = len(mons)
    all_mon = sorted({_mono_mul(a, b) for a in mons for b in mons})
    y = {m: cp.Variable(name=f"y{i}") for i, m in enumerate(all_mon)}
    zero = tuple(0 for _ in variables)
    M = cp.bmat([[y[_mono_mul(mons[i], mons[j])] for j in range(N)]
                 for i in range(N)])
    cons = [M >> 0, y[zero] == 1]
    for h in equalities:
        pd = sp.Poly(h, *variables).as_dict()
        hdeg = max((sum(e) for e in pd), default=0)
        for alpha in mons:
            if hdeg + 2 * sum(alpha) > 2 * t:
                continue
            expr = 0
            for exps, coeff in pd.items():
                expr = expr + float(coeff) * y[_mono_mul(
                    exps, _mono_mul(alpha, alpha))]
            cons.append(expr == 0)
    return cp.Problem(cp.Minimize(0), cons), y, M


def solve_moment_sdp(variables, equalities, t, solver=None):
    """Solve the relaxation. 'infeasible' is a NECESSARY-condition signal only;
    not a certificate until verify_certificate() confirms the rational identity."""
    built = build_moment_sdp(variables, equalities, t)
    if built is None:
        return {"status": "cvxpy-unavailable"}
    prob, y, M = built
    prob.solve(solver=solver)
    out = {"status": prob.status}
    if prob.status not in ("infeasible", "infeasible_inaccurate"):
        out["moment_matrix"] = None if M.value is None else np.array(M.value)
    return out


# ------------------------------------------------------------------ #
# 4. EXACT rational Positivstellensatz certificate verification
# ------------------------------------------------------------------ #
def verify_certificate(variables, equalities, multipliers, sos_terms, rhs=-1):
    """Exactly verify  sum_i lambda_i h_i + sum_j s_j^2 == rhs over QQ.
    Returns True iff the identity holds (proving the real variety empty)."""
    assert len(multipliers) == len(equalities)
    expr = sum(sp.nsimplify(l) * h for l, h in zip(multipliers, equalities))
    expr += sum(sp.expand(s ** 2) for s in sos_terms)
    return sp.simplify(sp.expand(expr - rhs)) == 0


# ------------------------------------------------------------------ #
# 5. Two-sided validation
# ------------------------------------------------------------------ #
def legendre_symbol_pair(p):
    """POSITIVE control skeleton for prime length p. The real companion b must be
    taken from the published catalog; the placeholder below only fixes a."""
    def leg(i):
        if i % p == 0:
            return 1
        return 1 if pow(i, (p - 1) // 2, p) == 1 else -1
    a = [leg(i) for i in range(p)]
    b = [leg(i) for i in range(p)]  # placeholder companion
    return a, b


def brute_force_compressed_empty(L, d, symmetry=None, cap=10 ** 7):
    """Honestly exhaust a small modeled compressed subclass; report empty/nonempty.
    Only runs when |D|^k <= cap so the enumeration is real, not aspirational."""
    D = compressed_alphabet(L, d)
    tgt = compressed_target_constant(L, d)
    nrm = compressed_norm_constant(L, d)
    rep = {r: (symmetry(r) if symmetry else r) for r in range(d)}
    reps = sorted(set(rep.values()))
    order = {v: i for i, v in enumerate(reps)}
    k = 2 * len(reps)
    if len(D) ** k > cap:
        return {"status": "too-large-to-exhaust", "space": len(D) ** k}
    found = 0
    for assign in iproduct(D, repeat=k):
        u = [assign[order[rep[r]]] for r in range(d)]
        v = [assign[len(reps) + order[rep[r]]] for r in range(d)]
        if sum(x * x for x in u) + sum(x * x for x in v) != nrm:
            continue
        if abs(sum(u)) != 1 or abs(sum(v)) != 1:
            continue
        if all(periodic_autocorr(u, kk) + periodic_autocorr(v, kk) == tgt
               for kk in range(1, d)):
            found += 1
            if found > 3:
                break
    return {"status": "nonempty" if found else "EMPTY", "witnesses": found}


if __name__ == "__main__":
    L, d = 333, 37
    print("compressed PA target :", compressed_target_constant(L, d))  # -18
    print("compressed norm const:", compressed_norm_constant(L, d))    # 650
    print("alphabet             :", compressed_alphabet(L, d))
    vs, eqs = build_polynomial_system(L, d)
    print(f"model: {len(vs)} vars, {len(eqs)} equalities (d={d})")
