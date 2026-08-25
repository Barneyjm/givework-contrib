"""
hnp_toolkit.py -- Hessian-Nilpotent Polynomial (HNP) toolkit for the Jacobian
Conjecture reduction (Bass-Connell-Wright + de Bondt--van den Essen symmetric
reduction).

A homogeneous quartic P in n variables is an HNP iff its Hessian H = Hess(P),
a symmetric matrix whose entries are quadratic forms, is NILPOTENT over Q[x].
For such P the map F = X + grad(P) has Jacobian JF = I + H, which is unipotent,
so det(JF) = 1.  The Jacobian Conjecture predicts every such F is a polynomial
automorphism.  A genuine counterexample -- constant nonzero Jacobian, non-
polynomial inverse -- would live among the NON-triangularizable HNPs, which
first appear at n = 5 (all HNPs are linearly triangularizable for n <= 4,
de Bondt).

This module gives an EXACT-arithmetic (over Q) oracle to (a) build the
coefficient-space nilpotency system, (b) VERIFY a candidate's nilpotency
symbolically (H^n == 0, never merely numerically), (c) filter candidates, and
(d) compute and verify the formal inverse of F order by order, reporting the
\"apparent inverse degree\".  It does NOT itself solve the nilpotency system for
n = 5, 6 -- that expensive search (Groebner / homotopy continuation) is handed
to sandbox chunks; this toolkit is the checker every emitted candidate passes
through.

Requires: sympy.  Pure exact rational arithmetic; no floating point.
"""

from itertools import combinations_with_replacement
import sympy as sp


# ---------------------------------------------------------------------------
# variables, monomials, generic quartic
# ---------------------------------------------------------------------------
def make_vars(n):
    """x1..xn as sympy symbols."""
    return list(sp.symbols(f"x1:{n + 1}"))


def monomials_of_degree(vars, d):
    """All degree-d monomials in `vars` (as sympy expressions)."""
    monos = []
    for combo in combinations_with_replacement(range(len(vars)), d):
        m = sp.Integer(1)
        for i in combo:
            m *= vars[i]
        monos.append(m)
    return monos


def generic_quartic(vars, prefix="c"):
    """P = sum c_alpha x^alpha over all degree-4 monomials.
    Returns (P, coeff_symbols, monomials)."""
    monos = monomials_of_degree(vars, 4)
    coeffs = list(sp.symbols(f"{prefix}0:{len(monos)}"))
    P = sum(c * m for c, m in zip(coeffs, monos))
    return P, coeffs, monos


# ---------------------------------------------------------------------------
# Hessian, gradient, nilpotency
# ---------------------------------------------------------------------------
def hessian(P, vars):
    n = len(vars)
    return sp.Matrix(n, n, lambda i, j: sp.diff(P, vars[i], vars[j]))


def gradient(P, vars):
    return [sp.expand(sp.diff(P, v)) for v in vars]


def nilpotency_conditions(P, vars):
    """Polynomial equations (in the coefficients of P) whose simultaneous
    vanishing is EQUIVALENT to H(P) being nilpotent, obtained from
    trace(H^k) = 0 for k = 1..n (char 0 => all eigenvalues 0 => H nilpotent).

    Each trace is a polynomial in x whose x-coefficients are the equations to
    hand to a solver.  Returns a deduplicated list of nonzero expressions in
    the unknown coefficients of P.
    """
    H = hessian(P, vars)
    n = len(vars)
    conds = set()
    Hk = sp.eye(n)
    for _k in range(1, n + 1):
        Hk = (Hk * H).applyfunc(sp.expand)
        tr = sp.expand(Hk.trace())
        if tr == 0:
            continue
        p = sp.Poly(tr, *vars)
        for c in p.coeffs():
            c = sp.expand(c)
            if c != 0:
                conds.add(c)
    return list(conds)


def verify_nilpotent(P, vars):
    """EXACT symbolic test: is H(P)^n identically 0 over Q[x]?  This is the
    only trustworthy nilpotency check -- numerical vanishing is not enough."""
    H = hessian(P, vars)
    n = len(vars)
    Hn = H
    for _ in range(n - 1):
        Hn = (Hn * H).applyfunc(sp.expand)
    return all(sp.expand(e) == 0 for e in Hn)


# ---------------------------------------------------------------------------
# filters: genuine hardness
# ---------------------------------------------------------------------------
def grad_independent(P, vars):
    """Are the gradient components (cubics) linearly independent over Q (== C
    for rational data)?  If not, a linear change kills a component and the
    example is really lower-dimensional -- discard it."""
    g = gradient(P, vars)
    monos = monomials_of_degree(vars, 3)
    rows = []
    for gi in g:
        pi = sp.Poly(gi, *vars) if gi != 0 else None
        rows.append([pi.coeff_monomial(m) if pi is not None else sp.Integer(0)
                     for m in monos])
    return sp.Matrix(rows).rank() == len(vars)


def triangularizability_note():
    """Deciding linear triangularizability means searching for T in GL_n with
    T^{-1} H(TX) T strictly upper triangular over Q[x].  That is a polynomial
    system in the n^2 entries of T and is left to a dedicated solver subtask.

    A cheap NECESSARY condition (not sufficient): if H is strictly
    triangularizable then it admits a complete flag 0 = V0 < V1 < ... < Vn of
    x-INDEPENDENT subspaces with H(x) V_{i} <= V_{i-1} for all x.  In
    particular the constant-coefficient matrices {H_e := coeff of x_e in H}
    must be SIMULTANEOUSLY strictly triangularizable by one T.  Failure of
    simultaneous triangularizability of {H_e} therefore CERTIFIES non-
    triangularizability; success is inconclusive and must be confirmed by the
    full solver.
    """
    return None


# ---------------------------------------------------------------------------
# formal inverse of F = X + grad(P)
# ---------------------------------------------------------------------------
def _truncate(expr, vars, D):
    """Drop all terms of total degree > D."""
    p = sp.Poly(sp.expand(expr), *vars)
    out = sp.Integer(0)
    for mono, coeff in p.terms():
        if sum(mono) <= D:
            term = coeff
            for i, e in enumerate(mono):
                term *= vars[i] ** e
            out += term
    return sp.expand(out)


def formal_inverse(P, vars, D):
    """Compute G with F(G(X)) = X up to total degree D, where F = X + grad(P)
    and N := grad(P) is homogeneous of degree 3.  Uses the contraction
    G = X - N(G), truncated to degree D at every step (each substitution
    triples the lowest new degree, so this reaches a fixed point in a few
    iterations).  Returns (G, apparent_degree).
    """
    n = len(vars)
    N = gradient(P, vars)
    G = list(vars)
    max_iters = D + 2
    for _ in range(max_iters):
        subs = {vars[i]: G[i] for i in range(n)}
        newG = [_truncate(vars[i] - N[i].xreplace(subs), vars, D)
                for i in range(n)]
        if newG == G:
            break
        G = newG
    deg = 0
    for g in G:
        if g != 0:
            deg = max(deg, sp.Poly(g, *vars).total_degree())
    return G, deg


def verify_inverse(P, vars, G, D):
    """Check F(G(X)) = X up to total degree D, exactly over Q."""
    n = len(vars)
    N = gradient(P, vars)
    subs = {vars[i]: G[i] for i in range(n)}
    for i in range(n):
        comp = _truncate(G[i] + N[i].xreplace(subs), vars, D)
        if sp.expand(comp - vars[i]) != 0:
            return False
    return True


def profile_candidate(P, vars, D=None):
    """Full pipeline for one candidate quartic P.  Returns a dict with the
    nilpotency verdict, the filters, and the inverse-degree profile.  D
    defaults to 2*3^(n-1) (well past the BCW bound 3^(n-1))."""
    n = len(vars)
    if D is None:
        D = 2 * 3 ** (n - 1)
    nil = verify_nilpotent(P, vars)
    rep = {
        "n": n,
        "nilpotent_symbolic": bool(nil),
        "grad_independent": None,
        "apparent_inverse_degree": None,
        "bcw_bound": 3 ** (n - 1),
        "inverse_verified_to_D": None,
        "D": D,
        "flag_exceeds_bcw": None,
    }
    if not nil:
        return rep
    rep["grad_independent"] = bool(grad_independent(P, vars))
    G, deg = formal_inverse(P, vars, D)
    rep["apparent_inverse_degree"] = int(deg)
    rep["inverse_verified_to_D"] = bool(verify_inverse(P, vars, G, D))
    rep["flag_exceeds_bcw"] = bool(deg > 3 ** (n - 1))
    return rep


# ---------------------------------------------------------------------------
# constructor used to build de Bondt-style examples (rank-r \"forms\" quartics)
# ---------------------------------------------------------------------------
def from_forms(A, g, tvars, xvars):
    """Build P(x) = g(u_1,...,u_r) where u_k = sum_i A[i][k] x_i are linear
    forms (A is n x r rational) and g is a quartic in tvars = (t_1,...,t_r).
    Then Hess_x(P) = A * Hess_t(g)(u) * A^T; nilpotency can be arranged by
    choosing A, g so that this product is nilpotent.  This is exactly the
    mechanism behind de Bondt's non-triangularizable dim-5 HNPs.  Returns P as
    a polynomial in xvars.  (Verify the result with verify_nilpotent.)

    NB: a rank-1 rational HNP is impossible -- P=phi(L) gives Hess=phi''*(a a^T)
    with trace phi''*sum(a_i^2) != 0 for rational a != 0 -- so use r >= 2.
    """
    A = sp.Matrix(A)
    u = [sum(A[i, k] * xvars[i] for i in range(len(xvars)))
         for k in range(len(tvars))]
    return sp.expand(g.xreplace({tvars[k]: u[k] for k in range(len(tvars))}))


# ---------------------------------------------------------------------------
# self-test scaffold (run: python hnp_toolkit.py)
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    # Control: n=4 examples must invert with small polynomial degree.
    # Seed candidates (from the solver / literature) go here, then:
    #   x = make_vars(4); print(profile_candidate(P, x))
    # A pass looks like nilpotent_symbolic=True, inverse_verified_to_D=True,
    # flag_exceeds_bcw=False for every n<=4 control.  Any n=5,6 candidate with
    # flag_exceeds_bcw=True (or inverse_verified_to_D=False at D=2*3^(n-1))
    # is a stubborn case to escalate -- re-verify det(JF)=1 and H^n=0 over Q
    # before claiming anything.
    for n in (4, 5, 6):
        x = make_vars(n)
        P, cs, monos = generic_quartic(x)
        conds = nilpotency_conditions(P, x)
        print(f"n={n}: {len(monos)} quartic monomials, "
              f"{len(conds)} nilpotency equations in the coefficients")
