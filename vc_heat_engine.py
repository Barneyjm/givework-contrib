"""vc_heat_engine.py

Dual symbolic engine for Zhao's Vanishing Conjecture (VC), the statement proven
EQUIVALENT to the Jacobian Conjecture (JC).

VC (quartic case): if P is a homogeneous quartic with Delta^m(P^m)=0 for all m>=1
(equivalently, by Zhao's theorem, P is Hessian-nilpotent), then Delta^m(P^{m+1})=0
for all sufficiently large m.   Delta = sum_i d^2/dx_i^2.

This module computes Delta^m(P^{m+1}) TWO independent ways and reconciles them:

  (i)  DIRECT   : iterated symbolic Laplacian.

  (ii) WICK/HEAT: from  (e^{(t/2)Delta} Q)(x) = E_{y~N(0,I)}[ Q(x + sqrt(t) y) ],
       matching the t^m coefficient gives
           Delta^m Q(x) = 2^m m! * sum_{beta even, |beta|=2m}
                              ( prod_i (beta_i-1)!! / beta! ) d^beta Q(x).
       prod_i (beta_i-1)!! is exactly the number of perfect matchings of the 2m
       derivative slots realizing leg-pattern beta -- Wick's theorem for the
       standard Gaussian.

Both must agree identically.  For any Hessian-nilpotent P, Delta^m(P^m)=0; the
open content of JC is the eventual vanishing of Delta^m(P^{m+1}).

Requires: sympy.

NOTE: This file was written by an agent that could not execute code. Run the
self-tests below to validate before trusting any output.
"""

from math import factorial
import random
import sympy as sp


def make_vars(n):
    return list(sp.symbols(f'x0:{n}'))


def laplacian(expr, vars):
    return sum(sp.diff(expr, v, 2) for v in vars)


def delta_m_direct(Q, vars, m):
    """Method (i): apply Delta m times by direct symbolic differentiation."""
    e = sp.expand(Q)
    for _ in range(m):
        e = sp.expand(laplacian(e, vars))
    return e


def double_factorial(k):
    """(k)!! with the conventions (-1)!! = 0!! = 1."""
    if k <= 0:
        return 1
    r = 1
    while k > 0:
        r *= k
        k -= 2
    return r


def even_multi_indices(n, total):
    """Yield all beta in N^n with every beta_i even and sum(beta) = total."""
    if total % 2 != 0:
        return
    half = total // 2

    def rec(i, rem):
        if i == n - 1:
            yield (rem,)
            return
        for e in range(rem + 1):
            for tail in rec(i + 1, rem - e):
                yield (e,) + tail

    for e in rec(0, half):
        yield tuple(2 * ei for ei in e)


def delta_m_wick(Q, vars, m):
    """Method (ii): Wick/heat-semigroup formula for Delta^m Q."""
    n = len(vars)
    Q = sp.expand(Q)
    coeff0 = sp.Integer(2) ** m * sp.factorial(m)
    result = sp.Integer(0)
    for beta in even_multi_indices(n, 2 * m):
        num, den = 1, 1
        for bi in beta:
            num *= double_factorial(bi - 1)
            den *= factorial(bi)
        d = Q
        for vi, bi in zip(vars, beta):
            if bi:
                d = sp.diff(d, vi, bi)
            if d == 0:
                break
        if d == 0:
            continue
        result += sp.Rational(num, den) * d
    return sp.expand(coeff0 * result)


def reconcile(P, vars, m):
    """Return the (expanded) difference direct - wick for Delta^m(P^{m+1}).
    Must be 0."""
    Q = sp.expand(P ** (m + 1))
    return sp.expand(delta_m_direct(Q, vars, m) - delta_m_wick(Q, vars, m))


def is_hessian_nilpotent(P, vars):
    """Independent nilpotency gate: H = Hessian(P); H is nilpotent iff H^n = 0
    (equivalently char poly = lambda^n). H may have polynomial entries."""
    n = len(vars)
    H = sp.hessian(P, vars)
    Hp = H
    for _ in range(n - 1):
        Hp = sp.expand(Hp * H)
    return Hp == sp.zeros(n, n)


def delta_m_P_m(P, vars, m):
    """Delta^m(P^m): must be identically 0 for every Hessian-nilpotent P (Zhao)."""
    return delta_m_direct(sp.expand(P ** m), vars, m)


def tau(P, vars, K=3, mmax=12):
    """Least M such that Delta^m(P^{m+1}) == 0 for ALL m in [M, M+K].

    Window-based (margin K) -- NOT first-vanishing -- because the sequence
    m -> Delta^m(P^{m+1}) is not known to be monotone. Returns None if no such
    window is found within mmax."""
    zero = {}

    def is_zero(m):
        if m not in zero:
            zero[m] = sp.expand(delta_m_direct(P ** (m + 1), vars, m)) == 0
        return zero[m]

    for M in range(0, mmax - K + 1):
        if all(is_zero(m) for m in range(M, M + K + 1)):
            return M
    return None


def _num_coeffs(expr, vars):
    p = sp.Poly(sp.expand(expr), *vars) if sp.expand(expr) != 0 else None
    if p is None:
        return []
    return [c for c in p.coeffs()]


def monovariant_probe(P, vars, mmax=8):
    """Tabulate several candidate monovariants of m -> Delta^m(P^{m+1}).

    Candidates (test each for genuine monotone decrease to 0 across a battery of
    >=50 HNPs before reporting any as a monovariant):
      - support   : number of distinct monomials
      - l1        : sum of |coefficient|
      - g_energy  : E_gamma[(Delta^m(P^{m+1}))^2]  (Gaussian energy, >= 0)
    """
    rows = []
    for m in range(0, mmax + 1):
        Q = sp.expand(delta_m_direct(P ** (m + 1), vars, m))
        if Q == 0:
            rows.append({'m': m, 'support': 0, 'l1': 0, 'g_energy': 0})
            continue
        coeffs = _num_coeffs(Q, vars)
        support = len(coeffs)
        l1 = sum(sp.Abs(c) for c in coeffs)
        # Gaussian energy via the Wick full-contraction of Q^2:
        # E_gamma[Q^2] = (Delta^{d}(Q^2)) / (2^d d!) with d = deg(Q^2)/2.
        Q2 = sp.expand(Q * Q)
        d = sp.total_degree(Q2, *vars)
        if d % 2 == 0:
            g = delta_m_direct(Q2, vars, d // 2) / (sp.Integer(2) ** (d // 2) * sp.factorial(d // 2))
            g = sp.simplify(g)
        else:
            g = sp.Integer(0)
        rows.append({'m': m, 'support': support, 'l1': sp.simplify(l1), 'g_energy': g})
    return rows


def _random_quartic(vars, seed=0, lo=-3, hi=3):
    random.seed(seed)
    monos = []
    n = len(vars)
    # all degree-4 monomials
    def gen(i, rem, cur):
        if i == n - 1:
            monos.append(cur + (rem,))
            return
        for e in range(rem + 1):
            gen(i + 1, rem - e, cur + (e,))
    gen(0, 4, ())
    P = sp.Integer(0)
    for exps in monos:
        c = random.randint(lo, hi)
        term = sp.Integer(c)
        for v, e in zip(vars, exps):
            term *= v ** e
        P += term
    return sp.expand(P)


def _self_test():
    print('== reconcile Wick vs direct on random (generic, non-HNP) quartics ==')
    for n in (2, 3):
        vars = make_vars(n)
        for seed in range(3):
            P = _random_quartic(vars, seed=seed)
            for m in (1, 2):
                diff = reconcile(P, vars, m)
                ok = diff == 0
                print(f'  n={n} seed={seed} m={m}: reconcile={ok}')
                assert ok, diff

    print('== HNP unit test: P = (x0 + i x1)^4 (Hessian-nilpotent, harmonic) ==')
    vars = make_vars(2)
    P = sp.expand((vars[0] + sp.I * vars[1]) ** 4)
    print('  is_hessian_nilpotent:', is_hessian_nilpotent(P, vars))
    assert is_hessian_nilpotent(P, vars)
    for m in (1, 2, 3):
        z = sp.expand(delta_m_P_m(P, vars, m))
        print(f'  Delta^{m}(P^{m}) == 0 :', z == 0)
        assert z == 0
        z2 = sp.expand(delta_m_direct(P ** (m + 1), vars, m))
        print(f'  Delta^{m}(P^{m+1}) == 0 :', z2 == 0)
    print('  tau(P) =', tau(P, vars))
    print('  monovariant probe:', monovariant_probe(P, vars, mmax=4))
    print('ALL SELF-TESTS PASSED')


if __name__ == '__main__':
    _self_test()
