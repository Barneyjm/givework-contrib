"""Inscribed-square polynomial system for Fourier-truncated (trig-polynomial) curves.

gamma(t) = x(t) + i y(t), x,y in span{1, cos kt, sin kt : k<=N}.
Inscribed square (t1,t2,t3,t4):
    (A) gamma1 + gamma3 = gamma2 + gamma4          (shared diagonal midpoint)
    (B) gamma3 - gamma1 = i (gamma4 - gamma2)      (diagonals equal & perpendicular)

Weierstrass u_j = tan(t_j/2): cos t=(1-u^2)/(1+u^2), sin t=2u/(1+u^2).
Each gamma(t_j) becomes R(u_j)/(1+u_j^2)^N with complex-poly R (deg <= 2N).
Clearing denominators in (A),(B) and splitting real/imag => 4 real polynomial
equations in u_1..u_4 (0-dimensional generically). Distinct t_j and non-degenerate
square are enforced by saturation.

AUTHORED WITHOUT EXECUTION. Run it, then cross-check the algebraic real-solution
count against the numerical brute check before trusting any number.

Requires: sympy (numpy optional for the numerical cross-check).
"""
import itertools
import sympy as sp


def gamma_of(t, xc, yc, N):
    """xc, yc: dicts with keys 0 (const), ('c',k), ('s',k). Returns complex sympy expr."""
    x = sp.sympify(xc.get(0, 0))
    y = sp.sympify(yc.get(0, 0))
    for k in range(1, N + 1):
        x += sp.sympify(xc.get(('c', k), 0)) * sp.cos(k * t)
        x += sp.sympify(xc.get(('s', k), 0)) * sp.sin(k * t)
        y += sp.sympify(yc.get(('c', k), 0)) * sp.cos(k * t)
        y += sp.sympify(yc.get(('s', k), 0)) * sp.sin(k * t)
    return x + sp.I * y


def build_system(xc, yc, N, saturate=True):
    """Return (u_symbols, [4 real polynomials], saturation_poly)."""
    ts = sp.symbols('t1 t2 t3 t4', real=True)
    us = sp.symbols('u1 u2 u3 u4', real=True)
    gam = [gamma_of(tj, xc, yc, N) for tj in ts]
    g1, g2, g3, g4 = gam
    E1 = g1 + g3 - g2 - g4
    E2 = (g3 - g1) - sp.I * (g4 - g2)
    # expand multiple angles cos(k t)->poly(cos t, sin t), then Weierstrass-substitute
    sub = {}
    for tj, uj in zip(ts, us):
        sub[sp.cos(tj)] = (1 - uj**2) / (1 + uj**2)
        sub[sp.sin(tj)] = 2 * uj / (1 + uj**2)
    eqs = []
    for E in (E1, E2):
        E = sp.expand_trig(E)
        E = E.subs(sub)
        E = sp.together(sp.expand(E))
        num = sp.numer(sp.cancel(E))          # clear (1+u_j^2)^N denominators
        num = sp.expand(num)
        eqs.append(sp.re(num))
        eqs.append(sp.im(num))
    eqs = [sp.expand(e) for e in eqs]
    sat = sp.prod([us[i] - us[j] for i, j in itertools.combinations(range(4), 2)])
    return us, eqs, sat


def to_msolve(us, eqs, sat=None, sat_var='w', path='system.ms'):
    """Write an msolve input file. If sat given, add w*sat-1=0 to force distinct t_j."""
    vars_ = list(us)
    polys = list(eqs)
    if sat is not None:
        w = sp.Symbol(sat_var, real=True)
        vars_ = vars_ + [w]
        polys = polys + [sp.expand(w * sat - 1)]
    with open(path, 'w') as f:
        f.write(','.join(str(v) for v in vars_) + '\n')
        f.write('0\n')  # characteristic 0
        f.write(',\n'.join(sp.srepr(p) if False else str(p) for p in polys) + '\n')
    return path


def numerical_check(xc, yc, N, tol=1e-7, seed=0):
    """Independent numerical root-finding to cross-check the algebraic count.
    Solves (A),(B) directly in t_1..t_4 from many random starts; returns the list of
    distinct, non-degenerate inscribed squares found (each with side length)."""
    import numpy as np
    from scipy.optimize import fsolve  # optional dependency

    def g(t):
        x = xc.get(0, 0.0) + sum(xc.get(('c', k), 0.0) * np.cos(k * t) +
                                 xc.get(('s', k), 0.0) * np.sin(k * t) for k in range(1, N + 1))
        y = yc.get(0, 0.0) + sum(yc.get(('c', k), 0.0) * np.cos(k * t) +
                                 yc.get(('s', k), 0.0) * np.sin(k * t) for k in range(1, N + 1))
        return x + 1j * y

    def F(T):
        g1, g2, g3, g4 = (g(T[0]), g(T[1]), g(T[2]), g(T[3]))
        eA = g1 + g3 - g2 - g4
        eB = (g3 - g1) - 1j * (g4 - g2)
        return [eA.real, eA.imag, eB.real, eB.imag]

    rng = np.random.default_rng(seed)
    found = []
    for _ in range(4000):
        T0 = rng.uniform(0, 2 * np.pi, 4)
        sol, info, ier, _ = fsolve(F, T0, full_output=True)
        if ier != 1:
            continue
        T = np.mod(sol, 2 * np.pi)
        Ts = np.sort(T)
        if np.min(np.diff(np.r_[Ts, Ts[0] + 2 * np.pi])) < 1e-3:
            continue  # coincident parameters -> degenerate
        side = abs(g(sol[2]) - g(sol[0])) / np.sqrt(2)
        if side < 1e-4:
            continue
        key = tuple(np.round(np.sort(T), 4))
        if all(max(abs(np.array(key) - np.array(k2))) > 1e-2 for k2 in found_keys) if (found_keys := [f[0] for f in found]) else True:
            found.append((key, float(side)))
    return found


if __name__ == '__main__':
    # Demo: ellipse N=1, gamma = a cos t + i b sin t. Known exact side 2ab/sqrt(a^2+b^2).
    a, b = sp.Rational(3, 2), sp.Rational(1, 1)
    xc = {('c', 1): a}
    yc = {('s', 1): b}
    us, eqs, sat = build_system(xc, yc, 1)
    print('Variables:', us)
    for i, e in enumerate(eqs):
        print(f'eq{i} =', e)
    to_msolve(us, eqs, sat, path='ellipse_N1.ms')
    print('exact predicted central-square side =',
          sp.nsimplify(2 * a * b / sp.sqrt(a**2 + b**2)), '=', float(2 * a * b / sp.sqrt(a**2 + b**2)))
    print('wrote ellipse_N1.ms ; solve with:  msolve -f ellipse_N1.ms -o out.txt')
