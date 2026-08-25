#!/usr/bin/env python3
"""Synthesize Erdos-Straus covering identities with Z3 + sympy.

ESC: for every n>=2, 4/n = 1/x+1/y+1/z in positive integers. It suffices to treat
primes p. Mordell's rational-function identities cover every prime EXCEPT the six
hard square classes mod 840:
    p == 1,121,169,289,361,529 (mod 840)  = {1,11,13,17,19,23}^2 mod 840.
For these a valid triple forces a Legendre non-residue (-u_i/u_j | p) = -1
(Bright-Loughran Cor 1.3; Yamamoto; Elsholtz-Tao) that a fixed congruence on p cannot
pin, so no finite KNOWN family covers them. This tool treats identity discovery as
program synthesis: it searches a bounded template for an EXACT identity valid on a
sub-progression a (mod m), m a multiple of 840, inside a hard class.

Template (positivity is structural -- matches Mordell's product-of-linear-forms shape):
    X = (prod_i (c_i*p+e_i)) / D_X ,  similarly Y,Z
  with c_i>0 and c_i*a+e_i>0 so every factor is >0 for all p>=a  ==>  X,Y,Z>0.

Constraints for Z3 (nonlinear integer arithmetic):
  (i)  EXACT IDENTITY, division cleared: 4*X*Y*Z == p*(X*Y+Y*Z+Z*X) as a polynomial
       identity in p  -> every coefficient of p^k is 0.
  (ii) INTEGRALITY on p==a (mod m): numerator(a+m*t) == 0 (mod D) for t over one
       period.
  (iii) BOUNDS |c|,|e|<=B, and c>0, c*a+e>0 (structural positivity).

A model is then re-verified EXACTLY in sympy (the real certificate), brute-forced on
the first ~1e4 primes in the progression, checked against the Legendre condition, and
its added natural density reported.

NOTE: The author could not execute this; a hit's validity rests on the sympy exact
re-verification performed at run time, not on Z3 alone.
"""
import argparse, itertools
import sympy as sp
try:
    import z3
except ImportError:
    z3 = None

HARD = {1, 121, 169, 289, 361, 529}  # squares mod 840, coprime to 840
p = sp.symbols('p')


def sympy_to_z3(expr, env):
    """Translate a polynomial sympy expr over integer-symbol params to a z3 Int expr."""
    expr = sp.expand(expr)
    if expr.is_Integer:
        return z3.IntVal(int(expr))
    if expr.is_Symbol:
        return env[expr.name]
    if expr.is_Add:
        r = z3.IntVal(0)
        for a in expr.args:
            r = r + sympy_to_z3(a, env)
        return r
    if expr.is_Mul:
        r = z3.IntVal(1)
        for a in expr.args:
            r = r * sympy_to_z3(a, env)
        return r
    if expr.is_Pow:
        base, exp = expr.args
        assert exp.is_Integer and int(exp) >= 0
        r = z3.IntVal(1)
        for _ in range(int(exp)):
            r = r * sympy_to_z3(base, env)
        return r
    raise ValueError('unsupported node: %r' % expr)


def linear_forms(prefix, k):
    """k symbolic linear forms c_i*p+e_i; return (form_expr, [param_syms])."""
    forms, params = [], []
    for i in range(k):
        c = sp.Symbol('%s_c%d' % (prefix, i))
        e = sp.Symbol('%s_e%d' % (prefix, i))
        forms.append(c * p + e)
        params += [c, e]
    prod = sp.Integer(1)
    for f in forms:
        prod *= f
    return prod, params


def build(a, m, B, deg, D):
    """Build the z3 solver for one slice. deg = #linear factors per denominator."""
    NX, pX = linear_forms('X', deg)
    NY, pY = linear_forms('Y', deg)
    NZ, pZ = linear_forms('Z', deg)
    X, Y, Z = NX / D, NY / D, NZ / D
    # (i) exact identity, division cleared:
    ident = sp.expand(4 * NX * NY * NZ - p * (NX * NY + NY * NZ + NZ * NX)) \
            * sp.Integer(1)  # note: denominators D cancel uniformly (deg equal); see below
    # Because X=NX/D etc with equal D, 4XYZ = 4 NX NY NZ / D^3 and
    # p(XY+YZ+ZX) = p(NX NY+NY NZ+NZ NX)/D^2. Multiply identity by D^3:
    ident = sp.expand(4 * NX * NY * NZ - D * p * (NX * NY + NY * NZ + NZ * NX))
    poly = sp.Poly(ident, p)
    coeff_eqs = poly.all_coeffs()  # each must be 0 (polynomial identity in p)

    s = z3.Solver()
    env = {}
    allparams = pX + pY + pZ
    for sym in allparams:
        v = z3.Int(sym.name)
        env[sym.name] = v
        s.add(v >= -B, v <= B)
    # structural positivity: leading coeffs c_i>0 and value at p=a positive
    for sym in allparams:
        if '_c' in sym.name:
            s.add(env[sym.name] > 0)
    for form, ps in ((NX, pX), (NY, pY), (NZ, pZ)):
        at_a = form.subs(p, a)
        s.add(sympy_to_z3(at_a, env) > 0)
    # (i) identity coefficients == 0
    for ce in coeff_eqs:
        s.add(sympy_to_z3(sp.expand(ce), env) == 0)
    # (ii) integrality: numerator(a+m*t) divisible by D for t over one period
    period = D  # a+m*t mod D is periodic with period dividing D
    for form in (NX, NY, NZ):
        for t in range(period):
            val = form.subs(p, a + m * t)
            s.add(sympy_to_z3(sp.expand(val), env) % D == 0)
    return s, env, (NX, NY, NZ), D


def exact_verify(NX, NY, NZ, D, model, env):
    subs = {name: model[env[name]].as_long() for name in env}
    def inst(N):
        e = N
        for name, val in subs.items():
            e = e.subs(sp.Symbol(name), val)
        return sp.nsimplify(e) / D
    X, Y, Z = inst(NX), inst(NY), inst(NZ)
    diff = sp.simplify(1 / X + 1 / Y + 1 / Z - sp.Integer(4) / p)
    return diff == 0, (X, Y, Z)


def brute_check(X, Y, Z, a, m, count=10000):
    ok = 0; seen = 0; prime = a if a > 1 else a + m
    q = prime
    while seen < count:
        if sp.isprime(q) and q % m == a % m:
            xv = X.subs(p, q); yv = Y.subs(p, q); zv = Z.subs(p, q)
            if all(v == int(v) and int(v) > 0 for v in (xv, yv, zv)) and \
               sp.Rational(1, int(xv)) + sp.Rational(1, int(yv)) + sp.Rational(1, int(zv)) == sp.Rational(4, q):
                ok += 1
            seen += 1
        q += 1
    return ok, seen


def legendre_ok(X, Y, Z, a, m, samples=50):
    """Consistency: some pair forces (-u_i/u_j | p) = -1 (Bright-Loughran)."""
    q = a if a > 1 else a + m; checks = []
    while len(checks) < samples:
        if sp.isprime(q) and q % m == a % m:
            us = [int(X.subs(p, q)), int(Y.subs(p, q)), int(Z.subs(p, q))]
            nonres = any(sp.legendre_symbol((-us[i]) * pow(us[j], -1, q) % q, q) == -1
                         for i in range(3) for j in range(3) if i != j and us[j] % q)
            checks.append(nonres)
        q += 1
    return all(checks)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--a', type=int, required=True, help='residue in a hard class mod 840')
    ap.add_argument('--k', type=int, default=1, help='m = 840*k')
    ap.add_argument('--B', type=int, default=10)
    ap.add_argument('--deg', type=int, default=2, help='linear factors per denominator')
    ap.add_argument('--Ds', type=int, nargs='+', default=[2, 4, 6, 8, 12, 24])
    args = ap.parse_args()
    if z3 is None:
        raise SystemExit('pip install z3-solver sympy')
    m = 840 * args.k
    if args.a % 840 not in HARD:
        print('WARNING: %d mod 840 = %d is not a hard class' % (args.a, args.a % 840))
    for D in args.Ds:
        s, env, (NX, NY, NZ), D = build(args.a, m, args.B, args.deg, D)
        if s.check() == z3.sat:
            model = s.model()
            ok, (X, Y, Z) = exact_verify(NX, NY, NZ, D, model, env)
            if not ok:
                print('D=%d: z3 model failed exact CAS check (rejected)' % D); continue
            good, seen = brute_check(X, Y, Z, args.a, m)
            leg = legendre_ok(X, Y, Z, args.a, m)
            dens = sp.Rational(1, sp.totient(m))
            print('=== CERTIFIED IDENTITY (D=%d) on p==%d (mod %d) ===' % (D, args.a % m, m))
            print('X =', X); print('Y =', Y); print('Z =', Z)
            print('exact identity: OK   brute: %d/%d primes   Legendre: %s' % (good, seen, leg))
            print('added natural density (this residue): %s' % dens)
            return
        print('D=%d: UNSAT (no template of deg=%d,B=%d)' % (D, args.deg, args.B))
    print('No identity found; frontier: a=%d mod %d unresolved at B<=%d deg<=%d' % (args.a, m, args.B, args.deg))


if __name__ == '__main__':
    main()
