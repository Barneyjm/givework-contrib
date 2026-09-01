#!/usr/bin/env python3
"""See module docstring in the task result. Tests whether f(x)=x^2+b x+c prime
production carries a global-invariant signal beyond the Bateman-Horn constant,
with mandatory leakage and overfitting/scale guards. NOT executed by author.
"""
from __future__ import annotations
import argparse, math, random
from dataclasses import dataclass

def sieve_primes(limit):
    if limit < 2: return []
    bs = bytearray([1]) * (limit + 1); bs[0]=bs[1]=0
    for i in range(2, int(limit**0.5)+1):
        if bs[i]: bs[i*i::i] = bytearray(len(bs[i*i::i]))
    return [i for i in range(limit+1) if bs[i]]

def kronecker(a, n):
    if n == 0: return 1 if a in (1,-1) else 0
    r = 1
    if n < 0:
        n = -n
        if a < 0: r = -r
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0: return 0
        if a % 8 in (3,5): r = -r
    a %= n
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0

def tonelli_shanks(a, p):
    a %= p
    if a == 0: return 0
    if p == 2: return a
    if pow(a, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, cc, t, res = s, pow(z, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(cc, 1 << (m-i-1), p)
        res = res*b % p; cc = b*b % p; t = t*cc % p; m = i
    return res

def roots_mod_p(b, c, p):
    if p == 2: return [r for r in (0,1) if (r*r+b*r+c) % 2 == 0]
    D = (b*b-4*c) % p; inv2 = pow(2, p-2, p)
    if D == 0: return [(-b)*inv2 % p]
    sq = tonelli_shanks(D, p)
    if sq is None: return []
    return sorted({((-b+sq)*inv2) % p, ((-b-sq)*inv2) % p})

def fundamental_and_conductor(D):
    if D == 0: return 0, 0
    n = abs(D); sq = 1; i = 2
    while i*i <= n:
        while n % (i*i) == 0: n //= i*i; sq *= i
        i += 1
    k = D // (sq*sq)
    Dfund = k if k % 4 == 1 else 4*k
    cond = int(round(math.sqrt(D/Dfund))) if Dfund != 0 else 0
    return Dfund, cond

def squarefree_kernel(D):
    if D == 0: return 0
    n = abs(D); sq = 1; i = 2
    while i*i <= n:
        while n % (i*i) == 0: n //= i*i; sq *= i
        i += 1
    return D // (sq*sq)

def class_number_imag(D):
    assert D < 0 and D % 4 in (0,1)
    h = 0; a = 1
    while 3*a*a <= -D:
        for b in range(-a + (a+D) % 2, a+1, 2):
            num = b*b - D
            if num % (4*a) != 0: continue
            cc = num // (4*a)
            if cc < a: continue
            if a == cc and b < 0: continue
            if b == -a and a != cc: continue
            h += 1
        a += 1
    return h

def L1_chi(D, terms=200000):
    Dfund, _ = fundamental_and_conductor(D)
    if Dfund == 0: return float('nan')
    s = 0.0
    for n in range(1, terms+1):
        chi = kronecker(Dfund, n)
        if chi: s += chi / n
    return s

def genus_count(D):
    Dfund, _ = fundamental_and_conductor(D)
    if Dfund == 0: return 0
    m = abs(Dfund); t = 0
    if Dfund % 2 == 0: t += 1
    mm = m
    while mm % 2 == 0: mm //= 2
    p = 3
    while p*p <= mm:
        if mm % p == 0:
            t += 1
            while mm % p == 0: mm //= p
        p += 2
    if mm > 1: t += 1
    return 1 << max(0, t-1)

def bateman_horn_constant(b, c, P0, primes):
    C = 1.0
    for p in primes:
        if p > P0: break
        w = len(roots_mod_p(b, c, p))
        C *= (1 - w/p) / (1 - 1/p)
    return C

def li_deg2(N):
    if N <= 2: return 0.0
    steps = 20000; lo, hi = 2.0, float(N); h = (hi-lo)/steps
    g = lambda t: 1.0/(2.0*math.log(t))
    s = g(lo)+g(hi)
    for i in range(1, steps): s += (4 if i % 2 else 2)*g(lo+i*h)
    return s*h/3.0

def count_primes_poly(b, c, N, small_primes):
    vmax = N*N + b*N + c
    limit = int(math.isqrt(max(2, vmax))) + 1
    alive = bytearray([1]) * (N+1); alive[0] = 0
    for p in small_primes:
        if p > limit: break
        for r in roots_mod_p(b, c, p):
            start = r if r >= 1 else r + p
            if start == 0: start = p
            for n in range(start, N+1, p):
                v = n*n + b*n + c
                if v != p: alive[n] = 0
    cnt = 0
    for n in range(1, N+1):
        if alive[n]:
            v = n*n + b*n + c
            if v > 1: cnt += 1
    return cnt

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def admissible(b, c):
    return not (b % 2 == 1 and c % 2 == 0)

@dataclass
class Row:
    b: int; c: int; D: int

def build_grid(bmax=100, cmax=100):
    return [Row(b, c, b*b-4*c) for b in range(-bmax, bmax+1)
            for c in range(-cmax, cmax+1) if admissible(b, c)]

def features_for(r, P0, primes, small_ks=(3,5,7,11,13)):
    D = r.D; Dfund, cond = fundamental_and_conductor(D)
    feat = {"b": r.b, "c": r.c, "D": D,
            "signD": (1 if D>0 else (-1 if D<0 else 0)),
            "Dfund": Dfund, "conductor": cond, "sqfree_kernel": squarefree_kernel(D),
            "C": bateman_horn_constant(r.b, r.c, P0, primes),
            "L1": L1_chi(D) if D != 0 else float('nan'),
            "genus": genus_count(D),
            "h": class_number_imag(D) if D < 0 else float('nan')}
    for k in small_ks: feat[f"kron_{k}"] = kronecker(D, k)
    return feat

def build_table(rows, Ns, P0, primes, subsample_for_bigN=None, seed=0):
    rng = random.Random(seed)
    li = {N: li_deg2(N) for N in Ns}
    table = []; subset = {}
    for N in Ns:
        k = (subsample_for_bigN or {}).get(N)
        subset[N] = set(rng.sample(range(len(rows)), k)) if k else None
    for i, r in enumerate(rows):
        rec = dict(features_for(r, P0, primes)); C = rec["C"]
        for N in Ns:
            if subset[N] is not None and i not in subset[N]: continue
            Y = count_primes_poly(r.b, r.c, N, primes); P = C*li[N]
            rec[f"Y_{N}"] = Y; rec[f"P_{N}"] = P
            rec[f"r_{N}"] = (Y/P - 1.0) if P > 0 else float('nan')
        table.append(rec)
    return table

def analyze(df, N, seed=0):
    import numpy as np
    from sklearn.ensemble import HistGradientBoostingRegressor
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import r2_score
    col = f"r_{N}"; d = df[df[col].notna()].copy()
    base = ["C"]; glob = ["h", "L1", "genus", "signD", "conductor"]
    tr, te = train_test_split(d, test_size=0.3, random_state=seed)
    def fit_score(cols, train=tr, test=te):
        m = HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05,
                                          max_iter=400, random_state=seed)
        m.fit(np.nan_to_num(train[cols].to_numpy(float)), train[col].to_numpy(float))
        return r2_score(test[col].to_numpy(float),
                        m.predict(np.nan_to_num(test[cols].to_numpy(float))))
    r2_base = fit_score(base); r2_full = fit_score(base+glob)
    def partial_corr(x, y, z):
        x, y, z = (np.asarray(v, float) for v in (x, y, z))
        mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
        x, y, z = x[mask], y[mask], z[mask]
        def resid(a, b):
            A = np.vstack([b, np.ones_like(b)]).T
            coef, *_ = np.linalg.lstsq(A, a, rcond=None); return a - A@coef
        return float(np.corrcoef(resid(x, z), resid(y, z))[0, 1])
    pcorr_h = partial_corr(d["h"], d[col], d["C"])
    perm = d.copy(); rngp = np.random.default_rng(seed)
    perm[col] = rngp.permutation(perm[col].to_numpy())
    trp, tep = train_test_split(perm, test_size=0.3, random_state=seed)
    incr_perm = fit_score(base+glob, trp, tep) - fit_score(base, trp, tep)
    return {"N": N, "n_rows": len(d), "r2_base_C": r2_base, "r2_full": r2_full,
            "incremental_R2_global_after_C": r2_full - r2_base,
            "partial_corr_h_given_C": pcorr_h,
            "incremental_R2_under_permutation": incr_perm,
            "std_r": float(np.nanstd(d[col].to_numpy(float))),
            "predicted_noise_std": math.sqrt(math.log(N)/N)}

def sanity_bh_x2p1(primes): return bateman_horn_constant(0, 1, 200000, primes)
def sanity_recount(b, c, lo, hi):
    return sum(1 for n in range(lo, hi+1) if is_prime(n*n+b*n+c))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bmax", type=int, default=100)
    ap.add_argument("--cmax", type=int, default=100)
    ap.add_argument("--P0", type=int, default=100000)
    ap.add_argument("--Ns", type=int, nargs="+", default=[100000, 1000000])
    ap.add_argument("--bigN", type=int, default=10000000)
    ap.add_argument("--bigN_sample", type=int, default=400)
    ap.add_argument("--out", default="table.csv")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    primes = sieve_primes(max(args.P0, int(math.isqrt(args.bigN)*3200)+10))
    print("sanity C(x^2+1) =", sanity_bh_x2p1(primes), " target ~1.3728")
    print("sanity recount n^2+1 primes n=1..2000 =", sanity_recount(0, 1, 1, 2000))
    rows = build_grid(args.bmax, args.cmax)
    print("admissible polynomials:", len(rows))
    Ns = list(args.Ns) + [args.bigN]
    table = build_table(rows, Ns, args.P0, primes,
                        subsample_for_bigN={args.bigN: args.bigN_sample}, seed=args.seed)
    try:
        import pandas as pd
        df = pd.DataFrame(table); df.to_csv(args.out, index=False)
        for N in Ns:
            if f"r_{N}" in df: print(analyze(df, N, seed=args.seed))
    except ImportError:
        import csv
        keys = sorted({k for row in table for k in row})
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
            for row in table: w.writerow(row)
        print("pandas/sklearn missing; wrote raw table only:", args.out)

if __name__ == "__main__":
    main()
