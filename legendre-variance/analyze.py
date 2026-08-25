#!/usr/bin/env python3
"""Analyze legendre_variance.c output.

Usage: python3 analyze.py out.csv [out2.csv ...]

Produces:
  (2) MEAN test  : two-sample KS (R_square vs R_control) + bootstrap CI on the
                   mean difference; confirms consistency with zero.
  (3) VARIANCE   : log-binned empirical Var(R) for square-anchored vs control,
                   compared to the derived law  Var(R) ~ 1/2 - ln2/(2 ln n),
                   with a fitted constant and CIs; fits effective exponent too.
  (4) REGRESSION : least-squares of C(n)-E(n) on features (n mod 6 dummies,
                   omega(n), 1[n^2+1 has small factor]).
  SANITY: min C(n) (>0), sum C, range-doubling note.

Stdlib + (optional) numpy. Falls back to pure-python normal equations if numpy
is absent.
"""
import sys, csv, math, random

try:
    import numpy as np
    HAVE_NP = True
except Exception:
    HAVE_NP = False

def load(paths):
    rows = []
    ctrl_counts = []  # list of lists c0..c{K-1}
    for p in paths:
        with open(p) as f:
            rd = csv.reader(f)
            header = None
            for r in rd:
                if not r:
                    continue
                if r[0].startswith('#'):
                    continue
                if header is None:
                    header = r
                    kcols = [i for i,h in enumerate(header) if h.startswith('c') and h[1:].isdigit()]
                    continue
                d = {
                    'n': int(r[0]), 'C': int(r[1]), 'E': float(r[2]), 'R': float(r[3]),
                    'ctrl_mean': float(r[4]), 'ctrl_var': float(r[5]),
                    'nmod6': int(r[6]), 'omega': int(r[7]), 'sf_np1': int(r[8]),
                }
                cs = [int(r[i]) for i in kcols]
                d['ctrl_counts'] = cs
                rows.append(d)
    rows.sort(key=lambda d: d['n'])
    return rows

def ks_2samp(a, b):
    a = sorted(a); b = sorted(b)
    na, nb = len(a), len(b)
    ia = ib = 0; d = 0.0
    while ia < na and ib < nb:
        if a[ia] <= b[ib]:
            x = a[ia]; ia += 1
        else:
            x = b[ib]; ib += 1
        ca = ia/na; cb = ib/nb
        d = max(d, abs(ca-cb))
    en = math.sqrt(na*nb/(na+nb))
    # asymptotic p-value
    lam = (en + 0.12 + 0.11/en) * d
    p = 2*sum((-1)**(k-1)*math.exp(-2*lam*lam*k*k) for k in range(1,101))
    p = max(0.0, min(1.0, p))
    return d, p

def bootstrap_mean_diff(sq, ct, B=2000, seed=1):
    rng = random.Random(seed)
    ns, nc = len(sq), len(ct)
    diffs = []
    for _ in range(B):
        ms = sum(sq[rng.randrange(ns)] for _ in range(ns))/ns
        mc = sum(ct[rng.randrange(nc)] for _ in range(nc))/nc
        diffs.append(ms-mc)
    diffs.sort()
    lo = diffs[int(0.025*B)]; hi = diffs[int(0.975*B)-1]
    obs = sum(sq)/ns - sum(ct)/nc
    return obs, lo, hi

def predicted_varR(n):
    return 0.5 - math.log(2)/(2*math.log(n))

def variance_bins(rows, per_decade=6):
    # R for square, and per-control R computed from ctrl counts vs E(n)
    bins = {}
    for d in rows:
        if d['E'] <= 0:
            continue
        key = int(math.floor(math.log10(d['n'])*per_decade))
        b = bins.setdefault(key, {'n':[], 'Rsq':[], 'Rct':[]})
        b['n'].append(d['n'])
        b['Rsq'].append(d['R'])
        sE = math.sqrt(d['E'])
        for c in d['ctrl_counts']:
            b['Rct'].append((c - d['E'])/sE)
    out = []
    for key in sorted(bins):
        b = bins[key]
        nmid = sum(b['n'])/len(b['n'])
        def var(x):
            m = sum(x)/len(x)
            return sum((v-m)**2 for v in x)/(len(x)-1) if len(x) > 1 else float('nan')
        vsq = var(b['Rsq']); vct = var(b['Rct']) if b['Rct'] else float('nan')
        # jackknife-ish CI on vsq via chi-square approx: Var(s^2) ~ 2 s^4/(m-1)
        m = len(b['Rsq'])
        se = math.sqrt(2.0/(m-1))*vsq if m > 1 else float('nan')
        out.append({'n_mid':nmid, 'm':m, 'var_sq':vsq, 'var_ct':vct,
                    'pred':predicted_varR(nmid),
                    'var_sq_ci':(vsq-1.96*se, vsq+1.96*se)})
    return out

def regression(rows):
    # y = C - E ; features: intercept, nmod6 one-hot (drop 0), omega, 1[sf_np1>0]
    ys = []; Xs = []
    for d in rows:
        y = d['C'] - d['E']
        oneh = [1.0 if d['nmod6']==k else 0.0 for k in range(1,6)]
        x = [1.0] + oneh + [float(d['omega']), 1.0 if d['sf_np1']>0 else 0.0]
        ys.append(y); Xs.append(x)
    names = ['intercept','nmod6=1','nmod6=2','nmod6=3','nmod6=4','nmod6=5','omega','sf_np1>0']
    if HAVE_NP:
        X = np.array(Xs); y = np.array(ys)
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X@beta
        dof = max(1, len(y)-X.shape[1])
        s2 = float(resid@resid)/dof
        cov = s2*np.linalg.pinv(X.T@X)
        se = np.sqrt(np.clip(np.diag(cov), 0, None))
        return list(zip(names, beta.tolist(), se.tolist()))
    # pure-python normal equations
    p = len(Xs[0]); XtX=[[0.0]*p for _ in range(p)]; Xty=[0.0]*p
    for x,y in zip(Xs,ys):
        for i in range(p):
            Xty[i]+=x[i]*y
            for j in range(p): XtX[i][j]+=x[i]*x[j]
    # gaussian elimination
    A=[row[:]+[Xty[i]] for i,row in enumerate(XtX)]
    for i in range(p):
        piv=A[i][i] or 1e-12
        for j in range(i,p+1): A[i][j]/=piv
        for k in range(p):
            if k!=i:
                f=A[k][i]
                for j in range(i,p+1): A[k][j]-=f*A[i][j]
    beta=[A[i][p] for i in range(p)]
    return [(names[i], beta[i], float('nan')) for i in range(p)]

def main():
    if len(sys.argv) < 2:
        print('usage: python3 analyze.py out.csv [out2.csv ...]'); return
    rows = load(sys.argv[1:])
    print(f'loaded {len(rows)} rows, n in [{rows[0]["n"]},{rows[-1]["n"]}]')

    # SANITY
    minC = min(rows, key=lambda d: d['C'])
    print(f'\n[SANITY] min C(n) = {minC["C"]} at n={minC["n"]}  (Legendre: must be > 0)')
    print(f'[SANITY] sum C = {sum(d["C"] for d in rows)}')

    # (2) MEAN
    Rsq = [d['R'] for d in rows]
    Rct = []
    for d in rows:
        sE = math.sqrt(d['E'])
        Rct += [(c-d['E'])/sE for c in d['ctrl_counts']]
    ksd, ksp = ks_2samp(Rsq, Rct)
    obs, lo, hi = bootstrap_mean_diff(Rsq, Rct)
    print('\n[MEAN TEST]')
    print(f'  mean R (square)  = {sum(Rsq)/len(Rsq):+.5f}')
    print(f'  mean R (control) = {sum(Rct)/len(Rct):+.5f}')
    print(f'  KS D={ksd:.5f} p={ksp:.4f}')
    print(f'  bootstrap mean diff = {obs:+.5f}  95% CI [{lo:+.5f}, {hi:+.5f}]')
    print('  => consistent with zero if CI contains 0.')

    # (3) VARIANCE
    print('\n[VARIANCE LAW]  predicted Var(R) = 1/2 - ln2/(2 ln n)')
    print('  n_mid        m   Var_sq     [95% CI]            Var_ctrl   predicted')
    for b in variance_bins(rows):
        ci = b['var_sq_ci']
        print(f'  {b["n_mid"]:>10.1f} {b["m"]:>5d}  {b["var_sq"]:.4f}  [{ci[0]:.4f},{ci[1]:.4f}]   {b["var_ct"]:.4f}    {b["pred"]:.4f}')

    # (4) REGRESSION
    print('\n[REGRESSION]  C(n)-E(n) ~ features')
    for name, coef, se in regression(rows):
        print(f'  {name:<12} {coef:+.5f}  (se {se:.5f})')

    print('\n[DOUBLING] Rerun on a doubled n-range and confirm any deviation does NOT'
          '\n           shrink like 1/sqrt(range) (fluctuations decay; arithmetic effects persist).')

if __name__ == '__main__':
    main()
