"""
murmuration_kernel/kernel_ladder.py

Interpretable murmuration kernel via the Sato-Tate Chebyshev ladder.

CORE IDENTITY (proof in README.md)
----------------------------------
Over the fiber x = p/N define the eps-weighted signed family measure
    nu_x = E_fiber[ eps_E * delta_{theta_{E,p}} ]
and let W = d nu_x / d mu_ST, with the Sato-Tate measure
    dmu_ST = (2/pi) sin^2(theta) dtheta   on [0, pi].
The second-kind Chebyshev polynomials  U_n(cos t) = sin((n+1)t)/sin t  are
ORTHONORMAL for mu_ST, and 2 cos theta = U_1(cos theta).  Hence
    W(theta, x) = sum_n c_n(x) U_n(cos theta),
    c_n(x) = < W, U_n >_{mu_ST} = E_fiber[ eps_E * U_n(cos theta_{E,p}) ],
and, because <U_1, U_n> = delta_{1n},
    M(x) := integral (2 cos theta) W(theta,x) dmu_ST(theta) = c_1(x)   EXACTLY.

So the murmuration function M(x) IS the n=1 rung of a Chebyshev ladder, and it
sees ONLY that rung. Every c_n(x) is a PLAIN eps-weighted binned average of a
polynomial in a_p/(2 sqrt(p)); the ladder needs no inversion and no black-box
fit. Higher rungs c_2, c_3, ... are SEPARATE observables (moment murmurations),
not the residual of M -- the residual of M must be modeled in x, not in theta.

IMPORTANT: this file was authored in an environment with no interpreter and has
NOT been executed. It is a reviewable specification meant to run on an LMFDB
dump (see README.md). Treat all numbers it would print as pending, not proved.
"""
from __future__ import annotations

import argparse
import numpy as np

try:
    import pandas as pd
except Exception:  # pandas optional; CSV loader falls back to numpy
    pd = None


# --------------------------------------------------------------------------- #
# Chebyshev-2 basis (orthonormal for the Sato-Tate measure)
# --------------------------------------------------------------------------- #
def cheb_U(K: int, t: np.ndarray) -> np.ndarray:
    """Return array shape (K+1, len(t)) with rows U_0..U_K evaluated at cos=t.

    Recurrence: U_0 = 1, U_1 = 2t, U_{k+1} = 2 t U_k - U_{k-1}.
    """
    t = np.asarray(t, dtype=float)
    out = np.empty((K + 1, t.size), dtype=float)
    out[0] = 1.0
    if K >= 1:
        out[1] = 2.0 * t
    for k in range(1, K):
        out[k + 1] = 2.0 * t * out[k] - out[k - 1]
    return out


# --------------------------------------------------------------------------- #
# Data model
# --------------------------------------------------------------------------- #
REQUIRED_COLUMNS = ("label", "N", "p", "ap", "eps", "rank")


def load_dataset(path: str):
    """Load a curves table. Expected columns: label, N, p, ap, eps, rank.

    One row per (curve, prime). eps in {+1,-1} is the GLOBAL root number.
    Returns a dict of numpy arrays plus derived t = a_p/(2 sqrt p), x = p/N.
    """
    if pd is not None:
        df = pd.read_csv(path)
        cols = {c: df[c].to_numpy() for c in REQUIRED_COLUMNS}
    else:
        raw = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
        cols = {c: np.asarray(raw[c]) for c in REQUIRED_COLUMNS}
    N = cols["N"].astype(float)
    p = cols["p"].astype(float)
    ap = cols["ap"].astype(float)
    t = ap / (2.0 * np.sqrt(p))          # = cos theta in [-1, 1]
    x = p / N                            # murmuration variable
    return {
        "label": np.asarray(cols["label"]),
        "N": N, "p": p, "ap": ap,
        "eps": cols["eps"].astype(float),
        "rank": cols["rank"].astype(float),
        "t": t, "x": x,
    }


# --------------------------------------------------------------------------- #
# Sanity checks
# --------------------------------------------------------------------------- #
def check_hasse(d, tol=1e-9):
    """Hasse bound |a_p| <= 2 sqrt(p)  <=>  |t| <= 1."""
    bad = np.abs(d["t"]) > 1.0 + tol
    n_bad = int(bad.sum())
    return {"n_violations": n_bad, "max_abs_t": float(np.max(np.abs(d["t"])))}


def check_single_curve_collapse(d, label, K=4, xbins=24):
    """Sato-Tate collapse test.

    For ONE fixed curve, the UNWEIGHTED conditional ladder
        cbar_n(x) = E[ U_n(cos theta) | x ]
    must -> 0 for n>=1 with NO x-dependence (Sato-Tate). If it shows real
    x-structure, the pipeline is leaking family/eps information -> BUG.
    Returns per-n the max |cbar_n(x)| over x-bins (should be ~ sampling noise).
    """
    mask = d["label"] == label
    xx, tt = d["x"][mask], d["t"][mask]
    edges = np.linspace(xx.min(), xx.max(), xbins + 1)
    idx = np.clip(np.digitize(xx, edges) - 1, 0, xbins - 1)
    U = cheb_U(K, tt)
    out = {}
    for n in range(1, K + 1):
        per_bin = np.array([U[n][idx == b].mean() if np.any(idx == b) else 0.0
                            for b in range(xbins)])
        out[f"max_abs_cbar_{n}"] = float(np.max(np.abs(per_bin)))
    return out


# --------------------------------------------------------------------------- #
# The Chebyshev ladder c_n(x) = E_fiber[ eps * U_n(cos theta) ]
# --------------------------------------------------------------------------- #
def compute_ladder(d, K=4, xbins=40, xrange=None, n_boot=200, seed=0):
    """Return x-bin centers and the eps-weighted ladder c_0..c_K with bootstrap CIs.

    c_1(x) is exactly the murmuration function M(x).
    """
    x, t, eps = d["x"], d["t"], d["eps"]
    lo, hi = (x.min(), x.max()) if xrange is None else xrange
    m = (x >= lo) & (x <= hi)
    x, t, eps = x[m], t[m], eps[m]
    edges = np.linspace(lo, hi, xbins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    idx = np.clip(np.digitize(x, edges) - 1, 0, xbins - 1)
    U = cheb_U(K, t)                      # (K+1, Npts)
    weighted = eps[None, :] * U          # eps * U_n

    c = np.zeros((K + 1, xbins))
    counts = np.zeros(xbins, dtype=int)
    for b in range(xbins):
        sel = idx == b
        counts[b] = int(sel.sum())
        if counts[b]:
            c[:, b] = weighted[:, sel].mean(axis=1)

    # bootstrap over (curve,prime) rows within each bin
    rng = np.random.default_rng(seed)
    boot = np.zeros((n_boot, K + 1, xbins))
    for b in range(xbins):
        sel = np.flatnonzero(idx == b)
        if sel.size == 0:
            continue
        for it in range(n_boot):
            s = rng.choice(sel, size=sel.size, replace=True)
            boot[it, :, b] = weighted[:, s].mean(axis=1)
    lo_ci = np.percentile(boot, 2.5, axis=0) if n_boot else c
    hi_ci = np.percentile(boot, 97.5, axis=0) if n_boot else c
    return {"x": centers, "counts": counts, "c": c, "ci_lo": lo_ci, "ci_hi": hi_ci}


def rank_parity_decomposition(d, xbins=40, xrange=None):
    """M(x) = f_even * <a/sqrt p>_even  -  f_odd * <a/sqrt p>_odd, since eps=(-1)^rank.

    Returns the two unsigned first-moment curves and the population fractions.
    """
    even = (d["rank"].astype(int) % 2 == 0)
    parts = {}
    for name, mask in (("even", even), ("odd", ~even)):
        sub = {k: (v[mask] if isinstance(v, np.ndarray) and v.shape == d["x"].shape else v)
               for k, v in d.items()}
        sub["eps"] = np.ones_like(sub["x"])            # unsigned first moment
        parts[name] = compute_ladder(sub, K=1, xbins=xbins, xrange=xrange, n_boot=0)
    parts["frac_even"] = float(even.mean())
    parts["frac_odd"] = float((~even).mean())
    return parts


# --------------------------------------------------------------------------- #
# Leading-term closed form for M(x) = c_1(x)
# --------------------------------------------------------------------------- #
def fit_leading_form(x, M, model="chirp"):
    """Fit a LOW-COMPLEXITY closed form to M(x). Candidate ansaetze (seeds for
    symbolic regression / PySR); the winner is chosen by held-out error, NOT here.

      'chirp'   : A * x**(-a) * sin(w*sqrt(x) + phi)      (increasing frequency)
      'fourier' : sum_{k<=K} [a_k cos(2 pi k x) + b_k sin(2 pi k x)]
    Returns (predict_fn, params). Requires scipy for 'chirp'.
    """
    x = np.asarray(x, float); M = np.asarray(M, float)
    if model == "chirp":
        from scipy.optimize import curve_fit
        def f(x, A, a, w, phi):
            return A * np.power(np.clip(x, 1e-9, None), -a) * np.sin(w * np.sqrt(x) + phi)
        p0 = [1.0, 0.5, 10.0, 0.0]
        popt, _ = curve_fit(f, x, M, p0=p0, maxfev=20000)
        return (lambda xx, p=popt: f(np.asarray(xx, float), *p)), popt
    if model == "fourier":
        K = 6
        cols = [np.ones_like(x)]
        for k in range(1, K + 1):
            cols += [np.cos(2 * np.pi * k * x), np.sin(2 * np.pi * k * x)]
        A = np.stack(cols, axis=1)
        coef, *_ = np.linalg.lstsq(A, M, rcond=None)
        def pred(xx, coef=coef, K=K):
            xx = np.asarray(xx, float)
            c = [np.ones_like(xx)]
            for k in range(1, K + 1):
                c += [np.cos(2 * np.pi * k * xx), np.sin(2 * np.pi * k * xx)]
            return np.stack(c, 1) @ coef
        return pred, coef
    raise ValueError(model)


def reference_density(x):
    """Zubrilina (2023) murmuration density benchmark. INTENTIONALLY unfilled.

    Do NOT transcribe her formula from memory. Populate from her published
    formula / table and unit-test against the sample values in her paper before
    using it as the held-out ground truth. Raising keeps the pipeline honest.
    """
    raise NotImplementedError(
        "Load Zubrilina's murmuration density from the paper; see README hook.")


def heldout_report(train, test, K=4, xbins=40, model="chirp"):
    """Fit leading M on TRAIN conductor range, evaluate on held-out TEST range.

    Baseline = no-tilt (M == 0, i.e. c_1 with eps removed). PROGRESS is defined
    as beating that baseline's RMSE on the held-out range.
    """
    L_tr = compute_ladder(train, K=K, xbins=xbins, n_boot=0)
    L_te = compute_ladder(test, K=K, xbins=xbins, n_boot=0)
    pred, params = fit_leading_form(L_tr["x"], L_tr["c"][1], model=model)
    m_pred = pred(L_te["x"]); m_true = L_te["c"][1]
    rmse_model = float(np.sqrt(np.mean((m_pred - m_true) ** 2)))
    rmse_trivial = float(np.sqrt(np.mean(m_true ** 2)))     # no-tilt baseline
    return {
        "params": np.asarray(params).tolist(),
        "rmse_model_heldout": rmse_model,
        "rmse_trivial_heldout": rmse_trivial,
        "beats_baseline": rmse_model < rmse_trivial,
        "x": L_te["x"].tolist(),
        "M_true": m_true.tolist(),
        "M_pred": m_pred.tolist(),
        "higher_rungs": {f"c{n}": L_te["c"][n].tolist() for n in range(2, K + 1)},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", help="curves table: label,N,p,ap,eps,rank")
    ap.add_argument("--split", type=float, default=None,
                    help="conductor threshold: N<split trains, N>=split held out")
    ap.add_argument("--K", type=int, default=4)
    ap.add_argument("--xbins", type=int, default=40)
    ap.add_argument("--model", default="chirp", choices=["chirp", "fourier"])
    args = ap.parse_args()

    d = load_dataset(args.csv)
    print("[hasse]", check_hasse(d))
    lab0 = d["label"][0]
    print(f"[collapse:{lab0}]", check_single_curve_collapse(d, lab0, K=args.K))

    if args.split is None:
        args.split = float(np.median(d["N"]))
    tr = {k: (v[d["N"] < args.split] if isinstance(v, np.ndarray) and v.shape == d["N"].shape else v)
          for k, v in d.items()}
    te = {k: (v[d["N"] >= args.split] if isinstance(v, np.ndarray) and v.shape == d["N"].shape else v)
          for k, v in d.items()}
    rep = heldout_report(tr, te, K=args.K, xbins=args.xbins, model=args.model)
    print("[heldout] rmse_model=%.4g rmse_trivial=%.4g beats=%s params=%s" % (
        rep["rmse_model_heldout"], rep["rmse_trivial_heldout"],
        rep["beats_baseline"], rep["params"]))
    rp = rank_parity_decomposition(d)
    print("[rank-parity] frac_even=%.3f frac_odd=%.3f" % (rp["frac_even"], rp["frac_odd"]))


if __name__ == "__main__":
    main()
