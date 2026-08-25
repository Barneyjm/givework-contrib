"""Invert the explicit formula: from M_n(t) recover the low-zero frequencies gamma_j.

Steps per n:
  1. Restrict to a clean t-window (drop small-X transient).
  2. Form g(t) = e^{t/2} * M_n(t) (remove the common GRH envelope) and detrend (subtract a
     low-order polynomial / smooth to kill the lower-order tail).
  3. Lomb-Scargle-free uniform periodogram of g(t) -> candidate peaks gamma_j.
  4. Nonlinear least squares refine A_j, gamma_j, phi_j on the top K peaks.
  5. GRH probe: also fit M_n(t) = sum A_j e^{-b t} cos(gamma_j t + phi_j) with FREE b; report b
     (expect ~0.5; a clean deviation is evidence bearing on GRH -- flag).
  6. Block-bootstrap over t-subwindows -> error bar on gamma_1.
  7. Self-consistency: reinject fitted params and report residual vs observed M_n.

Requires numpy, scipy.
"""
import argparse
import numpy as np
from scipy.optimize import curve_fit


def detrend(t, g, deg=3):
    c = np.polyfit(t, g, deg)
    return g - np.polyval(c, t)


def periodogram(t, g, gmax=25.0, ng=4000):
    """Uniform-grid periodogram (t is uniform). Return (freqs, power)."""
    dt = t[1] - t[0]
    freqs = np.linspace(0.2, gmax, ng)
    P = np.empty_like(freqs)
    gg = g - g.mean()
    for i, w in enumerate(freqs):
        c = np.cos(w * t); s = np.sin(w * t)
        P[i] = (gg @ c) ** 2 + (gg @ s) ** 2
    return freqs, P / len(t)


def find_peaks(freqs, P, k=3, sep=0.5):
    order = np.argsort(P)[::-1]
    peaks = []
    for idx in order:
        w = freqs[idx]
        if all(abs(w - p) > sep for p in peaks):
            peaks.append(w)
        if len(peaks) >= k:
            break
    return sorted(peaks)


def model_fixed_env(t, *params):
    # params = [A1,g1,phi1, A2,g2,phi2, ...], envelope e^{-t/2}
    out = np.zeros_like(t)
    for i in range(0, len(params), 3):
        A, g, ph = params[i], params[i + 1], params[i + 2]
        out += A * np.exp(-t / 2.0) * np.cos(g * t + ph)
    return out


def model_free_env(t, b, *params):
    out = np.zeros_like(t)
    for i in range(0, len(params), 3):
        A, g, ph = params[i], params[i + 1], params[i + 2]
        out += A * np.exp(-b * t) * np.cos(g * t + ph)
    return out


def fit_one(t, M, k=3, lmfdb=None):
    g = np.exp(t / 2.0) * M
    gd = detrend(t, g)
    freqs, P = periodogram(t, gd, gmax=25.0)
    peaks = find_peaks(freqs, P, k=k)
    # NLS on fixed envelope
    p0 = []
    for w in peaks:
        p0 += [1.0 / abs(complex(0.5, w)), w, 0.0]
    try:
        popt, pcov = curve_fit(model_fixed_env, t, M, p0=p0, maxfev=20000)
        perr = np.sqrt(np.diag(pcov))
    except Exception as e:
        popt, perr = np.array(p0), np.full(len(p0), np.nan)
    gammas = sorted((popt[i + 1], perr[i + 1]) for i in range(0, len(popt), 3))
    # GRH envelope probe
    try:
        popt2, _ = curve_fit(model_free_env, t, M, p0=[0.5] + list(popt), maxfev=20000)
        b = popt2[0]
    except Exception:
        b = float('nan')
    resid = float(np.sqrt(np.mean((M - model_fixed_env(t, *popt)) ** 2)))
    return {'peaks_periodogram': peaks, 'gammas_nls': gammas, 'free_envelope_b': b,
            'residual_rms': resid, 'lmfdb_ref': lmfdb}


def bootstrap_gamma1(t, M, k=3, nboot=40, frac=0.7, seed=0):
    rng = np.random.default_rng(seed)
    n = len(t); m = int(frac * n)
    vals = []
    for _ in range(nboot):
        start = rng.integers(0, n - m)
        sl = slice(start, start + m)
        try:
            r = fit_one(t[sl], M[sl], k=k)
            vals.append(r['gammas_nls'][0][0])
        except Exception:
            pass
    vals = np.array(vals)
    return (float(np.median(vals)), float(np.std(vals))) if len(vals) else (float('nan'), float('nan'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--tmin', type=float, default=None)
    ap.add_argument('--k', type=int, default=3)
    ap.add_argument('--lmfdb-n1', type=float, default=None)
    args = ap.parse_args()
    d = np.load(args.input, allow_pickle=True)
    t = d['t']; M = d['M']
    mask = np.isfinite(M[:, 0])
    if args.tmin is not None:
        mask &= (t >= args.tmin)
    t = t[mask]; M = M[mask]
    ncol = M.shape[1]
    print('n | gamma_1 (+-)      | next gammas            | free-env b | resid_rms')
    for n in range(ncol):
        col = M[:, n]
        if not np.any(col):
            continue
        r = fit_one(t, col, k=args.k, lmfdb=(args.lmfdb_n1 if n == 0 else None))
        g1, e1 = bootstrap_gamma1(t, col, k=args.k)
        nexts = ', '.join('%.3f' % gg for gg, _ in r['gammas_nls'][1:3])
        print('%d | %.4f +- %.4f | %s | %.4f | %.3e'
              % (n + 1, g1, e1, nexts, r['free_envelope_b'], r['residual_rms']))
        if n == 0 and args.lmfdb_n1:
            print('    LMFDB n=1 lowest zero ref: %.4f' % args.lmfdb_n1)


if __name__ == '__main__':
    main()
