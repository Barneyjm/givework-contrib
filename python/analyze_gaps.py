#!/usr/bin/env python3
"""Analyze consecutive-gap checkpoint CSV from segmented_gap_sieve.c.

Computes correctly-normalized R_d(x), ranks anomalies, and hunts a conserved
invariant.  The central soundness fix: the raw Hardy-Littlewood pair count is
NOT the consecutive-gap count.  For d >> log x, pairs over-count consecutive
gaps (a prime almost always lies in the interior).  We therefore predict a
Brent-Wolf consecutive count and EMPIRICALLY CALIBRATE a per-checkpoint
baseline from a basket of generic even d so calibrated R_d ~ 1.  The null is
'R_d stable near its calibrated baseline', not 'raw pair ratio = 1'.

Usage: python3 analyze_gaps.py checkpoints.csv > report.txt
"""
import sys, csv, math
from collections import defaultdict

C2 = 0.6601618158468695  # twin-prime constant

def singular_series(d):
    # S(d) = 2 C_2 * prod_{p|d, p>2} (p-1)/(p-2)
    s = 2.0 * C2
    m = d // 2
    p = 3
    while p * p <= m:
        if m % p == 0:
            s *= (p - 1) / (p - 2)
            while m % p == 0:
                m //= p
        p += 2
    if m > 1 and m > 2:  # remaining odd prime factor > 2
        s *= (m - 1) / (m - 2)
    return s

def load(path):
    data = defaultdict(dict)  # x -> {d: count}
    xs = []
    with open(path) as f:
        r = csv.reader(f)
        header = next(r)
        for row in r:
            if not row or row[0] == 'x':
                continue
            x, d, c = int(row[0]), int(row[1]), int(row[2])
            if not data[x]:
                xs.append(x)
            data[x][d] = c
    xs = sorted(set(xs))
    return xs, data

def predicted_consecutive(d, x):
    """Brent-Wolf-style prediction of the CUMULATIVE consecutive-gap count.
    Base density S(d)*x/(log x)^2 for pairs at distance d, times a crude
    empty-interior suppression exp(-(d - meangap)/meangap) capped at 1.
    The residual model error is removed by empirical calibration below, so
    only the d-shape needs to be roughly right.
    """
    L = math.log(x)
    mean_gap = L
    base = singular_series(d) * x / (L * L)
    excess = max(0.0, (d - mean_gap)) / mean_gap
    supp = math.exp(-excess)
    return base * supp

def main():
    if len(sys.argv) < 2:
        print('usage: analyze_gaps.py checkpoints.csv'); return
    xs, data = load(sys.argv[1])
    ds = sorted({d for x in xs for d in data[x]})
    # use later checkpoints where statistics are large
    good_x = [x for x in xs if x >= 10**7]
    if not good_x:
        good_x = xs

    # raw ratio r_d(x) = C_d(x) / predicted_consecutive(d,x)
    raw = {(d, x): (data[x].get(d, 0) / predicted_consecutive(d, x)
                    if predicted_consecutive(d, x) > 0 else float('nan'))
           for d in ds for x in good_x}

    # basket of 'generic' d for calibration: moderate d, exclude tiny and huge
    basket = [d for d in ds if 6 <= d <= 60]
    # per-checkpoint baseline = median raw over basket
    def median(v):
        v = sorted(v); n = len(v)
        return v[n//2] if n % 2 else 0.5*(v[n//2-1]+v[n//2])
    baseline = {x: median([raw[(d, x)] for d in basket if not math.isnan(raw[(d, x)])])
                for x in good_x}

    # calibrated R_d(x)
    R = {(d, x): (raw[(d, x)] / baseline[x] if baseline[x] else float('nan'))
         for d in ds for x in good_x}

    # SANITY: R_2 should be ~1 across checkpoints (pair == consecutive for d=2)
    r2 = [R[(2, x)] for x in good_x if not math.isnan(R[(2, x)])]
    print('SANITY R_2 mean=%.4f min=%.4f max=%.4f (expect ~1)' %
          (sum(r2)/len(r2), min(r2), max(r2)))
    print('twin(gap2) final count = %d (expect 27412679 at N=1e10)' %
          data[xs[-1]].get(2, -1))

    # bootstrap fluctuation band from robustly-infinite d (the basket): how much
    # does R_d wander across the last third of checkpoints?
    tail = good_x[len(good_x)*2//3:]
    def trend(d):
        vals = [R[(d, x)] for x in tail if not math.isnan(R[(d, x)])]
        return (vals[-1] - vals[0]) if len(vals) >= 2 else 0.0
    band = [trend(d) for d in basket]
    mu = sum(band)/len(band)
    sd = (sum((b-mu)**2 for b in band)/len(band))**0.5 or 1e-9

    # ANOMALY ranking: d whose R_d trends toward 0 beyond the band
    print('\n=== ANOMALY RANKING (R_d trending down beyond band) ===')
    scored = []
    for d in ds:
        t = trend(d)
        z = (t - mu) / sd
        last = R[(d, good_x[-1])]
        scored.append((z, d, t, last))
    for z, d, t, last in sorted(scored)[:15]:
        flag = 'FLAG' if (z < -3 and last < 0.5) else ''
        print('d=%3d  trend=%+.3f  z=%+.2f  R_last=%.3f  %s' % (d, t, z, last, flag))
    print('(FLAG = candidate for disjoint-range recount, NOT a disproof)')

    # INVARIANT HUNT: three functionals across checkpoints
    print('\n=== INVARIANT HUNT ===')
    # (a) variance-weighted sum  W(x) = sum_d w_d R_d,  w_d ~ predicted count
    W = []
    for x in good_x:
        num = den = 0.0
        for d in ds:
            if math.isnan(R[(d, x)]):
                continue
            w = predicted_consecutive(d, x)
            num += w * R[(d, x)]; den += w
        W.append(num/den if den else float('nan'))
    Wm = sum(W)/len(W); Wsd = (sum((w-Wm)**2 for w in W)/len(W))**0.5
    print('(a) weighted-sum W: mean=%.4f cv=%.4f' % (Wm, Wsd/(Wm or 1)))

    # (b) neighbor ratio R_d/R_{d+2}, averaged; report its cv
    ratios = []
    for x in good_x:
        rr = []
        for d in basket:
            a, b = R.get((d, x)), R.get((d+2, x))
            if a and b and not math.isnan(a) and not math.isnan(b) and b != 0:
                rr.append(a/b)
        ratios.append(sum(rr)/len(rr) if rr else float('nan'))
    rm = sum(v for v in ratios if not math.isnan(v))/len(ratios)
    print('(b) mean neighbor ratio: %.4f' % rm)

    # (c) martingale-like increments dR_d(x_k) rescaled by std; a conserved
    # invariant shows |sum of increments| << sqrt(k)*step_std (sub-diffusive)
    print('(c) increment sub-diffusion test (|drift|/random-walk expectation):')
    for d in [2, 6, 30, 210 if 210 in ds else basket[-1]]:
        incs = []
        for i in range(1, len(good_x)):
            a, b = R[(d, good_x[i-1])], R[(d, good_x[i])]
            if not math.isnan(a) and not math.isnan(b):
                incs.append(b - a)
        if len(incs) < 3:
            continue
        step_sd = (sum(v*v for v in incs)/len(incs))**0.5 or 1e-9
        drift = abs(sum(incs))
        rw = step_sd * math.sqrt(len(incs))
        print('   d=%3d  |drift|=%.3f  RW_expect=%.3f  ratio=%.3f %s' %
              (d, drift, rw, drift/rw,
               '<- conserved' if drift/rw < 0.5 else ''))
    print('\nInterpretation: a functional whose cv or drift/RW ratio is far below')
    print('the i.i.d. expectation is the conserved-invariant candidate.')

if __name__ == '__main__':
    main()
