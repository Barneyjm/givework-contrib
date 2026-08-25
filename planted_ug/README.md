# Planted Unique Games via the cavity method

Treat random planted Unique Label Cover over Z_k as a statistical-inference model
(equivalently: planted Max-2-Lin(Z_k) with edge noise = **censored labeled SBM / Z_k
synchronization**) and use belief propagation (the cavity method) plus spectral and
SDP baselines to hunt for an **algorithmic hard phase**: a regime where a planted
near-satisfying assignment exists but efficient local algorithms all fail.

## Model
Variables `x_i in Z_k`; each edge carries `x_j - x_i = c_ij (mod k)`. Plant `x*`, set
`c_ij` to the true difference with prob `1-eta`, else uniform (edge noise). Bayes-optimal
edge factor: `a = (1-eta)+eta/k` (consistent), `b = eta/k` (inconsistent).

## Files
- `planted_ug_cavity.py` — BP/cavity fixed point + Bethe free entropy; spectral Z_k-sync
  estimator (top eigenvector of the Hermitian connection matrix, character 1); optional
  cvxpy synchronization SDP; graph ensembles (random d-regular, ER, **non-expanders**:
  hypercube `Z_2^m`, 2D torus, planted two-cluster); overlap-to-planted up to a global
  shift; four sanity gates; brute-force partition function.
- `run_sweep.py` — phase-diagram sweep over `(ensemble, k, eta, degree/size)`, writes
  `phase_diagram.{csv,json}` and (if matplotlib present) BP-overlap heatmaps.

## Run
```
pip install numpy            # cvxpy, matplotlib optional
python planted_ug_cavity.py --sanity      # ACCEPTANCE TEST — run this first
python run_sweep.py --reps 5
python run_sweep.py --sdp                  # add SDP baseline (small n only)
```

## Sanity gates (acceptance)
1. `gate1_eta0_regular_overlap` ~ 1.0 (perfect recovery at eta=0 on tree-like graph).
2. `gate2_abs_err` ~ 1e-6 (Bethe free energy matches brute-force logZ on n=8, k=3).
3. `gate3_bp_overlap_by_eta` crosses ~0 near `eta_c = (1-1/sqrt(d))/2` for Z_2 (d=5):
   the Kesten–Stigum / censored-SBM threshold. **Primary validation gate.**
4. `gate4_overlap_std_over_inits` small (BP fixed point stable across random inits).

## What to look for (the prize)
On expanders (random d-regular, ER) BP is conjecturally information-optimal — **no**
computational-statistical gap; use them only to reproduce known thresholds. Concentrate on
the non-expander families and track how any detection/recovery or algorithmic gap onset
moves with the control parameter (hypercube `m`, torus `L`, two-cluster `c_out`), i.e. with
shrinking spectral gap / rising threshold rank. A clean *"no hard phase on expanders; gap
emerges only as threshold rank grows"* is itself a valuable positive result.

## Status
The author who wrote this did **not** execute it. The math (BP update, Bethe free energy,
thresholds) is derived and hand-checked on trivial cases; all empirical claims require
running the code. Start with `--sanity`.
