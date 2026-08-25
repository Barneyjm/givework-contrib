# Murmuration kernel as an interpretable Sato-Tate tilt

## Idea

Model murmuration not as separate from Sato-Tate but as the **n=1 rung of a
Chebyshev ladder** of the Sato-Tate measure.

For a non-CM `E/Q`, write `a_p = 2 sqrt(p) cos(theta_p)`, so `t := cos theta =
a_p/(2 sqrt p)` and `a_p/sqrt p = 2 cos theta`. Over the fiber `x = p/N` define
the **eps-weighted signed family measure**

```
nu_x = E_fiber[ eps_E * delta_{theta_{E,p}} ],   eps_E = global root number
```

and let `W(theta,x) = d nu_x / d mu_ST`, where `dmu_ST = (2/pi) sin^2 theta
dtheta` is the Sato-Tate measure on `[0,pi]`.

## Why this is the right basis (fit-free, identifiable)

The second-kind Chebyshev polynomials `U_n(cos t) = sin((n+1)t)/sin t` are
**orthonormal for `mu_ST`**:

```
int_0^pi U_m(cos t) U_n(cos t) dmu_ST = delta_mn
```

(because `int_0^pi sin((m+1)t) sin((n+1)t) dt = (pi/2) delta_mn`), and
`2 cos theta = U_1(cos theta)`. Expanding `W` in this basis:

```
W(theta,x) = sum_n c_n(x) U_n(cos theta),
c_n(x)     = <W,U_n>_{mu_ST} = E_fiber[ eps_E * U_n(a_p/(2 sqrt p)) ].
```

Each `c_n(x)` is a **plain eps-weighted binned average** — no inversion, no
black-box fit. And the murmuration function is exactly one rung:

```
M(x) := int (2 cos theta) W dmu_ST = int U_1 W dmu_ST = c_1(x).   (EXACT)
```

So `M(x)` identifies **only** the `U_1` mode of `W`; every other theta-mode of
`W` is invisible to `M`. This is the precise form of the soundness caveat that
`W` is not determined by `M`. The interpretable deliverable is therefore not
"a `W` that fits" but the ladder `{c_n(x)}` itself, computed directly.

## Consequences (answers to the task's questions)

- **Residual of `M`:** no theta-mode other than `U_1` feeds `M`, so the residual
  of `M` relative to a leading fit must be modeled **in x** (Fourier/Chebyshev
  in x), not in theta. The genuine theta-ladder content is the *separate*
  observables `c_2(x), c_3(x), ...` (higher / moment murmurations).
- **Single-curve collapse (leakage test):** for a fixed `E`, the *unweighted*
  `cbar_n(x) = E[U_n|x] -> 0` for `n>=1` by Sato-Tate, with **no** x-dependence.
  Any x-structure from an unweighted single-curve slice is a pipeline bug. All
  murmuration x-structure is forced by the `eps` weighting — the quantitative
  fingerprint of the `a_p`-vs-root-number correlation.
- **Rank parity:** `eps_E = (-1)^rank`, so
  `M(x) = f_even <a_p/sqrt p>_even - f_odd <a_p/sqrt p>_odd`.

## Dataset spec

One CSV, one row per `(curve, prime)`, columns:

| col | meaning |
|-----|---------|
| `label` | LMFDB curve label (isogeny class ok) |
| `N` | conductor |
| `p` | prime (good reduction, `p` not dividing `N`) |
| `ap` | trace of Frobenius `a_p` |
| `eps` | global root number in `{+1,-1}` |
| `rank` | (analytic or Mordell-Weil) rank, for the parity split |

Source: LMFDB elliptic-curve dumps (`ec_curvedata`, `ec_mfhecke`/`ec_aplist`),
or computed via Sage/PARI point counting (Schoof for large `p`). Use a fixed
conductor window `[N0, 2 N0]`, exclude CM curves. Target `~10^4`-`10^5` curves.
Train on `N < split`, hold out `N >= split`.

## Held-out benchmark

`reference_density(x)` is a deliberately **unfilled hook**. Populate it from
Zubrilina (2023), *Murmurations* — her explicit continuous murmuration density
for weight-2 newforms — and unit-test against the sample values in the paper
**before** using it as ground truth. Do not transcribe the formula from memory.

## Running

```
python kernel_ladder.py curves.csv --split <N> --K 4 --xbins 40 --model chirp
```

Prints: Hasse violation count; the single-curve collapse maxima (should be ~0);
held-out RMSE of the fitted leading `M` vs the no-tilt baseline; rank fractions.

**Status:** authored without an interpreter and **not executed**. Reviewable
specification only — run it on real LMFDB data to obtain any numbers.
