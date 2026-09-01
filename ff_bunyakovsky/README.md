# ff_bunyakovsky

Exact computation of the function-field Bateman-Horn / Bunyakovsky analog over
`F_q[t]`, used to expose the missing local invariant that makes the naive
prime-density heuristic fail in characteristic p.

## What it computes
For `F in F_q[t][x]` with `deg_x F = m`, and each argument degree `d`:
- `emp`  : # arguments `a` of `deg_t = d` (leading in `F_q^*`, lower coeffs free)
  with `F(a)` irreducible in `F_q[t]` (`polisirreducible`).
- `emp2` : same count via factorization degree-profile — an INDEPENDENT cross-check.
- `S`    : partial singular series `prod_{deg P <= B} (1 - w_P/|P|)/(1-1/|P|)^m`.
- `Ed`   : naive expectation `S*(q-1)q^d/(m d)`  (the `log` is the t-degree).
- `kappa`: `emp/Ed`, the correction the task wants localized.

All counts are EXACT (irreducibility over `F_q[t]` is exact) — zero statistical error.

## Run
```
gp -q ff_bunyakovsky.gp
```
Requires PARI/GP >= 2.11 (uses `ffembed`/`ffmap`).

## Sanity checks to verify from the output
1. `emp == emp2` on every row (two independent methods).
2. `S` stabilizes as you raise the P-degree bound `B` (edit the `run(...)` calls).
3. `kappa -> 1` for the tame control `x^2 + t*x + 1` at odd `q` — the heuristic
   MUST hold where there is no char-p pathology. Any `kappa != 1` for the
   Artin-Schreier / inseparable / Frobenius families is then signal, not a bug.

## Known analytic facts (see task write-up)
- `x^p - x - t` over `F_p` has a FIXED divisor `t` (Fermat) => `S(F)=0` correctly;
  the genuine test is at `q = p^f`, `f > 1`.
- The char-p corrections are inseparability/Frobenius phenomena with no integer analog.
