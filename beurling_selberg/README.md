# Beurling-Selberg certificate vs. the RH log-power gap

Reframes 'is there a prime in (x, x+H]?' as convex feasibility via the explicit formula
and numerically optimizes the extremal minorant to shave the log-power under RH.

## Run
```
python beurling_selberg_certificate.py --x 1e6 --M 1000 --basis 40 --sweep
```
prints a `theta*(basis, M)` row. Expected qualitative result (see analysis): theta* falls
from ~2 (sharp indicator, tiny basis) toward a FLOOR at **theta = 1** (Cramer) as the basis
grows; larger basis improves the constant C, not the power. Breaking theta=1 requires
zero-density / pair-correlation input beyond RH.

## Sanity checks (task items i-iii)
- (i) `sanity_zero_sum` vs a direct psi(x+H)-psi(x)-H at moderate x.
- (ii) `verify_minorant` re-checks w<=1 on a 10x-finer grid (slack must be <=0).
- (iii) the sharp-band / n_basis small choice must recover ~sqrt(x) log^2 x.

## Honest status
Written but NOT executed by the author (produced in a no-interpreter run). The `TAIL(T)`
bound beyond gamma_M is the loose step and is reported separately so runs can see whether
it, or the zero-sum, binds. Treat any theta* < 1 as a suspected minorant-violation bug
until re-verified on a finer grid.
