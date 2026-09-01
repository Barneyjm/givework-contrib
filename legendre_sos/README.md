# Moment/SoS infeasibility pipeline for compressed Legendre pairs (L=333)

Goal: apply the moment / sum-of-squares (Lasserre) hierarchy to the *compressed*
kernel of the length-333 Legendre-pair problem (Hadamard order 668, smallest
unknown), producing a self-verifying rational infeasibility certificate for a
symmetric compressed subclass.

## Math (derived in the task writeup)
For x in {+-1}^L, |xhat(j)|^2 = sum_k PA_x(k) w^{jk}. A Legendre pair gives
|ahat(j)|^2+|bhat(j)|^2 = 2L+2 = 668 for j != 0 (and 2 at j=0, so row sums +-1).

Periodic compression by d (L = d*e), x^(d)_r = sum_s x_{r+s d}, satisfies
`xhat^(d)(j) = xhat(e j)` (folding, since w_L^{de*js}=1). Hence the compressed pair
(u,v) obeys the SAME flat spectrum at compatible frequencies:
  PA_u(k)+PA_v(k) = -2L/d  (= -6 at d=111, -18 at d=37),
  sum u^2 + sum v^2 = (2+668(d-1))/d  (= 662 at d=111, 650 at d=37),
  entries are sums of e values +-1, row sums +-1.
These are NECESSARY conditions, so infeasibility of the small (37- or 111-var)
compressed system rules out length-333 pairs in the modeled class.

## Usage
```
python legendre_sos.py                         # no-solver smoke test
# then, on real hardware with cvxpy + SCS/MOSEK:
vs, eqs = build_polynomial_system(333, 37, symmetry=my_H_orbit_map)
res = solve_moment_sdp(vs, eqs, t=2)           # degree-4 relaxation
# if res['status']=='infeasible': rationalize the dual, then REQUIRE
verify_certificate(vs, eqs, multipliers, sos_terms) == True
```

## Validation (mandatory, two-sided)
- POSITIVE control: a known small Legendre pair (e.g. prime length from the
  catalog) must NOT be certified infeasible.
- NEGATIVE control: `brute_force_compressed_empty` on a small modeled subclass
  must agree with the relaxation's emptiness.

## Caveats
- Ruling out a length-333 Legendre pair does NOT settle Hadamard order 668;
  other constructions remain. Treat any result as narrowing the search.
- The exact `verify_certificate` (over QQ) is the trust anchor: never report an
  infeasibility result from solver floats alone.
- Unrun by the author: the SDP localizing-matrix builder is untested and the
  `legendre_symbol_pair` companion is a placeholder.
