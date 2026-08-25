# ESC strong-approximation detector

Detector for a *beyond-algebraic* (transcendental) failure of strong approximation on
Erdos-Straus surfaces `U_n : 4xyz = n(xy+yz+zx)`, whose positive-integer points are the
solutions of `4/n = 1/x + 1/y + 1/z`.

Ground truth (not re-derived): Bright & Loughran, *Brauer-Manin obstruction for
Erdos-Straus surfaces*, Bull. LMS 52 (2020), arXiv:1908.02526. Theorem 1.1: no BM
obstruction to existence. Theorem 1.2 / Cor 1.3: an algebraic BM obstruction to strong
approximation -- for odd `n` and any natural solution `u`,
`prod_{p|n} (-u1/u3, -u2/u3)_p = -1`.

## What the code does
- `esc_solutions(n)` -- all positive solutions (finite: `n/4 < x <= 3n/4`), exact ints.
- `verify_exact` -- exact check `n(xy+yz+zx)=4xyz`.
- `thm12_product` / `null_check_thm12` -- the Theorem 1.2 Hilbert-symbol invariant; must
  equal `-1` for odd `n`. This is a *proven* identity, so any failure is an enumeration
  bug, not a discovery (pipeline null-check).
- `local_image` -- image of the S3-orbit of the global solution set in `U_n(Z/ell^k)`.
- `smooth_local_points` -- brute-force `U_n(Z/ell^k)` keeping Jacobian-nonzero-mod-`ell`
  points (independent brute-force count).
- `analyze` -- per-residue-class coverage of the algebraically-allowed set with Wilson-95
  error bars, over the 6 hard classes {1,121,169,289,361,529} mod 840 plus a control.

## Run
```
sage esc_sa_detector.sage
```
The self-tests must print `ALL SELF-TESTS PASSED`.

## Known gap (review item)
`algebraically_allowed(n, ell, k)` currently returns the **full** smooth set and reports
`brauer_restricted=False`. The true algebraically-allowed set is the smooth set
intersected with the ell-adic localization of the Theorem 1.2 constraint, which needs the
explicit quaternion algebra class `A` from BL section 4 and its local invariant
`inv_ell(A(x))`. Fill this before trusting the allowed-set comparison.

## Scaling
The target regime is primes up to ~1e6 in each class, panel `ell^k` in {4,8,9,25}. This is
meant to run as chunked jobs on donated CPU (one prime sub-range per chunk).
