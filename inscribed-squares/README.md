# Inscribed squares of Fourier-truncated curves — solver artifact

Exact/certified enumeration and size bounds for inscribed squares of smooth Jordan
curves whose coordinates are trigonometric polynomials of degree <= N:

    gamma(t) = x(t) + i y(t),  x,y in span{1, cos kt, sin kt : k <= N}
            = sum_{k=-N}^{N} c_k e^{ikt}   (c_k in C; a complex-valued curve).

## The system
Inscribed square = (t1,t2,t3,t4) with
  (A) gamma1 + gamma3 = gamma2 + gamma4      (diagonals share midpoint)
  (B) gamma3 - gamma1 = i (gamma4 - gamma2)  (diagonals equal length & perpendicular)
Both are holomorphic in z_j = exp(i t_j). Weierstrass u_j = tan(t_j/2) turns them into
**4 real polynomial equations in u_1..u_4** (0-dimensional generically). Enforce:
- distinct parameters: saturate by prod_{i<j}(u_i - u_j)  (the `sat` poly / msolve w-trick);
- non-degenerate square: |gamma3 - gamma1| != 0, i.e. side > 0;
- embeddedness (Jordan): gamma injective on [0,2pi) — a semialgebraic side test on the
  chosen coefficient box (check gamma'(t) != 0 and no self-intersections).

## Files
- `inscribed_squares_trig.py` — sympy generator: `build_system(xc,yc,N)` returns the 4 real
  polynomials; `to_msolve(...)` exports an msolve `.ms` file; `numerical_check(...)` is an
  independent fsolve-based cross-check that must agree with the algebraic real count.
- `certify_hc.jl` — HomotopyContinuation.jl: solves and **certifies** the count over C then
  filters real/distinct/non-degenerate.

## Sanity-check protocol (do this for every tested curve)
1. Exhibit the square numerically; verify side equalities |P2-P1|=|P3-P2|=|P4-P3|=|P1-P4|
   and right angles (adjacent side dot products = 0).
2. Cross-check the algebraic real-solution count (msolve / certified HC) against
   `numerical_check` — they must agree.
3. Confirm the solver-returned curve is genuinely embedded (no self-crossing), so the
   square is truly inscribed.

## Validation anchor (hand-proved, must reproduce)
Ellipse N=1, gamma = a cos t + i b sin t: unique central inscribed square with
**side = 2ab / sqrt(a^2 + b^2)** (= sqrt(2) for the unit circle). Certified size lower
bound over the whole ellipse family: S_max(a,b) >= 2ab/sqrt(a^2+b^2). Under normalization
a^2+b^2=2 the largest square -> 0 as b->0 while staying smooth & embedded (no uniform
positive lower bound; aspect ratio controls the size law).

## Not yet run
This code was authored without execution. Produce the N=2/N=3 counts, wall/parity maps,
SOS certificates, and extremal curve by running it on donated CPU (see the platform
decomposition). Trust no count until step-2 cross-check passes.
