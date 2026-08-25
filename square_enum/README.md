# Exact inscribed-square enumerator (square-peg compactness stress-test)

Finds **all** inscribed squares of a closed polyline, exactly over the rationals, and
provides degeneration families to probe whether the largest inscribed square `L*(n)`
can be driven to zero as a curve is made rougher while staying a Jordan curve.

## Method
A candidate square places one vertex `z_i = V_i + s_i (W_i - V_i)` on each of four ordered
edges. The square conditions

    (E1) z1 + z3 = z2 + z4          # equal diagonal midpoints
    (E2) z3 - z1 = i (z4 - z2)      # diagonals equal length & perpendicular  (i = R90)

split (real/imag) into a 4x4 rational system in `(s1,s2,s3,s4)`:

    R1 [ dx1,-dx2, dx3,-dx4] = ax2+ax4-ax1-ax3
    R2 [ dy1,-dy2, dy3,-dy4] = ay2+ay4-ay1-ay3
    R3 [-dx1,-dy2, dx3, dy4] = ay2-ay4+ax1-ax3
    R4 [-dy1, dx2, dy3,-dx4] = ax4-ax2-ay3+ay1

Solved exactly (`fractions.Fraction` Gaussian elimination). Keep `0<=s_i<=1`, reject the
degenerate point solution `|z2-z1|^2 = 0`, and verify each survivor is a true square
(4 equal squared sides + one right-angle dot product = 0).

## Dedup & chunking
All four cyclic rotations of the label satisfy (E2), so each square appears with `z1` on its
minimum-index edge. The search therefore restricts to tuples with `a = min(a,b,c,d)` and
dedups by the canonical sorted 4-point set. Because slices of the `a` index are independent,
`run.py` accepts an `a_slice` so a large search fans out across sandbox chunks.

## Run
    python -m square_enum.sanity          # ellipse -> exactly 1 square; odd, stable counts
    echo '{"family":"koch","params":{"depth":3}}' | python -m square_enum.run

## Sanity guarantees (must hold before trusting any degeneration data)
- fine ellipse (a != b): exactly one square, side `1/sqrt(1/a^2 + 1/b^2)`.
- generic smooth curve: ODD, refinement-stable square count.
- polygon reporting ZERO squares => a bug (polygons always contain one), not a discovery.

## Families (roughness increasing)
- `koch_loop(depth)` — exact rational Koch/Cesaro snowflake loop.
- `weierstrass_loop(coeffs, n)` — radial lacunary loop, `sum|a_k| < 1` keeps it embedded.
- `accordion(teeth, amp)` — many near-collinear teeth.
Each reported with `L*(n)`, `L_min(n)`, total variation, and a box-dimension estimate.

## Caution
A genuine embedded Jordan limit with no non-degenerate inscribed square would be a
counterexample to the square-peg problem; treat any `L*(n) -> 0` trend with heavy skepticism
and re-run at 2-4x edge count to rule out discretization noise or loss of embeddedness.
