# Gauss circle problem — explainer

A diagram-first, ~90 second explainer. Class ConjectureVideo(BeatScene) lives in
sc_gauss-circle.py, the spec in gauss-circle.json. It imports only viz + Manim and
honours the narrate()/close_beat() contract; no close beat is written here, since
the shared call-to-action outro is appended downstream.

## What each beat draws

- title: The name and subtitle, with a small lattice-and-circle flourish beneath
  (a nine-by-nine grid of points, the ones inside radius four painted red, a blue
  circle through them).

- statement (the centerpiece): A thirteen-by-thirteen integer lattice on the left
  and a blue circle that grows from the origin out to radius six. Every point that
  falls inside turns red, while a live readout on the right counts them (N) against
  the smooth area pi*r^2. The two numbers track each other closely the whole way.
  N is recomputed by lattice_count() every frame, so the tally can never disagree
  with the dots on screen (for instance N(6) = 113 versus pi*36 = 113.10).

- background: A number line of the error exponent from 0.5 to 1.0. A green dashed
  line marks the conjectured limit at one-half. A red marker starts at Gauss's
  exponent of one and steps left to Sierpinski's two-thirds (1906) and then to
  Huxley's 131/208, about 0.63 (2003) — creeping toward one-half but never
  reaching it.

- why: The error term E(r) = N(r) - pi*r^2 plotted as r runs from 1 to about 20,
  computed point by point with lattice_count(). It oscillates above and below zero
  and slowly widens. A green dashed envelope of about sqrt(r) shows the conjectured
  size; a wider blue dashed envelope of about r^0.63 shows the only bound anyone
  has proven. A caption states Hardy's 1915 lower bound: the swings are at least
  about sqrt(r), so the exponent can never fall below one-half.

- impact: Three icon rows — a lattice-in-a-circle, a divisor symbol d(n), and a
  summation sign — for the model-problem role, the Dirichlet divisor twin, and the
  exponential-sum machinery it seeded.

## What is proven versus conjectured

- Proven: Gauss bounded the error by about r; Sierpinski got O(r^(2/3)) in 1906;
  Huxley reached the exponent 131/208 (about 0.6298) in 2003; Hardy showed in 1915
  that the error is not O(sqrt(r)) — it is infinitely often at least about sqrt(r),
  so the exponent is at least one-half.
- Conjectured: the true exponent is exactly one-half, that is,
  E(r) = O(r^(1/2 + eps)) for every eps > 0. This remains open.

## Caveats

- The envelope constants (1.3 on the sqrt(r) envelope, 1.4 on the r^0.63 one) are
  illustrative, chosen so the curves read cleanly over this radius range; they are
  not the true implied constants. The honest content is the exponents 1/2 and 0.63.
  Because Hardy's bound guarantees the error exceeds sqrt(r) infinitely often, the
  red curve is expected to occasionally poke past the green envelope — that is the
  point, not a rendering bug.
- 131/208 = 0.62980... is the standard cited best exponent (Huxley, 2003). Later
  refinements exist in the literature; this video reports the widely-quoted figure
  and does not claim it is the final word.
- Every count and every plotted error value is computed inside the scene by
  lattice_count(); nothing is hard-coded, so the picture cannot contradict the
  arithmetic. Simultaneous mobject counts stay modest (169 lattice dots at peak,
  one polyline for the error curve).

## Rendering it yourself

From this directory:

    podman run --rm -e SPEC_PATH=/m/gauss-circle.json -e NARR_DIR=/m/narration_gauss-circle -v $PWD:/m -w /m docker.io/manimcommunity/manim:stable manim -ql --disable_caching sc_gauss-circle.py ConjectureVideo

Without a narration_gauss-circle/durations.json the beats fall back to short holds,
which is fine for checking that it renders and the diagrams read.
