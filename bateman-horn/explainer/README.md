# Bateman-Horn conjecture -- explainer video

A ~90-second, diagram-first explainer. Two production files plus this note.

- `bateman-horn.json` -- the spec: `name`, `subtitle`, `statement`, `tex`,
  `background[]`, `why[]`, `impact[]`, and `narration{}` (one spoken line per
  beat: `title`, `statement`, `background`, `why`, `impact`).
- `sc_bateman-horn.py` -- `class ConjectureVideo(BeatScene)` importing the
  shared kit from `viz.py`. Each beat calls `self.narrate("<beat>")` first and
  `self.close_beat()` last, with `self.pace(...)` between. No closing beat is
  written -- the shared call-to-action outro is appended downstream.

## The five diagrams (every beat is drawn, not a text list)

1. **title** -- a polynomial "machine" `f(n)=n^2+1` emitting its values; the
   prime outputs (n = 1, 2, 4, 6, 10 -> 2, 5, 17, 37, 101) light up gold.
   Primality is computed by sieve, not hard-coded.
2. **statement** -- the asymptotic `Q(N) ~ (C/prod deg f_i) * int dt/(ln t)^k`,
   with the shaded area under `1/(ln t)^2` (the integral) on the left and, on
   the right, the partial products of `C` marching down to the dashed twin
   constant (computed live).
3. **background** -- the heuristic: `1/ln t` and `1/(ln t)^2` density curves,
   beside a mod-5 residue wheel where the two roots of `n(n+2)` (residues 0 and
   3, computed) are marked forbidden -- this is `omega(5)=2`, the correction.
4. **why** -- a family tree: Bateman-Horn at the root, arrows down to the prime
   number theorem (`f=n`), twin primes (`f=n, n+2`), Landau's open `n^2+1`, and
   Schinzel's Hypothesis H.
5. **impact** -- the payoff: the measured cumulative twin-prime count up to
   `N = 10^5` (gold dots, from the sieve) overlaid on the Bateman-Horn
   prediction `2*C2 * int_2^N dt/(ln t)^2` (blue curve, numerically integrated).
   They track closely: measured 1224 vs ~1249 predicted. Both numbers are
   computed and printed by the scene, never typed in.

## Data is computed, not hard-coded

`sc_bateman-horn.py` runs an Eratosthenes sieve and a trapezoidal integration
at build time. The only literal constant is `2*C2 = 1.3203236...` (the
Hardy-Littlewood twin-prime constant, used like pi, cited in-source).

## Facts (all verifiable)

- Bateman & Horn, 1962, *Mathematics of Computation* -- the general conjecture.
- Hardy-Littlewood -- the twin-prime asymptotic (a special case).
- Schinzel's Hypothesis H -- the qualitative (infinitely-often) statement.
- Primes of the form `n^2+1` -- one of Landau's problems, still open.
- No nonlinear case of Bateman-Horn is proved; it remains conjectural.

## Reconcile / verify before publishing (NOT done in the authoring run)

This scene was authored without network access to the shared kit and without a
local Manim/LaTeX renderer, so it was **not rendered**. Before publishing:

1. Fetch `viz.py` and reconcile: the local palette constants
   (`BG/INK/MUTED/ACCENT/PRIME/GOOD/WARN`) against the shared palette, and the
   exact `narrate` / `pace` / `close_beat` behavior of the real `BeatScene`.
2. Render with the podman/docker command from the kit README, then extract a
   few frames and confirm nothing overlaps or runs off-screen (the bottom
   ~1.2 units are left clear for the narration subtitle).
3. Confirm the `MathTex` strings compile in the container's LaTeX.
