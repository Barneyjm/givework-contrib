# Bochner-Riesz conjecture -- explainer

A ~90-second, diagram-first explainer. The animation carries the idea; text is only a caption.

## Files
- `bochner-riesz.json` -- the spec: `name`, `subtitle`, `statement`, `tex`, `background[]`, `why[]`, `impact[]`, and a `narration{}` script with one spoken line per beat.
- `sc_bochner-riesz.py` -- `ConjectureVideo(BeatScene)`, importing the shared kit from `viz.py`. Beats: `title`, `statement`, `background`, `why`, `impact`. No close beat (the shared outro is appended downstream).

## The one picture
The multiplier `m(xi) = (1 - |xi|^2 / R^2)_+^delta` is a **smoothing knob**: `delta = 0` is a razor cutoff, larger `delta` fades the frequency-ball edge more gently.
- **title** animates the radial profile `(1 - r^2)^delta` as `delta` sweeps.
- **statement** shows the frequency ball's radial taper and the exact `L^p` window on a number line (computed for `n = 2, delta = 0` -> `p in (4/3, 4)`).
- **background** sums a square wave with the Bochner-Riesz weights; the Gibbs ringing melts as `delta` grows 0 -> 2 (a genuine finite sum, computed live).
- **why** widens the window `|1/p - 1/2| < (1+2delta)/(2n)` up to the critical index `delta = (n-1)/2`, where all `1 < p < infinity` work.
- **impact** draws the chain **Bochner-Riesz => restriction => Kakeya**.

Every displayed number is computed from the arithmetic (`p_window`, `inv_p_halfwidth`, `br_square`), so the picture cannot drift from the statement.

## Facts (fact-check basis)
- Statement: means of order `delta > 0` are bounded on `L^p(R^n)` exactly when `2n/(n+1+2delta) < p < 2n/(n-1-2delta)`.
- Equivalent form: `|1/p - 1/2| < (1+2delta)/(2n)`.
- Critical index `delta = (n-1)/2`: for `delta >= (n-1)/2` boundedness on all `L^p`, `1 < p < infinity`, is a **classical theorem**.
- Status: proved for `n = 2` (Carleson-Sjolin, 1972); **open in general for `n >= 3`**.

## Render
Use the podman/docker command from the kit's top-level `video/README.md`, pointing it at `sc_bochner-riesz.py` / class `ConjectureVideo`. Extract a few frames per beat to confirm the diagrams are legible and nothing overlaps or runs off-screen. This scene was authored in an environment without rendering; it has **not** yet been rendered -- verify before publishing.
