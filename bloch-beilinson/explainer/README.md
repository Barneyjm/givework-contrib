# Bloch–Beilinson — diagram-first explainer

Two source files for the givework video kit, plus this note.

- `bloch-beilinson.json` — the spec (name, subtitle, statement, tex, background / why /
  impact, and a one-line narration per beat).
- `sc_bloch-beilinson.py` — the Manim scene `ConjectureVideo(BeatScene)`, importing the
  shared kit `viz.py`.

## The one picture

Chow groups — algebraic cycles up to rational equivalence — are the least-understood objects
in algebraic geometry. The conjecture says a single hidden **filtration** organizes them, and
that each layer is governed by an **L-value**. The video draws that ladder and where it comes
from.

## Beats (each is an animated diagram, not a bulleted list)

1. **title** — a surface X with 0-cycles (points) and a divisor (a curve) drawn on it.
2. **statement** — the descending filtration `F^0 ⊇ F^1 ⊇ F^2 ⊇ F^{p+1}=0` as nested boxes,
   with the graded pieces `Gr_F^ν` labeled by the cohomology `H^{2p-ν}(X)` they come from.
3. **background** — rational equivalence: a point sweeps a family (≅ P^1) from A to B, so
   `[A] = [B]` in `CH_0(X)`; a side tower shows `CH^0=Z`, `CH^1=Pic` known, `CH^p=?` open.
4. **why** — the motivic L-function `L(M,s)` tangent to zero at an integer `s=n`; the order of
   vanishing equals the rank of a graded piece (the same shape as Birch–Swinnerton-Dyer).
5. **impact** — the "infinite-dimensional" cloud of 0-cycles (Mumford) collapsing into the
   ordered bands of the filtration.

All displayed data (box sizes, the L-graph, the point cloud) is computed in code, not
hand-placed, so the picture cannot drift from the arithmetic.

## Render

Use the podman/docker command from `video/README.md` in the kit; the scene class is
`ConjectureVideo`. For example:

```
podman run --rm -v "$PWD":/work -w /work <kit-image> \
    manim -qm sc_bloch-beilinson.py ConjectureVideo
```

Then extract a few frames to confirm nothing overlaps or runs off-screen.

## Accuracy (every claim fact-checkable)

- **Theorems** (shown as fact): `CH^0(X)=Z`, `CH^1(X)=Pic(X)`; `F^1` is the subgroup of
  homologically trivial cycles; Mumford's result that a smooth projective surface with a
  nonzero holomorphic 2-form has an "infinite-dimensional" group of 0-cycles.
- **Conjectural** (shown as conjecture): the existence of the functorial filtration, its
  finite length `p+1`, the identification of graded pieces with pieces of the motive, and
  the link between graded pieces and special values of motivic L-functions (Beilinson).
- Named mathematicians: Spencer Bloch and Alexander Beilinson. No dates are asserted.

## Authoring caveat

This scene was written in a run with **no network access and no local Manim**, so it was
*not* rendered here and is unverified against the real `viz.py`. It follows the documented
`BeatScene` contract (`self.narrate` first, `self.close_beat` last, `self.pace` for waits,
no close-beat outro). The palette is pulled from `viz` via a small `_kit(...)` helper with
Manim-color fallbacks so it renders even if the kit's color names differ — a contributor
with kit access should render it, extract frames, and map the `_kit(...)` names to the real
palette.
