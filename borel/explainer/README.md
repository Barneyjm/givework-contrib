# Borel conjecture -- explainer

A ~90-second, diagram-first explainer for the **Borel conjecture**:

> Two closed aspherical manifolds with isomorphic fundamental groups are homeomorphic.

## Files
- `borel.json` -- spec: name, subtitle, statement, `tex`, `background[]`, `why[]`,
  `impact[]`, and a `narration{}` script with one spoken line per beat
  (`title`, `statement`, `background`, `why`, `impact`).
- `sc_borel.py` -- Manim scene, `class ConjectureVideo(BeatScene)`, importing the
  shared kit from `viz.py`. Each beat calls `self.narrate("<beat>")` first and
  `self.close_beat()` last, with `self.pace(...)` for waits. No close beat is
  written here; the shared call-to-action outro is appended downstream.

## The picture
The core animation is the **flat torus** -- a square with identified edges --
beside its **universal cover**, the plane `R^2` tiled by the `Z^2` lattice. The
torus's two generating loops lift to unit deck translations in the cover, so
`pi_1 = Z^2` acting on a contractible space is exactly what *aspherical* means.
The `why` beat contrasts **lens spaces** (not aspherical: homotopy equivalent but
not homeomorphic) to show that asphericity is the hypothesis that makes homotopy
force homeomorphism. The `impact` beat places the status on a dimension line.

All lattice coordinates are computed in `sc_borel.py`, never hard-coded, so the
drawing matches the arithmetic.

## Facts (kept conservative)
- *Aspherical* := the universal cover is contractible.
- For aspherical manifolds, `pi_1` determines the homotopy type.
- Borel is **open in general**; confirmed in low dimensions and for many groups
  (via the Farrell-Jones conjecture).
- The **smooth/diffeomorphism** version is **false**, so the conclusion is
  homeomorphism, not diffeomorphism.
No precise dates or unverified attributions are asserted.

## Status / before publishing
This scene was authored without access to the running kit and has **not been
rendered**. Before publishing, a contributor should:
1. reconcile the palette import (`INK/MUTED/ACCENT/ACCENT2`) with `viz.py`;
2. confirm `self.pace()` takes seconds (assumed here);
3. render with the kit's podman/docker command and extract a few frames to
   confirm the diagrams are legible and nothing overlaps or runs off-screen.
