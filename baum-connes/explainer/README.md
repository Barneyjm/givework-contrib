# Baum-Connes conjecture -- explainer

A ~90 second, diagram-first explainer. Animation carries the idea; on-screen text is
only short labels, and the spoken line for each beat lives in the spec's `narration`.

## Files
- `baum-connes.json` -- the spec: `name`, `subtitle`, `statement`, `tex`,
  `background[]`, `why[]`, `impact[]`, and a `narration{}` script with one line per
  beat (`title`, `statement`, `background`, `why`, `impact`).
- `sc_baum-connes.py` -- Manim scene `ConjectureVideo(BeatScene)`, importing the shared
  kit from `viz.py`. Each beat calls `self.narrate("<beat>")` first and
  `self.close_beat()` last, with `self.pace(...)` for waits. No close beat is written
  here -- the shared call-to-action outro is appended downstream.

## The picture (why these diagrams)
The abstract statement is drawn through the smallest honest example, **G = Z**:
1. **background** -- Z acts on the line R by translation; the quotient R/Z wraps into
   the circle S^1. By Fourier / Pontryagin duality the dual of Z is S^1, so the shift
   operator has spectrum the whole unit circle and `C*_r(Z) = C(S^1)`.
   Both sides of the assembly map then become the K-theory of the circle.
2. **why** -- for G = Z both sides are `(K0, K1) = (Z, Z)` and the map is that
   isomorphism; a nested-regions landscape shows where the conjecture is proven
   (amenable, a-T-menable -- Higson-Kasparov; hyperbolic -- Lafforgue) versus open.
3. **impact** -- the two consequences: Novikov (a higher signature unchanged as a
   manifold deforms) and Kaplansky-Kadison (for torsion-free G, the only idempotent
   traces are 0 and 1).

All displayed integers (lattice points, spectral samples, K-group ranks) are computed
in the scene, so the picture cannot drift from the arithmetic.

## Render
Use the podman/docker command from `video/README.md` in the kit, targeting the class
`ConjectureVideo` in `sc_baum-connes.py`, with `viz.py` on the import path. Extract a
few frames to confirm the diagrams are legible and nothing overlaps or runs off-screen
(check `beat_background` and `beat_why` in particular).

## Accuracy notes
- The Baum-Connes conjecture is **open in general**; it is a theorem for amenable and,
  more generally, a-T-menable (Haagerup) groups (Higson-Kasparov) and for hyperbolic
  groups (Lafforgue). No counterexample to the conjecture itself is known.
- Injectivity of the assembly map implies the Novikov conjecture; the full conjecture
  for torsion-free groups implies the Kaplansky-Kadison idempotent conjecture.
- `C*_r(Z) = C(S^1)` and `K_0(C(S^1)) = K_1(C(S^1)) = Z` are standard.

## Authoring caveat
This scene was authored without executing Manim or fetching `viz.py` (no code execution
and blocked network in the authoring run). It follows the BeatScene API as stated in the
kit README (`narrate`, `close_beat`, `pace`). Before merge, confirm the `pace()`
signature (an integer is passed here) and, if the shared kit exposes named palette
colors, swap the local hex accents at the top of `sc_baum-connes.py` for them.
