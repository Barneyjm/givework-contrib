# Artin conjecture (L-functions) - explainer

A ~90-second, diagram-first explainer. An animation carries each idea; the
spoken narration is the only text that matters, and on-screen text is caption /
label only.

## Files
- `artin-l-functions.json` - the spec: `name`, `subtitle`, `statement`, `tex`,
  `background[]`, `why[]`, `impact[]`, and `narration{}` (one spoken line per
  beat: `title`, `statement`, `background`, `why`, `impact`).
- `sc_artin-l-functions.py` - Manim scene `ConjectureVideo(BeatScene)`,
  importing the shared kit from `viz.py`. Each beat calls `self.narrate(beat)`
  first, uses `self.pace(...)` for timing, and `self.close_beat()` last. No
  close/outro beat (the shared call-to-action is appended downstream).

## The picture
The conjecture: for every nontrivial irreducible representation `rho` of the
Galois group of a number-field extension, the Artin L-function `L(s, rho)` is
**entire** - holomorphic on all of C, with no pole anywhere.

The factorization `zeta_L(s) = prod_rho L(s, rho)^{dim rho}` puts the whole
pole of the Dedekind zeta function into the *trivial* representation's factor.
The conjecture says every other factor is pole-free.

The central `why` beat makes this visible on the real axis and computes the
curves at render time from truncated Dirichlet series, so the picture cannot
drift from the arithmetic:
- `zeta(s) = eta(s) / (1 - 2^{1-s})` - a genuine simple pole at `s = 1`
  (dives to -inf just left of 1, comes from +inf just right of it);
- `L(s, chi)` for `chi` the Legendre character mod 23 (nontrivial) - smooth
  and finite everywhere, an *entire* Dirichlet L-function.
Sanity checks of the formula: `zeta(1/2) ~= -1.4603`, `zeta(2) = pi^2/6`.

## What is known vs conjectured
- **Proven:** 1-dimensional (abelian) `rho`, via Artin reciprocity, which
  identifies `L(s, rho)` with a Hecke / Dirichlet L-function (entire). Brauer's
  induction theorem gives every `L(s, rho)` a meromorphic continuation to all
  of C (but does not rule out poles). Some 2-dimensional cases are known.
- **Conjectured / open in general:** that *no* nontrivial irreducible `rho`
  ever produces a pole. It follows from the strong Artin conjecture (`rho`
  automorphic), part of the Langlands program.

## Render
Use the podman/docker command from `video/README.md`, e.g.:
```
podman run --rm -v "$PWD":/work -w /work <manim-image> \
    manim -qm sc_artin-l-functions.py ConjectureVideo
```
Then extract a few frames from the `why` beat and confirm the zeta branches and
the entire L-curve are legible and nothing overlaps or runs off-screen.

> Note: this scene was authored in a sandbox without network or a Manim
> runtime, so it has **not** yet been rendered. Before publishing, confirm the
> `viz.py` API (`narrate` / `close_beat` / `pace`) and, if desired, swap the
> local color constants at the top of the scene for the shared kit palette.
