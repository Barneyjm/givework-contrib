# Andrews–Curtis conjecture — explainer

A ~90-second, diagram-first explainer. Text is only a caption; each beat is a picture.

## Files

- `andrews-curtis.json` — the spec: `name`, `subtitle`, `statement`, `tex`, `background[]`,
  `why[]`, `impact[]`, and a `narration{}` with one spoken line per beat
  (`title`, `statement`, `background`, `why`, `impact`).
- `sc_andrews-curtis.py` — `class ConjectureVideo(BeatScene)`, importing the shared kit
  (`from viz import BeatScene`). Each beat calls `self.narrate("<beat>")` first,
  `self.close_beat()` last, and paces with `self.pace(...)`. No close/outro beat is written
  here (the shared call-to-action is appended downstream).

## What each beat draws

1. **title** — the trivial presentation ⟨x,y | x,y⟩ beside a scrambled balanced one
   ⟨x,y | x²yx⁻¹, yxy⟩, joined by an “connected by AC-moves?” arrow.
2. **background** — three before→after panels: Nielsen (combine relators), Conjugate
   (r ↦ w r w⁻¹), Stabilize (add a fresh generator z and the relator z).
3. **statement** — the star diagram: an explicit Andrews–Curtis trivialization
   ⟨x,y | x²yx⁻¹, yxy⟩ → ⟨x,y | x, y⟩ in three moves (conjugate r₁; r₂←r₂r₁⁻¹; r₁←r₁r₂⁻¹).
   Every word is COMPUTED by a small free-group reducer in the file and `assert`ed to land on
   the trivial presentation, so the animation can never disagree with the arithmetic.
4. **why** — a branching search-tree rooted at the trivial presentation, with a distant
   `AK(n)?` node whose connection is unknown; caption notes that words can lengthen before
   they shrink, so the search space is astronomical.
5. **impact** — the Akbulut–Kirby family AK(n) = ⟨x,y | xⁿ=yⁿ⁺¹, xyx=yxy⟩, with the n=2 row
   (reduces / AC-trivial) and the n=3 row (candidate counterexample) generated from n.

## Facts (kept conservative, please re-check before publishing)

- The conjecture was posed by J. J. Andrews and M. L. Curtis (1965) and remains open in general.
- AC-moves = Nielsen transformations on the relators, conjugation of a relator, and
  stabilization (add/remove a generator together with a relator equal to it). They preserve the
  presented group.
- AK(n) = ⟨x,y | xⁿ = yⁿ⁺¹, xyx = yxy⟩ are balanced presentations of the trivial group and the
  best-known candidate counterexamples. AK(2) is known to be AC-trivial; larger n have long
  resisted and are attacked with extensive/AI-guided computer search.
- Zeeman's collapsibility conjecture implies both the Poincaré conjecture and the
  Andrews–Curtis conjecture. Poincaré is now proved, so that route does not settle AC.

## Rendering

Render with the podman/docker manim command from the kit's top-level `video/README.md`
(the container ships LaTeX, which the `MathTex` labels need). Then extract a few frames and
check the **why** tree and **impact** rows for overlap / off-screen text.

## Status / TODO (honest)

This scene was authored but **not yet rendered** (the authoring environment had no code
execution). Before publishing:

- Reconcile with the real `viz.py`: use its exported palette constants if any (this file
  defines a local dark-theme palette), confirm the background color, and confirm how
  `narrate` locates each beat's line in the JSON (assumed keyed by beat name).
- Confirm whether `close_beat()` already clears the stage; if so, drop the manual `FadeOut`
  calls at the end of each beat here (they would then be redundant).
- Render, frame-check legibility, and adjust scales/`buff` if anything runs off-screen.
