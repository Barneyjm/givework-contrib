# Bost conjecture — explainer

A ~90-second, diagram-first explainer for the **Bost conjecture**: the
Baum–Connes-style *assembly map with coefficients in the Banach algebra
L¹(G)* is an isomorphism.

## Files
- `bost.json` — spec: name, subtitle, statement, `tex`, `background[]`, `why[]`,
  `impact[]`, and a per-beat `narration{}` (title, statement, background, why, impact).
- `sc_bost.py` — `class ConjectureVideo(BeatScene)` importing the shared kit
  (`viz.py`). One diagram per beat; no close beat (the shared outro is appended
  downstream).

## The pictures (each beat draws the math, not a list)
1. **title** — the assembly map as a bridge, geometry → algebra.
2. **statement** — a slice of ̲EG (a regular tree) —μ_L¹→ the algebra L¹(G),
   with the conjectured `≅` and the formula K^G_*(̲EG) → K_*(L¹(G)).
3. **background** — the core picture: two completions of ℂ[ℤ]. Laurent polynomials
   ⊂ Wiener algebra L¹(ℤ) ⊂ C(𝕋)=C*_r(ℤ). For f = cosθ − cos3θ the bars of
   |aₙ| (L¹ view) sit beside the reconstructed curve (C* view); the scene computes
   ||f||₁ = 2.00 ≥ ||f||_∞ ≈ 1.54.
4. **why** — the expander obstruction. The Petersen graph and its adjacency
   spectrum {3, 1×5, −2×4} (computed with numpy); the gap λ₁−λ₂ = 2 is the
   expansion the C*-completion feels. Baum–Connes **with coefficients** is false
   (Higson–Lafforgue–Skandalis, 2002; Gromov expander/monster groups).
5. **impact** — two routes to the K-theory prize; the C*_r route is walled off by
   the expander, the L¹ route stays open (Lafforgue's Banach KK-theory).

All displayed numbers are computed in-scene so the picture matches the arithmetic.

## Render (see the kit README for the canonical command)
```
podman run --rm -v "$PWD":/work -w /work <manim-image> \
  manim -qm sc_bost.py ConjectureVideo
```
Then extract a few frames and confirm nothing overlaps or runs off-screen.

## Status / to reconcile against the real viz.py
This scene was authored without access to `viz.py` (offline run) and has **not**
been rendered. Before rendering, reconcile: (a) the palette import names
(`PAPER/INK/ACCENT/MUTED/GOOD/BAD` — imported with a dark-theme fallback), (b) how
`BeatScene` loads the matching `bost.json` and renders `self.narrate(beat)`
captions, and (c) the `self.pace(seconds)` signature and whether `construct`
should be overridden. Then render and frame-check.

## Honesty
Counterexamples are to Baum–Connes **with coefficients**, not the plain
conjecture. Attributions are limited to J.-B. Bost (the conjecture's namesake)
and V. Lafforgue (Banach KK-theory / injectivity); no other dates or bounds are
claimed.
