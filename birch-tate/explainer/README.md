# Birch–Tate conjecture — explainer

Diagram-first ~90s explainer for the **Birch–Tate conjecture**:

> For a totally real number field `F`,  `|K₂(O_F)| = w₂(F) · |ζ_F(−1)|`.

## Files
- `birch-tate.json` — the spec (name, subtitle, statement, tex, background[], why[], impact[],
  and a `narration{}` script with one spoken line per beat).
- `sc_birch-tate.py` — `class ConjectureVideo(BeatScene)` importing the shared kit from `viz.py`.
  Five beats: `title`, `statement`, `background`, `why`, `impact`. No close beat (the shared
  call-to-action outro is appended downstream).

## The picture
1. **title** — a bridge forms between two shores: *K-theory* (algebra) and *ζ-values* (analysis).
2. **statement** — the equation is assembled term-by-term, each glossed (order of a group / weight /
   zeta value).
3. **background** — split screen: left, `K₂(O_F)` as a finite group of Steinberg symbols `{a,b}`;
   right, the Dedekind zeta function and its value at `s = −1`.
4. **why** — a **balance scale** for `F = ℚ`: left pan `|K₂(ℤ)| = 2`, right pan
   `24 · (1/12) = 2`. The beam stays level — the click.
5. **impact** — the bridge is solid except one highlighted plank at the **prime 2** (the 2-torsion gap).

All displayed numbers are **computed** in the scene with `fractions`
(`ζ(−1) = −B₂/2 = −1/12`, `w₂(ℚ) = 24`, product `= 2 = |K₂(ℤ)|`), with an `assert` guarding
against drift — they are never hard-coded.

## Facts (all verifiable)
- `K₂(ℤ) ≅ ℤ/2ℤ`, so `|K₂(ℤ)| = 2`.
- `ζ(−1) = −1/12`; `w₂(ℚ) = 24` (largest `N` with `(ℤ/N)×` of exponent dividing 2); `24 · 1/12 = 2`.
- For totally real `F`, `ζ_F(−1) ∈ ℚ` (Siegel–Klingen).
- **Status:** the odd part is a theorem — the Iwasawa Main Conjecture (Mazur–Wiles for abelian
  fields, Wiles for totally real fields) together with Quillen–Lichtenbaum (Voevodsky–Rost /
  norm-residue). The **2-primary part** is the delicate remainder; the conjecture stands **proven
  up to 2-torsion**. Named for Bryan Birch and John Tate. (No specific year is asserted.)

## Render
Use the podman/docker command from the kit `video/README.md`, targeting `ConjectureVideo` in
`sc_birch-tate.py`, then extract a few frames to confirm legibility and non-overlap.

## ⚠️ Verification caveat (must reconcile before publishing)
This scene was authored **without network access to the shared kit**, so:
- the palette uses **standard Manim colors** as a fallback — swap `PAL_*` for the `viz.py`
  palette constants to match house style;
- `self.narrate("<beat>")` is assumed to pull its caption text from `birch-tate.json` by beat key;
  confirm the loading mechanism and that keys `title/statement/background/why/impact` line up;
- the scene has **not been rendered** — render and frame-check before publishing.
