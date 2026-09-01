# Bombieri–Lang conjecture — explainer

A ~90 second, diagram-first explainer. Two files plus this note:

- `bombieri-lang.json` — the spec (name, subtitle, statement, tex, `background[]`,
  `why[]`, `impact[]`, and a `narration{}` line per beat).
- `sc_bombieri-lang.py` — `class ConjectureVideo(BeatScene)` importing the shared
  kit from `viz.py`. One diagram per beat; each beat calls `self.narrate(<beat>)`
  first and `self.close_beat()` last, with `self.pace(...)` for waits. No close /
  call-to-action beat (appended downstream).

## The idea, in one picture

The conjecture: **on a variety of general type over a number field, the rational
points are not Zariski dense.** The centerpiece `background` beat draws the
*genus trichotomy for curves*, the case we understand:

| curve | Kodaira | rational points | status |
|-------|---------|-----------------|--------|
| genus 0 (conic) | κ = −∞ | dense | classical |
| genus 1 (elliptic) | κ = 0 | finitely generated group | Mordell–Weil |
| genus ≥ 2 (general type) | κ = dim | **finitely many** | Faltings, 1983 |

Bombieri–Lang is the conjectural extension of the genus≥ 2 finiteness to varieties
of general type in every dimension (open for dim ≥ 2).

## Data is computed, not hard-coded

- genus 0: rational points on `x^2+y^2=1` via `t ↦ ((1-t^2)/(1+t^2), 2t/(1+t^2))`.
- genus 1: the exact group law on `y^2 = x^3 - 2`, generator `P=(3,5)`, doubled to
  `2P = (129/100, -383/1000)` (exact; `(129/100)^3 - 2 = 146689/1000000 = (383/1000)^2`).
- genus 2: rational Weierstrass points of `y^2 = x(x-1)(x-2)(x-3)(x-4)`.

## Facts (all verifiable)

- **Faltings' theorem** (Mordell conjecture), 1983 — THEOREM.
- **Mordell–Weil**: `E(K)` is a finitely generated abelian group — THEOREM.
- **Bombieri–Lang** — CONJECTURE, proven only for curves, open in dimension ≥ 2.
- **Caporaso–Harris–Mazur**, 1997: Bombieri–Lang implies a uniform bound `N(g,K)`
  on `#C(K)` for all genus-g curves — THEOREM (conditional implication).

## ⚠ Unverified — checklist before merge

This was authored with **no network and no render container**, so the scene is
*not yet rendered*. Please:

1. Reconcile with the real `viz.py`: confirm the `BeatScene` API — how it locates
   `bombieri-lang.json` (a defensive `slug = "bombieri-lang"` class attribute is
   set; adjust if it uses a different mechanism) and the exact signatures of
   `narrate` / `close_beat` / `pace`. Swap the local `COLOR_*` constants for the
   `viz` palette names.
2. Render with the podman/docker command from the kit README and extract a few
   frames; fix any overlap / off-screen in the `background` triptych and the
   `impact` boxes.
3. Check the narration lines total ~90s across the five beats.
