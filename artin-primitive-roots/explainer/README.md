# Artin's conjecture on primitive roots — explainer

A ~90-second, diagram-first explainer built on the shared `viz.py` kit.

## Files
- `artin-primitive-roots.json` — the spec: name, subtitle, statement, `tex`, `background[]`,
  `why[]`, `impact[]`, and one spoken `narration` line per beat (title, statement,
  background, why, impact).
- `sc_artin-primitive-roots.py` — `class ConjectureVideo(BeatScene)`, importing the shared
  kit from `viz.py`. Beats run in order; each calls `self.narrate("<beat>")` first and
  `self.close_beat()` last, with `self.pace(...)` between. No close/outro beat is written
  here — the shared call-to-action is appended downstream.

## The idea, drawn
`g` is a **primitive root** mod a prime `p` exactly when its powers sweep **every** nonzero
remainder — i.e. `ord_p(g) = p − 1`. The picture is the doubling map `x → 2x (mod p)` drawn
as chords on a ring of the residues `1..p−1`:
- **mod 11**: `1,2,4,8,5,10,9,7,3,6` → one closed 10-cycle through *all* residues, so 2 is a
  primitive root.
- **mod 7**: `1,2,4` → stalls (order 3 ≠ 6), missing `3,5,6`.

The `why` beat plots the **running fraction** of primes for which 2 is a primitive root; it
converges to **Artin's constant ≈ 0.3739558**. Orbits and the density curve are **computed at
render time** from a sieve, so the animation cannot drift from the arithmetic.

## Facts (all verifiable)
- Under the **Generalized Riemann Hypothesis**, **Hooley (1967)** proved the conjecture with
  the predicted density.
- Unconditionally it is open for **every single** integer `g`.
- **Heath-Brown (1986)**: at most two primes can be exceptions ⇒ at least one of `2, 3, 5` is
  a primitive root for infinitely many primes — but which one is not known.
- `−1` (order 2) and perfect squares (always quadratic residues) can never have order `p−1`,
  which is why they are excluded.

## Rendering
Render with the repository's podman/docker Manim command (see `video/README.md`), targeting
`ConjectureVideo` in `sc_artin-primitive-roots.py`, then extract a few frames to confirm the
diagrams are legible and nothing overlaps or runs off-screen.

> Status: authored without a render pass (the authoring environment had no sandbox/network).
> Before publishing, align the placeholder palette constants at the top of the scene with
> `viz.py`, confirm the `narrate`/`pace`/`close_beat` signatures, and render to verify.
