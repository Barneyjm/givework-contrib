# Andrica's Conjecture -- explainer

A ~90-second, diagram-first explainer for **Andrica's conjecture**:

> For consecutive primes p_n < p_{n+1},  sqrt(p_{n+1}) - sqrt(p_n) < 1.

Proposed by Dorin Andrica (1986). **Open.** No counterexample has ever been
found; the largest observed value is sqrt(11) - sqrt(7) ~= 0.6708, at the gap
from 7 to 11.

## Files
- `andrica.json` -- the spec (name, subtitle, statement, tex, background/why/impact,
  and a one-line-per-beat narration script).
- `sc_andrica.py` -- `ConjectureVideo(BeatScene)`, importing the shared kit from
  `viz.py`. Five diagram beats: **title**, **statement**, **background**, **why**,
  **impact**. No close beat (the shared call-to-action outro is appended downstream).

## The five pictures
1. **title** -- the curve y=sqrt(x) emerges with primes ticked; the inequality caption.
2. **statement** -- y=sqrt(x); the 7->11 rise (~0.67) braced against a unit `1` bar.
3. **background** -- *the anchor*: scatter of A_n = sqrt(p_{n+1})-sqrt(p_n) vs n, the
   red conjecture ceiling y=1, and the gold record dot at ~0.67. The points hug the floor.
4. **why** -- A_n < 1  <=>  g_n < 2*sqrt(p_n)+1: prime-gap bars sitting under the
   rising 2*sqrt(p_n)+1 envelope, which they never touch.
5. **impact** -- the gap exponent line: Andrica needs 1/2 = 0.500, while the best
   proven unconditional bound is p_n^0.525 (Baker-Harman-Pintz, 2001) -- the open sliver.

All prime data is **computed live** from a sieve in `sc_andrica.py`, so the picture
cannot drift from the arithmetic.

## Render (from the video/ kit dir, per the top-level README)
Use the podman/docker command from `video/README.md`, e.g.

```
podman run --rm -v "$PWD":/work -w /work <kit-image> \
  manim -qm andrica/explainer/sc_andrica.py ConjectureVideo
```

Then extract a few frames to confirm every beat is legible and nothing overlaps
or runs off-screen.

## Reviewer notes (authoring run had no network + no interpreter)
The scene was written against the **documented** kit contract only
(`BeatScene`, `self.narrate("<beat>")` first, `self.close_beat()` last,
`self.pace(...)` between) and uses standard Manim for every visual. Before
publishing, please confirm against `sc_collatz.py`:
- how `BeatScene` binds its JSON spec (a `spec`/`spec_name`/`json_spec` class attr
  is set, plus the `andrica.json` filename convention -- keep whichever the kit uses);
- the exact signatures of `narrate` / `pace` / `close_beat`.

## Facts (all verifiable)
- Record max A_n = sqrt(11) - sqrt(7) ~= 0.6708 at the 7->11 gap.
- Equivalence: A_n < 1  iff  g_n = p_{n+1}-p_n < 2*sqrt(p_n) + 1.
- Best proven unconditional gap bound: g_n << p_n^0.525 (Baker-Harman-Pintz, 2001);
  since 0.525 > 0.500 it does not reach Andrica.
- Even the Riemann Hypothesis gives only g_n << sqrt(p_n) * log(p_n) -- a log factor short.
- The conjecture is unproven.
