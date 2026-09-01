# Berry–Tabor conjecture — explainer

A ~90-second, diagram-first explainer. The animation carries the idea; captions
and narration are secondary.

## Files
- `berry-tabor.json` — the spec: name, subtitle, statement, tex, and the
  `background[]`, `why[]`, `impact[]` caption arrays plus a one-line `narration`
  script per beat.
- `sc_berry-tabor.py` — `ConjectureVideo(BeatScene)`, importing the shared kit
  from `viz.py`. Five beats: `title`, `statement`, `background`, `why`, `impact`
  (the shared call-to-action outro is appended downstream, so there is no close
  beat here).

## The idea
The **Berry–Tabor conjecture** (Berry & Tabor, 1977) says that the energy levels
of a *generic integrable* quantum system behave, statistically, like a **Poisson
process**: the nearest-neighbor spacings follow `P(s) = e^{-s}`, with **no level
repulsion**. This is one half of the quantum-chaos dichotomy — the other half
(Bohigas–Giannoni–Schmit) says *chaotic* systems instead follow random-matrix
(Wigner–Dyson) statistics, whose spacings vanish at `s = 0`. The conjecture
remains **open in general**; it is proved only for special families.

## The picture (why it clicks)
The canonical integrable example is the rectangular billiard / flat torus, whose
levels are pure arithmetic:

    lambda_{m,n} = m^2/a^2 + n^2/b^2 ,   m, n >= 1 .

The scene **computes** this spectrum for a generic (irrational) squared aspect
ratio `b^2/a^2 = phi` (the golden ratio), unfolds the bulk into nearest-neighbor
spacings, histograms them, and overlays `e^{-s}`. The bars land on the
exponential, and a cluster of near-zero spacings makes the absence of repulsion
visible. The final beat puts this Poisson curve beside the Wigner curve
`(pi/2) s e^{-pi s^2/4}` (which vanishes at `s = 0`).

All displayed data is derived from the arithmetic at scene load — nothing about
the histogram is hardcoded, so the picture cannot drift from the numbers.

## Render
Place `sc_berry-tabor.py` and `berry-tabor.json` beside the kit's `viz.py`, then
run the podman/docker Manim command documented in the top-level `video/README.md`
of the kit, targeting scene `ConjectureVideo`. Extract a few frames and confirm
the lattice+ellipse beat and the two-panel impact beat are legible and free of
overlap.

## Facts (all verifiable)
- Berry & Tabor stated the conjecture in 1977 (\"Level clustering in the regular
  spectrum\").
- Poisson nearest-neighbor spacing law: `P(s) = e^{-s}` (no repulsion).
- Wigner surmise (GOE): `P(s) = (pi/2) s e^{-pi s^2 / 4}` (linear repulsion at
  small `s`).
- The conjecture is still open in general.
