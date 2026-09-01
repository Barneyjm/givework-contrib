# Big-line-big-clique -- diagram-first explainer

A ~90 second explainer for the **big-line-big-clique conjecture**, built on the
shared givework video kit (`video/viz.py`).

> For all k and l, every sufficiently large finite planar point set contains
> l collinear points **or** k points that are pairwise mutually visible.

## Files
- `big-line-big-clique.json` -- the beat spec: `name`, `subtitle`, `statement`,
  `tex`, `background[]`, `why[]`, `impact[]`, and a `narration{}` script with one
  spoken line per beat (title, statement, background, why, impact).
- `sc_big-line-big-clique.py` -- `ConjectureVideo(BeatScene)`, five beats, each a
  computed diagram (no close beat; the shared outro is appended downstream).

## The idea in one picture
Model the point set as the **integer lattice**, where p and q see each other iff
`gcd(|dx|, |dy|) == 1` (otherwise a lattice point sits on the open segment).
Then a full grid **row** is a set of collinear points -- the "big line", where
the largest mutually-visible set is only 2 -- and a **unit square** is a
4-clique of pairwise-visible points. The scene draws both inside one point set,
making the conjecture's dichotomy concrete. Every edge is generated from
`visible()`; the blocked/visible cases are guarded by `assert`, so the picture
cannot drift from the arithmetic.

### Beats
1. **title** -- a computed visibility "star" from the grid centre.
2. **statement** -- a 5x5 lattice showing a 5-point collinear row (big line) and
   a unit-square K4 (4-clique) at once.
3. **background** -- the blocker: the middle of three collinear points breaks the
   outer pair (red/blocked), while a neighbour and an off-line point stay visible.
4. **why** -- a grid growing 3x3 -> 4x4 -> 5x5; the longest line grows with the
   side length, so a big set cannot keep every line short.
5. **impact** -- the full computed visibility graph with a clique and a line
   highlighted inside it.

## Rendering
This contribution was authored with **no network and no code execution**, so it
has **not been rendered here**. Render with the podman/docker command in
`video/README.md`; the scene class is `ConjectureVideo`. After rendering, extract
a few frames and confirm the lattice stays above the caption band and nothing
overlaps or runs off-screen.

## Assumptions to verify against the kit
- `BeatScene` provides `narrate(beat)`, `close_beat()`, `pace(seconds)` and loads
  the spec. Spec discovery is assumed to be by slug next to the scene; a
  `SPEC = "big-line-big-clique"` class attribute is included as a hint -- adjust
  if the kit uses a different loader hook.
- Colours are local hex constants; swap for the kit palette if house style needs.
- `tex` is provided for kits that render it; the scene itself uses `Text` (no
  LaTeX) to stay render-robust.

## Fact-check before publishing
- The conjecture is commonly attributed to Kara, Por and Wood (2005); re-verify
  the citation.
- Stated facts: visibility = the open segment is empty of set points; the largest
  clique on a line is 2; general position => the whole set is one clique; the
  conjecture is **open in general**.
