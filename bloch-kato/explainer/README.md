# Bloch–Kato (Tamagawa number conjecture) — explainer

A ~90-second, diagram-first explainer for the **Bloch–Kato conjecture**, i.e. the
**Tamagawa number conjecture** on special values of motivic L-functions. (Not to be
confused with the Bloch–Kato *norm residue* theorem in Milnor K-theory — different result.)

## Files
- `bloch-kato.json` — spec: name, subtitle, statement, `tex`, `background[]`, `why[]`,
  `impact[]`, and a `narration{}` script with one spoken line per beat.
- `sc_bloch-kato.py` — Manim scene `ConjectureVideo(BeatScene)` importing the shared kit
  from `viz.py`. Beats: `title, statement, background, why, impact`. Each beat calls
  `self.narrate(<beat>)` first and `self.close_beat()` last; `self.pace(...)` holds between
  animations. No close beat is written — the shared call-to-action outro is appended downstream.

## The picture
The centerpiece (background beat) draws the conjecture's **oldest shadow**, the analytic
class number formula, for the Gaussian field `Q(i)`:

- `zeta_{Q(i)}(s) = zeta(s) * beta(s)`, so `Res_{s=1} zeta_{Q(i)} = beta(1) = pi/4` —
  animated as **Leibniz's alternating series** converging to `pi/4` (partial sums are
  computed in the scene, not hard-coded);
- the **class number formula** `2^{r1}(2pi)^{r2} h R / (w sqrt|d|)` with
  `r1=0, r2=1, h=1, R=1, w=4, |d|=4` evaluates to `2pi/8 = pi/4`.

Two independent routes meet at `pi/4`. The other beats show the schematic L-value =
period · regulator · #(Galois cohomology) with Tamagawa number 1 (statement), the upgrade
from Beilinson's “up to a rational” to Bloch–Kato's exact factor over `zeta` special values
(why), and a status tree — class number formula and Tate motives proven, BSD and the general
case open (impact).

## Facts (all verifiable)
- Conjecture formulated by S. Bloch and K. Kato, *L-functions and Tamagawa numbers of
  motives*, in **The Grothendieck Festschrift, Vol. I (1990)**.
- `beta(1) = pi/4` (Leibniz); `Res_{s=1} zeta_{Q(i)} = pi/4` via the analytic class number
  formula — both computed independently in the scene.
- `zeta(2)=pi^2/6`, `zeta(4)=pi^4/90`, `zeta(-1)=-1/12`, `zeta(-3)=1/120`.
- The conjecture for the motive `h^1(E)` of an elliptic curve is the Birch and
  Swinnerton-Dyer conjecture. Proven cases include the class number formula and
  Tate / Dirichlet motives; the general conjecture is open.

## Render
Use the podman/docker Manim command from `video/README.md`, e.g. render
`ConjectureVideo` from `sc_bloch-kato.py`, then extract a few frames per beat to confirm
diagrams are legible and nothing overlaps or runs off-screen.

## Status / caveats for the next contributor
- This scene was **authored but not rendered** by the original contributor: that run was
  non-interactive with no shell/Manim, and could not fetch the shared kit. Before merge,
  (1) confirm `BeatScene` and the `narrate/close_beat/pace` signatures + import path against
  the real `viz.py`, and (2) render + frame-check. The scene deliberately draws with plain
  Manim primitives and a small local palette, so it depends on the kit only for those three
  documented methods.
