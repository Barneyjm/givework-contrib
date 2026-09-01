# Brennan's conjecture — diagram-first explainer

`ConjectureVideo(BeatScene)` — a ~90 second, five-beat explainer where an
animation carries each idea and narration is only a caption.

## The beats (each one is a picture)

| beat | what is drawn |
| --- | --- |
| **title** | a Cartesian grid bent into the unit disk by the conformal map `w = tanh(z)` — cells curve, angles stay 90° |
| **statement** | domain `Ω` —f→ disk `𝔻`, then `∫_Ω |f'|^p dA < ∞` with the open window `(4/3, 4)` drawn on a computed `p`-axis |
| **background** | the extremal **slit** domain: distance level-sets crowd the tip, and the tip computation `∫₀¹ r^(1−p/2) dr < ∞ ⇺ p < 4` |
| **why** | harmonic measure crowding the slit-tip image, beside the duality `∫_Ω|f'|^p = ∫_𝔻|g'|^{2−p}` and `B(−2)=1` |
| **impact** | the `p`-axis with both endpoints marked **sharp** and the `p = 4` end flagged **open** |

## The mathematics (all displayed values are verifiable)

- Statement: for a conformal `f: Ω → 𝔻` of a simply connected domain,
  `∫_Ω |f'|^p dA < ∞` for `4/3 < p < 4` (Brennan, 1978).
- Slit tip: a `2π` corner is straightened by a square root, `f(z) ~ (z−z₀)^(1/2)`,
  so `|f'| ~ r^(−1/2)` and `∫₀¹ r^(−p/2)·r dr = ∫₀¹ r^(1−p/2) dr < ∞ ⇺ 1−p/2 > −1 ⇺ p < 4`.
- Duality (`g = f⁻¹`, change of variables): `∫_Ω |f'|^p dA = ∫_𝔻 |g'|^{2−p} dA`,
  hence `∫_𝔻 |g'|^{−t} dA < ∞` for `t < 2`; the borderline `t = 2` (`p = 4`) is the deep case.
- Equivalent to the universal integral means spectrum satisfying `B(−2) = 1`.
- Honest status of the problem: sharp at both endpoints; known on a sub-range; the
  hard end near `p = 4` remains open. (No specific current-best numeric bound is
  asserted here.)

Geometry is computed from these facts (the `tanh` map, the `4/3` and `4`
endpoints) rather than hard-coded, so the picture cannot drift from the arithmetic.

## Rendering

The scene imports the shared kit (`from viz import BeatScene`), so `viz.py` must be
importable at render time. Place `sc_brennan.py` + `brennan.json` alongside the kit
(or add the kit directory to `PYTHONPATH`), then, using the container image from the
kit README:

```sh
podman run --rm -v "$PWD:/work" -w /work docker.io/manimcommunity/manim:stable \
  manim -qm sc_brennan.py ConjectureVideo
# extract a few frames to check legibility / no overlap:
#   ffmpeg -i media/videos/sc_brennan/720p30/ConjectureVideo.mp4 -vf fps=1 frame_%02d.png
```

(Use the exact command / image pinned by the kit's own README if it differs.)

## Reconcile before publishing

This scene was authored without the kit in hand (the run had no network). Before
merge, confirm against the real `viz.py`:

1. `self.narrate(beat)` / `self.close_beat()` / `self.pace(...)` signatures.
2. How `BeatScene` locates the spec (I set class attrs `slug` / `spec` /
   `spec_path = "brennan"` as a best guess).
3. Whether to swap the local hex palette constants for the kit's named palette.

All drawing uses standard Manim CE only, so nothing depends on un-fetched helpers.
