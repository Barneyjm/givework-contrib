# Beilinson conjecture -- explainer

A ~90-second, diagram-first explainer. The animation carries the idea; captions
are short.

## The one picture

A **regulator is the covolume of a lattice**, and every rung of the
special-values program reads the same law:

> (special L-value) = (rational number) x (that covolume).

- **units** in the log embedding -> Dirichlet regulator (class number formula)
- **rational points** under the Neron-Tate height -> BSD regulator
- **motivic cohomology** inside Deligne cohomology -> Beilinson regulator

## Beats

1. **title** -- a schematic `L(M,s)` touching zero at an integer point `s=n`
   (order of vanishing = rank), and the color-coded law `L*(M,n) = c . R(M)`.
2. **statement** -- a 2D lattice with a shaded fundamental parallelogram whose
   area `|det[v1 v2]|` is computed live: the regulator as a covolume.
3. **background** -- `F = Q(sqrt2)`: the unit `eps = 1+sqrt2` plotted in the log
   embedding on the norm line `x+y=0`; segment length `R = log(1+sqrt2) = 0.8814`;
   the class number formula residue `= 0.6232`, computed in code. **Proven.**
4. **why** -- the real locus of the elliptic curve `37a: y^2+y=x^3-x` (rank 1),
   generator `P=(0,0)` marked; the regulator is the Neron-Tate height. BSD is a
   Millennium Problem, **known only for analytic rank 0 and 1**.
5. **impact** -- a four-rung staircase (Dirichlet, Borel `s>=2`, BSD, Beilinson),
   each carrying a covolume icon under the shared banner.

Every displayed number is **computed from the arithmetic** in `sc_beilinson.py`
(via the `math` module), so the picture cannot drift from the math.

## What is proven vs conjectural

- Class number formula (Dirichlet) -- **theorem**.
- `zeta_F(s)` at integers `s>=2` (Borel) -- **theorem** (up to a rational factor).
- BSD -- **open** (Clay Millennium Problem); known for analytic rank 0 and 1.
- Beilinson's conjecture in general -- **open**.

## Rendering / verification (still to do)

This spec + scene were authored without network access to `video/viz.py` and
without a render pass. Before publishing:

1. Fetch the real `video/viz.py`; **swap the palette block** in `sc_beilinson.py`
   for the kit's color constants, and confirm the signatures of
   `self.narrate`, `self.pace`, and `self.close_beat`.
2. Render with the podman/docker command from `video/README.md` and extract a
   few frames; check every beat is legible and nothing overlaps or runs
   off-screen (tune `.scale(...)` / `.shift(...)` as needed).

Do **not** add a close/CTA beat -- the shared call-to-action outro is appended
downstream.
