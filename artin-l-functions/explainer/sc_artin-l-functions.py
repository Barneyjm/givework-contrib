"""Artin conjecture (L-functions) - diagram-first explainer.

Scene: ConjectureVideo(BeatScene), five beats: title, statement, background,
why, impact. The mathematics is DRAWN, not listed.

The central 'why' beat COMPUTES real values at render time from truncated
Dirichlet series and graphs them, so the picture cannot drift from the
arithmetic:
  * zeta(s) = eta(s) / (1 - 2^{1-s})   -> a genuine simple pole at s = 1
  * L(s, chi), chi = Legendre symbol mod 23 (a nontrivial character)
                                       -> entire: smooth and finite everywhere
Sanity checks of the eta formula: zeta(1/2) ~= -1.4603, zeta(2) = pi^2/6.

Render (see video/README.md), e.g.:
  podman run --rm -v \"$PWD\":/work -w /work <manim-image> \\
      manim -qm sc_artin-l-functions.py ConjectureVideo

NOTE: the shared kit (viz.py) supplies BeatScene, self.narrate(beat),
self.close_beat(), self.pace(t). Everything else here is core Manim, and the
colors below are local constants; swap them for the kit palette if desired.
"""

from manim import *
from viz import BeatScene

# --- local palette (dark-background friendly; replace with kit palette) ---
INK = "#ECECEC"
MUTED = "#9AA0A6"
WARM = "#E4572E"   # the pole / the trivial representation
COOL = "#3D9BE9"   # entire / nontrivial representations
GOLD = "#F4B942"
GREEN = "#4CAF7D"


# --------------------------------------------------------------------------
# Honest, computed number theory (truncated Dirichlet series).
# --------------------------------------------------------------------------
def _eta(s, N=4000):
    """Dirichlet eta: sum (-1)^{n-1} n^{-s}. Converges for s > 0."""
    total = 0.0
    for n in range(1, N + 1):
        total += (1.0 if n % 2 == 1 else -1.0) * n ** (-s)
    return total


def zeta(s):
    """zeta(s) = eta(s) / (1 - 2^{1-s}); simple pole at s = 1."""
    denom = 1.0 - 2.0 ** (1.0 - s)
    if abs(denom) < 1e-9:
        return 1e9
    return _eta(s) / denom


def _legendre23(n):
    """Legendre symbol (n / 23): +1, -1, or 0. A nontrivial character mod 23."""
    r = n % 23
    if r == 0:
        return 0
    return 1 if pow(r, 11, 23) == 1 else -1


def L_chi(s, N=6900):
    """Dirichlet L-function of the character (./23). Entire (no pole).
    N is a multiple of the period 23 so whole periods cancel cleanly."""
    total = 0.0
    for n in range(1, N + 1):
        c = _legendre23(n)
        if c:
            total += c * n ** (-s)
    return total


def _clamp(v, lo=-6.3, hi=6.3):
    return max(lo, min(hi, v))


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ------------------------------------------------------------------
    def _card(self, label_tex, sub, color):
        box = RoundedRectangle(corner_radius=0.12, width=3.0, height=1.5,
                               stroke_color=color, fill_color=color,
                               fill_opacity=0.10)
        lab = MathTex(label_tex, color=INK).scale(0.75)
        cap = Text(sub, font_size=17, color=color)
        inner = VGroup(lab, cap).arrange(DOWN, buff=0.14)
        return VGroup(box, inner)

    # ------------------------------------------------------------------ 1
    def beat_title(self):
        self.narrate("title")

        plane = NumberPlane(
            x_range=[-2, 3, 1], y_range=[-2, 2, 1],
            x_length=8.0, y_length=4.6,
            background_line_style={"stroke_color": MUTED,
                                   "stroke_opacity": 0.14},
            axis_config={"stroke_color": MUTED, "stroke_opacity": 0.5},
        ).shift(UP * 0.2)
        re_lab = MathTex(r"\mathrm{Re}\,s", color=MUTED).scale(0.5)
        re_lab.next_to(plane.x_axis.get_end(), DOWN, buff=0.12)
        im_lab = MathTex(r"\mathrm{Im}\,s", color=MUTED).scale(0.5)
        im_lab.next_to(plane.y_axis.get_end(), RIGHT, buff=0.12)

        obj = MathTex(r"L(s,\rho)", color=INK).scale(1.3)
        obj.move_to(plane.c2p(-1.05, 1.15))

        pole_pt = plane.c2p(1, 0)
        star = Star(n=6, outer_radius=0.16, color=WARM,
                    fill_color=WARM, fill_opacity=1.0).move_to(pole_pt)
        ring = Circle(radius=0.42, color=WARM,
                      stroke_opacity=0.7).move_to(pole_pt)
        s1 = MathTex(r"s=1", color=WARM).scale(0.7)
        s1.next_to(pole_pt, DOWN + RIGHT, buff=0.18)
        q = Text("pole?", font_size=22, color=WARM)
        q.next_to(pole_pt, UP, buff=0.5)

        self.play(Create(plane), FadeIn(re_lab), FadeIn(im_lab))
        self.play(Write(obj))
        self.play(FadeIn(star, scale=0.4), Create(ring), FadeIn(s1))
        self.play(FadeIn(q, shift=DOWN * 0.2))
        self.pace(1.0)

        grp = VGroup(plane, re_lab, im_lab, obj, star, ring, s1, q)
        self.play(FadeOut(grp))
        self.close_beat()

    # ------------------------------------------------------------------ 2
    def beat_statement(self):
        self.narrate("statement")

        top = MathTex(r"\zeta_L(s)=\zeta(s)\,\cdot\,L(s,\varepsilon)"
                      r"\,\cdot\,L(s,\rho)^{2}", color=INK).scale(0.95)
        top.to_edge(UP, buff=1.05)
        ctx = Text("L = splitting field of  x^3 - x - 1,   Gal(L/Q) = S_3",
                   font_size=20, color=MUTED)
        ctx.next_to(top, DOWN, buff=0.22)

        triv = self._card(r"\mathbf{1}\ \to\ \zeta(s)",
                          "pole at s = 1", WARM)
        sgn = self._card(r"\varepsilon\ \to\ L(s,\varepsilon)",
                         "entire (Dirichlet)", COOL)
        std = self._card(r"\rho\ \to\ L(s,\rho)^{2}",
                         "entire?  (Artin)", GOLD)
        row = VGroup(triv, sgn, std).arrange(RIGHT, buff=0.55)
        row.next_to(ctx, DOWN, buff=0.7)

        connectors = VGroup(*[
            Line(top.get_bottom(), c[0].get_top(),
                 stroke_color=MUTED, stroke_opacity=0.5)
            for c in (triv, sgn, std)
        ])

        self.play(Write(top))
        self.play(FadeIn(ctx, shift=UP * 0.1))
        self.play(Create(connectors), run_time=0.8)
        self.play(LaggedStart(*[FadeIn(c, shift=UP * 0.2) for c in row],
                              lag_ratio=0.35))
        self.play(Indicate(triv[0], color=WARM, scale_factor=1.05),
                  Indicate(std[0], color=GOLD, scale_factor=1.05))
        self.pace(1.0)

        grp = VGroup(top, ctx, connectors, row)
        self.play(FadeOut(grp))
        self.close_beat()

    # ------------------------------------------------------------------ 3
    def beat_background(self):
        self.narrate("background")

        euler = MathTex(r"L(s,\rho)=\prod_{p}\ \det\!\big(1-\rho(\mathrm{Frob}_p)"
                        r"\,p^{-s}\big)^{-1}", color=INK).scale(0.9)
        euler.to_edge(UP, buff=1.1)

        primes = [2, 3, 5, 7, 11]
        toks = VGroup(*[
            VGroup(
                Circle(radius=0.34, color=COOL, fill_color=COOL,
                       fill_opacity=0.12),
                MathTex(str(p), color=INK).scale(0.7),
            ) for p in primes
        ]).arrange(RIGHT, buff=0.5)
        toks.next_to(euler, DOWN, buff=0.7)
        pl = Text("one factor per prime", font_size=19, color=MUTED)
        pl.next_to(toks, DOWN, buff=0.2)

        # convergence half-plane
        plane = NumberPlane(
            x_range=[-1, 3, 1], y_range=[-1.6, 1.6, 1],
            x_length=5.2, y_length=3.0,
            background_line_style={"stroke_color": MUTED,
                                   "stroke_opacity": 0.12},
            axis_config={"stroke_color": MUTED, "stroke_opacity": 0.5},
        )
        plane.to_edge(DOWN, buff=1.15).shift(LEFT * 3.0)
        strip = Rectangle(width=(plane.c2p(3, 0)[0] - plane.c2p(1, 0)[0]),
                          height=plane.height,
                          stroke_width=0, fill_color=COOL, fill_opacity=0.16)
        strip.move_to([(plane.c2p(3, 0)[0] + plane.c2p(1, 0)[0]) / 2,
                       plane.get_center()[1], 0])
        conv = Text("Re(s) > 1: converges", font_size=18, color=COOL)
        conv.next_to(plane, UP, buff=0.12)

        arrow = Arrow(plane.get_right() + RIGHT * 0.1,
                      plane.get_right() + RIGHT * 1.7,
                      color=WARM, buff=0.1)
        brauer = VGroup(
            Text("Brauer:", font_size=20, color=WARM),
            Text("meromorphic on all of C", font_size=18, color=INK),
            Text("(poles allowed)", font_size=17, color=WARM),
        ).arrange(DOWN, buff=0.12)
        brauer.next_to(arrow, RIGHT, buff=0.2)

        self.play(Write(euler))
        self.play(LaggedStart(*[FadeIn(t, shift=UP * 0.2) for t in toks],
                              lag_ratio=0.25), FadeIn(pl))
        self.play(Create(plane), FadeIn(strip), FadeIn(conv))
        self.play(GrowArrow(arrow), FadeIn(brauer, shift=RIGHT * 0.2))
        self.pace(1.0)

        grp = VGroup(euler, toks, pl, plane, strip, conv, arrow, brauer)
        self.play(FadeOut(grp))
        self.close_beat()

    # ------------------------------------------------------------------ 4
    def beat_why(self):
        self.narrate("why")

        axes = Axes(
            x_range=[0, 2, 0.5], y_range=[-6, 6, 3],
            x_length=8.6, y_length=5.1, tips=False,
            axis_config={"color": MUTED, "include_numbers": True,
                         "font_size": 20},
        ).shift(UP * 0.35 + LEFT * 0.4)
        xlab = MathTex("s", color=MUTED).scale(0.7)
        xlab.next_to(axes.x_axis.get_end(), DOWN, buff=0.15)

        # asymptote at s = 1
        asymptote = DashedLine(axes.c2p(1, -6), axes.c2p(1, 6),
                               color=WARM, stroke_opacity=0.55)

        # zeta(s): two branches around the pole (computed)
        z_left = axes.plot(lambda s: _clamp(zeta(s)),
                           x_range=[0.35, 0.965, 0.01], color=WARM)
        z_right = axes.plot(lambda s: _clamp(zeta(s)),
                            x_range=[1.035, 2.0, 0.01], color=WARM)
        # L(s, chi): entire (computed)
        l_curve = axes.plot(lambda s: _clamp(L_chi(s)),
                            x_range=[0.35, 2.0, 0.01], color=COOL)

        pole_txt = Text("pole at s = 1", font_size=20, color=WARM)
        pole_txt.next_to(axes.c2p(1, 6), UP, buff=0.1)

        # legend
        z_key = Line(ORIGIN, RIGHT * 0.5, color=WARM)
        z_t = MathTex(r"\zeta(s)", color=INK).scale(0.6)
        z_t.next_to(z_key, RIGHT, buff=0.15)
        l_key = Line(ORIGIN, RIGHT * 0.5, color=COOL)
        l_t = MathTex(r"L(s,\chi)\ \text{entire}", color=INK).scale(0.6)
        l_t.next_to(l_key, RIGHT, buff=0.15)
        legend = VGroup(VGroup(z_key, z_t),
                        VGroup(l_key, l_t)).arrange(DOWN, aligned_edge=LEFT,
                                                    buff=0.2)
        legend.to_corner(UR, buff=0.5)

        self.play(Create(axes), FadeIn(xlab))
        self.play(FadeIn(legend))
        self.play(Create(asymptote))
        self.play(Create(z_left), Create(z_right), run_time=1.4)
        self.play(FadeIn(pole_txt, shift=DOWN * 0.15))
        self.play(Create(l_curve), run_time=1.4)
        self.play(Flash(axes.c2p(1.5, _clamp(L_chi(1.5))), color=COOL,
                        line_length=0.15))
        self.pace(1.0)

        grp = VGroup(axes, xlab, asymptote, z_left, z_right, l_curve,
                     pole_txt, legend)
        self.play(FadeOut(grp))
        self.close_beat()

    # ------------------------------------------------------------------ 5
    def beat_impact(self):
        self.narrate("impact")

        n1 = self._card(r"\rho\ \text{automorphic}", "Langlands", COOL)
        n2 = self._card(r"L(s,\rho)\ \text{entire}", "automorphic L", GREEN)
        n3 = self._card(r"\text{Artin conjecture}", "resolved", GOLD)
        chain = VGroup(n1, n2, n3).arrange(RIGHT, buff=1.15)
        chain.shift(UP * 0.5)

        a1 = Arrow(n1[0].get_right(), n2[0].get_left(), color=MUTED, buff=0.12)
        a2 = Arrow(n2[0].get_right(), n3[0].get_left(), color=MUTED, buff=0.12)

        b_known = VGroup(
            Text("1-dim: proven", font_size=19, color=GREEN),
            Text("(Artin reciprocity)", font_size=16, color=MUTED),
        ).arrange(DOWN, buff=0.08)
        b_open = VGroup(
            Text("general: open", font_size=19, color=WARM),
            Text("some 2-dim known", font_size=16, color=MUTED),
        ).arrange(DOWN, buff=0.08)
        badges = VGroup(b_known, b_open).arrange(RIGHT, buff=2.4)
        badges.next_to(chain, DOWN, buff=1.0)

        cornerstone = Text("cornerstone of non-abelian class field theory",
                           font_size=20, color=INK)
        cornerstone.next_to(badges, DOWN, buff=0.55)

        self.play(FadeIn(n1, shift=UP * 0.2))
        self.play(GrowArrow(a1), FadeIn(n2, shift=UP * 0.2))
        self.play(GrowArrow(a2), FadeIn(n3, shift=UP * 0.2))
        self.play(FadeIn(badges, shift=UP * 0.15))
        self.play(Write(cornerstone))
        self.pace(1.0)

        grp = VGroup(chain, a1, a2, badges, cornerstone)
        self.play(FadeOut(grp))
        self.close_beat()
