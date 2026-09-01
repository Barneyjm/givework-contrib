"""Bochner-Riesz conjecture -- diagram-first explainer.

Scene: ConjectureVideo(BeatScene). Five beats, each carried by an animation:
  title      - the tapering multiplier (1-|xi|^2)_+^delta as a smoothing knob
  statement  - the frequency ball's radial taper + the exact L^p window (n=2)
  background - Bochner-Riesz summation of a square wave: ringing melts as delta grows
  why        - the allowed 1/p window widening to the critical index
  impact     - Bochner-Riesz atop Fourier restriction and the Kakeya problem

Every displayed number is COMPUTED from the arithmetic, never hard-coded, so the
picture cannot drift from the mathematics.

Contract (from the authoring kit): each beat calls self.narrate(\"<beat>\") first and
self.close_beat() last; self.pace(...) spaces the waits. No close beat is written --
the shared call-to-action outro is appended downstream.
"""

import numpy as np
from manim import *

from viz import BeatScene

# Local palette (kept independent of kit-internal names so the scene renders even
# if palette constants are renamed; swap for the kit palette to match house style).
ACCENT = "#4FC3F7"  # cool blue  -- the multiplier / frequency side
WARM = "#FFB74D"    # amber      -- delta, the reconstruction
GOOD = "#81C784"    # green      -- the allowed region
MUTED = "#90A4AE"   # grey       -- axes, targets
INK = "#ECEFF1"     # near-white -- labels


# --- mathematics, computed not hard-coded ------------------------------------

def mult(r, delta):
    """Radial Bochner-Riesz multiplier profile (1 - r^2)_+^delta, r = |xi|/R."""
    b = 1.0 - r * r
    return b ** delta if b > 0 else 0.0


def br_square(x, R, delta):
    """Bochner-Riesz mean (order delta, radius R) of the odd square wave.

    Square wave = sum over odd k of (4/pi)(1/k) sin(kx); the Bochner-Riesz mean
    weights term k by (1 - (k/R)^2)_+^delta.  delta=0 is the sharp partial sum
    (Gibbs ringing); larger delta smooths it.
    """
    s = 0.0
    k = 1
    while k < R:
        w = 1.0 - (k / R) ** 2
        if w > 0:
            s += (4.0 / np.pi) * np.sin(k * x) / k * (w ** delta)
        k += 2
    return s


def p_window(n, delta):
    """Exact open L^p interval (lower, upper); upper=inf past the critical index."""
    lower = 2 * n / (n + 1 + 2 * delta)
    denom = n - 1 - 2 * delta
    upper = 2 * n / denom if denom > 0 else np.inf
    return lower, upper


def inv_p_halfwidth(n, delta):
    """Half-width of the allowed 1/p window: |1/p - 1/2| < (1+2delta)/(2n)."""
    return (1 + 2 * delta) / (2 * n)


class ConjectureVideo(BeatScene):
    SLUG = "bochner-riesz"  # harmless hint; kit loads bochner-riesz.json by convention

    def construct(self):
        self.title_beat()
        self.statement_beat()
        self.background_beat()
        self.why_beat()
        self.impact_beat()

    # -- 1. title: the multiplier as a knob -----------------------------------
    def title_beat(self):
        self.narrate("title")

        axes = Axes(
            x_range=[0, 1.3, 0.5], y_range=[0, 1.15, 0.5],
            x_length=6.5, y_length=3.4,
            axis_config={"include_tip": False, "color": MUTED},
        ).shift(DOWN * 0.4)
        xlab = axes.get_x_axis_label(MathTex(r"|\xi|/R", color=INK).scale(0.7))
        ylab = axes.get_y_axis_label(MathTex(r"m(\xi)", color=INK).scale(0.7))

        dtr = ValueTracker(0.25)
        curve = always_redraw(lambda: axes.plot(
            lambda r: mult(r, dtr.get_value()),
            x_range=[0, 1.29, 0.01], color=ACCENT,
        ))
        dlbl = always_redraw(lambda: MathTex(
            rf"\delta = {dtr.get_value():.2f}", color=WARM,
        ).scale(0.85).next_to(axes, UP, buff=0.15).shift(RIGHT * 2.0))

        self.play(Create(axes), FadeIn(xlab), FadeIn(ylab))
        self.play(Create(curve), FadeIn(dlbl))
        self.play(dtr.animate.set_value(2.0), run_time=2.6)
        self.play(dtr.animate.set_value(0.5), run_time=1.6)
        self.pace(1)
        self.play(*[FadeOut(m) for m in (axes, xlab, ylab, curve, dlbl)])
        self.close_beat()

    # -- 2. statement: frequency ball + exact L^p window ----------------------
    def statement_beat(self):
        self.narrate("statement")

        n, delta = 2, 0.0
        R = 2.1
        rings = VGroup()
        segments = 20
        for i in range(segments, 0, -1):
            outer = R * i / segments
            inner = R * (i - 1) / segments
            w = mult((outer + inner) / (2 * R), 1.0)  # taper the shading itself
            rings.add(Annulus(
                inner_radius=inner, outer_radius=outer,
                color=ACCENT, fill_opacity=0.12 + 0.8 * w, stroke_width=0,
            ))
        ball = VGroup(rings, Circle(radius=R, color=ACCENT, stroke_width=2))
        ball.to_edge(LEFT, buff=0.9).shift(UP * 0.2)
        ball_lbl = MathTex(r"\xi\text{-space}", color=MUTED).scale(0.6).next_to(ball, UP, buff=0.15)

        lo, hi = p_window(n, delta)  # n=2, delta=0  ->  4/3, 4  (computed)
        nl = NumberLine(
            x_range=[1, 5, 1], length=5.0, include_numbers=True,
            color=MUTED, decimal_number_config={"num_decimal_places": 0},
        ).to_edge(RIGHT, buff=0.9).shift(DOWN * 0.6)
        left_x, right_x = nl.number_to_point(lo)[0], nl.number_to_point(hi)[0]
        band = Rectangle(
            width=right_x - left_x, height=0.55, color=GOOD,
            fill_opacity=0.35, stroke_width=0,
        ).move_to([(left_x + right_x) / 2, nl.get_center()[1], 0])
        plbl = MathTex(r"p", color=INK).scale(0.7).next_to(nl, RIGHT, buff=0.15)
        endpts = MathTex(
            rf"\tfrac{{2n}}{{n+1+2\delta}}={lo:.3f}", r"\;<\;p\;<\;",
            rf"\tfrac{{2n}}{{n-1-2\delta}}={hi:.0f}", color=INK,
        ).scale(0.55).next_to(nl, UP, buff=0.35)
        caption = MathTex(rf"n={n},\ \delta={delta:.0f}", color=WARM).scale(0.65)
        caption.next_to(band, DOWN, buff=0.3)

        self.play(FadeIn(ball, shift=RIGHT * 0.3), FadeIn(ball_lbl))
        self.play(Create(nl), FadeIn(plbl))
        self.play(FadeIn(endpts, shift=DOWN * 0.2))
        self.play(GrowFromCenter(band), FadeIn(caption))
        self.pace(1)
        self.play(*[FadeOut(m) for m in (ball, ball_lbl, nl, plbl, band, endpts, caption)])
        self.close_beat()

    # -- 3. background: summability, ringing melting as delta grows -----------
    def background_beat(self):
        self.narrate("background")

        axes = Axes(
            x_range=[-np.pi, np.pi, np.pi / 2], y_range=[-1.45, 1.45, 1],
            x_length=9.5, y_length=3.8,
            axis_config={"include_tip": False, "color": MUTED},
        ).shift(DOWN * 0.25)

        # target square wave (the thing we are trying to reconstruct)
        target = VGroup(
            Line(axes.c2p(-np.pi, -1), axes.c2p(0, -1)),
            Line(axes.c2p(0, 1), axes.c2p(np.pi, 1)),
            DashedLine(axes.c2p(0, -1), axes.c2p(0, 1)),
        ).set_color(MUTED)

        R = 15
        dtr = ValueTracker(0.0)
        approx = always_redraw(lambda: axes.plot(
            lambda x: br_square(x, R, dtr.get_value()),
            x_range=[-np.pi + 0.001, np.pi - 0.001, 0.02], color=WARM,
        ))
        dlbl = always_redraw(lambda: MathTex(
            rf"\delta = {dtr.get_value():.2f}", color=WARM,
        ).scale(0.85).next_to(axes, UP, buff=0.1).shift(RIGHT * 2.4))

        self.play(Create(axes), Create(target))
        self.play(Create(approx), FadeIn(dlbl))
        self.pace(1)  # linger on the Gibbs ringing at delta = 0
        self.play(dtr.animate.set_value(2.0), run_time=3.4)
        self.pace(1)
        self.play(*[FadeOut(m) for m in (axes, target, approx, dlbl)])
        self.close_beat()

    # -- 4. why: the 1/p window widening to the critical index ----------------
    def why_beat(self):
        self.narrate("why")

        n = 3
        nl = NumberLine(
            x_range=[0, 1, 0.25], length=9.5, include_numbers=True, color=MUTED,
            decimal_number_config={"num_decimal_places": 2},
        ).shift(DOWN * 0.2)
        axis_lbl = MathTex(r"1/p", color=INK).scale(0.75).next_to(nl, RIGHT, buff=0.2)
        mid = DashedLine(
            nl.number_to_point(0.5) + UP * 0.6, nl.number_to_point(0.5) + DOWN * 0.6,
            color=ACCENT,
        )
        mid_lbl = MathTex(r"p=2", color=ACCENT).scale(0.6).next_to(mid, UP, buff=0.1)
        rule = MathTex(
            r"\left|\tfrac{1}{p}-\tfrac{1}{2}\right| < \tfrac{1+2\delta}{2n}", color=INK,
        ).scale(0.85).to_edge(UP, buff=0.9)

        dtr = ValueTracker(0.05)

        def band_maker():
            hw = inv_p_halfwidth(n, dtr.get_value())
            a, b = max(0.0, 0.5 - hw), min(1.0, 0.5 + hw)
            xa, xb = nl.number_to_point(a)[0], nl.number_to_point(b)[0]
            r = Rectangle(
                width=max(xb - xa, 0.001), height=0.6, color=GOOD,
                fill_opacity=0.4, stroke_width=0,
            ).move_to([(xa + xb) / 2, nl.get_center()[1], 0])
            return r

        band = always_redraw(band_maker)
        dlbl = always_redraw(lambda: MathTex(
            rf"n={n},\ \delta={dtr.get_value():.2f}", color=WARM,
        ).scale(0.75).next_to(nl, DOWN, buff=0.5))

        self.play(Write(rule))
        self.play(Create(nl), FadeIn(axis_lbl), Create(mid), FadeIn(mid_lbl))
        self.play(FadeIn(band), FadeIn(dlbl))
        self.pace(1)
        # grow delta to the critical index (n-1)/2 = 1, where the window fills (0,1)
        self.play(dtr.animate.set_value((n - 1) / 2), run_time=3.2)
        crit = MathTex(r"\delta=\tfrac{n-1}{2}:\ \text{all }1<p<\infty", color=GOOD)
        crit.scale(0.65).next_to(dlbl, DOWN, buff=0.2)
        self.play(FadeIn(crit))
        self.pace(1)
        self.play(*[FadeOut(m) for m in (rule, nl, axis_lbl, mid, mid_lbl, band, dlbl, crit)])
        self.close_beat()

    # -- 5. impact: the chain Bochner-Riesz => restriction => Kakeya ----------
    def impact_beat(self):
        self.narrate("impact")

        # Bochner-Riesz icon: a small tapering ball
        br_rings = VGroup()
        for i in range(10, 0, -1):
            w = mult((i - 0.5) / 10, 1.0)
            br_rings.add(Annulus(
                inner_radius=0.07 * (i - 1), outer_radius=0.07 * i,
                color=ACCENT, fill_opacity=0.15 + 0.8 * w, stroke_width=0,
            ))
        br_icon = VGroup(br_rings, Circle(radius=0.7, color=ACCENT, stroke_width=2))

        # Restriction icon: a sphere with a highlighted band (restricting F.T. to it)
        restr_icon = VGroup(
            Circle(radius=0.7, color=MUTED, stroke_width=2),
            Arc(radius=0.7, start_angle=PI / 6, angle=2 * PI / 3, color=WARM, stroke_width=6),
            Dot(color=WARM, radius=0.05),
        )

        # Kakeya icon: thin needles through a point, pointing every direction
        needles = VGroup()
        for deg in range(0, 180, 30):
            needle = Rectangle(width=1.4, height=0.09, color=GOOD, fill_opacity=0.5, stroke_width=0)
            needle.rotate(deg * DEGREES)
            needles.add(needle)
        kak_icon = VGroup(needles)

        icons = VGroup(br_icon, restr_icon, kak_icon).arrange(RIGHT, buff=1.7).shift(UP * 0.3)
        names = VGroup(
            Text("Bochner-Riesz", font_size=22, color=INK),
            Text("Restriction", font_size=22, color=INK),
            Text("Kakeya", font_size=22, color=INK),
        )
        for lbl, ic in zip(names, icons):
            lbl.next_to(ic, DOWN, buff=0.3)

        arr1 = MathTex(r"\Rightarrow", color=MUTED).scale(1.1)
        arr1.move_to((br_icon.get_right() + restr_icon.get_left()) / 2)
        arr2 = MathTex(r"\Rightarrow", color=MUTED).scale(1.1)
        arr2.move_to((restr_icon.get_right() + kak_icon.get_left()) / 2)

        status = Text("n = 2 solved  ·  n ≥ 3 open", font_size=24, color=WARM)
        status.to_edge(DOWN, buff=0.7)

        self.play(FadeIn(br_icon, scale=0.8), FadeIn(names[0]))
        self.play(Write(arr1), FadeIn(restr_icon, scale=0.8), FadeIn(names[1]))
        self.play(Write(arr2), FadeIn(kak_icon, scale=0.8), FadeIn(names[2]))
        self.play(FadeIn(status, shift=UP * 0.2))
        self.pace(1)
        self.play(*[FadeOut(m) for m in (icons, names, arr1, arr2, status)])
        self.close_beat()
