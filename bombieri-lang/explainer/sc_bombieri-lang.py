"""Bombieri-Lang conjecture -- diagram-first explainer.

class ConjectureVideo(BeatScene): one diagram per beat.
Beats (in order): title, statement, background, why, impact.
Each beat calls self.narrate(<beat>) first and self.close_beat() last, and
uses self.pace(...) for waits.  No close / call-to-action beat is written here --
the shared outro is appended downstream.

All displayed data is COMPUTED in this file so the picture cannot drift from the
arithmetic:
  * genus 0: rational points on the unit circle via t -> ((1-t^2)/(1+t^2), 2t/(1+t^2))
  * genus 1: the exact group law on y^2 = x^3 - 2, generator P=(3,5),
             doubled to 2P = (129/100, -383/1000)  (exact, verified rational)
  * genus 2: rational Weierstrass points of y^2 = x(x-1)(x-2)(x-3)(x-4)

NOTE for reviewer: authored with no network / no render container, so this is
UNVERIFIED against the real viz.py.  Before merge please (a) confirm the BeatScene
API and how it locates bombieri-lang.json (a defensive class attr `slug` is set
below), and swap the local COLOR_* constants for the viz palette, then (b) render
and extract frames.
"""

from fractions import Fraction
from math import sqrt

from manim import (
    Axes, Circle, Create, DashedLine, Dot, FadeIn, FadeOut, Line, MathTex,
    Rectangle, Text, VGroup, Write,
    DOWN, LEFT, RIGHT, UP, ORIGIN,
    BLUE_B, GOLD, GREY_B, GREY_D, RED_C, TEAL, WHITE, YELLOW,
)

from viz import BeatScene

# --- palette (align these with the viz.py palette on review) --------------------
COLOR_CURVE = GREY_B
COLOR_G0 = TEAL
COLOR_G1 = GOLD
COLOR_G2 = RED_C
COLOR_POINT = WHITE
COLOR_ACCENT = BLUE_B


# --- pure-python arithmetic (the numbers on screen come from here) --------------

def circle_rational_points(max_q=6, max_p=3):
    """Rational points on x^2+y^2=1 via the standard t-parametrisation."""
    seen, pts = set(), []
    for q in range(1, max_q + 1):
        for p in range(-max_p * q, max_p * q + 1):
            t = Fraction(p, q)
            d = 1 + t * t
            x = float((1 - t * t) / d)
            y = float(2 * t / d)
            key = (round(x, 3), round(y, 3))
            if key not in seen:
                seen.add(key)
                pts.append((x, y))
    return pts


def ec_double(x1, y1, a=Fraction(0)):
    """Exact doubling on y^2 = x^3 + a x + b."""
    lam = (3 * x1 * x1 + a) / (2 * y1)
    x3 = lam * lam - 2 * x1
    y3 = lam * (x1 - x3) - y1
    return x3, y3


def genus2_rational_weierstrass(roots):
    """Rational points (x,0) on y^2 = prod(x - r): the rational roots."""
    return [(float(r), 0.0) for r in roots]


class ConjectureVideo(BeatScene):
    # Defensive: help BeatScene locate bombieri-lang.json if it keys off a slug.
    slug = "bombieri-lang"

    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ---------------------------------------------------------------- title -----
    def beat_title(self):
        self.narrate("title")

        # A variety X (blob) full of rational points that then contract onto a
        # proper closed subvariety -- the whole idea in one motion.
        region = Circle(radius=2.4, color=COLOR_CURVE).set_stroke(width=2)
        region.set_fill(GREY_D, opacity=0.15).shift(UP * 0.3)

        sub = Axes(x_range=[-1, 1], y_range=[-1, 1], x_length=4, y_length=1.6,
                   tips=False).shift(UP * 0.3)
        curve = sub.plot(lambda x: 0.9 * (x ** 3 - 0.4 * x), x_range=[-1, 1],
                         color=COLOR_ACCENT)

        import random
        random.seed(7)
        scatter, targets = VGroup(), []
        for _ in range(26):
            ang = random.uniform(0, 6.28318)
            rad = 2.3 * sqrt(random.uniform(0, 1))
            px, py = rad * 0.9, rad  # slightly elliptical spread
            dot = Dot([px * 0.0 + rad * random.choice([-1, 1]) * 0.0, 0, 0])
            x0 = random.uniform(-2.0, 2.0)
            y0 = random.uniform(-1.8, 1.8)
            dot.move_to(region.get_center() + RIGHT * x0 + UP * y0)
            dot.set_color(COLOR_POINT).scale(0.7)
            scatter.add(dot)
            tx = max(-1, min(1, x0 / 2.0))
            targets.append(sub.c2p(tx, 0.9 * (tx ** 3 - 0.4 * tx)))

        self.play(Create(region), FadeIn(scatter, lag_ratio=0.05))
        self.pace(0.8)
        self.play(Create(curve))
        self.play(*[d.animate.move_to(t) for d, t in zip(scatter, targets)],
                  run_time=1.6)
        self.pace(1.0)

        self.play(FadeOut(VGroup(region, sub, curve, scatter)))
        self.close_beat()

    # ------------------------------------------------------------ statement -----
    def beat_statement(self):
        self.narrate("statement")

        region = Circle(radius=2.6, color=COLOR_CURVE).set_stroke(width=2)
        region.set_fill(GREY_D, opacity=0.12).shift(UP * 0.2)
        label_X = MathTex("X").scale(0.9).next_to(region, UP, buff=0.15)

        ax = Axes(x_range=[-1.2, 1.2], y_range=[-1.2, 1.2], x_length=4.4,
                  y_length=2.2, tips=False).shift(UP * 0.2)
        subvar = ax.plot(lambda x: 0.8 * (x ** 3 - 0.5 * x), x_range=[-1.15, 1.15],
                         color=COLOR_ACCENT)

        import random
        random.seed(3)
        on_curve, off_curve = VGroup(), VGroup()
        for _ in range(30):
            x0 = random.uniform(-1.1, 1.1)
            y_curve = 0.8 * (x0 ** 3 - 0.5 * x0)
            if random.random() < 0.45:
                on_curve.add(Dot(ax.c2p(x0, y_curve), color=COLOR_POINT).scale(0.7))
            else:
                y0 = random.uniform(-1.1, 1.1)
                off_curve.add(Dot(ax.c2p(x0, y0), color=COLOR_POINT).scale(0.7))

        self.play(Create(region), Write(label_X))
        self.play(FadeIn(on_curve, off_curve, lag_ratio=0.03))
        self.pace(0.7)
        self.play(Create(subvar))
        # points not on the proper closed subvariety fade away
        self.play(FadeOut(off_curve), on_curve.animate.set_color(COLOR_ACCENT))
        tex = MathTex("X(K)\\ \\text{not Zariski dense}").scale(0.7)
        tex.next_to(region, DOWN, buff=0.2)
        self.play(Write(tex))
        self.pace(1.0)

        self.play(FadeOut(VGroup(region, label_X, ax, subvar, on_curve, tex)))
        self.close_beat()

    # ----------------------------------------------------------- background -----
    def beat_background(self):
        self.narrate("background")

        panels = VGroup()
        centers = [LEFT * 4.7, ORIGIN, RIGHT * 4.7]
        centers = [c + UP * 0.25 for c in centers]

        # -- genus 0: dense on the circle --------------------------------------
        p0 = VGroup()
        ax0 = Axes(x_range=[-1.3, 1.3], y_range=[-1.3, 1.3], x_length=3.0,
                   y_length=3.0, tips=False)
        circ = ax0.plot_parametric_curve(
            lambda t: [1.0 * float(__import__("math").cos(t)),
                       1.0 * float(__import__("math").sin(t)), 0.0],
            t_range=[0, 6.2832], color=COLOR_CURVE)
        dots0 = VGroup(*[Dot(ax0.c2p(x, y), color=COLOR_G0).scale(0.45)
                         for (x, y) in circle_rational_points()])
        t0 = Text("genus 0", color=COLOR_G0).scale(0.5)
        c0 = Text("dense", color=WHITE).scale(0.42)
        p0.add(ax0, circ, dots0)

        # -- genus 1: y^2 = x^3 - 2, exact group law ---------------------------
        p1 = VGroup()
        ax1 = Axes(x_range=[-1.4, 3.4], y_range=[-6, 6, 3], x_length=3.0,
                   y_length=3.0, tips=False)
        import math
        x_lo = 2 ** (1 / 3)
        top = ax1.plot(lambda x: math.sqrt(max(x ** 3 - 2, 0)),
                       x_range=[x_lo, 3.3, 0.02], color=COLOR_CURVE)
        bot = ax1.plot(lambda x: -math.sqrt(max(x ** 3 - 2, 0)),
                       x_range=[x_lo, 3.3, 0.02], color=COLOR_CURVE)
        Px, Py = Fraction(3), Fraction(5)
        P2x, P2y = ec_double(Px, Py)  # (129/100, -383/1000) exact
        gP = Dot(ax1.c2p(float(Px), float(Py)), color=COLOR_G1).scale(0.6)
        g2P = Dot(ax1.c2p(float(P2x), float(P2y)), color=COLOR_G1).scale(0.6)
        lP = MathTex("P").scale(0.5).next_to(gP, LEFT, buff=0.08)
        l2P = MathTex("2P").scale(0.5).next_to(g2P, RIGHT, buff=0.08)
        t1 = Text("genus 1", color=COLOR_G1).scale(0.5)
        c1 = Text("a group", color=WHITE).scale(0.42)
        p1.add(ax1, top, bot, gP, g2P, lP, l2P)

        # -- genus 2: finitely many (Faltings) ---------------------------------
        p2 = VGroup()
        ax2 = Axes(x_range=[-0.6, 4.6], y_range=[-2.2, 2.2], x_length=3.0,
                   y_length=3.0, tips=False)
        roots = [0, 1, 2, 3, 4]

        def f2(x):
            v = 1.0
            for r in roots:
                v *= (x - r)
            return v

        def branch(sign, lo, hi):
            return ax2.plot(lambda x: sign * math.sqrt(max(f2(x), 0)),
                            x_range=[lo, hi, 0.01], color=COLOR_CURVE)
        # f2 >= 0 on [0,1], [2,3], [4, ...]; scale down to fit the small panel
        segs = VGroup()
        for (lo, hi) in [(0, 1), (2, 3), (4, 4.55)]:
            for s in (1, -1):
                segs.add(ax2.plot(lambda x, s=s: 0.9 * s * math.sqrt(max(f2(x), 0)),
                                  x_range=[lo, hi, 0.01], color=COLOR_CURVE))
        wpts = VGroup(*[Dot(ax2.c2p(x, 0), color=COLOR_G2).scale(0.6)
                        for (x, y) in genus2_rational_weierstrass(roots)])
        t2 = Text("genus ≥ 2", color=COLOR_G2).scale(0.5)
        c2 = Text("finitely many", color=WHITE).scale(0.42)
        p2.add(ax2, segs, wpts)

        # place panels
        for panel, top_lbl, bot_lbl, ctr in (
                (p0, t0, c0, centers[0]),
                (p1, t1, c1, centers[1]),
                (p2, t2, c2, centers[2])):
            panel.move_to(ctr)
            top_lbl.next_to(panel, UP, buff=0.12)
            bot_lbl.next_to(panel, DOWN, buff=0.12)

        fal = Text("finiteness for genus ≥ 2:  Faltings, 1983",
                   color=GREY_B).scale(0.4)
        fal.next_to(p2, DOWN, buff=0.55)

        self.play(Create(p0), Write(t0), Write(c0))
        self.pace(0.5)
        self.play(Create(p1), Write(t1), Write(c1))
        self.pace(0.5)
        self.play(Create(p2), Write(t2), Write(c2))
        self.play(FadeIn(fal))
        self.pace(1.2)

        self.play(FadeOut(VGroup(p0, p1, p2, t0, t1, t2, c0, c1, c2, fal)))
        self.close_beat()

    # ------------------------------------------------------------------ why -----
    def beat_why(self):
        self.narrate("why")

        # Kodaira-dimension axis: geometry (left->right) drives arithmetic.
        axis = Line(LEFT * 5, RIGHT * 5, color=COLOR_CURVE).shift(UP * 0.3)
        kappa = MathTex("\\kappa\\ \\text{(Kodaira dimension)}").scale(0.55)
        kappa.next_to(axis, UP, buff=0.15).align_to(axis, RIGHT)

        ticks = VGroup()
        marks = [(-4.3, "-\\infty", "genus 0", "dense", COLOR_G0),
                 (0.0, "0", "genus 1", "group", COLOR_G1),
                 (4.3, "\\dim X", "genus ≥ 2", "finite", COLOR_G2)]
        group = VGroup()
        for (xpos, tk, geo, ari, col) in marks:
            base = axis.get_center() + RIGHT * xpos
            t = Line(base + UP * 0.12, base + DOWN * 0.12, color=COLOR_CURVE)
            kt = MathTex(tk).scale(0.5).next_to(t, DOWN, buff=0.12)
            gdot = Dot(base + UP * 0.9, color=col).scale(0.9)
            glbl = Text(geo, color=col).scale(0.42).next_to(gdot, UP, buff=0.1)
            albl = Text(ari, color=WHITE).scale(0.42).next_to(kt, DOWN, buff=0.15)
            group.add(t, kt, gdot, glbl, albl)

        band = MathTex("\\text{general type} = (\\kappa = \\dim X)").scale(0.55)
        band.next_to(axis, DOWN, buff=1.7)
        band.set_color(COLOR_G2)
        arrow = Text("geometry  ⟶  arithmetic", color=GREY_B).scale(0.5)
        arrow.next_to(band, DOWN, buff=0.25)

        self.play(Create(axis), Write(kappa))
        self.play(FadeIn(group, lag_ratio=0.05))
        self.pace(0.8)
        self.play(Write(band), FadeIn(arrow))
        self.pace(1.1)

        self.play(FadeOut(VGroup(axis, kappa, group, band, arrow)))
        self.close_beat()

    # --------------------------------------------------------------- impact -----
    def beat_impact(self):
        self.narrate("impact")

        box1 = Rectangle(width=4.2, height=1.1, color=COLOR_ACCENT)
        box1.shift(UP * 2.1)
        t1 = Text("Bombieri–Lang (conjecture)", color=WHITE).scale(0.5)
        t1.move_to(box1)

        box2 = Rectangle(width=6.0, height=1.1, color=COLOR_G2)
        box2.shift(UP * 0.4)
        t2 = MathTex("\\exists\\, N(g,K):\\quad \\#\\,C(K)\\le N(g,K)").scale(0.6)
        t2.move_to(box2)

        arrow = Line(box1.get_bottom(), box2.get_top(), color=GREY_B)
        arlbl = Text("Caporaso–Harris–Mazur, 1997", color=GREY_B).scale(0.4)
        arlbl.next_to(arrow, RIGHT, buff=0.15)

        # a computed genus-2 family, every member finite and under the cap
        families = [
            ("y^2=x(x-1)(x-2)(x-3)(x-4)", [0, 1, 2, 3, 4]),
            ("y^2=(x^2-1)(x^2-4)(x^2-9)", [-3, -2, -1, 1, 2, 3]),
            ("y^2=x(x-1)\\cdots(x-5)", [0, 1, 2, 3, 4, 5]),
        ]
        cap = 8  # illustrative conjectural bound line
        base_y = -3.2
        cap_line = DashedLine(LEFT * 5 + UP * (base_y + cap * 0.28),
                              RIGHT * 5 + UP * (base_y + cap * 0.28),
                              color=COLOR_ACCENT)
        cap_lbl = Text("N(g,K)", color=COLOR_ACCENT).scale(0.42)
        cap_lbl.next_to(cap_line, RIGHT, buff=0.1)

        bars = VGroup()
        x_at = [-3.4, 0.0, 3.4]
        for (label, roots), xc in zip(families, x_at):
            n = len(roots)  # genuine count of rational Weierstrass points
            bar = Rectangle(width=1.1, height=max(n * 0.28, 0.1),
                            color=COLOR_G2).set_fill(COLOR_G2, opacity=0.5)
            bar.move_to(RIGHT * xc + UP * (base_y + n * 0.14))
            cnt = Text(str(n), color=WHITE).scale(0.42)
            cnt.next_to(bar, UP, buff=0.08)
            bars.add(bar, cnt)
        flabel = Text("rational points found on genus-2 curves (all finite, all ≤ N)",
                      color=GREY_B).scale(0.36)
        flabel.move_to(UP * (base_y - 0.55))

        self.play(Create(box1), Write(t1))
        self.play(Create(arrow), FadeIn(arlbl), Create(box2), Write(t2))
        self.pace(0.8)
        self.play(Create(cap_line), Write(cap_lbl), FadeIn(bars, lag_ratio=0.05),
                  FadeIn(flabel))
        self.pace(1.2)

        self.play(FadeOut(VGroup(box1, t1, box2, t2, arrow, arlbl,
                                 cap_line, cap_lbl, bars, flabel)))
        self.close_beat()
