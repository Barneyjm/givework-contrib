'''Diagram-first explainer for the Gauss circle problem.

Centerpiece: an actual integer lattice with an expanding circle. As the radius
grows, the points inside are highlighted and tallied live, racing the smooth
area pi*r^2. Then the error term E(r) = N(r) - pi*r^2 is plotted as its own
oscillating quantity, wrapped in a conjectured sqrt(r) envelope and the wider
r^0.63 envelope that is all anyone has proven. The exponent race, Gauss to
Sierpinski in 1906 to Huxley in 2003, creeps toward one-half without reaching it.

Every count on screen is computed by lattice_count() rather than hard-coded, so
the picture can never drift from the arithmetic.
'''

import math

import numpy as np

from viz import (
    BeatScene, PAPER, INK, RED, BLUE, YELLOW, GREEN,
    TITLE_KW, BODY_KW, MONO_KW, eyebrow, caption, fit_width, mathtex,
)
from manim import *


def lattice_count(r):
    '''Number of integer points (x, y) with x^2 + y^2 <= r^2. Computed, never guessed.'''
    r2 = r * r
    rmax = int(math.floor(r))
    c = 0
    for x in range(-rmax, rmax + 1):
        xx = x * x
        for y in range(-rmax, rmax + 1):
            if xx + y * y <= r2:
                c += 1
    return c


class ConjectureVideo(BeatScene):
    def build(self):
        self.beat_title(extra_build=self._title_flourish)
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # --- shared helpers ---------------------------------------------------
    def _mlabel(self, tex, fallback, scale=0.75, color=INK):
        m = mathtex(tex, color=color, scale=scale)
        return m if m is not None else caption(fallback, scale * 0.7, color=color)

    def _icon_row(self, icon, text):
        t = caption(text, 0.46, max_w=9.0)
        return VGroup(icon, t).arrange(RIGHT, buff=0.5)

    # small lattice + circle under the title
    def _title_flourish(self, _):
        unit = 0.34
        dots = VGroup()
        for x in range(-4, 5):
            for y in range(-4, 5):
                inside = x * x + y * y <= 16
                d = Dot([x * unit, y * unit, 0.0], radius=0.035,
                        color=RED if inside else INK)
                d.set_opacity(0.95 if inside else 0.32)
                dots.add(d)
        circ = Circle(radius=4 * unit, color=BLUE, stroke_width=4)
        g = VGroup(dots, circ).shift(DOWN * 2.15)
        self.play(FadeIn(dots), Create(circ), run_time=1.2)
        return g

    # --- beat: statement --------------------------------------------------
    def beat_statement(self):
        self.narrate('statement')
        unit = 0.5
        grid = 6
        base = LEFT * 3.3 + DOWN * 0.2

        dots = {}
        dgroup = VGroup()
        for x in range(-grid, grid + 1):
            for y in range(-grid, grid + 1):
                d = Dot(base + np.array([x * unit, y * unit, 0.0]),
                        radius=0.045, color=INK).set_opacity(0.5)
                dots[(x, y)] = d
                dgroup.add(d)

        head = eyebrow('COUNT THE LATTICE POINTS INSIDE RADIUS r').to_edge(UP, buff=0.5)
        self.play(FadeIn(head), FadeIn(dgroup), run_time=0.9)

        rt = ValueTracker(0.001)
        circle = always_redraw(
            lambda: Circle(radius=rt.get_value() * unit, color=BLUE, stroke_width=5).move_to(base))

        r_lbl = caption('radius  r =', 0.5, color=INK)
        n_lbl = caption('points  N =', 0.5, color=RED, weight=BOLD)
        a_lbl = caption('area  π r² =', 0.5, color=BLUE, weight=BOLD)
        labels = VGroup(r_lbl, n_lbl, a_lbl).arrange(DOWN, aligned_edge=LEFT, buff=0.6)
        labels.move_to(RIGHT * 2.5 + UP * 0.7)

        r_num = DecimalNumber(0.0, num_decimal_places=1, color=INK, font_size=34)
        n_num = Integer(0, color=RED, font_size=46)
        a_num = DecimalNumber(0.0, num_decimal_places=1, color=BLUE, font_size=46)
        r_num.add_updater(lambda m: m.set_value(rt.get_value()).next_to(r_lbl, RIGHT, buff=0.25))
        n_num.add_updater(lambda m: m.set_value(lattice_count(rt.get_value())).next_to(n_lbl, RIGHT, buff=0.25))
        a_num.add_updater(lambda m: m.set_value(math.pi * rt.get_value() ** 2).next_to(a_lbl, RIGHT, buff=0.25))

        self.add(circle)
        self.play(FadeIn(labels), FadeIn(r_num), FadeIn(n_num), FadeIn(a_num), run_time=0.6)

        def color_dots(g):
            r2 = rt.get_value() ** 2
            for (x, y), d in dots.items():
                if x * x + y * y <= r2:
                    d.set_color(RED).set_opacity(0.95)
                else:
                    d.set_color(INK).set_opacity(0.4)

        dgroup.add_updater(color_dots)
        self.play(rt.animate.set_value(float(grid)),
                  run_time=min(6.5, self.pace(0.6, 4.5)), rate_func=linear)
        dgroup.remove_updater(color_dots)
        for m in (r_num, n_num, a_num):
            m.clear_updaters()

        tail = caption('the count hugs the area — but never lands exactly on it.',
                       0.44, weight=BOLD).to_edge(DOWN, buff=0.5)
        self.play(FadeIn(tail, shift=UP * 0.12), run_time=0.5)
        self.close_beat(0.6)
        circle.clear_updaters()
        self.play(FadeOut(VGroup(head, dgroup, circle, labels, r_num, n_num, a_num, tail)),
                  run_time=0.5)

    # --- beat: background -------------------------------------------------
    def beat_background(self):
        self.narrate('background')
        head = eyebrow('CARL FRIEDRICH GAUSS · EARLY 1800s').to_edge(UP, buff=0.55)
        sub = caption('the race to shrink the error exponent', 0.5, weight=BOLD).next_to(head, DOWN, buff=0.22)
        self.play(FadeIn(head), FadeIn(sub, shift=UP * 0.1), run_time=0.6)

        nl = NumberLine(x_range=[0.5, 1.0, 0.1], length=9.5, include_numbers=True,
                        font_size=24, decimal_number_config={'num_decimal_places': 1},
                        color=INK, stroke_width=3).shift(DOWN * 0.4)
        xlab = caption('error exponent   (smaller is better)', 0.42).next_to(nl, DOWN, buff=0.5)
        self.play(Create(nl), FadeIn(xlab), run_time=0.7)

        tline = DashedLine(nl.n2p(0.5) + UP * 1.3, nl.n2p(0.5) + DOWN * 0.55, color=GREEN, stroke_width=4)
        tlab = caption('conjectured limit  1/2', 0.42, color=GREEN, weight=BOLD).next_to(tline, UP, buff=0.12)
        self.play(Create(tline), FadeIn(tlab), run_time=0.6)

        marker = Triangle(color=RED, fill_opacity=1, stroke_width=0).scale(0.18).rotate(PI)
        marker.next_to(nl.n2p(1.0), UP, buff=0.08)
        steps = [
            (1.0, 'Gauss, ~1800s', 'exponent 1'),
            (2.0 / 3.0, 'Sierpinski, 1906', '2/3 ≈ 0.667'),
            (131.0 / 208.0, 'Huxley, 2003', '131/208 ≈ 0.630'),
        ]
        tag = VGroup()
        self.play(FadeIn(marker), run_time=0.3)
        for i, (v, name, val) in enumerate(steps):
            newtag = VGroup(caption(name, 0.42, weight=BOLD),
                            caption(val, 0.36).set_opacity(0.85)).arrange(DOWN, buff=0.08)
            newtag.next_to(nl.n2p(v), UP, buff=0.95)
            if i == 0:
                self.play(marker.animate.next_to(nl.n2p(v), UP, buff=0.08),
                          FadeIn(newtag), run_time=0.6)
            else:
                self.play(marker.animate.next_to(nl.n2p(v), UP, buff=0.08),
                          FadeOut(tag), FadeIn(newtag),
                          run_time=min(1.7, self.pace(0.3, 1.0)))
            tag = newtag
        gap = caption('still stuck near 0.63 — the gap down to 1/2 is open.',
                      0.44, color=RED, weight=BOLD).next_to(xlab, DOWN, buff=0.45)
        self.play(FadeIn(gap, shift=UP * 0.1), run_time=0.6)
        self.close_beat(0.6)
        self.play(FadeOut(VGroup(head, sub, nl, xlab, tline, tlab, marker, tag, gap)), run_time=0.5)

    # --- beat: why --------------------------------------------------------
    def beat_why(self):
        self.narrate('why')
        hdr = self._mlabel('E(r)=N(r)-\\pi r^{2}', 'E(r) = N(r) - pi r^2', scale=0.75)
        hdr.to_edge(UP, buff=0.5)
        self.play(FadeIn(hdr), run_time=0.5)

        axes = Axes(x_range=[0, 20, 5], y_range=[-9, 9, 3], x_length=10.5, y_length=4.5,
                    tips=False, axis_config=dict(color=INK, stroke_width=2.5),
                    x_axis_config=dict(include_numbers=True, font_size=20),
                    y_axis_config=dict(include_numbers=True, font_size=20)).shift(DOWN * 0.45)
        xlab = caption('radius r', 0.4).next_to(axes.x_axis.get_right(), DOWN, buff=0.15)
        self.play(Create(axes), FadeIn(xlab), run_time=0.7)

        rs = [1.0 + 0.06 * i for i in range(0, 318)]  # radius 1 to about 20
        evals = [lattice_count(r) - math.pi * r * r for r in rs]
        pts = [axes.c2p(r, max(-8.7, min(8.7, e))) for r, e in zip(rs, evals)]
        curve = VMobject(color=RED, stroke_width=2.5)
        curve.set_points_as_corners(pts)
        self.play(Create(curve), run_time=min(3.5, self.pace(0.4, 2.2)))

        conj = VGroup(
            axes.plot(lambda r: 1.3 * math.sqrt(r), x_range=[1, 20], color=GREEN, stroke_width=3),
            axes.plot(lambda r: -1.3 * math.sqrt(r), x_range=[1, 20], color=GREEN, stroke_width=3),
        )
        prov = VGroup(
            axes.plot(lambda r: 1.4 * r ** 0.63, x_range=[1, 20], color=BLUE, stroke_width=3),
            axes.plot(lambda r: -1.4 * r ** 0.63, x_range=[1, 20], color=BLUE, stroke_width=3),
        )
        conj = VGroup(*[DashedVMobject(c, num_dashes=44) for c in conj])
        prov = VGroup(*[DashedVMobject(c, num_dashes=44) for c in prov])

        clab = caption('conjectured: within √r', 0.42, color=GREEN, weight=BOLD)
        plab = caption('only proven: within r^0.63', 0.42, color=BLUE, weight=BOLD)
        legend = VGroup(plab, clab).arrange(DOWN, aligned_edge=LEFT, buff=0.2)
        legend.next_to(hdr, DOWN, buff=0.15).to_edge(LEFT, buff=0.7)

        self.play(Create(prov), FadeIn(plab), run_time=min(1.6, self.pace(0.4, 1.0)))
        self.play(Create(conj), FadeIn(clab), run_time=min(1.6, self.pace(0.5, 1.0)))

        hardy = caption(
            'Hardy, 1915: the swings are provably at least about √r — so the exponent can never drop below 1/2.',
            0.4, weight=BOLD).to_edge(DOWN, buff=0.45)
        self.play(FadeIn(hardy, shift=UP * 0.1), run_time=0.6)
        self.close_beat(0.6)
        self.play(FadeOut(VGroup(hdr, axes, xlab, curve, conj, prov, legend, hardy)), run_time=0.5)

    # --- beat: impact -----------------------------------------------------
    def beat_impact(self):
        self.narrate('impact')
        head = eyebrow('WHY THIS ONE CIRCLE MATTERS').to_edge(UP, buff=0.6)
        self.play(FadeIn(head), run_time=0.4)

        ico1 = VGroup()
        for x in range(-1, 2):
            for y in range(-1, 2):
                ico1.add(Dot([x * 0.16, y * 0.16, 0.0], radius=0.03, color=INK))
        ico1.add(Circle(radius=0.27, color=RED, stroke_width=4))
        ico2 = self._mlabel('d(n)', 'd(n)', scale=0.6, color=BLUE)
        ico3 = self._mlabel('\\sum', 'Σ', scale=0.95, color=GREEN)

        rows = VGroup(
            self._icon_row(ico1, 'The template for counting whole-number points inside any shape.'),
            self._icon_row(ico2, 'Its twin — the Dirichlet divisor problem — hides behind the same wall.'),
            self._icon_row(ico3, 'The exponential-sum methods built for it now power number theory.'),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.75).next_to(head, DOWN, buff=0.85)

        self.play(LaggedStart(*[FadeIn(r, shift=RIGHT * 0.3) for r in rows], lag_ratio=0.5),
                  run_time=min(3.5, self.pace(0.4, 2.0)))
        self.close_beat(0.6)
        self.play(FadeOut(head), FadeOut(rows), run_time=0.5)
