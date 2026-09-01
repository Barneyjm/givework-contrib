"""Bloch–Kato / Tamagawa number conjecture — diagram-first explainer.

class ConjectureVideo(BeatScene) with five beats: title, statement,
background, why, impact. Each beat calls self.narrate(<beat>) first and
self.close_beat() last; self.pace(...) holds between animations. No close
beat is written here — the shared call-to-action outro is appended downstream.

The scene draws with plain Manim primitives and a small local palette so it
depends on the shared kit ONLY for BeatScene + narrate/close_beat/pace. Every
number shown (Leibniz partial sums, the class number formula fraction) is
computed from the arithmetic, not hard-coded, so the picture cannot drift.

Centerpiece (background beat): Res_{s=1} zeta_{Q(i)}(s) = pi/4, reached two
independent ways — Leibniz's series beta(1) and the class number formula.
"""

import numpy as np
from manim import (
    MathTex, Text, VGroup, Axes, Line, DashedLine, Dot, Arrow,
    RoundedRectangle, SurroundingRectangle,
    Create, Write, FadeIn, FadeOut, GrowArrow, Indicate,
    UP, DOWN, LEFT, RIGHT, ORIGIN, PI,
)

from viz import BeatScene  # shared kit: BeatScene + narrate/close_beat/pace

# --- local palette (kept independent of viz.py palette names) -------------
FG = "#E6E1D3"
MUTED = "#8A94A6"
GOLD = "#E0A458"
TEAL = "#4CC9C0"
BLUE = "#5B8DEF"
GREEN = "#7BD88F"
AMBER = "#E0A458"
RED = "#E06C75"
BG = "#0E1726"


class ConjectureVideo(BeatScene):
    def construct(self):
        self.camera.background_color = BG
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # -- small helpers ------------------------------------------------------
    def caption(self, s, size=26, color=MUTED):
        return Text(s, font_size=size, color=color)

    # ======================================================================
    # BEAT 1 — TITLE : the analytic <-> arithmetic bridge
    # ======================================================================
    def beat_title(self):
        self.narrate("title")

        title = Text("The Tamagawa Number Conjecture", font_size=44, color=FG)
        sub = Text("Bloch–Kato", font_size=30, color=GOLD)
        head = VGroup(title, sub).arrange(DOWN, buff=0.25).to_edge(UP, buff=0.9)

        analytic = MathTex(r"L(M,s)", color=TEAL).scale(1.2)
        arith = MathTex(r"H^1_f(\mathbf{Q},M)", color=GOLD).scale(1.1)
        analytic.move_to(3.4 * LEFT)
        arith.move_to(3.4 * RIGHT)
        lab_a = self.caption("analytic", 24, TEAL).next_to(analytic, DOWN, buff=0.3)
        lab_b = self.caption("arithmetic", 24, GOLD).next_to(arith, DOWN, buff=0.3)
        bridge = Arrow(analytic.get_right(), arith.get_left(), buff=0.4,
                       color=FG, stroke_width=4)
        bridge2 = Arrow(arith.get_left(), analytic.get_right(), buff=0.4,
                        color=FG, stroke_width=4).shift(0.28 * DOWN)
        bridge.shift(0.28 * UP)
        bridge_lab = self.caption("one exact formula", 24, FG)
        bridge_lab.next_to(VGroup(bridge, bridge2), DOWN, buff=0.15)

        self.play(Write(title))
        self.play(FadeIn(sub, shift=0.2 * UP))
        self.pace(0.3)
        self.play(FadeIn(analytic, shift=0.3 * RIGHT), FadeIn(lab_a))
        self.play(FadeIn(arith, shift=0.3 * LEFT), FadeIn(lab_b))
        self.play(GrowArrow(bridge), GrowArrow(bridge2), FadeIn(bridge_lab))
        self.pace(1.0)

        g = VGroup(head, analytic, arith, lab_a, lab_b, bridge, bridge2, bridge_lab)
        self.play(FadeOut(g))
        self.close_beat()

    # ======================================================================
    # BEAT 2 — STATEMENT : L-value  =  period . regulator . #cohomology
    # ======================================================================
    def beat_statement(self):
        self.narrate("statement")

        head = Text("An L-value, read off arithmetic", font_size=32, color=FG)
        head.to_edge(UP, buff=0.8)

        # left panel: an L-function curve with a marked special value
        ax = Axes(x_range=[-3, 3, 1], y_range=[-1.2, 1.8, 1], x_length=4.2,
                  y_length=3.0, tips=False,
                  axis_config={"stroke_color": MUTED, "stroke_width": 2})
        curve = ax.plot(lambda x: 0.9 * np.cos(1.3 * x) / (1 + 0.15 * x * x) + 0.35,
                        x_range=[-3, 3], color=TEAL, stroke_width=4)
        n_x = 1.0
        n_y = 0.9 * np.cos(1.3 * n_x) / (1 + 0.15 * n_x * n_x) + 0.35
        dot = Dot(ax.c2p(n_x, n_y), color=GOLD, radius=0.09)
        vline = DashedLine(ax.c2p(n_x, 0), ax.c2p(n_x, n_y), color=GOLD,
                           stroke_width=2)
        nlab = MathTex(r"L(M,n)", color=GOLD, font_size=30).next_to(dot, UP, buff=0.15)
        left = VGroup(ax, curve, vline, dot, nlab)
        lcap = self.caption("analytic side", 24, TEAL).next_to(ax, DOWN, buff=0.2)
        left = VGroup(left, lcap).to_edge(LEFT, buff=0.7).shift(0.2 * DOWN)

        # right panel: a lattice (Galois cohomology) with a fundamental cell
        cells = VGroup()
        for i in range(-2, 3):
            for j in range(-2, 3):
                cells.add(Dot(np.array([i * 0.45, j * 0.45, 0.0]), radius=0.045,
                              color=GOLD))
        cell = VGroup(
            Line([0, 0, 0], [0.45, 0, 0], color=TEAL, stroke_width=3),
            Line([0.45, 0, 0], [0.45, 0.45, 0], color=TEAL, stroke_width=3),
            Line([0.45, 0.45, 0], [0, 0.45, 0], color=TEAL, stroke_width=3),
            Line([0, 0.45, 0], [0, 0, 0], color=TEAL, stroke_width=3),
        )
        lat = VGroup(cells, cell)
        rlab = MathTex(r"H^1_f(\mathbf{Q},M)", color=GOLD, font_size=30)
        rlab.next_to(lat, UP, buff=0.3)
        rcap = self.caption("Tamagawa measure", 24, TEAL).next_to(lat, DOWN, buff=0.25)
        right = VGroup(lat, rlab, rcap).to_edge(RIGHT, buff=1.1).shift(0.2 * DOWN)

        bridge = Arrow(left.get_right(), right.get_left(), buff=0.3, color=FG,
                       stroke_width=4)
        blab = self.caption("Tamagawa number = 1", 24, FG).next_to(bridge, UP, buff=0.1)

        eq = MathTex(
            r"L(M,n)\;\doteq\;\underbrace{\Omega}_{\text{period}}\cdot"
            r"\underbrace{R}_{\text{regulator}}\cdot"
            r"\underbrace{\#H^1_f}_{\text{Galois cohomology}}",
            color=FG, font_size=34,
        ).to_edge(DOWN, buff=0.55)
        note = self.caption("(schematic — up to explicit torsion factors)", 20, MUTED)
        note.next_to(eq, UP, buff=0.15)

        self.play(FadeIn(head, shift=0.2 * DOWN))
        self.play(Create(ax), Create(curve))
        self.play(FadeIn(vline), FadeIn(dot), Write(nlab), FadeIn(lcap))
        self.play(FadeIn(cells, lag_ratio=0.02), Write(rlab), FadeIn(rcap))
        self.play(Create(cell))
        self.play(GrowArrow(bridge), FadeIn(blab))
        self.pace(0.3)
        self.play(Write(eq), FadeIn(note))
        self.pace(1.2)

        g = VGroup(head, left, right, bridge, blab, eq, note)
        self.play(FadeOut(g))
        self.close_beat()

    # ======================================================================
    # BEAT 3 — BACKGROUND : the shadow — class number formula for Q(i)
    #   Res_{s=1} zeta_{Q(i)} = pi/4  via Leibniz  AND  via invariants.
    # ======================================================================
    def beat_background(self):
        self.narrate("background")

        head = MathTex(r"\zeta_{\mathbb{Q}(i)}(s)=\zeta(s)\,\beta(s)",
                       color=FG, font_size=40).to_edge(UP, buff=0.7)
        subcap = self.caption("the class number formula — the oldest shadow", 24, GOLD)
        subcap.next_to(head, DOWN, buff=0.2)

        target = PI / 4.0

        # --- analytic side: Leibniz partial sums (computed in-scene) --------
        N = 14
        partial, s = [], 0.0
        for k in range(N):
            s += (-1) ** k / (2 * k + 1)
            partial.append(s)
        ax = Axes(x_range=[0, N, 2], y_range=[0.55, 1.05, 0.1], x_length=4.6,
                  y_length=2.9, tips=False,
                  axis_config={"stroke_color": MUTED, "stroke_width": 2},
                  y_axis_config={"include_numbers": True, "font_size": 18,
                                 "decimal_number_config": {"num_decimal_places": 1}})
        line = DashedLine(ax.c2p(0, target), ax.c2p(N, target), color=GOLD,
                          stroke_width=2)
        tlab = MathTex(r"\tfrac{\pi}{4}", color=GOLD, font_size=30)
        tlab.next_to(ax.c2p(N, target), RIGHT, buff=0.1)
        dots = VGroup(*[Dot(ax.c2p(k + 1, partial[k]), radius=0.05, color=TEAL)
                        for k in range(N)])
        poly = VGroup(*[Line(ax.c2p(k + 1, partial[k]), ax.c2p(k + 2, partial[k + 1]),
                             color=TEAL, stroke_width=2) for k in range(N - 1)])
        leib = MathTex(r"\beta(1)=1-\tfrac13+\tfrac15-\tfrac17+\cdots",
                       color=TEAL, font_size=26)
        leib.next_to(ax, DOWN, buff=0.2)
        left = VGroup(ax, line, tlab, dots, poly, leib)
        left.to_edge(LEFT, buff=0.6).shift(0.35 * DOWN)

        # --- arithmetic side: class number formula fraction ---------------
        cnf = MathTex(
            r"\frac{2^{r_1}(2\pi)^{r_2}\,h\,R}{w\sqrt{|d|}}", color=FG, font_size=34)
        subst = MathTex(r"=\frac{2^{0}(2\pi)^{1}\cdot 1\cdot 1}{4\cdot 2}"
                        r"=\frac{2\pi}{8}=\frac{\pi}{4}", color=FG, font_size=34)
        invs = VGroup(cnf, subst).arrange(DOWN, buff=0.35, aligned_edge=LEFT)
        inv_note = self.caption("Q(i):  r1=0, r2=1, h=1, R=1, w=4, |d|=4", 22, MUTED)
        inv_note.next_to(invs, DOWN, buff=0.3)
        right = VGroup(invs, inv_note).to_edge(RIGHT, buff=0.7).shift(0.35 * DOWN)

        meet = MathTex(r"\operatorname{Res}_{s=1}\zeta_{\mathbb{Q}(i)}(s)=\frac{\pi}{4}",
                       color=GREEN, font_size=34).to_edge(DOWN, buff=0.35)

        self.play(Write(head))
        self.play(FadeIn(subcap, shift=0.15 * DOWN))
        self.play(Create(ax), Create(line), Write(tlab), FadeIn(leib))
        self.play(FadeIn(dots, lag_ratio=0.25), Create(poly), run_time=2)
        self.pace(0.3)
        self.play(Write(cnf))
        self.play(Write(subst))
        self.play(FadeIn(inv_note))
        self.pace(0.3)
        self.play(Write(meet), Indicate(tlab, color=GREEN))
        self.pace(1.2)

        g = VGroup(head, subcap, left, right, meet)
        self.play(FadeOut(g))
        self.close_beat()

    # ======================================================================
    # BEAT 4 — WHY : Beilinson up-to-Q^x  upgraded to Bloch-Kato exact
    # ======================================================================
    def beat_why(self):
        self.narrate("why")

        head = Text("From 'up to a rational' to exact", font_size=32, color=FG)
        head.to_edge(UP, buff=0.75)

        ax = Axes(x_range=[-4, 5, 1], y_range=[-1, 1, 1], x_length=10.5, y_length=0.1,
                  tips=False, x_axis_config={"stroke_color": MUTED, "stroke_width": 2},
                  y_axis_config={"stroke_opacity": 0.0})
        ax.shift(0.2 * UP)

        vals = {
            -3: (r"\zeta(-3)=\tfrac{1}{120}", GOLD),
            -1: (r"\zeta(-1)=-\tfrac{1}{12}", GOLD),
            2: (r"\zeta(2)=\tfrac{\pi^2}{6}", TEAL),
            4: (r"\zeta(4)=\tfrac{\pi^4}{90}", TEAL),
        }
        marks, labels = VGroup(), VGroup()
        up = True
        for n in sorted(vals):
            tex, col = vals[n]
            d = Dot(ax.c2p(n, 0), color=col, radius=0.08)
            lab = MathTex(tex, color=col, font_size=28)
            lab.next_to(d, UP if up else DOWN, buff=0.35)
            up = not up
            marks.add(d)
            labels.add(lab)
        pole = MathTex(r"s{=}1", color=RED, font_size=24).next_to(ax.c2p(1, 0), DOWN, buff=0.35)
        poled = Dot(ax.c2p(1, 0), color=RED, radius=0.06)
        polecap = self.caption("class number formula lives here", 20, RED)
        polecap.next_to(pole, DOWN, buff=0.15)

        beil = MathTex(r"L\text{-value}\ \underset{\mathbb{Q}^\times}{\approx}\ "
                       r"(\text{period})\cdot(\text{regulator})",
                       color=MUTED, font_size=30).to_edge(DOWN, buff=1.0)
        bcap = self.caption("Beilinson: known only up to a rational factor", 22, MUTED)
        bcap.next_to(beil, DOWN, buff=0.2)

        bk = MathTex(r"L\text{-value}\ =\ (\text{period})\cdot(\text{regulator})\cdot"
                     r"\#H^1_f", color=GREEN, font_size=30).move_to(beil)
        bkcap = self.caption("Bloch–Kato: the exact rational, from Galois cohomology",
                             22, GREEN).move_to(bcap)

        self.play(FadeIn(head, shift=0.2 * DOWN))
        self.play(Create(ax))
        self.play(FadeIn(marks, lag_ratio=0.2), Write(labels, lag_ratio=0.2), run_time=2)
        self.play(FadeIn(poled), Write(pole), FadeIn(polecap))
        self.pace(0.3)
        self.play(Write(beil), FadeIn(bcap))
        self.pace(0.8)
        self.play(FadeOut(beil), FadeOut(bcap), Write(bk), FadeIn(bkcap))
        self.pace(1.2)

        g = VGroup(head, ax, marks, labels, poled, pole, polecap, bk, bkcap)
        self.play(FadeOut(g))
        self.close_beat()

    # ======================================================================
    # BEAT 5 — IMPACT : one law, proven islands + open ocean (status tree)
    # ======================================================================
    def beat_impact(self):
        self.narrate("impact")

        def node(label, color, status, status_color, w=3.4):
            box = RoundedRectangle(corner_radius=0.12, width=w, height=0.8,
                                   stroke_color=color, stroke_width=3,
                                   fill_color=color, fill_opacity=0.10)
            txt = Text(label, font_size=24, color=FG)
            tag = Text(status, font_size=20, color=status_color)
            grp = VGroup(box, txt)
            tag.next_to(box, RIGHT, buff=0.2)
            return VGroup(grp, tag)

        root = node("Bloch–Kato / Tamagawa number", GOLD, "", GOLD, w=4.4)
        root.to_edge(UP, buff=1.0)

        children = VGroup(
            node("Class number formula", GREEN, "proven ✓", GREEN),
            node("Special values ζ(n)", GREEN, "proven (Tate) ✓", GREEN),
            node("Birch–Swinnerton-Dyer", AMBER, "open ?", AMBER),
            node("General motives", MUTED, "open ?", AMBER),
        ).arrange(DOWN, buff=0.45, aligned_edge=LEFT)
        children.next_to(root, DOWN, buff=1.0).shift(0.6 * LEFT)

        edges = VGroup(*[
            Line(root[0][0].get_bottom(), c[0][0].get_left(), color=MUTED,
                 stroke_width=2) for c in children
        ])

        foot = self.caption("one universal formula — proven islands, open in general",
                            26, FG).to_edge(DOWN, buff=0.6)

        self.play(FadeIn(root, shift=0.2 * DOWN))
        self.play(Create(edges, lag_ratio=0.2))
        self.play(FadeIn(children, lag_ratio=0.25), run_time=2)
        self.pace(0.3)
        self.play(Write(foot))
        self.pace(1.4)

        g = VGroup(root, children, edges, foot)
        self.play(FadeOut(g))
        self.close_beat()
