"""Bloch–Beilinson conjectures — diagram-first explainer.

Scene: ConjectureVideo(BeatScene). Reads bloch-beilinson.json for narration.
Every beat DRAWS the mathematics; on-screen text is only a caption via
self.narrate(). The shared call-to-action outro is appended downstream, so this
file writes no close beat.

NOTE: this scene was authored in a run with no network and no local manim, so it
could not be rendered here. It follows the documented BeatScene contract
(self.narrate first, self.close_beat last, self.pace for waits) and pulls the
palette from viz.py defensively, with Manim-color fallbacks, so it still renders
if the exact kit color names differ. A contributor with kit access should render
it and map the _kit(...) names to the real viz palette.
"""

import numpy as np
from manim import *


def _kit(name, fallback):
    """Prefer the shared kit's palette entry; fall back to a Manim color."""
    try:
        import viz
    except Exception:
        return fallback
    obj = getattr(viz, name, None)
    if obj is not None:
        return obj
    pal = getattr(viz, "palette", None)
    if pal is not None:
        val = getattr(pal, name, None)
        if val is None and isinstance(pal, dict):
            val = pal.get(name)
        if val is not None:
            return val
    return fallback


INK = _kit("INK", "#0f1117")
ACC1 = _kit("ACCENT", "#4ea1ff")
ACC2 = _kit("ACCENT2", "#ffd24a")
ACC3 = _kit("ACCENT3", "#ff6b6b")
MUTE = _kit("MUTE", "#8a8f98")

from viz import BeatScene


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    def beat_title(self):
        self.narrate("title")
        surface = RoundedRectangle(width=7.2, height=4.2, corner_radius=0.8,
                                   color=ACC1, stroke_width=3)
        surface.set_fill(ACC1, opacity=0.05).move_to(0.2 * UP)
        xlab = MathTex("X", color=ACC1).scale(0.9)
        xlab.move_to(surface.get_corner(UL) + 0.5 * DR)
        pts = [np.array([-1.9, 0.9, 0]), np.array([1.5, 1.2, 0]),
               np.array([0.5, -0.8, 0])]
        dots = VGroup(*[Dot(p, radius=0.1, color=ACC2) for p in pts])
        curve = ParametricFunction(
            lambda t: np.array([t, 0.2 + 0.5 * np.sin(1.25 * t), 0]),
            t_range=[-2.6, 2.6], color=ACC3, stroke_width=4)
        tag0 = Text("0-cycles (points)", color=ACC2).scale(0.4)
        tag0.next_to(dots[1], UR, buff=0.1)
        tag1 = Text("divisor (codim 1)", color=ACC3).scale(0.4)
        tag1.next_to(curve.get_start(), DL, buff=0.05)
        self.play(Create(surface), FadeIn(xlab))
        self.play(Create(curve), FadeIn(tag1))
        self.play(LaggedStart(*[GrowFromCenter(d) for d in dots],
                              lag_ratio=0.25), FadeIn(tag0))
        self.pace(1.5)
        grp = VGroup(surface, xlab, dots, curve, tag0, tag1)
        self.play(FadeOut(grp))
        self.close_beat()

    def beat_statement(self):
        self.narrate("statement")
        eq = MathTex(r"CH^{p}(X)_{\mathbb{Q}}=F^{0}\supseteq F^{1}"
                     r"\supseteq\cdots\supseteq F^{p+1}=0").scale(0.8)
        eq.to_edge(UP, buff=0.4)
        levels = 3
        boxes = VGroup()
        labels = VGroup()
        w0, h0 = 5.6, 3.6
        for i in range(levels):
            w = w0 - i * 1.25
            h = h0 - i * 0.95
            rect = RoundedRectangle(width=w, height=h, corner_radius=0.22,
                                    stroke_width=3,
                                    color=interpolate_color(
                                        ManimColor(ACC1), ManimColor(ACC3),
                                        i / (levels - 1)))
            rect.move_to(0.1 * DOWN)
            boxes.add(rect)
            lab = MathTex("F^{%d}" % i, color=rect.get_color()).scale(0.6)
            lab.next_to(rect.get_corner(UL), DR, buff=0.08)
            labels.add(lab)
        center = MathTex(r"F^{p+1}=0", color=MUTE).scale(0.5)
        center.move_to(0.1 * DOWN)
        anno = MathTex(r"\mathrm{Gr}_F^{\nu}\;\longleftarrow\;H^{2p-\nu}(X)",
                       color=ACC2).scale(0.55)
        anno.next_to(boxes[0], RIGHT, buff=0.3).shift(1.0 * UP)
        arrow = Arrow(anno.get_bottom(), boxes[0].get_right() + 0.2 * UP,
                      buff=0.1, color=ACC2, stroke_width=3)
        self.play(Write(eq))
        for i in range(levels):
            self.play(Create(boxes[i]), FadeIn(labels[i]), run_time=0.7)
        self.play(FadeIn(center))
        self.play(FadeIn(anno), GrowArrow(arrow))
        self.pace(1.5)
        grp = VGroup(eq, boxes, labels, center, anno, arrow)
        self.play(FadeOut(grp))
        self.close_beat()

    def beat_background(self):
        self.narrate("background")
        surface = RoundedRectangle(width=6.8, height=4.0, corner_radius=0.8,
                                   color=ACC1, stroke_width=3)
        surface.set_fill(ACC1, opacity=0.05).move_to(0.2 * UP + 0.6 * LEFT)
        a = np.array([-2.4, -0.4, 0])
        b = np.array([1.6, 1.1, 0])
        A = Dot(a, color=ACC2, radius=0.09)
        B = Dot(b, color=ACC2, radius=0.09)
        lA = MathTex("A", color=ACC2).scale(0.6).next_to(A, DOWN, 0.12)
        lB = MathTex("B", color=ACC2).scale(0.6).next_to(B, UP, 0.12)
        path = ParametricFunction(
            lambda t: a * (1 - t) + b * t + np.array([0, 0.9 * np.sin(np.pi * t), 0]),
            t_range=[0, 1], color=ACC3, stroke_width=3)
        fam = Text("family ~ P^1", color=ACC3).scale(0.38)
        fam.next_to(path.point_from_proportion(0.5), UP, 0.15)
        mover = Dot(a, color=ACC3, radius=0.11)
        trail = TracedPath(mover.get_center, stroke_color=ACC3, stroke_width=4)
        eq = MathTex(r"[A]=[B]\ \in\ CH_0(X)", color=ACC2)
        eq.scale(0.7).next_to(surface, DOWN, buff=0.2).shift(0.6 * RIGHT)
        tower = VGroup(
            MathTex(r"CH^{0}=\mathbb{Z}", color=MUTE).scale(0.5),
            MathTex(r"CH^{1}=\mathrm{Pic}", color=MUTE).scale(0.5),
            MathTex(r"CH^{p}=\ ?", color=ACC3).scale(0.5),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.25)
        tower.to_edge(RIGHT, buff=0.3).shift(0.6 * UP)
        self.play(Create(surface), FadeIn(tower))
        self.play(GrowFromCenter(A), GrowFromCenter(B), FadeIn(lA), FadeIn(lB))
        self.add(trail, mover)
        self.play(FadeIn(fam))
        self.play(MoveAlongPath(mover, path), run_time=2.4, rate_func=linear)
        self.play(Indicate(A), Indicate(B), FadeIn(eq))
        self.pace(1.2)
        grp = VGroup(surface, A, B, lA, lB, path, fam, mover, trail, eq, tower)
        self.play(FadeOut(grp))
        self.close_beat()

    def beat_why(self):
        self.narrate("why")
        n = 2
        axes = Axes(x_range=[n - 1.3, n + 1.3, 0.5], y_range=[-0.4, 1.3, 0.5],
                    x_length=6.4, y_length=3.4, tips=False,
                    axis_config={"include_numbers": False, "color": MUTE})
        axes.move_to(0.4 * DOWN)

        def Lfunc(s):
            return 0.6 * (s - n) ** 2 * (1.0 + 0.15 * (s - n))

        graph = axes.plot(Lfunc, x_range=[n - 1.25, n + 1.25], color=ACC1)
        zero = Dot(axes.c2p(n, 0), color=ACC3, radius=0.09)
        slab = MathTex("s=%d" % n, color=MUTE).scale(0.55)
        slab.next_to(axes.c2p(n, 0), DOWN, 0.18)
        xlabel = axes.get_x_axis_label(MathTex("s", color=MUTE).scale(0.7))
        Llab = MathTex("L(M,s)", color=ACC1).scale(0.65)
        Llab.next_to(axes.c2p(n - 1.05, Lfunc(n - 1.05)), UL, 0.1)
        order = MathTex(r"\mathrm{ord}_{s=%d}\,L(M,s)=\dim\,\mathrm{Gr}_F" % n,
                        color=ACC2).scale(0.62)
        order.to_edge(UP, buff=0.4)
        bsd = MathTex(r"\text{cf. }\ \mathrm{ord}_{s=1}L=\mathrm{rank}\,E(\mathbb{Q})",
                      color=MUTE).scale(0.5)
        bsd.next_to(order, DOWN, buff=0.2)
        self.play(Create(axes), FadeIn(xlabel))
        self.play(Create(graph), FadeIn(Llab))
        self.play(GrowFromCenter(zero), FadeIn(slab))
        self.play(Write(order))
        self.play(FadeIn(bsd))
        self.pace(1.5)
        grp = VGroup(axes, graph, zero, slab, xlabel, Llab, order, bsd)
        self.play(FadeOut(grp))
        self.close_beat()

    def beat_impact(self):
        self.narrate("impact")
        rng = np.random.default_rng(7)
        N = 44
        cloud = VGroup()
        for _ in range(N):
            x = rng.uniform(-6.1, -1.4)
            y = rng.uniform(-2.1, 2.5)
            cloud.add(Dot([x, y, 0], radius=0.055, color=ACC2, fill_opacity=0.9))
        left_lab = Text("CH_0(X): 'infinite-dimensional' (Mumford)",
                        color=ACC2).scale(0.4)
        left_lab.to_corner(UL, buff=0.4)
        bands_y = [1.7, 0.65, -0.4, -1.45]
        band_names = ["F^{0}", "F^{1}", "F^{2}", "0"]
        bands = VGroup()
        blabels = VGroup()
        for by, nm in zip(bands_y, band_names):
            ln = Line([2.0, by, 0], [4.9, by, 0], color=MUTE, stroke_width=2)
            bands.add(ln)
            bl = MathTex(nm, color=ACC1).scale(0.55).next_to(ln, RIGHT, 0.15)
            blabels.add(bl)
        right_lab = MathTex(r"F^{0}\supseteq F^{1}\supseteq F^{2}\supseteq 0",
                            color=ACC1).scale(0.6).to_corner(UR, buff=0.4)
        self.play(LaggedStart(*[GrowFromCenter(d) for d in cloud],
                              lag_ratio=0.01, run_time=1.5), FadeIn(left_lab))
        self.play(Create(bands), FadeIn(blabels), FadeIn(right_lab))
        anims = []
        for i, d in enumerate(cloud):
            by = bands_y[i % 4]
            tx = rng.uniform(2.15, 4.75)
            ty = by + rng.uniform(-0.1, 0.1)
            anims.append(d.animate.move_to([tx, ty, 0]).set_color(ACC1))
        self.play(LaggedStart(*anims, lag_ratio=0.02, run_time=3.0))
        self.pace(1.5)
        grp = VGroup(cloud, left_lab, bands, blabels, right_lab)
        self.play(FadeOut(grp))
        self.close_beat()
