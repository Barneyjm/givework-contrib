"""
Big-line-big-clique conjecture -- diagram-first explainer.

Scene: ConjectureVideo(BeatScene). The shared kit (viz.py) provides BeatScene,
which handles the title/subtitle, the spoken-line captions (self.narrate(beat)),
beat teardown (self.close_beat()) and pacing (self.pace(seconds)). Do NOT add a
close beat here -- the shared call-to-action outro is appended downstream.

Every figure is COMPUTED from the arithmetic of visibility so the picture cannot
drift from the math. We model the point set as the integer lattice, where two
points p, q see each other iff the open segment pq contains no lattice point,
i.e. gcd(|dx|, |dy|) == 1. On a lattice this makes:
  - a full grid row = collinear points (the \"big line\"; clique <= 2 there), and
  - a unit square = a 4-clique (K4) of pairwise-visible points.
"""

from math import gcd
from itertools import combinations

from manim import *
from viz import BeatScene

# Local palette (hex) so the scene does not depend on kit-internal colour names.
INK     = "#e6edf3"   # points and neutral marks
BLOCKED = "#f85149"   # blocked / not-visible
CLIQUE  = "#3fb950"   # mutually-visible clique
LINE_HL = "#e3b341"   # collinear-line highlight
VIS     = "#58a6ff"   # visible edge


def visible(p, q):
    """Integer lattice points see each other iff gcd(|dx|,|dy|) == 1."""
    return gcd(abs(q[0] - p[0]), abs(q[1] - p[1])) == 1


class ConjectureVideo(BeatScene):
    # Hint for the shared kit's spec loader (spec lives next to this scene).
    SPEC = "big-line-big-clique"

    # ---- geometry helpers -------------------------------------------------
    def to_screen(self, pt):
        return self.grid_origin + RIGHT * (pt[0] * self.unit) + UP * (pt[1] * self.unit)

    def make_dots(self, pts, color=INK, radius=0.07):
        return {pt: Dot(self.to_screen(pt), radius=radius, color=color) for pt in pts}

    def edges_of(self, pts, color=VIS, width=3, opacity=1.0):
        """All mutually-visible pairs among pts, computed from visible()."""
        lines = VGroup()
        for a, b in combinations(pts, 2):
            if visible(a, b):
                lines.add(Line(self.to_screen(a), self.to_screen(b),
                               color=color, stroke_width=width, stroke_opacity=opacity))
        return lines

    def label(self, text, color=INK, size=26):
        return Text(text, color=color, font_size=size)

    # ---- beats ------------------------------------------------------------
    def construct(self):
        # Lattice sits in the upper region; captions occupy the bottom ~1.2 units.
        self.unit = 0.92
        self.grid_origin = np.array([-1.9, -1.55, 0.0])

        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    def beat_title(self):
        self.narrate("title")
        pts = [(x, y) for y in range(5) for x in range(5)]
        dots = self.make_dots(pts)
        self.play(LaggedStart(*[GrowFromCenter(d) for d in dots.values()],
                              lag_ratio=0.03, run_time=1.3))
        # A visibility \"star\": every point the centre (2,2) can see, computed live.
        centre = (2, 2)
        star = VGroup(*[
            Line(self.to_screen(centre), self.to_screen(p), color=VIS, stroke_width=3)
            for p in pts if p != centre and visible(centre, p)
        ])
        self.play(Indicate(dots[centre], color=VIS, scale_factor=1.6), run_time=0.5)
        self.play(Create(star), run_time=1.4)
        self.pace(1.0)
        self.play(FadeOut(star))
        self.close_beat()

    def beat_statement(self):
        self.narrate("statement")
        pts = [(x, y) for y in range(5) for x in range(5)]
        dots = self.make_dots(pts)
        self.play(LaggedStart(*[GrowFromCenter(d) for d in dots.values()],
                              lag_ratio=0.02, run_time=0.9))

        # The \"big line\": the whole bottom row is collinear (l = 5).
        row = [(x, 0) for x in range(5)]
        line = Line(self.to_screen(row[0]), self.to_screen(row[-1]),
                    color=LINE_HL, stroke_width=6)
        line_lbl = self.label("l = 5 collinear", color=LINE_HL, size=24)
        line_lbl.next_to(line, UP, buff=0.15).shift(LEFT * 1.3)
        self.play(Create(line),
                  *[dots[p].animate.set_color(LINE_HL) for p in row], run_time=0.9)
        self.play(FadeIn(line_lbl, shift=UP * 0.1), run_time=0.5)

        # The clique: a unit square is a 4-clique (all six pairs primitive).
        sq = [(2, 2), (3, 2), (2, 3), (3, 3)]
        kedges = self.edges_of(sq, color=CLIQUE, width=4)
        k_lbl = self.label("k = 4 mutually visible", color=CLIQUE, size=24)
        k_lbl.next_to(self.to_screen((3, 3)), UR, buff=0.15)
        self.play(*[dots[p].animate.set_color(CLIQUE) for p in sq], run_time=0.5)
        self.play(Create(kedges), FadeIn(k_lbl), run_time=1.2)
        self.pace(1.5)
        self.close_beat()

    def beat_background(self):
        self.narrate("background")
        # Three collinear points: the middle one blocks the outer pair.
        A, M, B = (0, 0), (1, 0), (2, 0)
        far = (1, 2)  # off the line -> visible from A
        allp = [A, M, B, far]
        dots = self.make_dots(allp)
        self.play(*[GrowFromCenter(d) for d in dots.values()], run_time=0.7)

        seg_AB = Line(self.to_screen(A), self.to_screen(B), color=INK, stroke_width=4)
        self.play(Create(seg_AB), run_time=0.6)
        # M sits on AB -> A and B are NOT visible.
        assert not visible(A, B)
        self.play(seg_AB.animate.set_color(BLOCKED),
                  Indicate(dots[M], color=BLOCKED, scale_factor=1.7), run_time=0.7)
        blocked_lbl = self.label("blocked", color=BLOCKED, size=22)
        blocked_lbl.next_to(seg_AB, UP, buff=0.12)
        self.play(FadeIn(blocked_lbl), run_time=0.4)
        self.pace(0.9)

        # A neighbour on the line IS visible; so is an off-line point.
        assert visible(A, M) and visible(A, far)
        seg_AM = Line(self.to_screen(A), self.to_screen(M), color=VIS, stroke_width=5)
        seg_Af = Line(self.to_screen(A), self.to_screen(far), color=VIS, stroke_width=5)
        vis_lbl = self.label("visible", color=VIS, size=22)
        vis_lbl.next_to(self.to_screen(far), RIGHT, buff=0.15)
        self.play(FadeOut(seg_AB), FadeOut(blocked_lbl), run_time=0.4)
        self.play(Create(seg_AM), Create(seg_Af), FadeIn(vis_lbl), run_time=1.0)
        self.pace(1.3)
        self.close_beat()

    def beat_why(self):
        self.narrate("why")
        # A growing set forces a growing line: the longest row = the side length,
        # read straight off the grid at each step.
        prev = VGroup()
        tag = VGroup()
        for n in (3, 4, 5):
            pts = [(x, y) for y in range(n) for x in range(n)]
            dots = VGroup(*self.make_dots(pts).values())
            top_row = [(x, n - 1) for x in range(n)]
            longest = n  # longest line in an n x n grid is its side length, = n
            line = Line(self.to_screen(top_row[0]), self.to_screen(top_row[-1]),
                        color=LINE_HL, stroke_width=6)
            new_tag = self.label(f"n = {n * n} points    longest line = {longest}",
                                 color=INK, size=26).to_edge(UP).shift(DOWN * 0.15)
            self.play(FadeOut(prev), FadeOut(tag), run_time=0.3)
            self.play(FadeIn(dots), run_time=0.6)
            self.play(Create(line), run_time=0.6)
            self.play(FadeIn(new_tag), run_time=0.3)
            self.pace(0.8)
            prev = VGroup(dots, line)
            tag = new_tag
        self.pace(1.0)
        self.close_beat()

    def beat_impact(self):
        self.narrate("impact")
        # The visibility graph: draw EVERY mutually-visible edge (computed), then
        # pick out one clique and one line living inside the same graph.
        pts = [(x, y) for y in range(5) for x in range(5)]
        dots = self.make_dots(pts)
        graph = self.edges_of(pts, color=VIS, width=1.5, opacity=0.30)
        self.play(*[GrowFromCenter(d) for d in dots.values()], run_time=0.6)
        self.play(Create(graph), run_time=1.7)

        sq = [(2, 2), (3, 2), (2, 3), (3, 3)]
        clique = self.edges_of(sq, color=CLIQUE, width=4)
        row = [(x, 0) for x in range(5)]
        line = Line(self.to_screen(row[0]), self.to_screen(row[-1]),
                    color=LINE_HL, stroke_width=6)
        self.play(Create(clique),
                  *[dots[p].animate.set_color(CLIQUE) for p in sq], run_time=0.9)
        self.play(Create(line),
                  *[dots[p].animate.set_color(LINE_HL) for p in row], run_time=0.9)
        self.pace(1.5)
        self.close_beat()
