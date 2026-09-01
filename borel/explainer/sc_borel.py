"""Borel conjecture -- diagram-first explainer scene.

Class: ConjectureVideo(BeatScene)
Beats (one spoken narration line each, from borel.json): title, statement,
background, why, impact.  No close beat is written here -- the shared
call-to-action outro is appended downstream.

The one picture: the TORUS drawn as a square with identified edges, together with
its UNIVERSAL COVER -- the flat plane R^2 tiled by the Z^2 lattice, on which the
fundamental group acts by deck translations.  'Aspherical' means exactly that the
universal cover is contractible, and this beat shows the two generating loops of
the torus lifting to unit translations in the cover.  The 'why' beat contrasts a
lens space (not aspherical: homotopy equivalent yet not homeomorphic) so the role
of the asphericity hypothesis is visible.

All lattice data is COMPUTED below, never hard-coded, so the drawing cannot drift
from the arithmetic.

NOTE for the next contributor (this file was authored without access to viz.py):
  * reconcile the palette import with viz.py's shared palette constants;
  * confirm self.pace() takes a number of seconds (assumed here);
  * render with the kit's podman/docker command and frame-check legibility.
"""

from manim import *
from viz import BeatScene

# --- palette --------------------------------------------------------------
# Kept local so the scene renders standalone; swap for viz.py's palette names
# (e.g. INK / ACCENT / ...) once the kit is in hand.
try:  # prefer the shared kit palette if the names match
    from viz import INK, MUTED, ACCENT, ACCENT2  # type: ignore
except Exception:  # pragma: no cover - fallback keeps the file self-contained
    INK = "#E8ECF1"
    MUTED = "#8A94A6"
    ACCENT = "#4FC3F7"
    ACCENT2 = "#FFB74D"

OK = "#66BB6A"
NO = "#EF5350"


class ConjectureVideo(BeatScene):
    # ---- small reusable pieces -------------------------------------------
    def _torus_icon(self, side=2.0, ca=ACCENT, cb=ACCENT2, sw=6):
        """A torus drawn as a square with identified edges (a>a on top/bottom,
        b>b on left/right).  This is the flat-torus picture that connects
        directly to the Z^2 universal cover."""
        sq = Square(side_length=side, color=MUTED, stroke_width=2)
        tip = 0.14
        top = Arrow(sq.get_corner(UL), sq.get_corner(UR), buff=0, color=ca,
                    stroke_width=sw, max_tip_length_to_length_ratio=tip)
        bot = Arrow(sq.get_corner(DL), sq.get_corner(DR), buff=0, color=ca,
                    stroke_width=sw, max_tip_length_to_length_ratio=tip)
        left = Arrow(sq.get_corner(DL), sq.get_corner(UL), buff=0, color=cb,
                     stroke_width=sw, max_tip_length_to_length_ratio=tip)
        right = Arrow(sq.get_corner(DR), sq.get_corner(UR), buff=0, color=cb,
                      stroke_width=sw, max_tip_length_to_length_ratio=tip)
        return VGroup(sq, top, bot, left, right)

    def _lattice(self, n=2, step=0.8):
        """The universal cover R^2 with the Z^2 lattice; the highlighted unit
        square is one fundamental domain.  Lattice points are computed."""
        R = n * step
        grid = VGroup()
        for k in range(-n, n + 1):
            grid.add(Line([k * step, -R, 0], [k * step, R, 0],
                          stroke_width=1.5, color=MUTED))
            grid.add(Line([-R, k * step, 0], [R, k * step, 0],
                          stroke_width=1.5, color=MUTED))
        pts = [(i, j) for i in range(-n, n + 1) for j in range(-n, n + 1)]
        dots = VGroup(*[Dot([i * step, j * step, 0], radius=0.05, color=ACCENT2)
                        for (i, j) in pts])
        fund = Square(side_length=step, color=ACCENT, fill_opacity=0.18,
                      stroke_width=3).move_to([step / 2.0, step / 2.0, 0])
        grp = VGroup(grid, fund, dots)
        grp.step = step  # stash for the lift animation
        return grp

    def _badge(self, tex, color=INK):
        return MathTex(tex, color=color).scale(0.8)

    # ---- beats -----------------------------------------------------------
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    def beat_title(self):
        self.narrate("title")
        heading = Text("The Borel Conjecture", color=INK, weight=BOLD).scale(0.9)
        heading.to_edge(UP, buff=1.0)
        torus = self._torus_icon(side=2.2).shift(DOWN * 0.4)
        pi = self._badge(r"\pi_1", ACCENT).next_to(torus, RIGHT, buff=0.5)
        self.play(Write(heading), run_time=1.2)
        self.play(Create(torus), run_time=1.4)
        self.play(FadeIn(pi, shift=LEFT * 0.3), run_time=0.8)
        self.pace(1.0)
        self.play(FadeOut(VGroup(heading, torus, pi)), run_time=0.6)
        self.close_beat()

    def beat_statement(self):
        self.narrate("statement")
        M = self._torus_icon(side=1.7).shift(LEFT * 3.4 + UP * 0.3)
        N = self._torus_icon(side=1.7).shift(RIGHT * 3.4 + UP * 0.3)
        mlab = Text("M", color=INK).scale(0.6).next_to(M, UP, buff=0.2)
        nlab = Text("N", color=INK).scale(0.6).next_to(N, UP, buff=0.2)
        iso = self._badge(r"\pi_1(M)\;\cong\;\pi_1(N)").shift(DOWN * 2.2)
        self.play(Create(M), Create(N), FadeIn(mlab), FadeIn(nlab), run_time=1.4)
        self.play(Write(iso), run_time=1.0)
        self.pace(0.6)
        imp = self._badge(r"\Longrightarrow", ACCENT).scale(1.2)
        homeo = Text("homeomorphic", color=OK).scale(0.55).next_to(imp, DOWN, buff=0.3)
        center = VGroup(imp, homeo).move_to(UP * 0.3)
        # morph M into N to assert topological sameness
        Ncopy = N.copy()
        self.play(FadeIn(imp), run_time=0.5)
        self.play(Transform(M.copy(), Ncopy), FadeIn(homeo), run_time=1.4)
        self.pace(1.0)
        self.play(FadeOut(VGroup(M, N, mlab, nlab, iso, center, Ncopy)), run_time=0.6)
        self.close_beat()

    def beat_background(self):
        self.narrate("background")
        # left: the flat torus; right: its universal cover, the tiled plane
        torus = self._torus_icon(side=2.0).shift(LEFT * 3.6 + UP * 0.2)
        cover = self._lattice(n=2, step=0.8).shift(RIGHT * 3.6 + UP * 0.2)
        arrow = Arrow(torus.get_right(), cover.get_left(), buff=0.35,
                      color=INK, stroke_width=4)
        clab = Text("universal cover", color=MUTED).scale(0.4)
        clab.next_to(arrow, UP, buff=0.15)
        self.play(Create(torus), run_time=1.2)
        self.play(GrowArrow(arrow), FadeIn(clab), run_time=0.7)
        self.play(Create(cover), run_time=1.6)
        # the two generating loops of the torus (cross opposite edges)
        c = torus[0].get_center()
        h = torus[0].width / 2.0
        loop_a = Line([c[0] - h, c[1], 0], [c[0] + h, c[1], 0],
                      color=ACCENT2, stroke_width=6)
        loop_b = Line([c[0], c[1] - h, 0], [c[0], c[1] + h, 0],
                      color=ACCENT, stroke_width=6)
        # ...lift to unit deck translations in the cover (computed from step)
        s = cover.step
        o = cover.get_center() + np.array([-s * 0.5, -s * 0.5, 0])  # a lattice pt
        lift_a = Arrow(o, o + np.array([s, 0, 0]), buff=0, color=ACCENT2,
                       stroke_width=6, max_tip_length_to_length_ratio=0.3)
        lift_b = Arrow(o, o + np.array([0, s, 0]), buff=0, color=ACCENT,
                       stroke_width=6, max_tip_length_to_length_ratio=0.3)
        self.play(Create(loop_a), Create(loop_b), run_time=0.9)
        self.play(TransformFromCopy(loop_a, lift_a),
                  TransformFromCopy(loop_b, lift_b), run_time=1.2)
        pi = self._badge(r"\pi_1(T^2)\;=\;\mathbb{Z}^2", ACCENT).shift(DOWN * 2.6)
        self.play(Write(pi), run_time=0.9)
        self.pace(1.0)
        self.play(FadeOut(VGroup(torus, cover, arrow, clab, loop_a, loop_b,
                                 lift_a, lift_b, pi)), run_time=0.6)
        self.close_beat()

    def beat_why(self):
        self.narrate("why")
        # logical flow: aspherical -> pi_1 fixes homotopy type -> same topology?
        def box(txt, color=INK):
            t = Text(txt, color=color).scale(0.42)
            r = SurroundingRectangle(t, color=MUTED, buff=0.18,
                                     corner_radius=0.08)
            return VGroup(r, t)
        b1 = box("aspherical M, N")
        b2 = box("same homotopy type")
        b3 = box("homeomorphic", OK)
        flow = VGroup(b1, b2, b3).arrange(RIGHT, buff=1.0).shift(UP * 1.1)
        a12 = Arrow(b1.get_right(), b2.get_right() + LEFT * b2.width,
                    buff=0.12, color=INK, stroke_width=3)
        a23 = Arrow(b2.get_right(), b3.get_right() + LEFT * b3.width,
                    buff=0.12, color=ACCENT, stroke_width=3)
        t12 = Text("pi_1 fixes it", color=MUTED).scale(0.32).next_to(a12, UP, buff=0.1)
        t23 = Text("Borel?", color=ACCENT).scale(0.34).next_to(a23, UP, buff=0.1)
        self.play(FadeIn(b1), run_time=0.5)
        self.play(GrowArrow(a12), FadeIn(t12), FadeIn(b2), run_time=0.9)
        self.play(GrowArrow(a23), FadeIn(t23), FadeIn(b3), run_time=0.9)
        self.pace(0.6)
        # counterexample branch: drop asphericity -> lens spaces break the last arrow
        lens = Text("lens spaces: not aspherical", color=NO).scale(0.4)
        chain = MathTex(r"L\;\simeq\;L'\;\;\not\approx\;\;L'", color=INK).scale(0.7)
        branch = VGroup(lens, chain).arrange(DOWN, buff=0.3).shift(DOWN * 1.6)
        cross = Cross(a23, stroke_color=NO, stroke_width=6).scale(1.1)
        self.play(FadeIn(branch, shift=UP * 0.2), run_time=1.0)
        self.play(Create(cross), run_time=0.6)
        self.pace(1.0)
        self.play(FadeOut(VGroup(flow, a12, a23, t12, t23, branch, cross)),
                  run_time=0.6)
        self.close_beat()

    def beat_impact(self):
        self.narrate("impact")
        # dimension number line: known low-dim + many groups, open in general
        dims = [1, 2, 3, 4, 5]
        line = NumberLine(x_range=[1, 6, 1], length=8, include_numbers=True,
                          color=MUTED, font_size=26).shift(UP * 0.9)
        known = VGroup()
        for d in dims:
            p = line.number_to_point(d)
            if d <= 3:
                mark = Text("check", color=OK).scale(0.0001)  # placeholder sizing
                mark = MathTex(r"\checkmark", color=OK).scale(0.7).move_to(p + UP * 0.4)
            else:
                mark = MathTex(r"?", color=ACCENT).scale(0.7).move_to(p + UP * 0.4)
            known.add(mark)
        cap_low = Text("low dimensions: known", color=OK).scale(0.36)
        cap_low.next_to(line, DOWN, buff=0.3).shift(LEFT * 2.2)
        cap_grp = Text("many groups (Farrell-Jones): known", color=ACCENT).scale(0.36)
        cap_grp.next_to(cap_low, DOWN, buff=0.2, aligned_edge=LEFT)
        cap_open = Text("general case: open", color=INK).scale(0.36)
        cap_open.next_to(cap_grp, DOWN, buff=0.2, aligned_edge=LEFT)
        self.play(Create(line), run_time=1.0)
        self.play(LaggedStartMap(FadeIn, known, shift=DOWN * 0.2), run_time=1.0)
        self.play(FadeIn(cap_low), run_time=0.4)
        self.play(FadeIn(cap_grp), run_time=0.4)
        self.play(FadeIn(cap_open), run_time=0.4)
        self.pace(0.6)
        smooth = MathTex(r"\text{smooth version: } \times", color=NO).scale(0.55)
        smooth.next_to(cap_open, DOWN, buff=0.35, aligned_edge=LEFT)
        self.play(Write(smooth), run_time=0.8)
        self.pace(1.2)
        self.play(FadeOut(VGroup(line, known, cap_low, cap_grp, cap_open, smooth)),
                  run_time=0.6)
        self.close_beat()
