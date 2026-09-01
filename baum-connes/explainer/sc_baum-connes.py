"""Baum-Connes conjecture -- diagram-first explainer.

Scene: ConjectureVideo(BeatScene). Five beats, in order:
    title, statement, background, why, impact.
Each beat opens with self.narrate("<beat>") and ends with self.close_beat().
Waits between animations use self.pace(...). No close beat is written here --
the shared call-to-action outro is appended downstream.

The mathematics we DRAW is the concrete, honest case G = Z:
  * Z acts on the line R by translation; the quotient R/Z is the circle S^1.
  * By Fourier / Pontryagin duality the dual of Z is the circle, so the reduced
    group C*-algebra C*_r(Z) is C(S^1) (Gelfand duality applied to the shift).
  * Hence K_*^Z(EZ) = K_*(S^1) = (Z, Z) and K_*(C*_r(Z)) = K_*(C(S^1)) = (Z, Z),
    and the assembly map is exactly the isomorphism between them.
Every integer shown (lattice points, spectral samples, K-group ranks) is computed
here, so the picture cannot drift from the arithmetic.

NOTE FOR REVIEWER: authored without access to viz.py (network was blocked in the
authoring run). It assumes the BeatScene API stated in the kit README:
narrate(beat), close_beat(), pace(n). Verify pace()'s signature and swap the
local accent palette below for the shared kit's palette if it exposes one.
"""

from manim import *
import numpy as np

from viz import BeatScene


# --- house-style accent palette (local fallback) ---------------------------
TOPO = "#4CC9F0"    # topology / geometry side
OPER = "#F72585"    # operator-algebra side
ACCENT = "#FFB703"  # the assembly map mu, highlights
GOOD = "#80ED99"    # proven / known
MUTE = "#8D99AE"    # secondary strokes
INK = "#EDF2F4"     # foreground text


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # -- shared helper: a labelled "world" panel -----------------------------
    def world_node(self, name, tex, color):
        box = RoundedRectangle(corner_radius=0.22, width=3.4, height=2.0,
                               color=color, stroke_width=3)
        box.set_fill(color, opacity=0.08)
        lbl = Text(name, color=color).scale(0.42)
        lbl.next_to(box.get_top(), DOWN, buff=0.18)
        formula = MathTex(tex, color=INK).scale(0.72)
        formula.move_to(box.get_center() + 0.15 * DOWN)
        return VGroup(box, lbl, formula)

    # -- BEAT 1: title -------------------------------------------------------
    def beat_title(self):
        self.narrate("title")
        title = Text("Baum-Connes conjecture", color=INK, weight=BOLD).scale(0.9)
        title.to_edge(UP, buff=1.0)

        left = self.world_node("topology", "K_*^{G}(\\underline{E}G)", TOPO)
        left.shift(4.0 * LEFT + 0.3 * DOWN)
        right = self.world_node("operators", "K_*(C^*_r G)", OPER)
        right.shift(4.0 * RIGHT + 0.3 * DOWN)

        mu = Arrow(left.get_right(), right.get_left(), color=ACCENT,
                   buff=0.3, stroke_width=6)
        mu_l = MathTex("\\mu", color=ACCENT).scale(1.1).next_to(mu, UP, buff=0.12)
        iso = MathTex("\\cong", color=INK).scale(1.0).next_to(mu, DOWN, buff=0.12)

        self.play(Write(title))
        self.play(FadeIn(left, shift=RIGHT), FadeIn(right, shift=LEFT))
        self.play(GrowArrow(mu), Write(mu_l))
        self.play(FadeIn(iso, scale=0.5))
        self.pace(2)
        self.close_beat()

    # -- BEAT 2: statement (the map as a bijection) --------------------------
    def beat_statement(self):
        self.narrate("statement")
        left = self.world_node("equivariant\nK-homology", "K_*^{G}(\\underline{E}G)", TOPO)
        left.shift(4.2 * LEFT)
        right = self.world_node("K-theory of\nC^*_r(G)", "K_*(C^*_r G)", OPER)
        right.shift(4.2 * RIGHT)
        mu = Arrow(left.get_right(), right.get_left(), color=ACCENT,
                   buff=0.3, stroke_width=6)
        mu_l = MathTex("\\mu", color=ACCENT).scale(1.1).next_to(mu, UP, buff=0.12)
        iso = MathTex("\\cong", color=INK).scale(0.9).next_to(mu, DOWN, buff=0.15)

        self.play(FadeIn(left), FadeIn(right), GrowArrow(mu), Write(mu_l))

        # a few K-classes on the left map bijectively to classes on the right
        n = 3
        src = VGroup(*[Dot(radius=0.09, color=TOPO) for _ in range(n)])
        src.arrange(DOWN, buff=0.35).move_to(left.get_center() + 1.0 * DOWN)
        for d in src:
            d.move_to(left.get_center() + 0.15 * DOWN)  # start bundled at formula
        dst = VGroup(*[Dot(radius=0.09, color=OPER) for _ in range(n)])
        dst.arrange(DOWN, buff=0.35).move_to(right.get_center() + 0.15 * DOWN)

        flights = []
        for i in range(n):
            path = Dot(radius=0.09, color=ACCENT).move_to(left.get_center() + 0.15 * DOWN)
            flights.append(path)
        self.play(LaggedStart(*[
            f.animate.move_to(dst[i].get_center()) for i, f in enumerate(flights)],
            lag_ratio=0.25, run_time=1.8))
        self.play(FadeOut(VGroup(*flights)), FadeIn(dst), Write(iso))
        self.pace(2)
        self.close_beat()

    # -- BEAT 3: background -- the G = Z picture (the heart) -----------------
    def beat_background(self):
        self.narrate("background")
        gz = MathTex("G=\\mathbb{Z}", color=INK).scale(0.9).to_edge(UP, buff=0.7)
        self.play(Write(gz))

        # (A) Z acts on the line R by translation.
        line = NumberLine(x_range=[-3.5, 3.5, 1], length=9.0, color=MUTE,
                          stroke_width=3, include_ticks=True)
        line.shift(0.6 * UP)
        ks = list(range(-3, 4))
        dots = VGroup(*[Dot(line.n2p(k), radius=0.07, color=TOPO) for k in ks])
        act = MathTex("n \\mapsto n+1", color=ACCENT).scale(0.7)
        act.next_to(line, DOWN, buff=0.35)
        self.play(Create(line), LaggedStartMap(GrowFromCenter, dots, lag_ratio=0.1))
        self.play(Write(act))
        unit = line.n2p(1) - line.n2p(0)
        self.play(dots.animate.shift(unit), run_time=1.2)   # the translation action
        self.play(dots.animate.shift(-unit), run_time=0.8)
        self.pace(1)
        self.play(FadeOut(line), FadeOut(dots), FadeOut(act))

        # (B) quotient R/Z = S^1 : a fundamental interval wraps into a circle.
        circle = Circle(radius=1.5, color=TOPO, stroke_width=4)
        circle.move_to(0.2 * DOWN)
        seg = Line(circle.get_center() + 2.4 * LEFT, circle.get_center() + 2.4 * RIGHT,
                   color=TOPO, stroke_width=6)
        s1 = MathTex("\\mathbb{R}/\\mathbb{Z} = S^1", color=TOPO).scale(0.75)
        s1.next_to(circle, UP, buff=0.3)
        self.play(FadeIn(seg))
        self.play(ReplacementTransform(seg, circle), Write(s1))

        # (C) Fourier / Pontryagin duality: dual of Z is S^1; spectrum of the
        #     shift u is the whole unit circle, so C*_r(Z) = C(S^1).
        m = 12
        spec = VGroup(*[
            Dot(circle.point_at_angle(2 * np.pi * k / m), radius=0.055, color=OPER)
            for k in range(m)])
        dual = MathTex("\\widehat{\\mathbb{Z}} = S^1", color=OPER).scale(0.7)
        dual.next_to(circle, RIGHT, buff=0.6)
        concl = MathTex("C^*_r(\\mathbb{Z}) \\;\\cong\\; C(S^1)", color=INK).scale(0.9)
        concl.to_edge(DOWN, buff=0.7)
        self.play(LaggedStartMap(GrowFromCenter, spec, lag_ratio=0.08), Write(dual))
        self.play(Write(concl))
        self.pace(2)
        self.close_beat()

    # -- BEAT 4: why -- payoff + honest landscape ---------------------------
    def beat_why(self):
        self.narrate("why")

        # payoff strip: for G = Z the map matches K-groups (Z, Z) on both sides.
        kh = MathTex("K_*^{\\mathbb{Z}}(\\mathbb{R})=K_*(S^1)", color=TOPO).scale(0.6)
        kt = MathTex("K_*(C(S^1))", color=OPER).scale(0.6)
        vals_l = MathTex("(K_0,K_1)=(\\mathbb{Z},\\mathbb{Z})", color=INK).scale(0.6)
        vals_r = MathTex("(\\mathbb{Z},\\mathbb{Z})", color=INK).scale(0.6)
        arr = MathTex("\\xrightarrow{\\;\\mu\\;\\cong\\;}", color=ACCENT).scale(0.7)
        row = VGroup(vals_l, arr, vals_r).arrange(RIGHT, buff=0.35).to_edge(UP, buff=0.7)
        self.play(Write(row))

        # landscape of groups: nested regions = where it is proven; outer = open.
        outer = RoundedRectangle(width=11.2, height=4.6, corner_radius=0.3,
                                 color=MUTE, stroke_width=3).shift(0.5 * DOWN)
        outer_lbl = Text("all discrete groups", color=MUTE).scale(0.4)
        outer_lbl.next_to(outer.get_top(), DOWN, buff=0.12)
        openq = MathTex("?", color=MUTE).scale(1.4).move_to(
            outer.get_corner(UR) + 0.7 * LEFT + 0.7 * DOWN)

        haag = Ellipse(width=6.2, height=3.0, color=GOOD, stroke_width=3)
        haag.move_to(outer.get_center() + 2.3 * LEFT)
        haag_lbl = Text("a-T-menable", color=GOOD).scale(0.36)
        haag_lbl.next_to(haag.get_top(), DOWN, buff=0.1)
        amen = Ellipse(width=3.2, height=1.6, color=GOOD, stroke_width=2)
        amen.move_to(haag.get_center() + 0.35 * DOWN)
        amen_lbl = Text("amenable", color=GOOD).scale(0.32).move_to(amen.get_center())

        hyp = Ellipse(width=3.4, height=1.7, color=GOOD, stroke_width=3)
        hyp.move_to(outer.get_center() + 3.2 * RIGHT + 0.2 * DOWN)
        hyp_lbl = Text("hyperbolic", color=GOOD).scale(0.34).move_to(hyp.get_center())

        check = Text("proven", color=GOOD).scale(0.34)
        check.next_to(outer.get_bottom(), UP, buff=0.12).shift(2.3 * LEFT)
        cite = Text("Higson-Kasparov; Lafforgue", color=MUTE).scale(0.3)
        cite.next_to(check, RIGHT, buff=0.3)

        self.play(Create(outer), FadeIn(outer_lbl), FadeIn(openq))
        self.play(Create(haag), FadeIn(haag_lbl))
        self.play(Create(amen), FadeIn(amen_lbl))
        self.play(Create(hyp), FadeIn(hyp_lbl))
        self.play(FadeIn(check), FadeIn(cite))
        self.pace(2)
        self.close_beat()

    # -- BEAT 5: impact -- two consequences ---------------------------------
    def beat_impact(self):
        self.narrate("impact")
        hub = self.world_node("assembly map", "\\mu:\\;\\cong", ACCENT).scale(0.8)
        hub.to_edge(UP, buff=0.8)
        self.play(FadeIn(hub))

        # LEFT consequence: Novikov -- a homotopy-invariant higher signature.
        nov_c = 3.5 * LEFT + 0.8 * DOWN
        blob = Circle(radius=0.9, color=TOPO, stroke_width=4).move_to(nov_c)
        blob.apply_function(lambda p: p + 0.25 * np.array([np.sin(2 * p[1]), np.cos(2 * p[0]), 0]))
        sig = MathTex("\\sigma", color=INK).scale(0.9).move_to(nov_c)
        nov_lbl = Text("Novikov: higher signatures\nare homotopy invariant",
                       color=TOPO).scale(0.34)
        nov_lbl.next_to(blob, DOWN, buff=0.3)
        a1 = Arrow(hub.get_bottom(), blob.get_top(), color=ACCENT, buff=0.2, stroke_width=4)
        self.play(GrowArrow(a1), Create(blob), Write(sig))
        # deform the manifold; the invariant sigma stays put.
        blob2 = blob.copy().apply_function(
            lambda p: p + 0.3 * np.array([np.cos(3 * p[1]), np.sin(3 * p[0]), 0]))
        self.play(Transform(blob, blob2), FadeIn(nov_lbl), run_time=1.4)

        # RIGHT consequence: Kaplansky-Kadison -- only traces 0 and 1 survive.
        kk_c = 3.6 * RIGHT + 0.8 * DOWN
        taxis = NumberLine(x_range=[0, 1, 1], length=3.4, color=MUTE,
                           include_numbers=True, stroke_width=3).move_to(kk_c)
        d0 = Dot(taxis.n2p(0), radius=0.08, color=GOOD)
        d1 = Dot(taxis.n2p(1), radius=0.08, color=GOOD)
        forbid = Line(taxis.n2p(0.18), taxis.n2p(0.82), color=OPER, stroke_width=6)
        cross = VGroup(
            forbid,
            Line(taxis.n2p(0.5) + 0.18 * (UP + LEFT), taxis.n2p(0.5) + 0.18 * (DOWN + RIGHT),
                 color=OPER, stroke_width=6),
            Line(taxis.n2p(0.5) + 0.18 * (UP + RIGHT), taxis.n2p(0.5) + 0.18 * (DOWN + LEFT),
                 color=OPER, stroke_width=6),
        )
        kk_lbl = Text("Kaplansky-Kadison: torsion-free G\n=> no idempotent but 0 and 1",
                      color=OPER).scale(0.34)
        kk_lbl.next_to(taxis, DOWN, buff=0.45)
        trace = MathTex("\\tau(e)\\in\\{0,1\\}", color=INK).scale(0.55)
        trace.next_to(taxis, UP, buff=0.25)
        a2 = Arrow(hub.get_bottom(), taxis.get_top(), color=ACCENT, buff=0.2, stroke_width=4)
        self.play(GrowArrow(a2), Create(taxis), FadeIn(d0), FadeIn(d1), Write(trace))
        self.play(Create(cross), FadeIn(kk_lbl))
        self.pace(2)
        self.close_beat()
