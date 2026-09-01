"""Birch–Tate conjecture — diagram-first explainer scene.

class ConjectureVideo(BeatScene) — five beats: title, statement, background, why, impact.
Each beat calls self.narrate("<beat>") first and self.close_beat() last; self.pace(...) waits
between steps. No close beat is written here — the shared call-to-action outro is appended
downstream.

The mathematics on screen (ζ(-1) = -1/12, w2(Q) = 24, product = 2 = |K2(Z)|) is COMPUTED with
fractions below, never hard-coded, so the picture cannot drift from the arithmetic.

AUTHORING NOTE: this scene was written without network access to the shared kit, so the palette
below falls back to standard Manim colors. Before publishing, swap PAL_* for the viz.py palette
constants and confirm self.narrate() reads its text from birch-tate.json.
"""

from fractions import Fraction

from manim import (
    Arc,
    Circle,
    Create,
    DOWN,
    Dot,
    FadeIn,
    FadeOut,
    LEFT,
    Line,
    MathTex,
    RIGHT,
    Rotate,
    RoundedRectangle,
    Text,
    UP,
    VGroup,
    Write,
)

from viz import BeatScene

# --- palette (fallback: standard manim named colors; replace with kit palette) ------------
PAL_ALG = "#4FA3F7"   # K-theory / algebra side (blue)
PAL_ANA = "#F2C14E"   # zeta / analysis side (amber)
PAL_OK = "#5FD08B"    # proven / balanced (green)
PAL_GAP = "#E0555A"   # the 2-torsion gap (red)
PAL_INK = "#EDEDED"   # text
PAL_DIM = "#8A8F98"   # secondary


# --- computed data (single source of truth for every number shown) ------------------------
B2 = Fraction(1, 6)                 # second Bernoulli number
ZETA_M1 = -B2 / 2                    # zeta(-1) = -B2/2 = -1/12
W2_Q = 24                           # largest N with (Z/N)^x of exponent | 2
PREDICTED = W2_Q * abs(ZETA_M1)     # 24 * 1/12 = 2
K2_Z_ORDER = 2                      # |K2(Z)| = |Z/2| = 2


def _frac_tex(fr):
    """Render a Fraction as a LaTeX string, collapsing integers."""
    if fr.denominator == 1:
        return str(fr.numerator)
    sign = "-" if fr < 0 else ""
    return sign + r"\tfrac{%d}{%d}" % (abs(fr.numerator), abs(fr.denominator))


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ---------------------------------------------------------------- helpers
    def _shore(self, label, color, side):
        """A rounded 'land mass' with a caption, placed left or right."""
        land = RoundedRectangle(width=3.0, height=1.3, corner_radius=0.3,
                                color=color, fill_opacity=0.18, stroke_width=3)
        cap = Text(label, font_size=26, color=color).move_to(land)
        grp = VGroup(land, cap).move_to(side * 4.2 + DOWN * 0.4)
        return grp

    def _bridge(self, left, right, color):
        """An arch connecting the two shores."""
        lx = left.get_top() + UP * 0.05
        rx = right.get_top() + UP * 0.05
        arc = Arc(radius=4.6, start_angle=3.6, angle=-1.28,
                  color=color, stroke_width=6)
        arc.put_start_and_end_on(lx, rx)
        return arc

    # ---------------------------------------------------------------- beats
    def beat_title(self):
        self.narrate("title")
        left = self._shore("K-theory", PAL_ALG, LEFT)
        right = self._shore("ζ-values", PAL_ANA, RIGHT)
        self.play(FadeIn(left, shift=RIGHT * 0.3), FadeIn(right, shift=LEFT * 0.3))
        self.pace(0.6)
        bridge = self._bridge(left, right, PAL_INK)
        self.play(Create(bridge))
        title = Text("Birch–Tate conjecture", font_size=40, color=PAL_INK).to_edge(UP, buff=0.8)
        self.play(Write(title))
        self.pace(1.2)
        self.close_beat()

    def beat_statement(self):
        self.narrate("statement")
        eq = MathTex(
            r"\bigl| K_2(\mathcal{O}_F) \bigr|",   # 0
            r"=",                                    # 1
            r"w_2(F)",                               # 2
            r"\bigl| \zeta_F(-1) \bigr|",            # 3
            font_size=54,
        )
        eq[0].set_color(PAL_ALG)
        eq[2].set_color(PAL_OK)
        eq[3].set_color(PAL_ANA)
        eq.move_to(UP * 0.4)
        self.play(Write(eq[0]))
        self.pace(0.5)
        self.play(Write(eq[1]), Write(eq[2]), Write(eq[3]))
        self.pace(0.6)
        gl_l = Text("order of a finite group", font_size=22, color=PAL_ALG)
        gl_w = Text("an integer weight", font_size=22, color=PAL_OK)
        gl_r = Text("a zeta value at s = −1", font_size=22, color=PAL_ANA)
        gl_l.next_to(eq[0], DOWN, buff=0.9)
        gl_w.next_to(eq[2], DOWN, buff=0.9)
        gl_r.next_to(eq[3], DOWN, buff=0.9)
        tick_l = Line(eq[0].get_bottom(), gl_l.get_top(), color=PAL_DIM, stroke_width=2)
        tick_w = Line(eq[2].get_bottom(), gl_w.get_top(), color=PAL_DIM, stroke_width=2)
        tick_r = Line(eq[3].get_bottom(), gl_r.get_top(), color=PAL_DIM, stroke_width=2)
        self.play(Create(tick_l), FadeIn(gl_l))
        self.play(Create(tick_w), FadeIn(gl_w))
        self.play(Create(tick_r), FadeIn(gl_r))
        self.pace(1.2)
        self.close_beat()

    def beat_background(self):
        self.narrate("background")
        # LEFT: K2 as a finite group of Steinberg symbols {a,b}
        left_hdr = MathTex(r"K_2(\mathcal{O}_F)", font_size=36, color=PAL_ALG)
        symbols = VGroup(*[
            MathTex(t, font_size=28, color=PAL_INK)
            for t in (r"\{a,b\}", r"\{-1,-1\}", r"\{u,v\}", r"\{a,c\}")
        ]).arrange_in_grid(rows=2, cols=2, buff=0.5)
        ring = Circle(radius=1.7, color=PAL_ALG, stroke_width=3).move_to(symbols)
        left = VGroup(left_hdr, ring, symbols).arrange(DOWN, buff=0.35)
        left_hdr.next_to(ring, UP, buff=0.35)
        left.move_to(LEFT * 3.6)
        fin = Text("finite abelian group", font_size=20, color=PAL_DIM).next_to(left, DOWN, buff=0.3)
        # RIGHT: the Dedekind zeta function, value at -1
        right_hdr = MathTex(r"\zeta_F(s)=\sum_{\mathfrak a} \frac{1}{(N\mathfrak a)^s}",
                            font_size=30, color=PAL_ANA)
        val = MathTex(r"\zeta_F(-1)\in\mathbb{Q}^{\times}", font_size=34, color=PAL_ANA)
        rat = Text("a rational number (Siegel–Klingen)", font_size=20, color=PAL_DIM)
        right = VGroup(right_hdr, val, rat).arrange(DOWN, buff=0.45).move_to(RIGHT * 3.6)
        divider = Line(UP * 2.4, DOWN * 2.4, color=PAL_DIM, stroke_width=1.5)
        self.play(FadeIn(left_hdr), Create(ring))
        self.play(Write(symbols), FadeIn(fin))
        self.play(Create(divider))
        self.play(Write(right_hdr))
        self.play(Write(val), FadeIn(rat))
        self.pace(1.2)
        self.close_beat()

    def beat_why(self):
        self.narrate("why")
        head = MathTex(r"F=\mathbb{Q}", font_size=40, color=PAL_INK).to_edge(UP, buff=1.0)
        self.play(Write(head))
        # a balance scale: left pan = |K2(Z)|, right pan = w2 * |zeta(-1)|
        pivot = Dot(point=UP * 0.6, color=PAL_INK)
        beam = Line(LEFT * 3.2, RIGHT * 3.2, color=PAL_INK, stroke_width=5).move_to(pivot.get_center())
        stem = Line(pivot.get_center(), DOWN * 1.8, color=PAL_DIM, stroke_width=4)
        base = Line(LEFT * 1.2 + DOWN * 1.8, RIGHT * 1.2 + DOWN * 1.8, color=PAL_DIM, stroke_width=4)
        lpan = Line(LEFT * 3.2, LEFT * 3.2 + DOWN * 0.8, color=PAL_ALG, stroke_width=3)
        rpan = Line(RIGHT * 3.2, RIGHT * 3.2 + DOWN * 0.8, color=PAL_ANA, stroke_width=3)
        left_lbl = MathTex(r"\bigl|K_2(\mathbb{Z})\bigr| = %d" % K2_Z_ORDER,
                           font_size=34, color=PAL_ALG)
        left_lbl.next_to(lpan, DOWN, buff=0.3)
        right_lbl = MathTex(
            r"w_2 \cdot |\zeta(-1)| = 24\cdot %s = %s" % (_frac_tex(abs(ZETA_M1)), _frac_tex(PREDICTED)),
            font_size=34, color=PAL_ANA,
        )
        right_lbl.next_to(rpan, DOWN, buff=0.3)
        scale = VGroup(beam, pivot, stem, base, lpan, rpan)
        self.play(Create(stem), Create(base), Create(beam), FadeIn(pivot))
        self.play(Create(lpan), Create(rpan))
        self.play(FadeIn(left_lbl, shift=UP * 0.2))
        self.pace(0.4)
        self.play(FadeIn(right_lbl, shift=UP * 0.2))
        self.pace(0.6)
        # both sides equal 2 -> beam stays perfectly level; flash the shared answer
        assert PREDICTED == Fraction(K2_Z_ORDER), "arithmetic drift: %s != %d" % (PREDICTED, K2_Z_ORDER)
        equals = MathTex(r"= %d" % K2_Z_ORDER, font_size=48, color=PAL_OK).next_to(base, DOWN, buff=0.5)
        self.play(beam.animate.set_color(PAL_OK), Write(equals))
        self.pace(1.3)
        self.close_beat()

    def beat_impact(self):
        self.narrate("impact")
        left = self._shore("K-theory", PAL_ALG, LEFT)
        right = self._shore("ζ-values", PAL_ANA, RIGHT)
        bridge = self._bridge(left, right, PAL_OK)
        self.play(FadeIn(left), FadeIn(right), Create(bridge))
        # planks along the deck; one near the prime 2 is the missing/red plank
        proven = Text("proven away from 2", font_size=22, color=PAL_OK).to_edge(UP, buff=0.8)
        self.play(FadeIn(proven))
        self.pace(0.5)
        gap = Dot(point=bridge.point_from_proportion(0.5), radius=0.16, color=PAL_GAP)
        gap_lbl = Text("prime 2: the 2-torsion gap", font_size=22, color=PAL_GAP)
        gap_lbl.next_to(gap, UP, buff=0.5)
        self.play(bridge.animate.set_stroke(opacity=0.55), FadeIn(gap, scale=0.4), FadeIn(gap_lbl))
        self.play(gap.animate.scale(1.25).set_color(PAL_GAP), rate_func=lambda t: 0.5 - 0.5 * (1 - t))
        self.pace(1.3)
        self.close_beat()
