"""Andrews-Curtis conjecture -- diagram-first explainer.

Scene: ConjectureVideo(BeatScene). Beats: title, background, statement, why, impact.
Every word shown in the reduction is COMPUTED here by a tiny free-group reducer, so
the picture cannot drift from the arithmetic (the reduction is asserted to land on the
trivial presentation at import time).

Depends only on the documented kit contract: `from viz import BeatScene`, and per beat
`self.narrate(\"<beat>\")` first, `self.close_beat()` last, `self.pace(...)` for waits.
The spoken caption for each beat is pulled by BeatScene from andrews-curtis.json.
"""

from manim import *
from viz import BeatScene


# ---------------------------------------------------------------------------
# Tiny free-group calculator over generators x, y.
# lowercase letter = generator, uppercase = its inverse (x <-> X, y <-> Y).
# ---------------------------------------------------------------------------
def _inv_letter(c):
    return c.lower() if c.isupper() else c.upper()


def reduce_word(w):
    stack = []
    for c in w:
        if stack and stack[-1] == _inv_letter(c):
            stack.pop()
        else:
            stack.append(c)
    return "".join(stack)


def inv(w):
    return "".join(_inv_letter(c) for c in reversed(w))


def mul(a, b):
    return reduce_word(a + b)


def conj(r, w):
    """Return w^{-1} r w, freely reduced."""
    return reduce_word(inv(w) + r + w)


def word_to_tex(w):
    if w == "":
        return "1"
    out, i = [], 0
    while i < len(w):
        c = w[i]
        base = c.lower()
        sign = 1 if c.islower() else -1
        j = i
        while j < len(w) and w[j] == c:
            j += 1
        power = sign * (j - i)
        out.append(base if power == 1 else base + "^{%d}" % power)
        i = j
    return "".join(out)


def pres_tex(r1, r2):
    return r"\langle x,y \,\mid\, %s,\ %s\rangle" % (word_to_tex(r1), word_to_tex(r2))


def build_reduction():
    """The star diagram: an explicit AC-trivialization, verified in code."""
    r1, r2 = "xxyX", "yxy"                 # <x,y | x^2 y x^-1 , yxy>
    steps = [((r1, r2), None)]
    r1 = conj(r1, "x")                     # r1 <- x^-1 r1 x  ->  xy
    steps.append(((r1, r2), r"r_1 \leftarrow x^{-1}\,r_1\,x"))
    r2 = mul(r2, inv(r1))                  # r2 <- r2 r1^-1   ->  y
    steps.append(((r1, r2), r"r_2 \leftarrow r_2\,r_1^{-1}"))
    r1 = mul(r1, inv(r2))                  # r1 <- r1 r2^-1   ->  x
    steps.append(((r1, r2), r"r_1 \leftarrow r_1\,r_2^{-1}"))
    assert (r1, r2) == ("x", "y"), ("reduction failed", r1, r2)
    return steps


REDUCTION = build_reduction()

# Local palette (dark-theme readable). Reconcile names with viz.py if it exports a palette.
INK = "#EDEAE3"
ACCENT = "#F4B942"
COOL = "#5FB0E5"
WARM = "#E86A5A"
MUTED = "#8C877E"
GOOD = "#7BC96F"


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_background()
        self.beat_statement()
        self.beat_why()
        self.beat_impact()

    # -- 1. title ----------------------------------------------------------
    def beat_title(self):
        self.narrate("title")
        base = MathTex(r"\langle\, x,\ y \ \mid\ x,\ y\,\rangle", color=INK).scale(1.1)
        base_lbl = Text("trivial presentation", font_size=24, color=MUTED)
        left = VGroup(base, base_lbl).arrange(DOWN, buff=0.3)

        scrambled = MathTex(pres_tex("xxyX", "yxy"), color=ACCENT).scale(1.1)
        scr_lbl = Text("a balanced presentation of the trivial group",
                       font_size=24, color=MUTED)
        right = VGroup(scrambled, scr_lbl).arrange(DOWN, buff=0.3)

        row = VGroup(left, right).arrange(RIGHT, buff=2.0).move_to(ORIGIN)

        self.play(Write(scrambled), FadeIn(scr_lbl, shift=UP * 0.2))
        self.pace(0.6)
        self.play(Write(base), FadeIn(base_lbl, shift=UP * 0.2))

        arrow = Arrow(left.get_right(), right.get_left(), color=WARM, buff=0.35,
                      stroke_width=5)
        q = Text("connected by AC-moves?", font_size=24, color=WARM).next_to(
            arrow, UP, buff=0.2)
        self.play(GrowArrow(arrow), FadeIn(q, shift=DOWN * 0.15))
        self.pace(0.9)
        self.close_beat()
        self.play(FadeOut(VGroup(row, arrow, q)))

    # -- 2. background: the three moves -----------------------------------
    def _move_panel(self, title, before, after, color, note=None):
        t = Text(title, font_size=26, color=color)
        b = MathTex(before, color=INK).scale(0.8)
        ar = MathTex(r"\longrightarrow", color=MUTED).scale(0.8)
        a = MathTex(after, color=color).scale(0.8)
        body = VGroup(b, ar, a).arrange(DOWN, buff=0.22)
        parts = [t, body]
        if note:
            parts.append(Text(note, font_size=18, color=MUTED))
        return VGroup(*parts).arrange(DOWN, buff=0.28)

    def beat_background(self):
        self.narrate("background")
        p1 = self._move_panel("Nielsen", r"(r_1,\ r_2)", r"(r_1 r_2,\ r_2)", COOL,
                              note="combine two relators")
        p2 = self._move_panel("Conjugate", r"r", r"w\,r\,w^{-1}", ACCENT,
                              note="w a generator")
        p3 = self._move_panel("Stabilize", r"(\,\ldots\,)", r"(\,\ldots,\ z\,)", GOOD,
                              note="add a fresh generator z")
        panels = VGroup(p1, p2, p3).arrange(RIGHT, buff=1.1)
        if panels.width > 12.5:
            panels.scale_to_fit_width(12.5)
        panels.move_to(ORIGIN)
        for p in panels:
            self.play(FadeIn(p, shift=UP * 0.2), run_time=0.7)
            self.pace(0.4)
        self.pace(0.8)
        self.close_beat()
        self.play(FadeOut(panels))

    # -- 3. statement: the explicit reduction -----------------------------
    def beat_statement(self):
        self.narrate("statement")
        (r1, r2), _ = REDUCTION[0]
        pres = MathTex(pres_tex(r1, r2), color=ACCENT).scale(1.15).to_edge(UP, buff=1.5)
        self.play(Write(pres))
        self.pace(0.5)

        labels = VGroup()
        for (nr1, nr2), label in REDUCTION[1:]:
            lbl = MathTex(label, color=COOL).scale(0.75)
            if len(labels) == 0:
                lbl.next_to(pres, DOWN, buff=0.9)
            else:
                lbl.next_to(labels[-1], DOWN, buff=0.35)
            new = MathTex(pres_tex(nr1, nr2), color=ACCENT).scale(1.15).move_to(pres)
            self.play(FadeIn(lbl, shift=RIGHT * 0.2), Transform(pres, new), run_time=0.9)
            labels.add(lbl)
            self.pace(0.5)

        check = MathTex(r"\checkmark", color=GOOD).scale(1.2).next_to(pres, RIGHT, buff=0.4)
        done = Text("trivial presentation reached", font_size=24, color=GOOD).next_to(
            labels, DOWN, buff=0.5)
        self.play(pres.animate.set_color(GOOD), FadeIn(check, scale=0.5),
                  FadeIn(done, shift=UP * 0.2))
        self.pace(1.0)
        self.close_beat()
        self.play(FadeOut(VGroup(pres, labels, check, done)))

    # -- 4. why it matters: the search space & topology -------------------
    def beat_why(self):
        self.narrate("why")
        # A branching search graph: trivial presentation at the root, an AK candidate
        # dangling far away with an unknown connection.
        root = Dot(point=LEFT * 5.2, radius=0.11, color=GOOD)
        root_lbl = MathTex(r"\langle x,y\mid x,y\rangle", color=GOOD).scale(0.6).next_to(
            root, UP, buff=0.2)

        # layered layout (structure only, not a math quantity)
        layers = {
            0: [LEFT * 5.2],
            1: [LEFT * 3.2 + UP * 1.4, LEFT * 3.2 + DOWN * 1.4],
            2: [LEFT * 1.2 + UP * 2.1, LEFT * 1.2 + UP * 0.6,
                LEFT * 1.2 + DOWN * 0.6, LEFT * 1.2 + DOWN * 2.1],
            3: [RIGHT * 0.9 + UP * 1.9, RIGHT * 0.9 + UP * 0.9,
                RIGHT * 0.9 + DOWN * 0.9, RIGHT * 0.9 + DOWN * 1.9],
        }
        edges = VGroup()
        dots = VGroup(root)
        prev = layers[0]
        for depth in range(1, 4):
            cur = layers[depth]
            for i, pt in enumerate(cur):
                parent = prev[min(i // 2 if depth > 1 else i, len(prev) - 1)]
                edges.add(Line(parent, pt, color=MUTED, stroke_width=2))
                dots.add(Dot(point=pt, radius=0.07, color=COOL))
            prev = cur

        ak = Dot(point=RIGHT * 4.6, radius=0.13, color=WARM)
        ak_lbl = MathTex(r"AK(n)?", color=WARM).scale(0.7).next_to(ak, UP, buff=0.18)
        dashed = DashedLine(layers[3][1], ak.get_center(), color=WARM, stroke_width=2.5)
        qmark = Text("connection unknown", font_size=20, color=WARM).next_to(
            ak, DOWN, buff=0.25)

        caption = Text("moves may lengthen words before they shrink -- the tree is astronomical",
                       font_size=20, color=MUTED).to_edge(DOWN, buff=0.5)

        self.play(FadeIn(root, scale=0.5), Write(root_lbl))
        self.play(Create(edges), FadeIn(dots), run_time=1.4)
        self.play(FadeIn(ak, scale=0.5), Write(ak_lbl), Create(dashed), FadeIn(qmark))
        self.play(Indicate(ak, color=WARM, scale_factor=1.4))
        self.play(FadeIn(caption, shift=UP * 0.2))
        self.pace(1.0)
        self.close_beat()
        self.play(FadeOut(VGroup(root, root_lbl, edges, dots, ak, ak_lbl, dashed,
                                 qmark, caption)))

    # -- 5. impact: the Akbulut-Kirby candidates --------------------------
    def _ak_row(self, n, color, tag):
        r = MathTex(r"AK(%d):\ \langle x,y \mid x^{%d}=y^{%d},\ xyx=yxy\rangle"
                    % (n, n, n + 1), color=INK).scale(0.72)
        badge = Text(tag, font_size=22, color=color)
        return VGroup(r, badge).arrange(RIGHT, buff=0.5)

    def beat_impact(self):
        self.narrate("impact")
        general = MathTex(
            r"AK(n):\quad \langle\, x,y \ \mid\ x^{n}=y^{\,n+1},\ \ xyx=yxy \,\rangle",
            color=ACCENT).scale(0.95)
        sub = Text("balanced, presents the trivial group -- the classic suspects",
                   font_size=22, color=MUTED).next_to(general, DOWN, buff=0.3)
        head = VGroup(general, sub).to_edge(UP, buff=1.3)

        row2 = self._ak_row(2, GOOD, "reduces (AC-trivial)")
        row3 = self._ak_row(3, WARM, "candidate counterexample")
        rows = VGroup(row2, row3).arrange(DOWN, buff=0.7, aligned_edge=LEFT).move_to(
            DOWN * 0.6)

        self.play(Write(general), FadeIn(sub, shift=UP * 0.2))
        self.pace(0.5)
        self.play(FadeIn(row2, shift=RIGHT * 0.2))
        self.pace(0.4)
        self.play(FadeIn(row3, shift=RIGHT * 0.2))
        self.play(Indicate(row3[1], color=WARM))
        self.pace(1.0)
        self.close_beat()
