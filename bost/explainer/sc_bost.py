"""Bost conjecture — diagram-first explainer.

Scene: ConjectureVideo(BeatScene). The shared kit (viz.py) supplies BeatScene,
narrate(beat), pace(seconds), close_beat(), and the house palette. Every number
shown — the Fourier coefficients and the two norms, the Petersen spectrum and its
gap — is COMPUTED here so the picture cannot drift from the arithmetic.

NOTE (author): written against the documented BeatScene contract only; this run
could not fetch viz.py or render. Reconcile the palette import names, the spec
loading and pace() signature with the real kit, then render + frame-check.
"""

from manim import *
import numpy as np

from viz import BeatScene

# Best-effort palette: use the kit's house colors if present, else a readable
# dark-theme fallback (reconcile these names with viz.py before rendering).
try:
    from viz import PAPER, INK, ACCENT, MUTED, GOOD, BAD  # type: ignore
except Exception:  # pragma: no cover
    PAPER = "#0f1320"
    INK = "#e9ecf1"
    ACCENT = "#5aa9ff"
    MUTED = "#8b93a7"
    GOOD = "#4cd08a"
    BAD = "#ff5d6c"


class ConjectureVideo(BeatScene):
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ---- 1. title ----------------------------------------------------------
    def beat_title(self):
        self.narrate("title")
        left = Dot(LEFT * 3.4, radius=0.13, color=ACCENT)
        right = Dot(RIGHT * 3.4, radius=0.13, color=GOOD)
        gtxt = Text("geometry", font_size=26, color=MUTED).next_to(left, DOWN)
        atxt = Text("algebra", font_size=26, color=MUTED).next_to(right, DOWN)
        arc = ArcBetweenPoints(left.get_center(), right.get_center(),
                               angle=-PI / 3, color=INK, stroke_width=4)
        mu = MathTex(r"\mu", color=ACCENT).scale(1.2).next_to(arc, UP, buff=0.15)
        self.play(FadeIn(left, right), Write(gtxt), Write(atxt))
        self.play(Create(arc), FadeIn(mu, shift=DOWN * 0.2))
        self.pace(1.2)
        self.close_beat()

    # ---- 2. statement ------------------------------------------------------
    def beat_statement(self):
        self.narrate("statement")
        tree = self._tree().to_edge(LEFT, buff=0.9).shift(UP * 0.3)
        eglab = MathTex(r"\underline{E}G", color=MUTED).scale(0.85).next_to(tree, DOWN)
        alg = Circle(radius=0.9, color=GOOD).to_edge(RIGHT, buff=1.6).shift(UP * 0.3)
        alglab = MathTex(r"L^1(G)", color=MUTED).scale(0.85).next_to(alg, DOWN)
        arrow = Arrow(tree.get_right(), alg.get_left(), buff=0.4, color=INK)
        mu = MathTex(r"\mu_{L^1}", color=ACCENT).scale(0.95).next_to(arrow, UP, buff=0.1)
        iso = MathTex(r"\cong", color=GOOD).scale(0.95).next_to(arrow, DOWN, buff=0.1)
        formula = MathTex(
            r"\mu_{L^1}\colon K^{G}_{*}(\underline{E}G)\ "
            r"\xrightarrow{\ \cong\ }\ K_{*}\!\big(L^{1}(G)\big)",
            color=INK,
        ).scale(0.8).to_edge(DOWN, buff=0.7)
        self.play(Create(tree), Write(eglab))
        self.play(Create(alg), Write(alglab))
        self.play(GrowArrow(arrow), FadeIn(mu))
        self.play(Write(iso), Write(formula))
        self.pace(1.4)
        self.close_beat()

    # ---- 3. background: two completions of C[Z] ----------------------------
    def beat_background(self):
        self.narrate("background")
        # f = cos(theta) - cos(3 theta): Fourier coeffs a_{+-1}=+1/2, a_{+-3}=-1/2.
        ns = np.arange(-3, 4)
        a = np.array([-0.5, 0.0, 0.5, 0.0, 0.5, 0.0, -0.5])
        l1 = float(np.sum(np.abs(a)))                 # = 2.00
        th = np.linspace(0, 2 * np.pi, 600)
        vals = np.array([float(np.sum(a * np.cos(ns * t))) for t in th])
        sup = float(np.max(np.abs(vals)))             # ~= 1.54 = 8/(3*sqrt(3))

        bars = self._bars(np.abs(a), labels=[str(int(n)) for n in ns], color=ACCENT)
        bars.scale(0.9).to_edge(LEFT, buff=1.0).shift(UP * 0.5)
        blab = Text("|aₙ|  — Fourier coefficients (L¹ data)",
                    font_size=22, color=MUTED).next_to(bars, UP)

        ax = Axes(x_range=[0, 2 * np.pi, np.pi], y_range=[-2, 2, 1],
                  x_length=4.4, y_length=2.6, tips=False,
                  axis_config={"color": MUTED, "stroke_width": 2})
        curve = ax.plot(lambda t: float(np.sum(a * np.cos(ns * t))),
                        x_range=[0, 2 * np.pi], color=GOOD)
        cgrp = VGroup(ax, curve).to_edge(RIGHT, buff=1.0).shift(UP * 0.5)
        clab = Text("f on 𝕋  — the function itself (C* data)",
                    font_size=22, color=MUTED).next_to(cgrp, UP)

        nest = MathTex(
            r"\mathbb{C}[\mathbb{Z}]\ \subset\ "
            r"\underbrace{L^1(\mathbb{Z})}_{\text{Wiener}}\ \subset\ "
            r"\underbrace{C^*_r(\mathbb{Z})}_{C(\mathbb{T})}",
            color=INK,
        ).scale(0.8).to_edge(DOWN, buff=0.9)
        norms = MathTex(
            rf"\|f\|_1=\textstyle\sum_g|f(g)|={l1:.2f}\ \ge\ "
            rf"\|f\|_{{C^*_r}}\approx {sup:.2f}",
            color=INK,
        ).scale(0.72).next_to(nest, UP, buff=0.25)

        self.play(FadeIn(blab), *[GrowFromEdge(b, DOWN) for b in bars[0]])
        self.play(FadeIn(clab), Create(ax), Create(curve))
        self.play(Write(nest))
        self.play(Write(norms))
        self.pace(1.6)
        self.close_beat()

    # ---- 4. why: the expander obstruction ----------------------------------
    def beat_why(self):
        self.narrate("why")
        graph, adj = self._petersen()
        graph.scale(0.8).to_edge(LEFT, buff=1.1).shift(UP * 0.2)
        glab = Text("an expander: sparse, yet hard to cut",
                    font_size=22, color=MUTED).next_to(graph, DOWN)

        eig = np.sort(np.linalg.eigvalsh(adj))[::-1]   # [3, 1x5, -2x4]
        bars = self._bars(eig, labels=None, color=BAD, signed=True)
        bars.scale(0.85).to_edge(RIGHT, buff=1.0).shift(UP * 0.3)
        elab = Text("adjacency spectrum", font_size=22,
                    color=MUTED).next_to(bars, UP)
        gap = MathTex(rf"\lambda_1-\lambda_2={eig[0] - eig[1]:.0f}\ \ (\text{{gap}})",
                      color=GOOD).scale(0.72).next_to(bars, DOWN)

        self.play(Create(graph), FadeIn(glab))
        self.play(FadeIn(elab), *[GrowFromEdge(b, DOWN) for b in bars[0]])
        self.play(Write(gap))
        self.pace(1.5)
        self.close_beat()

    # ---- 5. impact ---------------------------------------------------------
    def beat_impact(self):
        self.narrate("impact")
        prize = VGroup(
            Text("Novikov-type", font_size=24, color=INK),
            Text("K-theory payoff", font_size=24, color=INK),
        ).arrange(DOWN, buff=0.12).to_edge(RIGHT, buff=1.3)
        star = Star(color=GOOD).scale(1.1).move_to(prize)
        star.set_fill(GOOD, opacity=0.18)

        top_a = MathTex(r"K_*(C^*_r G)", color=MUTED).scale(0.8)
        top_a.to_edge(LEFT, buff=0.9).shift(UP * 1.5)
        bot_a = MathTex(r"K_*(L^1 G)", color=MUTED).scale(0.8)
        bot_a.to_edge(LEFT, buff=0.9).shift(DOWN * 1.5)
        arr_top = Arrow(top_a.get_right(), star.get_left() + UP * 0.7,
                        buff=0.3, color=MUTED)
        arr_bot = Arrow(bot_a.get_right(), star.get_left() + DOWN * 0.7,
                        buff=0.3, color=GOOD)

        mid = arr_top.get_center()
        wall = Line(mid + UP * 0.55, mid + DOWN * 0.55, color=BAD, stroke_width=9)
        wtxt = Text("expander wall", font_size=20, color=BAD).next_to(wall, UP, buff=0.1)
        check = Text("✓", font_size=40, color=GOOD).next_to(arr_bot, UP, buff=0.05)

        self.play(FadeIn(star, prize))
        self.play(Write(top_a), Write(bot_a), GrowArrow(arr_top), GrowArrow(arr_bot))
        self.play(Create(wall), FadeIn(wtxt))
        self.play(FadeIn(check))
        self.pace(1.6)
        self.close_beat()

    # ---- helpers -----------------------------------------------------------
    def _bars(self, values, labels=None, color=ACCENT, signed=False):
        values = np.asarray(values, dtype=float)
        vmax = max(1e-9, float(np.max(np.abs(values))))
        unit = 2.2 / vmax
        w, gap = 0.30, 0.14
        rects = VGroup()
        for i, v in enumerate(values):
            h = max(abs(v) * unit, 0.02)
            r = Rectangle(width=w, height=h, fill_color=color,
                          fill_opacity=0.85, stroke_width=0)
            x = i * (w + gap)
            y = -h / 2 if (signed and v < 0) else h / 2
            r.move_to([x, y, 0])
            rects.add(r)
        cx = rects.get_center()[0]
        base = Line([rects.get_left()[0] - 0.1, 0, 0],
                    [rects.get_right()[0] + 0.1, 0, 0], color=MUTED, stroke_width=2)
        group = VGroup(rects, base)
        if labels:
            labs = VGroup()
            for r, s in zip(rects, labels):
                lab = Text(s, font_size=18, color=MUTED)
                lab.move_to([r.get_center()[0], -0.28, 0])
                labs.add(lab)
            group.add(labs)
        group.move_to([0, group.get_center()[1] - 0 * cx, 0])
        group.move_to(ORIGIN)
        return group

    def _tree(self):
        # a compact finite slice of a regular tree: geometry carrying a proper
        # action, standing in for the classifying space \underline{E}G.
        g = VGroup()
        root = np.array([-2.0, 0.0, 0.0])
        lvl1 = [np.array([-1.0, y, 0.0]) for y in (1.4, 0.0, -1.4)]
        g.add(Dot(root, radius=0.07, color=ACCENT))
        for p in lvl1:
            g.add(Line(root, p, color=INK, stroke_width=2))
            g.add(Dot(p, radius=0.055, color=ACCENT))
        for p in lvl1:
            for dy in (0.55, -0.55):
                q = p + np.array([1.0, dy, 0.0])
                g.add(Line(p, q, color=INK, stroke_width=2))
                g.add(Dot(q, radius=0.045, color=ACCENT))
        g.move_to(ORIGIN)
        return g

    def _petersen(self):
        outer = [np.array([np.cos(PI / 2 + i * 2 * PI / 5),
                           np.sin(PI / 2 + i * 2 * PI / 5), 0.0]) * 2.0
                 for i in range(5)]
        inner = [np.array([np.cos(PI / 2 + i * 2 * PI / 5),
                           np.sin(PI / 2 + i * 2 * PI / 5), 0.0]) * 1.0
                 for i in range(5)]
        pos = outer + inner
        edges = []
        for i in range(5):
            edges.append((i, (i + 1) % 5))            # outer cycle
            edges.append((i, 5 + i))                  # spokes
            edges.append((5 + i, 5 + (i + 2) % 5))    # inner pentagram
        adj = np.zeros((10, 10))
        for u, v in edges:
            adj[u, v] = adj[v, u] = 1.0
        g = VGroup()
        for u, v in edges:
            g.add(Line(pos[u], pos[v], color=INK, stroke_width=2))
        for p in pos:
            g.add(Dot(p, radius=0.08, color=ACCENT))
        return g, adj
