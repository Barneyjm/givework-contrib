"""
Berry–Tabor conjecture — diagram-first explainer.

Class: ConjectureVideo(BeatScene)   (shared kit lives in viz.py, colocated)
Beats: title, statement, background, why, impact.

The picture: the integrable rectangular-billiard / flat-torus spectrum
    lambda_{m,n} = m^2/a^2 + n^2/b^2   (here m^2 + phi*n^2, phi = golden ratio,
a *generic* irrational squared aspect ratio) is COMPUTED at load time, unfolded
into nearest-neighbor spacings, histogrammed, and shown to fall on the Poisson
curve P(s) = e^{-s}.  A final panel contrasts it with the Wigner random-matrix
curve (level repulsion).  Every number drawn in the \"why\" beat comes from the
arithmetic below, so the picture cannot drift from it.

RENDER: place this file and berry-tabor.json next to the kit's viz.py and run
the podman/docker manim command from the kit README (scene: ConjectureVideo).
"""

import math
from manim import *

import viz
from viz import BeatScene


# ---- palette: use viz's named colors when present, else safe dark-theme ----
def _p(name, default):
    return getattr(viz, name, default)

BG     = _p("BG",      "#0e1116")
INK    = _p("INK",     "#e8eef2")
MUTED  = _p("MUTED",   "#8b97a7")
ACCENT = _p("ACCENT",  "#4dd0e1")   # Poisson / integrable
WARM   = _p("ACCENT2", "#f0a35e")   # random-matrix / chaotic
GOOD   = _p("GOOD",    "#8bd450")


# --------------------------- computed spectrum ------------------------------
GAMMA = (1 + 5 ** 0.5) / 2   # generic (irrational) squared aspect ratio b^2/a^2


def _spectrum(nmax=60, gamma=GAMMA):
    return sorted(m * m + gamma * n * n
                  for m in range(1, nmax + 1)
                  for n in range(1, nmax + 1))


def _unfolded_spacings(levels, lo=0.15, hi=0.85):
    # Weyl density is asymptotically constant for lambda = m^2 + gamma n^2, so
    # dividing bulk gaps by their mean is a valid unfolding.
    a, b = int(len(levels) * lo), int(len(levels) * hi)
    bulk = levels[a:b]
    gaps = [bulk[i + 1] - bulk[i] for i in range(len(bulk) - 1)]
    mean = sum(gaps) / len(gaps)
    return [g / mean for g in gaps]


def _histogram(vals, smax=4.0, bins=20):
    w = smax / bins
    counts = [0] * bins
    for x in vals:
        if 0 <= x < smax:
            counts[int(x / w)] += 1
    tot = len(vals)
    dens = [c / (tot * w) for c in counts]
    return dens, w


LEVELS = _spectrum()
SPACINGS = _unfolded_spacings(LEVELS)
DENS, BINW = _histogram(SPACINGS)

POISSON = lambda s: math.exp(-s)
WIGNER = lambda s: (math.pi / 2) * s * math.exp(-math.pi * s * s / 4)


class ConjectureVideo(BeatScene):
    # help the kit find berry-tabor.json regardless of how it derives the slug
    slug = "berry-tabor"
    spec = "berry-tabor"
    SLUG = "berry-tabor"

    def construct(self):
        self.camera.background_color = BG
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ------------------------------ helpers ---------------------------------
    def _bar(self, axes, x0, x1, h, color):
        p0, p1 = axes.c2p(x0, 0), axes.c2p(x1, h)
        r = Rectangle(width=abs(p1[0] - p0[0]), height=abs(p1[1] - p0[1]),
                      stroke_width=1.2, stroke_color=color,
                      fill_color=color, fill_opacity=0.32)
        r.move_to([(p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2, 0])
        return r

    def _tick_spectrum(self, xs, y, color, length=0.5):
        ticks = VGroup(*[
            Line([x, y - length / 2, 0], [x, y + length / 2, 0],
                 stroke_color=color, stroke_width=2)
            for x in xs
        ])
        base = Line([min(xs) - 0.2, y, 0], [max(xs) + 0.2, y, 0],
                    stroke_color=MUTED, stroke_width=1.5)
        return VGroup(base, ticks)

    def _norm(self, seg, x0, x1):
        lo, hi = seg[0], seg[-1]
        return [x0 + (x1 - x0) * (v - lo) / (hi - lo) for v in seg]

    # ------------------------------- beats ----------------------------------
    def beat_title(self):
        self.narrate("title")
        title = Text("Berry–Tabor conjecture", color=INK, weight=BOLD).scale(0.95)
        sub = Text("regular spectra look random", color=MUTED).scale(0.5)
        sub.next_to(title, DOWN, buff=0.25)
        head = VGroup(title, sub).move_to([0, 1.4, 0])

        seg = LEVELS[len(LEVELS) // 2: len(LEVELS) // 2 + 42]
        spectrum = self._tick_spectrum(self._norm(seg, -5.0, 5.0), -1.2, ACCENT)
        cap = Text("energy levels", color=MUTED).scale(0.4)
        cap.next_to(spectrum, DOWN, buff=0.2)

        self.play(FadeIn(head, shift=UP * 0.2))
        self.play(Create(spectrum[0]),
                  LaggedStart(*[GrowFromCenter(t) for t in spectrum[1]],
                              lag_ratio=0.03))
        self.play(FadeIn(cap))
        self.pace(1.0)
        self.play(FadeOut(VGroup(head, spectrum, cap)))
        self.close_beat()

    def beat_statement(self):
        self.narrate("statement")
        seg = LEVELS[len(LEVELS) // 2: len(LEVELS) // 2 + 46]
        xs = self._norm(seg, -5.5, 5.5)
        spectrum = self._tick_spectrum(xs, 0.4, ACCENT)

        marks = VGroup(*[
            Ellipse(width=0.5, height=0.95, color=WARM, stroke_width=2)
            .move_to([(xs[i] + xs[i + 1]) / 2, 0.4, 0])
            for i in range(len(xs) - 1) if xs[i + 1] - xs[i] < 0.12
        ])
        clabel = Text("near-degeneracies — levels do not repel",
                      color=WARM).scale(0.42).move_to([0, -1.1, 0])
        formula = MathTex(r"\text{Poisson:}\;\; P(s)=e^{-s}",
                          color=INK).scale(0.75).move_to([0, 1.9, 0])

        self.play(Create(spectrum[0]),
                  LaggedStart(*[GrowFromCenter(t) for t in spectrum[1]],
                              lag_ratio=0.02))
        if len(marks):
            self.play(*[Create(m) for m in marks])
        self.play(FadeIn(clabel), Write(formula))
        self.pace(1.2)
        self.play(FadeOut(VGroup(spectrum, marks, clabel, formula)))
        self.close_beat()

    def beat_background(self):
        self.narrate("background")
        s = 0.42
        origin = [-3.7, -1.7, 0]
        E = 30.0
        dots = VGroup()
        inside = []
        for m in range(1, 9):
            for n in range(1, 9):
                p = [origin[0] + m * s, origin[1] + n * s, 0]
                d = Dot(p, radius=0.05, color=MUTED)
                dots.add(d)
                if m * m + GAMMA * n * n <= E:
                    inside.append(d)
        inside = VGroup(*inside)

        axm = Line(origin, [origin[0] + 9 * s, origin[1], 0],
                   stroke_color=MUTED, stroke_width=1.5)
        axn = Line(origin, [origin[0], origin[1] + 9 * s, 0],
                   stroke_color=MUTED, stroke_width=1.5)
        mlab = MathTex("m", color=MUTED).scale(0.5).next_to(axm, RIGHT, buff=0.1)
        nlab = MathTex("n", color=MUTED).scale(0.5).next_to(axn, UP, buff=0.1)

        ell = ParametricFunction(
            lambda t: [origin[0] + (E ** 0.5) * math.cos(t) * s,
                       origin[1] + ((E / GAMMA) ** 0.5) * math.sin(t) * s, 0],
            t_range=[0, math.pi / 2], color=ACCENT, stroke_width=3)

        formula = MathTex(r"\lambda_{m,n}=\frac{m^2}{a^2}+\frac{n^2}{b^2}",
                          color=INK).scale(0.85).move_to([3.2, 1.6, 0])
        note = Text("one lattice point = one level",
                    color=MUTED).scale(0.42).move_to([3.2, 0.5, 0])

        self.play(Create(axm), Create(axn), FadeIn(mlab), FadeIn(nlab))
        self.play(LaggedStart(*[FadeIn(d) for d in dots], lag_ratio=0.01))
        self.play(Write(formula))
        self.play(Create(ell), inside.animate.set_color(GOOD))
        self.play(FadeIn(note))
        self.pace(1.2)
        self.play(FadeOut(VGroup(dots, axm, axn, mlab, nlab, ell, formula, note)))
        self.close_beat()

    def beat_why(self):
        self.narrate("why")
        axes = Axes(x_range=[0, 4, 1], y_range=[0, 1.0, 0.25],
                    x_length=8.4, y_length=4.2, tips=False,
                    axis_config={"color": MUTED, "stroke_width": 2,
                                 "include_numbers": True, "font_size": 22}
                    ).move_to([0, -0.2, 0])
        xlab = Text("spacing  s = gap / mean gap", color=MUTED).scale(0.42)
        xlab.next_to(axes.x_axis, DOWN, buff=0.35)
        ylab = Text("P(s)", color=MUTED).scale(0.42).next_to(axes.y_axis, UP, buff=0.15)

        bars = VGroup(*[
            self._bar(axes, i * BINW, (i + 1) * BINW, h, ACCENT)
            for i, h in enumerate(DENS) if h > 0
        ])
        curve = axes.plot(POISSON, x_range=[0.02, 4, 0.02],
                          color=WARM, stroke_width=4)
        clab = MathTex(r"P(s)=e^{-s}", color=WARM).scale(0.75)
        clab.next_to(axes.c2p(2.2, POISSON(2.2)), UR, buff=0.15)

        self.play(Create(axes), FadeIn(xlab), FadeIn(ylab))
        self.play(LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars],
                              lag_ratio=0.03))
        self.play(Create(curve), Write(clab))
        self.pace(1.4)
        self.play(FadeOut(VGroup(axes, xlab, ylab, bars, curve, clab)))
        self.close_beat()

    def beat_impact(self):
        self.narrate("impact")

        def panel(center, curvefn, color, title, sub, clustered):
            ax = Axes(x_range=[0, 3, 1], y_range=[0, 1.0, 0.5],
                      x_length=4.6, y_length=2.3, tips=False,
                      axis_config={"color": MUTED, "stroke_width": 1.5,
                                   "include_numbers": False}).move_to(center)
            c = ax.plot(curvefn, x_range=[0.02, 3, 0.02], color=color, stroke_width=4)
            t = Text(title, color=color, weight=BOLD).scale(0.5)
            t.next_to(ax, UP, buff=0.45)
            st = Text(sub, color=MUTED).scale(0.34).next_to(t, DOWN, buff=0.08)
            if clustered:
                xs = [center[0] - 2.0]
                for g in SPACINGS[:26]:
                    xs.append(xs[-1] + 0.16 * g)
            else:
                xs = [center[0] - 2.0 + 0.16 * k for k in range(26)]
            spec = self._tick_spectrum(xs, center[1] + 2.55, color, length=0.32)
            return VGroup(ax, c, t, st, spec)

        left = panel([-3.5, -0.7, 0], POISSON, ACCENT,
                     "integrable", "Poisson  ·  no repulsion", clustered=True)
        right = panel([3.5, -0.7, 0], WIGNER, WARM,
                      "chaotic", "random matrix  ·  level repulsion", clustered=False)
        head = Text("two halves of quantum chaos", color=INK).scale(0.55)
        head.move_to([0, 3.4, 0])

        self.play(FadeIn(head))
        self.play(FadeIn(left, shift=RIGHT * 0.2), FadeIn(right, shift=LEFT * 0.2))
        self.pace(1.5)
        self.play(FadeOut(VGroup(head, left, right)))
        self.close_beat()
