"""
Bateman-Horn conjecture -- diagram-first explainer scene.

class ConjectureVideo(BeatScene): five beats -- title, statement, background,
why, impact -- each one a DRAWN diagram (never a bulleted list of sentences),
following the shared-kit contract: every beat calls self.narrate("<beat>")
first and self.close_beat() last, with self.pace(...) for waits between.

All displayed numbers are COMPUTED at build time (a twin-prime sieve + numeric
integration of the Bateman-Horn integral) so the picture cannot drift from the
arithmetic.  Do NOT add a closing beat -- the shared call-to-action outro is
appended downstream.

UNRENDERED in the authoring run (no manim/podman available) and written against
the documented BeatScene contract rather than a fetched viz.py; see README.md
for the reconcile checklist (palette names, narrate/pace/close_beat specifics).
"""

from manim import *
import numpy as np
import math

# --- local palette -----------------------------------------------------------
# NOTE: reconcile these names/values against viz.py's shared palette when the
# kit is available; kept local here so the module imports even if names differ.
BG     = "#0d1117"   # near-black background
INK    = "#e6edf3"   # primary text
MUTED  = "#8b949e"   # captions / secondary
ACCENT = "#58a6ff"   # blue  -- the conjecture / the prediction
PRIME  = "#f0b429"   # gold  -- primes / measured data
GOOD   = "#3fb950"   # green -- allowed residues / special cases
WARN   = "#f85149"   # red   -- forbidden residues / composites


# ---------------------------------------------------------------------------
#  Arithmetic (computed once at import; shared by the beats).
# ---------------------------------------------------------------------------

# Twin-prime contribution 2 * prod_{p>2} (1 - 1/(p-1)^2) = 2 * C2, where
# C2 = 0.6601618158468696... is the Hardy-Littlewood twin-prime constant
# (a classical constant, used here like pi).  2*C2 below.
TWIN_HL = 1.3203236316808249


def sieve(n):
    """Boolean primality table for 0..n (inclusive)."""
    is_p = bytearray([1]) * (n + 1)
    is_p[0] = 0
    if n >= 1:
        is_p[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return is_p


def _li2(N, steps=1500):
    """Trapezoidal estimate of the integral from 2 to N of dt/(ln t)^2."""
    if N <= 2:
        return 0.0
    h = (N - 2.0) / steps
    total = 0.0
    for i in range(steps + 1):
        t = 2.0 + i * h
        w = 1.0 if 0 < i < steps else 0.5
        total += w / (math.log(t) ** 2)
    return total * h


def twin_data(n_max, samples):
    """Cumulative #{n<=N : n and n+2 both prime} vs the Bateman-Horn prediction,
    at `samples` evenly spaced N values.  Returns (xs, actual, predicted)."""
    is_p = sieve(n_max + 2)
    running = 0
    cum = [0] * (n_max + 1)
    for n in range(2, n_max + 1):
        if is_p[n] and is_p[n + 2]:
            running += 1
        cum[n] = running
    xs = [int(n_max * (i + 1) / samples) for i in range(samples)]
    actual = [cum[x] for x in xs]
    predicted = [TWIN_HL * _li2(x) for x in xs]
    return xs, actual, predicted


def partial_products(primes):
    """Partial products 2 * prod_{3<=p<=M}(1 - 1/(p-1)^2) -> converges to 2*C2."""
    out, prod = [], 2.0
    for p in primes:
        prod *= (1.0 - 1.0 / (p - 1) ** 2)
        out.append(prod)
    return out


# Precompute the impact-beat data once (fast: sieve of 1e5 + 40 integrals).
_N_MAX = 100000
_XS, _ACT, _PRED = twin_data(_N_MAX, 40)


class ConjectureVideo(BeatScene):

    # -- helpers --------------------------------------------------------------
    def _clear(self, group):
        self.play(FadeOut(group))

    # ========================================================================
    #  BEAT 1 -- TITLE : a polynomial "machine" emitting values; primes glow.
    # ========================================================================
    def beat_title(self):
        self.narrate("title")

        title = Text("The Bateman-Horn Conjecture", color=INK, font_size=42)
        title.to_edge(UP, buff=0.65)

        poly = MathTex(r"f(n)=n^{2}+1", color=ACCENT, font_size=40)
        box = SurroundingRectangle(poly, color=ACCENT, buff=0.28,
                                   corner_radius=0.15)
        machine = VGroup(box, poly).move_to(UP * 0.9)
        feed = Text("n = 1, 2, 3, ...", color=MUTED, font_size=26)
        feed.next_to(machine, LEFT, buff=0.7)
        arrow_in = Arrow(feed.get_right(), box.get_left(), color=MUTED,
                         buff=0.15, stroke_width=3,
                         max_tip_length_to_length_ratio=0.15)

        ns = list(range(1, 11))
        vals = [n * n + 1 for n in ns]
        is_p = sieve(max(vals))
        chips = VGroup()
        for v in vals:
            prime = bool(is_p[v])
            chip = MathTex(rf"{v}", color=(PRIME if prime else MUTED),
                           font_size=34)
            chips.add(chip)
        chips.arrange(RIGHT, buff=0.55).scale_to_fit_width(12.2)
        chips.next_to(machine, DOWN, buff=1.15)

        legend = VGroup(
            Dot(color=PRIME, radius=0.09),
            Text("prime value", color=MUTED, font_size=22),
        ).arrange(RIGHT, buff=0.2).next_to(chips, DOWN, buff=0.55)

        self.play(Write(title))
        self.play(FadeIn(feed), GrowArrow(arrow_in), Create(box), Write(poly))
        self.pace(0.4)
        self.play(LaggedStart(*[FadeIn(c, shift=UP * 0.25) for c in chips],
                              lag_ratio=0.18, run_time=2.4))
        primes = VGroup(*[c for c, v in zip(chips, vals) if is_p[v]])
        self.play(LaggedStart(*[Indicate(c, color=PRIME, scale_factor=1.35)
                                for c in primes], lag_ratio=0.15))
        self.play(FadeIn(legend))
        self.pace(0.8)

        self._clear(VGroup(title, feed, arrow_in, machine, chips, legend))
        self.close_beat()

    # ========================================================================
    #  BEAT 2 -- STATEMENT : the formula, an area integral, a converging C.
    # ========================================================================
    def beat_statement(self):
        self.narrate("statement")

        formula = MathTex(
            r"Q(N)\ \sim\ \frac{C}{\prod_i \deg f_i}",
            r"\int_{2}^{N}\frac{dt}{(\ln t)^{k}}",
            font_size=44,
        )
        formula[0].set_color(INK)
        formula[1].set_color(ACCENT)
        formula.to_edge(UP, buff=0.8)

        cdef = MathTex(
            r"C=\prod_{p}\ \frac{1-\omega(p)/p}{(1-1/p)^{k}}",
            color=INK, font_size=34,
        ).next_to(formula, DOWN, buff=0.4)

        # left: area under 1/(ln t)^2
        ax = Axes(x_range=[2, 12, 2], y_range=[0, 2.4, 1],
                  x_length=4.6, y_length=2.9,
                  axis_config={"color": MUTED, "include_tip": False,
                               "font_size": 18})
        ax.to_corner(DL, buff=0.9).shift(UP * 0.2)
        curve = ax.plot(lambda t: 1.0 / (math.log(t) ** 2),
                        x_range=[2, 12], color=ACCENT)
        area = ax.get_area(curve, x_range=(2, 12), color=ACCENT, opacity=0.35)
        clab = MathTex(r"\tfrac{1}{(\ln t)^{k}}", color=ACCENT, font_size=28)
        clab.next_to(ax, UP, buff=0.12)

        # right: partial products of C converging to the dashed asymptote
        small = sieve(60)
        primes = [p for p in range(3, 60) if small[p]]
        pp = partial_products(primes)
        cax = Axes(x_range=[0, len(pp), 5], y_range=[1.25, 1.55, 0.1],
                   x_length=4.6, y_length=2.9,
                   axis_config={"color": MUTED, "include_tip": False,
                                "font_size": 18})
        cax.to_corner(DR, buff=0.9).shift(UP * 0.2)
        asymptote = DashedLine(cax.c2p(0, TWIN_HL), cax.c2p(len(pp), TWIN_HL),
                               color=PRIME)
        alab = MathTex(r"C", color=PRIME, font_size=30).next_to(
            asymptote, RIGHT, buff=0.1)
        dots = VGroup(*[Dot(cax.c2p(i + 1, y), color=INK, radius=0.045)
                        for i, y in enumerate(pp)])
        ctitle = Text("partial products over primes", color=MUTED,
                      font_size=20).next_to(cax, UP, buff=0.12)

        self.play(Write(formula))
        self.play(FadeIn(cdef, shift=DOWN * 0.2))
        self.pace(0.4)
        self.play(Create(ax), Create(curve), FadeIn(clab))
        self.play(FadeIn(area))
        self.pace(0.3)
        self.play(Create(cax), Create(asymptote), FadeIn(alab), FadeIn(ctitle))
        self.play(LaggedStart(*[FadeIn(d, scale=0.6) for d in dots],
                              lag_ratio=0.12, run_time=2.0))
        self.pace(0.8)

        self._clear(VGroup(formula, cdef, ax, curve, area, clab,
                           cax, asymptote, alab, dots, ctitle))
        self.close_beat()

    # ========================================================================
    #  BEAT 3 -- BACKGROUND : the 1/ln t heuristic + a mod-p residue wheel.
    # ========================================================================
    def beat_background(self):
        self.narrate("background")

        head = MathTex(
            r"\Pr[\,t\text{ prime}\,]\approx\frac{1}{\ln t}",
            r"\ \Longrightarrow\ ",
            r"\frac{1}{(\ln t)^{k}}",
            font_size=40,
        )
        head[0].set_color(INK)
        head[2].set_color(ACCENT)
        head.to_edge(UP, buff=0.8)

        # left: density curves 1/ln t (blue) vs 1/(ln t)^2 (gold)
        ax = Axes(x_range=[2, 30, 7], y_range=[0, 1.2, 0.5],
                  x_length=5.2, y_length=3.0,
                  axis_config={"color": MUTED, "include_tip": False,
                               "font_size": 18})
        ax.to_corner(DL, buff=0.9)
        g1 = ax.plot(lambda t: 1.0 / math.log(t), x_range=[2, 30], color=ACCENT)
        g2 = ax.plot(lambda t: 1.0 / (math.log(t) ** 2), x_range=[2, 30],
                     color=PRIME)
        l1 = MathTex(r"\tfrac{1}{\ln t}", color=ACCENT, font_size=26).next_to(
            ax.c2p(30, 1 / math.log(30)), RIGHT, buff=0.1)
        l2 = MathTex(r"\tfrac{1}{(\ln t)^{2}}", color=PRIME,
                     font_size=26).next_to(ax.c2p(30, 1 / math.log(30) ** 2),
                                           RIGHT, buff=0.1)

        # right: residues mod p for f = n(n+2); forbidden roots removed.
        p = 5
        roots = [r for r in range(p) if (r * (r + 2)) % p == 0]  # -> [0, 3]
        center = RIGHT * 3.6 + DOWN * 1.0
        radius = 1.35
        wheel = VGroup()
        node_dots = []
        for r in range(p):
            ang = PI / 2 - 2 * PI * r / p
            unit = np.array([math.cos(ang), math.sin(ang), 0.0])
            pos = center + radius * unit
            forbidden = r in roots
            d = Dot(pos, color=(WARN if forbidden else GOOD), radius=0.13)
            lab = Text(str(r), color=INK, font_size=22)
            lab.move_to(center + radius * 1.32 * unit)
            wheel.add(d, lab)
            node_dots.append((d, forbidden))
        ring = Circle(radius=radius, color=MUTED).move_to(center)
        wlab = MathTex(r"n(n+2)\ \mathrm{mod}\ 5", color=INK,
                       font_size=28).next_to(ring, UP, buff=0.35)
        wcount = MathTex(r"\omega(5)=2\ \text{forbidden}", color=WARN,
                         font_size=26).next_to(ring, DOWN, buff=0.35)

        self.play(Write(head))
        self.pace(0.3)
        self.play(Create(ax), Create(g1), FadeIn(l1))
        self.play(Create(g2), FadeIn(l2))
        self.pace(0.3)
        self.play(Create(ring), Write(wlab))
        self.play(LaggedStart(*[FadeIn(m) for m in wheel], lag_ratio=0.1))
        self.play(*[Indicate(d, color=WARN, scale_factor=1.4)
                    for d, f in node_dots if f], FadeIn(wcount))
        self.pace(0.8)

        self._clear(VGroup(head, ax, g1, g2, l1, l2, ring, wheel, wlab, wcount))
        self.close_beat()

    # ========================================================================
    #  BEAT 4 -- WHY : the master conjecture as a family tree of special cases.
    # ========================================================================
    def beat_why(self):
        self.narrate("why")

        root_lab = VGroup(
            Text("Bateman-Horn", color=INK, font_size=30),
            MathTex(r"Q(N)\sim \tfrac{C}{D}\!\int\!\tfrac{dt}{(\ln t)^k}",
                    color=ACCENT, font_size=26),
        ).arrange(DOWN, buff=0.12)
        root_box = SurroundingRectangle(root_lab, color=ACCENT, buff=0.22,
                                        corner_radius=0.12)
        root = VGroup(root_box, root_lab).to_edge(UP, buff=0.75)

        specs = [
            ("Prime Number Thm", r"f=n", GOOD),
            ("Twin primes", r"f=n,\ n+2", PRIME),
            ("Landau (open)", r"f=n^{2}+1", ACCENT),
            ("Schinzel H", r"\text{qualitative}", MUTED),
        ]
        leaves = VGroup()
        for name, tex, col in specs:
            inner = VGroup(
                Text(name, color=INK, font_size=22),
                MathTex(tex, color=col, font_size=24),
            ).arrange(DOWN, buff=0.1)
            b = SurroundingRectangle(inner, color=col, buff=0.18,
                                     corner_radius=0.1)
            leaves.add(VGroup(b, inner))
        leaves.arrange(RIGHT, buff=0.55).scale_to_fit_width(12.6)
        leaves.next_to(root, DOWN, buff=1.35)

        arrows = VGroup(*[
            Arrow(root_box.get_bottom(), leaf[0].get_top(), color=MUTED,
                  buff=0.12, stroke_width=3,
                  max_tip_length_to_length_ratio=0.08)
            for leaf in leaves
        ])

        self.play(Create(root_box), FadeIn(root_lab))
        self.pace(0.3)
        self.play(LaggedStart(*[GrowArrow(a) for a in arrows], lag_ratio=0.15))
        self.play(LaggedStart(*[FadeIn(l, shift=UP * 0.2) for l in leaves],
                              lag_ratio=0.2, run_time=2.2))
        self.pace(0.9)

        self._clear(VGroup(root, arrows, leaves))
        self.close_beat()

    # ========================================================================
    #  BEAT 5 -- IMPACT : predicted vs measured twin-prime count up to 10^5.
    # ========================================================================
    def beat_impact(self):
        self.narrate("impact")

        xs, act, pred = _XS, _ACT, _PRED
        ymax = max(max(act), max(pred)) * 1.12

        ax = Axes(
            x_range=[0, _N_MAX, _N_MAX / 4], y_range=[0, ymax, ymax / 4],
            x_length=9.4, y_length=4.7,
            axis_config={"color": MUTED, "include_tip": False,
                         "font_size": 16},
        ).to_edge(DOWN, buff=1.35).shift(UP * 0.1)
        xlab = ax.get_x_axis_label(MathTex("N", font_size=28, color=MUTED))
        ylab = ax.get_y_axis_label(
            Text("twin pairs up to N", font_size=20, color=MUTED),
            edge=UP, direction=UP,
        )

        pred_pts = [ax.c2p(x, y) for x, y in zip(xs, pred)]
        pred_curve = VMobject(color=ACCENT, stroke_width=5)
        pred_curve.set_points_as_corners(pred_pts)

        act_dots = VGroup(*[Dot(ax.c2p(x, y), color=PRIME, radius=0.05)
                            for x, y in zip(xs, act)])

        leg = VGroup(
            VGroup(Line(ORIGIN, RIGHT * 0.5, color=ACCENT, stroke_width=5),
                   Text("Bateman-Horn prediction", color=MUTED, font_size=20)
                   ).arrange(RIGHT, buff=0.18),
            VGroup(Dot(color=PRIME, radius=0.06),
                   Text("measured twin primes", color=MUTED, font_size=20)
                   ).arrange(RIGHT, buff=0.18),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.16)
        leg.to_corner(UL, buff=0.7)

        callout = MathTex(
            rf"N=10^{{5}}:\quad \text{{measured }}{act[-1]}"
            rf"\ \approx\ {round(pred[-1])}\ \text{{predicted}}",
            color=INK, font_size=30,
        ).to_edge(UP, buff=0.55)

        self.play(Create(ax), FadeIn(xlab), FadeIn(ylab))
        self.play(FadeIn(leg))
        self.play(Create(pred_curve, run_time=2.2))
        self.play(LaggedStart(*[FadeIn(d, scale=0.5) for d in act_dots],
                              lag_ratio=0.06, run_time=2.0))
        self.pace(0.4)
        self.play(Write(callout))
        self.pace(1.0)

        self._clear(VGroup(ax, xlab, ylab, pred_curve, act_dots, leg, callout))
        self.close_beat()

    # ------------------------------------------------------------------------
    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()
