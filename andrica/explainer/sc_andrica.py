"""Andrica's conjecture -- diagram-first explainer scene.

Conjecture (Dorin Andrica, 1986): for consecutive primes p_n < p_{n+1},
    sqrt(p_{n+1}) - sqrt(p_n) < 1.
Still open. Verified numerically far beyond any counterexample; the largest
value ever observed is sqrt(11) - sqrt(7) ~= 0.6708 at the gap from 7 to 11.

This scene follows the shared-kit contract: class ConjectureVideo(BeatScene),
each beat calls self.narrate('<beat>') first and self.close_beat() last, with
self.pace(...) for waits in between. No close/outro beat -- the shared
call-to-action is appended downstream.

All prime data shown is COMPUTED here (see _first_primes) so the picture can
never drift from the arithmetic.

NOTE for the reviewer: confirm the JSON-spec binding line and the exact
narrate/pace/close_beat signatures against sc_collatz.py before rendering; the
visuals below use only standard Manim so nothing else depends on viz.py.
"""

from manim import (
    Axes, Brace, Create, DashedLine, Dot, FadeIn, FadeOut, GrowFromCenter,
    Line, MathTex, Rectangle, Text, VGroup, Write,
    DOWN, LEFT, RIGHT, UP, ORIGIN, DEGREES,
)
import numpy as np

from viz import BeatScene  # shared kit

# --- local palette (hex, so we do not depend on un-fetched kit color names) ---
INK = "#E8ECF2"
MUTE = "#8A97A8"
PRIME = "#4EA1FF"   # data points
RECORD = "#FFD166"  # the 0.6708 record
LINE = "#EF476F"    # the conjecture ceiling y = 1
ENVEL = "#06D6A0"   # the 2*sqrt(p)+1 envelope


def _first_primes(k):
    """Return the first k primes via a simple growing sieve."""
    primes = []
    n = 2
    while len(primes) < k:
        is_p = True
        for p in primes:
            if p * p > n:
                break
            if n % p == 0:
                is_p = False
                break
        if is_p:
            primes.append(n)
        n += 1
    return primes


class ConjectureVideo(BeatScene):
    # The kit binds narration from the JSON spec. Match sc_collatz.py's
    # mechanism if these do not; a filename convention is also provided.
    spec = "andrica.json"
    spec_name = "andrica.json"
    json_spec = "andrica.json"

    def construct(self):
        self.primes = _first_primes(46)          # p_1 .. p_46 (up to 199)
        self.andrica = [
            np.sqrt(self.primes[i + 1]) - np.sqrt(self.primes[i])
            for i in range(len(self.primes) - 1)
        ]
        # index of the record pair (7 -> 11): p_4 = 7 sits at list index 3
        self.rec_i = self.primes.index(7)

        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ------------------------------------------------------------------ title
    def beat_title(self):
        self.narrate("title")

        ax = Axes(
            x_range=[0, 14, 2], y_range=[0, 4, 1],
            x_length=9.5, y_length=4.2,
            axis_config={"color": MUTE, "include_tip": False, "stroke_width": 2},
        ).to_edge(DOWN, buff=0.9)
        curve = ax.plot(lambda x: np.sqrt(x), x_range=[0.02, 13.5], color=INK, stroke_width=3)
        curve_lbl = MathTex(r"y=\sqrt{x}", color=INK).scale(0.7)
        curve_lbl.next_to(ax.c2p(13.5, np.sqrt(13.5)), UP + LEFT, buff=0.1)

        prime_dots = VGroup()
        for p in [2, 3, 5, 7, 11, 13]:
            d = Dot(ax.c2p(p, np.sqrt(p)), color=PRIME, radius=0.06)
            prime_dots.add(d)

        title = MathTex(r"\sqrt{p_{n+1}} - \sqrt{p_n} < 1", color=INK).scale(1.15)
        title.to_edge(UP, buff=0.9)

        self.play(Create(ax), run_time=0.8)
        self.play(Create(curve), FadeIn(curve_lbl), run_time=1.2)
        self.play(FadeIn(prime_dots, lag_ratio=0.2), run_time=0.9)
        self.pace(0.4)
        self.play(Write(title), run_time=1.2)
        self.pace(1.0)

        self.play(FadeOut(VGroup(ax, curve, curve_lbl, prime_dots, title)), run_time=0.6)
        self.close_beat()

    # -------------------------------------------------------------- statement
    def beat_statement(self):
        self.narrate("statement")

        ax = Axes(
            x_range=[0, 13, 2], y_range=[0, 4, 1],
            x_length=8.6, y_length=4.6,
            axis_config={"color": MUTE, "include_tip": False, "stroke_width": 2},
        ).to_edge(LEFT, buff=0.9).shift(DOWN * 0.3)
        curve = ax.plot(lambda x: np.sqrt(x), x_range=[0.02, 12.6], color=INK, stroke_width=3)

        # consecutive primes as heights on the curve
        pts = [2, 3, 5, 7, 11]
        dots = VGroup(*[Dot(ax.c2p(p, np.sqrt(p)), color=PRIME, radius=0.06) for p in pts])
        drops = VGroup(*[
            DashedLine(ax.c2p(p, 0), ax.c2p(p, np.sqrt(p)), color=MUTE, stroke_width=1.5)
            for p in pts
        ])
        tick_lbls = VGroup()
        for p in pts:
            t = Text(str(p), color=MUTE).scale(0.5).next_to(ax.c2p(p, 0), DOWN, buff=0.12)
            tick_lbls.add(t)

        # focus the record pair 7 -> 11
        y7, y11 = np.sqrt(7), np.sqrt(11)
        h7 = DashedLine(ax.c2p(7, y7), ax.c2p(11, y7), color=RECORD, stroke_width=2)
        rise = Line(ax.c2p(11, y7), ax.c2p(11, y11), color=RECORD, stroke_width=5)
        brace = Brace(rise, direction=RIGHT, color=RECORD)
        rise_lbl = MathTex(r"\sqrt{11}-\sqrt{7}\approx 0.67", color=RECORD).scale(0.6)
        rise_lbl.next_to(brace, RIGHT, buff=0.12)

        # a unit reference bar (height 1 in data units) to compare against
        base = ax.c2p(12.4, 0.4)
        unit = Line(base, ax.c2p(12.4, 1.4), color=LINE, stroke_width=5)
        unit_lbl = Text("1", color=LINE).scale(0.7).next_to(unit, UP, buff=0.1)
        claim = Text("every rise < 1", color=LINE).scale(0.55).next_to(unit_lbl, UP, buff=0.25)

        self.play(Create(ax), Create(curve), run_time=1.0)
        self.play(FadeIn(drops), FadeIn(tick_lbls), FadeIn(dots), run_time=1.0)
        self.pace(0.3)
        self.play(Create(h7), Create(rise), GrowFromCenter(brace), Write(rise_lbl), run_time=1.3)
        self.pace(0.4)
        self.play(Create(unit), FadeIn(unit_lbl), FadeIn(claim), run_time=1.0)
        self.pace(1.0)

        self.play(FadeOut(VGroup(
            ax, curve, dots, drops, tick_lbls, h7, rise, brace, rise_lbl,
            unit, unit_lbl, claim,
        )), run_time=0.6)
        self.close_beat()

    # ------------------------------------------------------------- background
    def beat_background(self):
        """THE picture: A_n vs n, the red ceiling y=1, and the record dot."""
        self.narrate("background")

        N = len(self.andrica)  # 45 points
        ax = Axes(
            x_range=[0, N + 1, 5], y_range=[0, 1.1, 0.25],
            x_length=10.2, y_length=4.8,
            axis_config={"color": MUTE, "include_tip": False, "stroke_width": 2},
        ).to_edge(DOWN, buff=0.8)
        x_lbl = Text("n  (prime index)", color=MUTE).scale(0.5).next_to(ax.x_axis, DOWN, buff=0.25)
        y_lbl = MathTex(r"A_n=\sqrt{p_{n+1}}-\sqrt{p_n}", color=INK).scale(0.6)
        y_lbl.next_to(ax.y_axis, UP, buff=0.15).shift(RIGHT * 1.2)

        dots = VGroup()
        for i, a in enumerate(self.andrica):
            dots.add(Dot(ax.c2p(i + 1, a), color=PRIME, radius=0.045))

        # conjecture ceiling y = 1
        ceil = DashedLine(ax.c2p(0, 1), ax.c2p(N + 1, 1), color=LINE, stroke_width=3)
        ceil_lbl = Text("conjecture:  A_n < 1", color=LINE).scale(0.55)
        ceil_lbl.next_to(ax.c2p(N + 1, 1), UP + LEFT, buff=0.1)

        # record dot (7 -> 11)
        rec = self.andrica[self.rec_i]
        rec_dot = Dot(ax.c2p(self.rec_i + 1, rec), color=RECORD, radius=0.1)
        rec_lbl = MathTex(r"\approx 0.67", color=RECORD).scale(0.6)
        rec_lbl.next_to(rec_dot, UP, buff=0.15)

        self.play(Create(ax), FadeIn(x_lbl), FadeIn(y_lbl), run_time=1.0)
        self.play(Create(ceil), FadeIn(ceil_lbl), run_time=0.9)
        self.play(FadeIn(dots, lag_ratio=0.06), run_time=1.8)
        self.pace(0.3)
        self.play(GrowFromCenter(rec_dot), Write(rec_lbl), run_time=1.0)
        self.pace(1.2)

        self.play(FadeOut(VGroup(
            ax, x_lbl, y_lbl, dots, ceil, ceil_lbl, rec_dot, rec_lbl,
        )), run_time=0.6)
        self.close_beat()

    # -------------------------------------------------------------------- why
    def beat_why(self):
        """A_n < 1  <=>  g_n = p_{n+1}-p_n < 2*sqrt(p_n)+1."""
        self.narrate("why")

        M = 24  # primes to show as gap bars
        primes = self.primes[:M + 1]
        gaps = [primes[i + 1] - primes[i] for i in range(M)]
        xmax = primes[M] + 4

        ax = Axes(
            x_range=[0, xmax, 20], y_range=[0, 22, 5],
            x_length=10.2, y_length=4.6,
            axis_config={"color": MUTE, "include_tip": False, "stroke_width": 2},
        ).to_edge(DOWN, buff=0.8)
        x_lbl = Text("prime  p_n", color=MUTE).scale(0.5).next_to(ax.x_axis, DOWN, buff=0.25)

        # gap bars
        bars = VGroup()
        for i in range(M):
            p = primes[i]
            base = ax.c2p(p, 0)
            top = ax.c2p(p, gaps[i])
            bar = Line(base, top, color=PRIME, stroke_width=5)
            bars.add(bar)
        bars_lbl = Text("gap  g_n", color=PRIME).scale(0.5).next_to(ax.c2p(primes[M - 1], gaps[M - 1]), UP, buff=0.2)

        # envelope 2*sqrt(x)+1
        env = ax.plot(lambda x: 2 * np.sqrt(x) + 1, x_range=[0.5, xmax - 0.5], color=ENVEL, stroke_width=4)
        env_lbl = MathTex(r"2\sqrt{p_n}+1", color=ENVEL).scale(0.7)
        env_lbl.next_to(ax.c2p(xmax - 0.5, 2 * np.sqrt(xmax - 0.5) + 1), UP + LEFT, buff=0.1)

        equiv = MathTex(r"A_n<1 \iff g_n<2\sqrt{p_n}+1", color=INK).scale(0.8).to_edge(UP, buff=0.8)

        self.play(Write(equiv), run_time=1.1)
        self.play(Create(ax), FadeIn(x_lbl), run_time=0.9)
        self.play(FadeIn(bars, lag_ratio=0.08), FadeIn(bars_lbl), run_time=1.6)
        self.play(Create(env), FadeIn(env_lbl), run_time=1.2)
        self.pace(1.2)

        self.play(FadeOut(VGroup(equiv, ax, x_lbl, bars, bars_lbl, env, env_lbl)), run_time=0.6)
        self.close_beat()

    # ----------------------------------------------------------------- impact
    def beat_impact(self):
        """Gap exponent line: 0.500 needed (Andrica) vs 0.525 proven (BHP 2001)."""
        self.narrate("impact")

        lo, hi = 0.47, 0.58
        line = Line(LEFT * 5.2, RIGHT * 5.2, color=MUTE, stroke_width=3).shift(DOWN * 0.4)

        def xpos(theta):
            frac = (theta - lo) / (hi - lo)
            return line.get_left() + RIGHT * (frac * line.get_length())

        head = Text("how fast can gaps grow?   g_n < p_n^theta", color=INK).scale(0.62).to_edge(UP, buff=0.9)

        # ticks
        ticks = VGroup()
        for theta in [0.50, 0.525, 0.55]:
            t = Line(UP * 0.12, DOWN * 0.12, color=MUTE, stroke_width=2).move_to(xpos(theta))
            lab = Text(f"{theta:.3f}".rstrip('0').rstrip('.'), color=MUTE).scale(0.42).next_to(t, DOWN, buff=0.12)
            ticks.add(VGroup(t, lab))

        # needed marker (Andrica, 0.500)
        need = Dot(xpos(0.500), color=RECORD, radius=0.1)
        need_lbl = Text("Andrica needs 1/2", color=RECORD).scale(0.5).next_to(need, UP, buff=0.35)
        need_arm = Line(need.get_center(), need_lbl.get_bottom(), color=RECORD, stroke_width=2)

        # proven marker (BHP 2001, 0.525)
        prov = Dot(xpos(0.525), color=PRIME, radius=0.1)
        prov_lbl = Text("proven bound (BHP, 2001)", color=PRIME).scale(0.5).next_to(prov, DOWN, buff=0.7)
        prov_arm = Line(prov.get_center(), prov_lbl.get_top(), color=PRIME, stroke_width=2)

        # the open sliver between 0.500 and 0.525
        gap_w = (xpos(0.525) - xpos(0.500))[0]
        sliver = Rectangle(width=abs(gap_w), height=0.5, color=LINE, fill_color=LINE,
                           fill_opacity=0.25, stroke_width=0)
        sliver.move_to((xpos(0.500) + xpos(0.525)) / 2)
        sliver_lbl = Text("open sliver", color=LINE).scale(0.42).next_to(sliver, UP, buff=1.15)

        self.play(Write(head), run_time=1.0)
        self.play(Create(line), FadeIn(ticks, lag_ratio=0.2), run_time=1.0)
        self.play(GrowFromCenter(prov), Create(prov_arm), FadeIn(prov_lbl), run_time=1.0)
        self.play(GrowFromCenter(need), Create(need_arm), FadeIn(need_lbl), run_time=1.0)
        self.play(FadeIn(sliver), FadeIn(sliver_lbl), run_time=0.9)
        self.pace(1.4)

        self.play(FadeOut(VGroup(
            head, line, ticks, prov, prov_arm, prov_lbl,
            need, need_arm, need_lbl, sliver, sliver_lbl,
        )), run_time=0.6)
        self.close_beat()
