"""
Artin's conjecture on primitive roots -- diagram-first explainer.

Class: ConjectureVideo(BeatScene). Beats: title, statement, background, why, impact.
Each beat calls self.narrate(\"<beat>\") first and self.close_beat() last, with self.pace(...)
for waits between. The shared call-to-action outro is appended downstream -- do NOT add a
close beat here.

The mathematics is DRAWN and COMPUTED at render time so the picture cannot drift from the
arithmetic: doubling orbits x -> 2x (mod p) on a ring of residues, and the running density
of primes for which 2 is a primitive root, converging to Artin's constant.

NOTE: the palette below is a dark-theme placeholder; align the hex/names to viz.py when it
is available. Only the documented BeatScene API (narrate/close_beat/pace) and standard Manim
are used, so the scene degrades gracefully if a kit helper differs.
"""

import numpy as np
from manim import *
from viz import BeatScene

# --- palette (dark-theme kit look; align to viz.py if its names/hex differ) ---
BG = "#0e1117"
INK = "#e8eaed"
MUTED = "#8b93a7"
ACCENT = "#5aa9e6"   # blue
ACCENT2 = "#f2b134"  # amber
GOOD = "#54c98a"     # green
BAD = "#e5615e"      # red

# Artin's constant  A = prod_p (1 - 1/(p(p-1))).  For g = 2 the density equals A exactly.
ARTIN = 0.3739558136


# ---------------- number theory (pure python, computed at render time) ----------------
def primes_up_to(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i in range(2, n + 1) if sieve[i]]


def orbit(g, p):
    """Powers of g mod p starting at 1 until they return to 1: [1, g, g^2, ...]."""
    seq = [1 % p]
    x = 1 % p
    while True:
        x = (x * g) % p
        if x == seq[0]:
            break
        seq.append(x)
    return seq


def is_primitive_root(g, p):
    return len(orbit(g, p)) == p - 1


def ring_positions(p, radius, center):
    """Residue v in 1..p-1 placed by index around a circle, starting at top, clockwise."""
    pos = {}
    n = p - 1
    for k, v in enumerate(range(1, p)):
        ang = PI / 2 - TAU * k / n
        pos[v] = center + radius * np.array([np.cos(ang), np.sin(ang), 0.0])
    return pos


class ConjectureVideo(BeatScene):
    def construct(self):
        self.camera.background_color = BG
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # -------------------------------------------------------------------- TITLE
    def beat_title(self):
        self.narrate("title")

        title = Text("Artin's Conjecture", color=INK, weight=BOLD).scale(0.95)
        sub = Text("on primitive roots", color=MUTED).scale(0.55)
        sub.next_to(title, DOWN, buff=0.2)
        VGroup(title, sub).move_to(UP * 2.4)
        self.play(FadeIn(title, shift=UP * 0.2), FadeIn(sub))

        # teaser: doubling ring on a small prime (2 is a primitive root mod 13 -> full sweep)
        p = 13
        center = DOWN * 0.7
        pos = ring_positions(p, 2.0, center)
        dots = VGroup(*[Dot(pos[v], radius=0.055, color=MUTED) for v in range(1, p)])
        seq = orbit(2, p)
        chords = VGroup()
        for i in range(len(seq)):
            a, b = seq[i], seq[(i + 1) % len(seq)]
            chords.add(Line(pos[a], pos[b], stroke_width=2.5, color=ACCENT))
        two = Text("2", color=ACCENT2, weight=BOLD).scale(0.7).move_to(center)

        self.play(FadeIn(dots), FadeIn(two))
        self.play(LaggedStart(*[Create(c) for c in chords], lag_ratio=0.12, run_time=2.4))
        self.pace(1.0)
        self.close_beat()

    # ---------------------------------------------------------------- STATEMENT
    def beat_statement(self):
        self.narrate("statement")

        p = 11
        center = LEFT * 2.7 + UP * 0.15
        pos = ring_positions(p, 2.15, center)
        dots, labels = VGroup(), VGroup()
        for v in range(1, p):
            dots.add(Dot(pos[v], radius=0.07, color=MUTED))
            lab = Text(str(v), color=MUTED).scale(0.42)
            lab.move_to(center + 1.3 * (pos[v] - center))
            labels.add(lab)
        title = Text("doubling mod 11", color=INK).scale(0.5).move_to(center + UP * 2.75)
        self.play(FadeIn(dots), FadeIn(labels), FadeIn(title))

        seq = orbit(2, p)  # computed: 1,2,4,8,5,10,9,7,3,6  -> all ten residues
        for i in range(len(seq)):
            a, b = seq[i], seq[(i + 1) % len(seq)]
            c = Line(pos[a], pos[b], stroke_width=3, color=ACCENT)
            self.play(Create(c),
                      dots[b - 1].animate.set_color(GOOD),
                      labels[b - 1].animate.set_color(INK),
                      run_time=0.33)
        dots[0].set_color(GOOD)
        labels[0].set_color(INK)

        seq_str = "  ".join(str(x) for x in seq) + "  → 1"
        readout = Text(seq_str, color=ACCENT2).scale(0.40).move_to(RIGHT * 3.5 + UP * 1.5)
        verdict = VGroup(
            Text("order = 10 = p - 1", color=GOOD).scale(0.52),
            Text("2 is a primitive root", color=INK).scale(0.52),
            Text("mod 11", color=INK).scale(0.52),
        ).arrange(DOWN, buff=0.16).move_to(RIGHT * 3.5 + DOWN * 0.6)
        self.play(FadeIn(readout), FadeIn(verdict, shift=UP * 0.2))
        self.pace(1.2)
        self.close_beat()

    # --------------------------------------------------------------- BACKGROUND
    def beat_background(self):
        self.narrate("background")

        p = 7
        center = LEFT * 3.3 + UP * 0.1
        pos = ring_positions(p, 1.9, center)
        seq = orbit(2, p)                       # computed: [1, 2, 4]
        visited = set(seq)
        missed = [v for v in range(1, p) if v not in visited]

        grp = VGroup()
        for v in range(1, p):
            col = GOOD if v in visited else BAD
            grp.add(Dot(pos[v], radius=0.08, color=col))
            lab = Text(str(v), color=col).scale(0.42)
            lab.move_to(center + 1.3 * (pos[v] - center))
            grp.add(lab)
        title = Text("doubling mod 7", color=INK).scale(0.5).move_to(center + UP * 2.45)
        self.play(FadeIn(grp), FadeIn(title))

        chords = VGroup()
        for i in range(len(seq)):
            a, b = seq[i], seq[(i + 1) % len(seq)]
            chords.add(Line(pos[a], pos[b], stroke_width=3, color=ACCENT))
        self.play(LaggedStart(*[Create(c) for c in chords], lag_ratio=0.4, run_time=1.6))

        miss = Text("misses " + ", ".join(map(str, missed)), color=BAD).scale(0.45)
        miss.move_to(center + DOWN * 2.45)
        self.play(FadeIn(miss))

        panel = VGroup(
            Text("needs  order(g) = p - 1", color=INK).scale(0.55),
            Text("here order(2) = 3 ≠ 6", color=BAD).scale(0.5),
            Text("-1  has order 2", color=MUTED).scale(0.46),
            Text("a perfect square is always", color=MUTED).scale(0.46),
            Text("a quadratic residue", color=MUTED).scale(0.46),
            Text("→ neither reaches p - 1", color=MUTED).scale(0.46),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.22).move_to(RIGHT * 3.1 + UP * 0.1)
        self.play(FadeIn(panel, shift=UP * 0.2))
        self.pace(1.3)
        self.close_beat()

    # ---------------------------------------------------------------------- WHY
    def beat_why(self):
        self.narrate("why")

        N = 3500
        primes = [q for q in primes_up_to(N) if q != 2]
        xs, ys, cnt = [], [], 0
        for i, q in enumerate(primes, start=1):
            if is_primitive_root(2, q):
                cnt += 1
            xs.append(q)
            ys.append(cnt / i)

        axes = Axes(
            x_range=[0, N, N // 4],
            y_range=[0, 0.6, 0.1],
            x_length=8.6,
            y_length=4.1,
            axis_config={"color": MUTED, "stroke_width": 2,
                         "include_tip": False, "font_size": 20},
        ).add_coordinates().move_to(DOWN * 0.15)

        xlab = Text("prime p", color=MUTED).scale(0.42).next_to(axes.x_axis, DOWN, buff=0.25)
        ylab = Text("fraction with 2 as primitive root", color=MUTED).scale(0.4)
        ylab.rotate(PI / 2).next_to(axes.y_axis, LEFT, buff=0.15)
        self.play(Create(axes), FadeIn(xlab), FadeIn(ylab))

        curve = axes.plot_line_graph(xs, ys, add_vertex_dots=False,
                                     line_color=ACCENT, stroke_width=3)
        line = DashedLine(axes.c2p(0, ARTIN), axes.c2p(N, ARTIN),
                          color=ACCENT2, stroke_width=3)
        alab = Text("Artin's constant ≈ 0.3739558", color=ACCENT2).scale(0.42)
        alab.next_to(axes.c2p(N, ARTIN), UP, buff=0.12).shift(LEFT * 2.5)

        self.play(Create(line), FadeIn(alab))
        self.play(Create(curve["line_graph"]), run_time=2.6)
        self.pace(1.3)
        self.close_beat()

    # ------------------------------------------------------------------- IMPACT
    def beat_impact(self):
        self.narrate("impact")

        tokens = VGroup()
        for n in (2, 3, 5):
            box = RoundedRectangle(corner_radius=0.15, width=1.15, height=1.15,
                                   stroke_color=MUTED, fill_color=BG, fill_opacity=1)
            num = Text(str(n), color=ACCENT2, weight=BOLD).scale(0.85).move_to(box)
            tokens.add(VGroup(box, num))
        tokens.arrange(RIGHT, buff=0.8).move_to(UP * 1.9)
        brace = Brace(tokens, DOWN, color=MUTED)
        atleast = Text("at least one is a primitive root for infinitely many primes",
                       color=GOOD).scale(0.42).next_to(brace, DOWN, buff=0.2)
        which = Text("(Heath-Brown, 1986 — but which one is unknown)",
                     color=MUTED).scale(0.38).next_to(atleast, DOWN, buff=0.12)
        self.play(FadeIn(tokens, shift=UP * 0.2))
        self.play(GrowFromCenter(brace), FadeIn(atleast), FadeIn(which))

        left = VGroup(
            Text("under GRH", color=INK).scale(0.5),
            Text("proved ✓", color=GOOD).scale(0.55),
            Text("Hooley, 1967", color=MUTED).scale(0.42),
        ).arrange(DOWN, buff=0.14)
        right = VGroup(
            Text("unconditionally", color=INK).scale(0.5),
            Text("open ?", color=BAD).scale(0.55),
            Text("for every single g", color=MUTED).scale(0.42),
        ).arrange(DOWN, buff=0.14)
        cols = VGroup(left, right).arrange(RIGHT, buff=2.6).move_to(DOWN * 2.1)
        divider = Line(cols.get_top(), cols.get_bottom(),
                       color=MUTED, stroke_width=1).move_to(cols)
        self.play(FadeIn(left, shift=RIGHT * 0.2), FadeIn(right, shift=LEFT * 0.2),
                  Create(divider))
        self.pace(1.4)
        self.close_beat()
