"""
Brennan's conjecture — diagram-first explainer.

Scene: ConjectureVideo(BeatScene). Five beats, each a picture:
  title      : a conformal map bending a grid into the disk (angles preserved)
  statement  : Omega --f--> D and the finite window 4/3 < p < 4 on a p-axis
  background : the slit-tip square-root singularity that forces the exponent 4
  why        : the g = f^{-1} duality and the harmonic-measure / spectrum link
  impact     : both endpoints sharp; the hard end near p = 4 still open

All geometry is computed from the mathematics (a tanh conformal map, the
r^(1-p/2) tip integral, the 4/3 and 4 endpoints) so the picture cannot drift
from the arithmetic. Drawing uses only standard Manim CE; the only kit
dependency is BeatScene (self.narrate / self.close_beat / self.pace).

NOTE: authored without the shared kit in hand (the run had no network). If the
real viz.py exposes a palette or a different spec loader, reconcile the color
constants below and the slug/spec class attributes, then render and check frames.
"""
from manim import *
import numpy as np
from viz import BeatScene

# --- local palette (swap for kit palette names once viz.py is available) ---
INK = "#EAECEF"
MUTED = "#8A94A6"
DISK = "#5AA9E6"
ACCENT = "#2DD4BF"
GOLD = "#F5C542"
CORAL = "#EF6461"
GREEN = "#4ADE80"


def _c2p(z, scale=2.3, shift=ORIGIN):
    """Complex number -> screen point, with a scale and a shift."""
    return np.array([z.real * scale, z.imag * scale, 0.0]) + shift


def conformal_grid(fmap, u_range, v_range, n=9, samples=64,
                   scale=2.3, shift=ORIGIN, color=DISK, sw=2.0):
    """VGroup of the images, under fmap, of a Cartesian grid on the given box."""
    g = VGroup()
    t = np.linspace(0.0, 1.0, samples)
    for u in np.linspace(u_range[0], u_range[1], n):
        pts = [_c2p(fmap(complex(u, v_range[0] + (v_range[1] - v_range[0]) * s)),
                    scale, shift) for s in t]
        g.add(VMobject().set_points_as_corners(pts).set_stroke(color, sw))
    for v in np.linspace(v_range[0], v_range[1], n):
        pts = [_c2p(fmap(complex(u_range[0] + (u_range[1] - u_range[0]) * s, v)),
                    scale, shift) for s in t]
        g.add(VMobject().set_points_as_corners(pts).set_stroke(color, sw))
    return g


class ConjectureVideo(BeatScene):
    # Best-guess spec linkage; reconcile with viz.py's loader if it differs.
    slug = "brennan"
    spec = "brennan.json"
    spec_path = "brennan.json"

    def construct(self):
        self.beat_title()
        self.beat_statement()
        self.beat_background()
        self.beat_why()
        self.beat_impact()

    # ---------------------------------------------------------------- title
    def beat_title(self):
        self.narrate("title")
        # A plain Cartesian grid (left) and its conformal image inside the
        # unit disk (right), via w = tanh(z) on a strip of half-height < pi/2.
        strip_u = (-1.15, 1.15)
        strip_v = (-1.45, 1.45)

        src = conformal_grid(lambda z: z * 0.9, strip_u, strip_v,
                             color=MUTED, sw=1.6, scale=1.15, shift=LEFT * 3.4)
        dst = conformal_grid(np.tanh, strip_u, strip_v,
                             color=DISK, sw=1.8, scale=2.2, shift=RIGHT * 3.4)
        disk = Circle(radius=2.2, color=INK, stroke_width=2.5).move_to(RIGHT * 3.4)

        arrow = Arrow(LEFT * 1.0, RIGHT * 1.0, buff=0.1, color=ACCENT, stroke_width=5)
        flab = MathTex("f", color=ACCENT).scale(0.9).next_to(arrow, UP, buff=0.12)
        heading = Tex(r"Brennan's Conjecture", color=INK).scale(1.0).to_edge(UP, buff=0.5)

        self.play(Write(heading), run_time=1.0)
        self.play(Create(src), run_time=1.6)
        self.pace(0.4)
        self.play(GrowArrow(arrow), FadeIn(flab), run_time=0.7)
        self.play(Create(disk), Create(dst), run_time=2.0)
        self.pace(1.0)
        self.close_beat()

    # ------------------------------------------------------------ statement
    def beat_statement(self):
        self.narrate("statement")
        blob = ParametricFunction(
            lambda t: _c2p(complex(
                1.05 * np.cos(t) + 0.28 * np.cos(2 * t) - 0.12 * np.cos(3 * t),
                0.95 * np.sin(t) - 0.22 * np.sin(2 * t)),
                scale=1.15, shift=LEFT * 3.6),
            t_range=[0, TAU], color=GOLD).set_stroke(width=3)
        omega = MathTex(r"\Omega", color=GOLD).scale(0.9).move_to(LEFT * 3.6)
        disk = Circle(radius=1.35, color=DISK, stroke_width=3).move_to(RIGHT * 3.6)
        dlab = MathTex(r"\mathbb{D}", color=DISK).scale(0.9).move_to(RIGHT * 3.6)
        arrow = Arrow(LEFT * 1.4, RIGHT * 1.4, buff=0.1, color=ACCENT, stroke_width=5)
        flab = MathTex("f", color=ACCENT).scale(0.9).next_to(arrow, UP, buff=0.12)
        top = VGroup(blob, omega, disk, dlab, arrow, flab).to_edge(UP, buff=0.55)

        integral = MathTex(r"\int_{\Omega} |f'|^{\,p}\,dA \;<\; \infty",
                           color=INK).scale(1.05)

        lo, hi = 4.0 / 3.0, 4.0  # the conjectured window, computed not hard-coded
        axis = NumberLine(x_range=[1.0, 4.5, 0.5], length=8.6, color=MUTED,
                          include_numbers=False, tick_size=0.06)
        band = Line(axis.n2p(lo), axis.n2p(hi), color=GREEN, stroke_width=9)
        m_lo = Circle(radius=0.08, color=CORAL, stroke_width=3).move_to(axis.n2p(lo))
        m_hi = Circle(radius=0.08, color=CORAL, stroke_width=3).move_to(axis.n2p(hi))
        t_lo = MathTex(r"\tfrac{4}{3}", color=CORAL).scale(0.75).next_to(m_lo, DOWN, buff=0.18)
        t_hi = MathTex(r"4", color=CORAL).scale(0.75).next_to(m_hi, DOWN, buff=0.18)
        finite = Tex(r"finite", color=GREEN).scale(0.7).next_to(band, UP, buff=0.15)
        plab = MathTex("p", color=MUTED).scale(0.8).next_to(axis, RIGHT, buff=0.15)
        axgrp = VGroup(axis, band, m_lo, m_hi, t_lo, t_hi, finite, plab)
        lower = VGroup(integral, axgrp).arrange(DOWN, buff=0.55).to_edge(DOWN, buff=0.6)

        self.play(Create(blob), FadeIn(omega), run_time=1.2)
        self.play(GrowArrow(arrow), FadeIn(flab), Create(disk), FadeIn(dlab), run_time=1.2)
        self.pace(0.3)
        self.play(Write(integral), run_time=1.2)
        self.play(Create(axis), FadeIn(plab), run_time=0.8)
        self.play(Create(band), FadeIn(m_lo), FadeIn(m_hi),
                  FadeIn(t_lo), FadeIn(t_hi), FadeIn(finite), run_time=1.1)
        self.pace(1.0)
        self.close_beat()

    # ----------------------------------------------------------- background
    def beat_background(self):
        self.narrate("background")
        # The slit domain: the plane cut along a ray, with the tip singled out.
        center = LEFT * 3.4
        frame = Square(side_length=4.6, color=MUTED, stroke_width=1.5,
                       stroke_opacity=0.4).move_to(center)
        slit = Line(center + LEFT * 2.3, center, color=CORAL, stroke_width=6)
        tip = Dot(center, color=GOLD, radius=0.09)
        tiplab = MathTex(r"z_0", color=GOLD).scale(0.7).next_to(tip, UR, buff=0.06)
        slab = Tex(r"slit", color=CORAL).scale(0.6).next_to(slit, DOWN, buff=0.12)

        # Concentric level-sets of distance r to the tip; |f'| ~ r^{-1/2} grows inward.
        arc_cols = [CORAL, GOLD, "#8BD450", ACCENT, DISK]
        arcs = VGroup()
        for k, rr in enumerate(np.linspace(0.35, 1.7, 5)):
            arcs.add(Arc(radius=rr, start_angle=-PI + 0.18, angle=2 * PI - 0.36,
                         arc_center=center, color=arc_cols[k], stroke_width=2.2))
        left = VGroup(frame, arcs, slit, tip, tiplab, slab).to_edge(LEFT, buff=0.7)

        # The arithmetic that forces the exponent 4.
        eq1 = MathTex(r"f(z)\ \sim\ (z-z_0)^{1/2}", color=INK).scale(0.85)
        eq2 = MathTex(r"|f'(z)|\ \sim\ r^{-1/2}", color=INK).scale(0.85)
        eq3 = MathTex(r"\int_0^1 r^{-p/2}\; r\,dr=\int_0^1 r^{\,1-\frac{p}{2}}\,dr",
                      color=INK).scale(0.78)
        eq4 = MathTex(r"<\infty \iff 1-\tfrac{p}{2}>-1 \iff p<4",
                      color=GREEN).scale(0.78)
        col = VGroup(eq1, eq2, eq3, eq4).arrange(DOWN, buff=0.42, aligned_edge=LEFT)
        col.to_edge(RIGHT, buff=0.7)

        self.play(Create(frame), Create(slit), FadeIn(slab), run_time=1.0)
        self.play(LaggedStart(*[Create(a) for a in arcs], lag_ratio=0.15), run_time=1.4)
        self.play(FadeIn(tip), FadeIn(tiplab), run_time=0.5)
        self.pace(0.3)
        self.play(Write(eq1), run_time=0.9)
        self.play(Write(eq2), run_time=0.9)
        self.play(Write(eq3), run_time=1.0)
        self.play(Write(eq4), run_time=1.0)
        self.pace(1.0)
        self.close_beat()

    # ------------------------------------------------------------------ why
    def beat_why(self):
        self.narrate("why")
        # LEFT: harmonic measure crowding the image of the slit tip.
        disk = Circle(radius=1.5, color=DISK, stroke_width=3).move_to(LEFT * 3.6 + DOWN * 0.2)
        c = disk.get_center()
        rng = np.random.default_rng(3)
        dots = VGroup()
        for a in np.linspace(-PI, PI, 420):
            wt = np.exp(2.4 * np.cos(a)) / np.exp(2.4)  # von Mises, peaks at a = 0
            if rng.random() < wt:
                dots.add(Dot(c + 1.5 * np.array([np.cos(a), np.sin(a), 0.0]),
                             radius=0.028, color=GREEN))
        tip = Dot(c + RIGHT * 1.5, color=GOLD, radius=0.07)
        hm = Tex(r"harmonic measure", color=GREEN).scale(0.6).next_to(disk, DOWN, buff=0.25)

        # RIGHT: the duality and the reduced, sharp statement.
        dual = MathTex(r"\int_{\Omega}|f'|^{p}\,dA=\int_{\mathbb{D}}|g'|^{\,2-p}\,dA",
                       color=INK).scale(0.72)
        gsub = MathTex(r"g=f^{-1}", color=MUTED).scale(0.6)
        reduced = MathTex(r"\int_{\mathbb{D}}|g'|^{-t}\,dA<\infty,\ \ t<2",
                          color=ACCENT).scale(0.72)
        spec = MathTex(r"\Longleftrightarrow\ B(-2)=1", color=GOLD).scale(0.72)
        col = VGroup(dual, gsub, reduced, spec).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        col.to_edge(RIGHT, buff=0.8)

        self.play(Create(disk), run_time=0.8)
        self.play(LaggedStart(*[FadeIn(d, scale=0.5) for d in dots], lag_ratio=0.01),
                  run_time=1.6)
        self.play(FadeIn(tip), FadeIn(hm), run_time=0.6)
        self.pace(0.3)
        self.play(Write(dual), FadeIn(gsub), run_time=1.2)
        self.play(Write(reduced), run_time=1.0)
        self.play(Write(spec), run_time=0.9)
        self.pace(1.0)
        self.close_beat()

    # --------------------------------------------------------------- impact
    def beat_impact(self):
        self.narrate("impact")
        lo, hi = 4.0 / 3.0, 4.0
        axis = NumberLine(x_range=[1.0, 4.5, 0.5], length=9.6, color=MUTED,
                          tick_size=0.07, include_numbers=False).move_to(DOWN * 0.3)
        band = Line(axis.n2p(lo), axis.n2p(hi), color=GREEN, stroke_width=10)
        finite = Tex(r"conjectured finite", color=GREEN).scale(0.72).next_to(band, UP, buff=0.28)
        m_lo = Circle(radius=0.09, color=CORAL, stroke_width=4).move_to(axis.n2p(lo))
        m_hi = Circle(radius=0.09, color=CORAL, stroke_width=4).move_to(axis.n2p(hi))
        f_lo = MathTex(r"\tfrac{4}{3}", color=CORAL).scale(0.8).next_to(m_lo, DOWN, buff=0.2)
        f_hi = MathTex(r"4", color=CORAL).scale(0.8).next_to(m_hi, DOWN, buff=0.2)
        s_lo = Tex(r"sharp", color=CORAL).scale(0.6).next_to(f_lo, DOWN, buff=0.15)
        s_hi = Tex(r"sharp", color=CORAL).scale(0.6).next_to(f_hi, DOWN, buff=0.15)
        plab = MathTex("p", color=MUTED).scale(0.8).next_to(axis, RIGHT, buff=0.2)

        star = Tex(r"hard end: still open", color=GOLD).scale(0.62).next_to(m_hi, UP, buff=0.9)
        lead = Line(star.get_bottom(), m_hi.get_top(), color=GOLD, stroke_width=2)
        eqv = MathTex(r"\Leftrightarrow B(-2)=1", color=GOLD).scale(0.55).next_to(star, UP, buff=0.12)

        self.play(Create(axis), FadeIn(plab), run_time=0.9)
        self.play(Create(band), FadeIn(finite), run_time=1.0)
        self.play(FadeIn(m_lo), FadeIn(m_hi), FadeIn(f_lo), FadeIn(f_hi), run_time=0.7)
        self.play(FadeIn(s_lo), FadeIn(s_hi), run_time=0.6)
        self.play(Create(lead), FadeIn(star), FadeIn(eqv), run_time=1.0)
        self.pace(1.2)
        self.close_beat()
