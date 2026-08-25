"""Exact rational closed polylines: reference + roughness-increasing families.

Every vertex is a (Fraction, Fraction). Trig-based curves are sampled and each
coordinate is snapped to a nearby rational via Fraction(x).limit_denominator(D);
the polyline is then exact and the enumerator runs in exact arithmetic.
"""
import math
from fractions import Fraction as F

DEN = 10 ** 6  # rational snap denominator bound


def _rat(x):
    return F(x).limit_denominator(DEN)


def ellipse(a, b, n):
    """Fine ellipse polyline, semi-axes a,b, n vertices. Reference: exactly one square."""
    a, b = float(a), float(b)
    return [(_rat(a * math.cos(2 * math.pi * k / n)),
             _rat(b * math.sin(2 * math.pi * k / n))) for k in range(n)]


def weierstrass_loop(coeffs, n):
    """Radial lacunary loop: r(t)=1+sum a_k cos(b_k t+phi_k).

    coeffs: list of (a_k, b_k integer, phi_k). Keep sum|a_k|<1 to stay embedded
    (star-shaped about origin => simple). Roughness grows as more/higher-b terms.
    """
    pts = []
    for k in range(n):
        t = 2 * math.pi * k / n
        r = 1.0 + sum(a * math.cos(b * t + phi) for (a, b, phi) in coeffs)
        pts.append((_rat(r * math.cos(t)), _rat(r * math.sin(t))))
    return pts


def _koch_edge(p, q, depth):
    if depth == 0:
        return [p]
    px, py = p
    qx, qy = q
    ax = px + (qx - px) * F(1, 3)
    ay = py + (qy - py) * F(1, 3)
    cx = px + (qx - px) * F(2, 3)
    cy = py + (qy - py) * F(2, 3)
    # apex of the outward bump (rotate (c-a) by +60 deg). cos60=1/2, sin60=sqrt3/2
    # sqrt3 is irrational -> snap to a rational approximation (keeps polyline exact).
    S3 = F(math.sqrt(3)).limit_denominator(10 ** 6)
    ux, uy = cx - ax, cy - ay
    bx = ax + (ux * F(1, 2) - uy * S3 / 2)
    by = ay + (ux * S3 / 2 + uy * F(1, 2))
    out = []
    out += _koch_edge((px, py), (ax, ay), depth - 1)
    out += _koch_edge((ax, ay), (bx, by), depth - 1)
    out += _koch_edge((bx, by), (cx, cy), depth - 1)
    out += _koch_edge((cx, cy), (qx, qy), depth - 1)
    return out


def koch_loop(depth):
    """Closed Koch snowflake at given recursion depth. Rational (with sqrt3 snapped)."""
    tri = [(F(0), F(0)), (F(1), F(0)),
           (F(1, 2), F(math.sqrt(3)).limit_denominator(10 ** 6) / 2)]
    verts = []
    for i in range(3):
        verts += _koch_edge(tri[i], tri[(i + 1) % 3], depth)
    return verts


def accordion(teeth, amp, base=F(2)):
    """Closed 'accordion': many near-collinear teeth on the top edge.

    A rectangle whose top edge is replaced by `teeth` shallow triangular teeth of
    height `amp`; small amp => near-collinear (strangles squares that must span it).
    """
    amp = F(amp)
    top = []
    for k in range(2 * teeth + 1):
        x = base * F(k, 2 * teeth)
        y = F(1) + (amp if k % 2 == 1 else F(0))
        top.append((x, y))
    bottom = [(base, F(0)), (F(0), F(0))]
    return top + bottom


# ---- roughness statistics -------------------------------------------------

def total_variation(verts):
    """Perimeter (a total-variation proxy) as a float."""
    m = len(verts)
    tv = 0.0
    for i in range(m):
        (ax, ay), (bx, by) = verts[i], verts[(i + 1) % m]
        tv += math.hypot(float(bx - ax), float(by - ay))
    return tv


def boxdim_estimate(verts, scales=(2, 4, 8, 16, 32, 64)):
    """Crude box-counting dimension estimate from occupied-cell counts."""
    xs = [float(x) for x, _ in verts]
    ys = [float(y) for _, y in verts]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    w = max(x1 - x0, y1 - y0) or 1.0
    logs = []
    for g in scales:
        cells = set()
        for (ax, ay), (bx, by) in zip(verts, verts[1:] + verts[:1]):
            steps = max(1, int(g * math.hypot(float(bx - ax), float(by - ay)) / w))
            for t in range(steps + 1):
                px = float(ax) + (float(bx) - float(ax)) * t / steps
                py = float(ay) + (float(by) - float(ay)) * t / steps
                cells.add((int((px - x0) / w * g), int((py - y0) / w * g)))
        logs.append((math.log(g), math.log(len(cells))))
    # slope of log(count) vs log(scale)
    n = len(logs)
    sx = sum(a for a, _ in logs); sy = sum(b for _, b in logs)
    sxx = sum(a * a for a, _ in logs); sxy = sum(a * b for a, b in logs)
    return (n * sxy - sx * sy) / (n * sxx - sx * sx)
