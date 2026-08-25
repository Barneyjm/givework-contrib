"""Exact enumerator of all inscribed squares of a closed polyline.

All arithmetic is exact over the rationals (fractions.Fraction). A square is
parameterized by one point z_i = V_i + s_i*(W_i - V_i) on each of four chosen
(ordered) edges. The square conditions are
    (E1) z1 + z3 = z2 + z4                (equal diagonal midpoints)
    (E2) z3 - z1 = i*(z4 - z2)            (diagonals equal & perpendicular)
which, split into real/imag parts, form a 4x4 rational linear system in
(s1,s2,s3,s4). See derivation in README.md.

Symmetry: all four cyclic rotations of (z1,z2,z3,z4) satisfy (E2), so every
square is found with z1 on its minimum-index edge -> enumerate only tuples with
a = min(a,b,c,d), then dedup by canonical vertex set.
"""
from fractions import Fraction as F


def solve4(A, b):
    """Exact solve of a 4x4 (n x n) rational system; None if singular."""
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][k] - f * M[col][k] for k in range(n + 1)]
    return [M[i][n] for i in range(n)]


def _edges(verts):
    m = len(verts)
    E = []
    for i in range(m):
        (ax, ay), (bx, by) = verts[i], verts[(i + 1) % m]
        E.append(((ax, ay), (bx - ax, by - ay)))
    return E


def _point(edge, s):
    (ax, ay), (dx, dy) = edge
    return (ax + s * dx, ay + s * dy)


def _is_square(z1, z2, z3, z4):
    """Exact check: z1,z2,z3,z4 in cyclic order form a nondegenerate square."""
    def sub(p, q):
        return (p[0] - q[0], p[1] - q[1])
    def n2(v):
        return v[0] * v[0] + v[1] * v[1]
    def dot(u, v):
        return u[0] * v[0] + u[1] * v[1]
    sides = [sub(z2, z1), sub(z3, z2), sub(z4, z3), sub(z1, z4)]
    L = n2(sides[0])
    if L == 0:
        return False
    if any(n2(s) != L for s in sides[1:]):
        return False
    return dot(sides[0], sides[1]) == 0  # right angle => square (equal sides + one 90deg)


def find_squares(verts, a_slice=None):
    """Return list of dicts {verts: 4 canonical points, side2: Fraction side^2}.

    verts: list of (Fraction, Fraction) polyline vertices (closed; last connects to first).
    a_slice: optional (lo, hi) restricting the min-edge index a to range(lo, hi).
    """
    E = _edges(verts)
    m = len(E)
    a_lo, a_hi = (0, m) if a_slice is None else a_slice
    out = {}
    for a in range(a_lo, a_hi):
        (ax1, ay1), (dx1, dy1) = E[a]
        for b in range(a, m):
            (ax2, ay2), (dx2, dy2) = E[b]
            for c in range(a, m):
                (ax3, ay3), (dx3, dy3) = E[c]
                for d in range(a, m):
                    (ax4, ay4), (dx4, dy4) = E[d]
                    A = [
                        [dx1, -dx2, dx3, -dx4],
                        [dy1, -dy2, dy3, -dy4],
                        [-dx1, -dy2, dx3, dy4],
                        [-dy1, dx2, dy3, -dx4],
                    ]
                    rhs = [
                        ax2 + ax4 - ax1 - ax3,
                        ay2 + ay4 - ay1 - ay3,
                        ay2 - ay4 + ax1 - ax3,
                        ax4 - ax2 - ay3 + ay1,
                    ]
                    sol = solve4(A, rhs)
                    if sol is None:
                        continue
                    s1, s2, s3, s4 = sol
                    if not all(0 <= s <= 1 for s in sol):
                        continue
                    z1 = _point(E[a], s1)
                    z2 = _point(E[b], s2)
                    z3 = _point(E[c], s3)
                    z4 = _point(E[d], s4)
                    if not _is_square(z1, z2, z3, z4):
                        continue
                    key = tuple(sorted((z1, z2, z3, z4)))
                    side2 = (z2[0] - z1[0]) ** 2 + (z2[1] - z1[1]) ** 2
                    out[key] = {"verts": list(key), "side2": side2}
    return list(out.values())


def side_lengths(squares):
    """Float side lengths (for reporting only; exact side^2 lives in each dict)."""
    return sorted(float(sq["side2"]) ** 0.5 for sq in squares)
