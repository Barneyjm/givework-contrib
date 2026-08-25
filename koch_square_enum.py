"""
Exact inscribed-square enumerator for Koch-type fractal Jordan loops.

Arithmetic is EXACT over the field Q(sqrt(3)) (all Koch coordinates live there), so every
"is this a true square" test is decided with zero floating-point error. This is the
computational track of the "renormalize the square peg on self-similar fractal loops" task.

WHAT IT DOES
------------
  * builds the Koch curve arc (and the closed Koch snowflake, a D3-symmetric NON-4-fold
    Jordan loop) to depth n, as an exact polyline of nodes in Q(sqrt3)^2;
  * enumerates inscribed squares whose four vertices are polyline NODES, in O(N^2):
    for every node pair taken as one diagonal, the other two square vertices are computed
    exactly and tested for membership in the node set;
  * reports the LARGEST such square (exact side^2) so one can track L*(depth n) and test
    whether it stabilizes to a positive limit as n -> infinity.

SQUARE TEST (exact). Cyclic-order vertices v1..v4 form a square iff
    (I)  v1 + v3 = v2 + v4                (common midpoint)
    (II) v1 - v3 = i (v4 - v2)            (diagonals equal & perpendicular)
Given a diagonal {A, C} the unique square is  B = M + rot90(A-M), D = M - rot90(A-M),
with M=(A+C)/2 and rot90(x,y)=(-y,x); everything stays in Q(sqrt3).

HONESTY / SCOPE
---------------
  * NODE-RESTRICTED: true inscribed squares may have vertices in edge interiors. The node
    finder yields a rigorous lower bound on L*(n) and a fast, exactly-verified family; the
    edge-interior refinement (rational parameter per edge) is the documented next step.
  * This file has NOT been executed by its author (no interpreter was available). The
    self-test main() is provided so a reviewer/CI can confirm behavior. Any convergence
    claim about L*(n) requires actually running it.

Ground-truth sanity check: on the unit square boundary the finder MUST return the corner
square. (For 4-fold rotation-orbit ground truth, feed a C4-symmetric curve; the finder must
recover the rotation orbit of any node as a square - see test_unit_square as the template.)
"""

from fractions import Fraction as F


# ---------------------------------------------------------------------------
# Field Q(sqrt3):  value = a + b*sqrt3,  a,b in Q
# ---------------------------------------------------------------------------
class Q3:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = F(a)
        self.b = F(b)

    def __add__(s, o):
        o = _q(o)
        return Q3(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        o = _q(o)
        return Q3(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        o = _q(o)
        # (a+b√3)(c+d√3) = (ac+3bd) + (ad+bc)√3
        return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)

    __radd__ = __add__
    __rmul__ = __mul__

    def __rsub__(s, o):
        return _q(o) - s

    def half(s):
        return Q3(s.a / 2, s.b / 2)

    def sign(s):
        a, b = s.a, s.b
        if a == 0:
            return (b > 0) - (b < 0)
        if b == 0:
            return (a > 0) - (a < 0)
        if a > 0 and b > 0:
            return 1
        if a < 0 and b < 0:
            return -1
        # mixed signs: compare a^2 vs 3 b^2
        d = a * a - 3 * b * b
        s_cmp = (d > 0) - (d < 0)
        return s_cmp if a > 0 else -s_cmp

    def __eq__(s, o):
        o = _q(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def key(s):
        return (s.a, s.b)

    def __repr__(s):
        return f"({s.a}+{s.b}*sqrt3)"


def _q(o):
    return o if isinstance(o, Q3) else Q3(o, 0)


ZERO = Q3(0, 0)
ONE = Q3(1, 0)
SQRT3 = Q3(0, 1)
HALF = Q3(F(1, 2), 0)
SQRT3_2 = Q3(0, F(1, 2))          # sqrt3 / 2


# ---------------------------------------------------------------------------
# Points and vector ops over Q3^2
# ---------------------------------------------------------------------------
def add(p, q):
    return (p[0] + q[0], p[1] + q[1])


def sub(p, q):
    return (p[0] - q[0], p[1] - q[1])


def scale(p, r):
    r = _q(r)
    return (p[0] * r, p[1] * r)


def mid(p, q):
    return ((p[0] + q[0]).half(), (p[1] + q[1]).half())


def rot60(v):
    x, y = v
    return (x * HALF - y * SQRT3_2, x * SQRT3_2 + y * HALF)


def rot90(v):
    x, y = v
    return (ZERO - y, x)


def dist2(p, q):
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return dx * dx + dy * dy


# ---------------------------------------------------------------------------
# Koch builders
# ---------------------------------------------------------------------------
def koch_edge(P, Q, depth):
    """Return list of nodes (excluding final Q) for a Koch arc P->Q at given depth."""
    if depth == 0:
        return [P]
    u = scale(sub(Q, P), F(1, 3))
    A = P
    B = add(P, u)
    C = add(B, rot60(u))          # apex
    D = add(P, scale(u, 2))
    pts = []
    pts += koch_edge(A, B, depth - 1)
    pts += koch_edge(B, C, depth - 1)
    pts += koch_edge(C, D, depth - 1)
    pts += koch_edge(D, Q, depth - 1)
    return pts


def koch_arc(depth):
    P = (ZERO, ZERO)
    Q = (ONE, ZERO)
    return koch_edge(P, Q, depth) + [Q]


def koch_snowflake(depth):
    """Closed D3-symmetric Koch snowflake as a node list (Jordan, no 90-deg rotation)."""
    V0 = (ZERO, ZERO)
    V1 = (ONE, ZERO)
    V2 = (HALF, SQRT3_2)
    nodes = []
    nodes += koch_edge(V0, V1, depth)
    nodes += koch_edge(V1, V2, depth)
    nodes += koch_edge(V2, V0, depth)
    return nodes


# ---------------------------------------------------------------------------
# Exact node-restricted inscribed-square finder
# ---------------------------------------------------------------------------
def find_squares(nodes):
    """Return list of (side2, (v1,v2,v3,v4)) for squares with all 4 vertices in nodes."""
    node_set = {(p[0].key(), p[1].key()) for p in nodes}
    N = len(nodes)
    seen = set()
    out = []
    for i in range(N):
        A = nodes[i]
        for j in range(i + 1, N):
            C = nodes[j]
            M = mid(A, C)
            r = rot90(sub(A, M))
            B = add(M, r)
            D = sub(M, r)
            kB = (B[0].key(), B[1].key())
            kD = (D[0].key(), D[1].key())
            if kB in node_set and kD in node_set:
                verts = tuple(sorted([
                    (A[0].key(), A[1].key()), kB,
                    (C[0].key(), C[1].key()), kD]))
                if verts in seen:
                    continue
                seen.add(verts)
                side2 = dist2(A, C).half()   # side^2 = diag^2 / 2
                out.append((side2, (A, B, C, D)))
    return out


def largest_square(nodes):
    sq = find_squares(nodes)
    if not sq:
        return None
    best = sq[0]
    for s in sq[1:]:
        if (s[0] - best[0]).sign() > 0:
            best = s
    return best


# ---------------------------------------------------------------------------
# Sanity self-tests (a reviewer/CI runs these; author did NOT execute them)
# ---------------------------------------------------------------------------
def test_unit_square():
    c = [(ZERO, ZERO), (ONE, ZERO), (ONE, ONE), (ZERO, ONE),
         (HALF, ZERO), (ONE, HALF), (HALF, ONE), (ZERO, HALF)]
    best = largest_square(c)
    assert best is not None, "unit square: no square found"
    assert best[0] == Q3(1, 0), f"unit square: expected side^2=1, got {best[0]}"
    print("test_unit_square OK  side^2 =", best[0])


def run_koch(depth):
    nodes = koch_snowflake(depth)
    best = largest_square(nodes)
    print(f"snowflake depth={depth}  nodes={len(nodes)}  "
          f"L*(node) side^2={best[0] if best else None}")
    return best


if __name__ == "__main__":
    test_unit_square()
    for d in range(0, 5):
        run_koch(d)
