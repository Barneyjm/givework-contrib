"""Sanity checks the enumerator MUST pass before any degeneration data is trusted."""
import math
from fractions import Fraction as F

from .inscribed_squares import find_squares, side_lengths
from . import curves


def check_ellipse(a=3, b=2, n=240):
    """Fine ellipse must yield exactly ONE square of side 1/sqrt(1/a^2+1/b^2)."""
    verts = curves.ellipse(a, b, n)
    sq = find_squares(verts)
    expected = 1.0 / math.sqrt(1.0 / a ** 2 + 1.0 / b ** 2)
    got = side_lengths(sq)
    ok_count = (len(sq) == 1)
    ok_side = bool(got) and abs(got[0] - expected) / expected < 0.05
    return {"count": len(sq), "expected_count": 1, "side": got, "expected_side": expected,
            "pass": ok_count and ok_side}


def check_odd_and_stable(a=3, b=2):
    """Smooth curve: count should be ODD and stable under refinement."""
    counts = [len(find_squares(curves.ellipse(a, b, n))) for n in (120, 200, 320)]
    return {"counts": counts, "all_odd": all(c % 2 == 1 for c in counts),
            "stable": len(set(counts)) == 1}


def check_polygon_nonzero():
    """Any polygon has an inscribed square; zero count => BUG, not a discovery."""
    tri = [(F(0), F(0)), (F(4), F(0)), (F(1), F(3))]
    n = len(find_squares(tri))
    return {"count": n, "pass": n >= 1}


def run():
    r = {"ellipse": check_ellipse(),
         "odd_stable": check_odd_and_stable(),
         "polygon": check_polygon_nonzero()}
    r["ALL_PASS"] = r["ellipse"]["pass"] and r["odd_stable"]["all_odd"] and r["polygon"]["pass"]
    return r


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=2, default=str))
