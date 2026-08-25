"""JSON-in / JSON-out entrypoint. Per-chunk input varies only `a_slice`.

Example input:
  {"family": "koch", "params": {"depth": 3}, "a_slice": [0, 20]}
  {"family": "weierstrass", "params": {"coeffs": [[0.2,3,0.0],[0.1,7,1.0]], "n": 400}}
  {"family": "accordion", "params": {"teeth": 8, "amp": 0.05}}
  {"family": "ellipse", "params": {"a": 3, "b": 2, "n": 240}}

Output: {n_squares, L_star, L_min, sides, total_variation, boxdim, a_slice}.
"""
import json
import sys
from fractions import Fraction as F

from .inscribed_squares import find_squares, side_lengths
from . import curves


def build(family, params):
    if family == "ellipse":
        return curves.ellipse(params["a"], params["b"], params["n"])
    if family == "koch":
        return curves.koch_loop(params["depth"])
    if family == "weierstrass":
        return curves.weierstrass_loop([tuple(c) for c in params["coeffs"]], params["n"])
    if family == "accordion":
        return curves.accordion(params["teeth"], params["amp"])
    raise ValueError("unknown family: %s" % family)


def main(spec):
    verts = build(spec["family"], spec.get("params", {}))
    a_slice = spec.get("a_slice")
    a_slice = tuple(a_slice) if a_slice else None
    sq = find_squares(verts, a_slice=a_slice)
    sides = side_lengths(sq)
    return {
        "family": spec["family"],
        "params": spec.get("params", {}),
        "a_slice": a_slice,
        "n_vertices": len(verts),
        "n_squares": len(sq),
        "L_star": (sides[-1] if sides else None),
        "L_min": (sides[0] if sides else None),
        "sides": sides,
        "total_variation": curves.total_variation(verts),
        "boxdim": curves.boxdim_estimate(verts),
    }


if __name__ == "__main__":
    spec = json.load(sys.stdin) if not sys.argv[1:] else json.loads(sys.argv[1])
    print(json.dumps(main(spec), indent=2, default=str))
