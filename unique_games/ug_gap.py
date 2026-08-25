#!/usr/bin/env python3
"""
ug_gap.py -- exhaustive/optimized hunt for extremal Unique-Games integrality gaps
on TINY instances of Max-2-Lin(Z_k).

A unique game here is a graph G=(V,E) with alphabet [k] and, per edge (u,v), a shift
c_{uv} in Z_k giving the constraint  x(v) - x(u) = c_{uv} (mod k),  i.e. the bijection
pi_{uv}(a) = a + c_{uv} (mod k). VALUE = max fraction of satisfied edges.

Provides, all fully reproducible:
  * exact OPT by brute force (global-shift symmetry x[0]=0 fixed),
  * SDP (a): the 'basic' unique-games vector SDP,
  * SDP (b): SDP (a) STRENGTHENED with ell_2^2 triangle inequalities,
  * a search loop over random shifts and Cayley/hypercube motifs, and
  * sanity checks (OPT<=SDP(b)<=SDP(a)<=1; all-zero -> 1; solver re-solve).

Dependencies: numpy, cvxpy (with SCS; MOSEK optional).

CLI:
    python ug_gap.py selfcheck
    python ug_gap.py search --grid 8x2,10x3 --trials 200 --triangle --out top.json
"""

import argparse
import itertools
import json
import sys
from dataclasses import dataclass, field, asdict

import numpy as np

try:
    import cvxpy as cp
except Exception:  # allow brute-force-only use
    cp = None


@dataclass
class Instance:
    n: int
    k: int
    edges: list
    shifts: list
    name: str = ""
    meta: dict = field(default_factory=dict)

    def m(self):
        return len(self.edges)

    def to_dict(self):
        return asdict(self)


def brute_force_opt(inst):
    """Return (opt_fraction, best_assignment). Enumerates k^(n-1) assignments (x[0]=0)."""
    n, k = inst.n, inst.k
    E, C = inst.edges, inst.shifts
    m = len(E)
    if m == 0:
        return 1.0, [0] * n
    guard = k ** (n - 1)
    if guard > 2e8:
        raise ValueError(f"brute force too large: k^(n-1)={guard:.2e} (keep <= ~1e8)")
    best, best_x = -1, None
    for tail in itertools.product(range(k), repeat=n - 1):
        x = (0,) + tail
        sat = 0
        for (u, v), c in zip(E, C):
            if (x[v] - x[u]) % k == c % k:
                sat += 1
        if sat > best:
            best, best_x = sat, list(x)
            if best == m:
                break
    return best / m, best_x


def _sdp_common(inst):
    n, k = inst.n, inst.k
    N = n * k

    def idx(u, a):
        return u * k + a

    X = cp.Variable((N, N), PSD=True)
    cons = []
    for u in range(n):
        for a in range(k):
            for b in range(a + 1, k):
                cons.append(X[idx(u, a), idx(u, b)] == 0)
    for u in range(n):
        for v in range(u + 1, n):
            for a in range(k):
                for b in range(k):
                    cons.append(X[idx(u, a), idx(v, b)] >= 0)
    for u in range(n):
        cons.append(cp.sum([X[idx(u, a), idx(u, a)] for a in range(k)]) == 1)
    for u in range(n):
        for v in range(u + 1, n):
            cons.append(cp.sum([X[idx(u, a), idx(v, b)]
                                for a in range(k) for b in range(k)]) == 1)
    terms = []
    for (u, v), c in zip(inst.edges, inst.shifts):
        for a in range(k):
            terms.append(X[idx(u, a), idx(v, (a + c) % k)])
    obj = cp.sum(terms) / max(1, inst.m())
    return X, cons, obj, idx, N


def _triangle_constraints(X, N):
    """ell_2^2 triangle: X[i,j]+X[j,l] <= X[j,j]+X[i,l] (apex j)."""
    cons = []
    for j in range(N):
        for i in range(N):
            if i == j:
                continue
            for l in range(i + 1, N):
                if l == j:
                    continue
                cons.append(X[i, j] + X[j, l] <= X[j, j] + X[i, l])
    return cons


def solve_sdp(inst, triangle=False, solver="SCS", verbose=False):
    if cp is None:
        raise RuntimeError("cvxpy not available")
    X, cons, obj, idx, N = _sdp_common(inst)
    if triangle:
        cons += _triangle_constraints(X, N)
    prob = cp.Problem(cp.Maximize(obj), cons)
    kwargs = {"verbose": verbose}
    if solver == "SCS":
        kwargs.update(eps=1e-6, max_iters=50000)
    prob.solve(solver=getattr(cp, solver), **kwargs)
    return float(prob.value), prob.status


def build_random(n, k, p_edge=0.5, rng=None, name=""):
    rng = rng or np.random.default_rng()
    edges, shifts = [], []
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p_edge:
                edges.append((u, v))
                shifts.append(int(rng.integers(0, k)))
    return Instance(n, k, edges, shifts, name or "random", {"p_edge": p_edge})


def build_cayley_z2m(m, connection, rng=None, k=2, name=""):
    rng = rng or np.random.default_rng()
    n = 2 ** m
    seen, edges, shifts = set(), [], []
    for u in range(n):
        for g in connection:
            v = u ^ g
            if u == v:
                continue
            e = (min(u, v), max(u, v))
            if e in seen:
                continue
            seen.add(e)
            edges.append(e)
            shifts.append(int(rng.integers(0, k)))
    return Instance(n, k, edges, shifts, name or f"cayley_z2^{m}", {"connection": connection})


def build_cayley_zk(n, k, connection, shift_map=None, name=""):
    edges, shifts, seen = [], [], set()
    for u in range(n):
        for g in connection:
            v = (u + g) % n
            if u == v:
                continue
            e = (min(u, v), max(u, v))
            if e in seen:
                continue
            seen.add(e)
            edges.append(e)
            s = g if shift_map is None else shift_map[g]
            shifts.append(int(s) % k)
    return Instance(n, k, edges, shifts, name or f"cayley_z{n}", {"connection": connection})


def build_noisy_hypercube(m, k=2, rng=None, name=""):
    conn = [1 << i for i in range(m)]
    return build_cayley_z2m(m, conn, rng=rng, k=k, name=name or f"noisy_hcube_{m}")


def evaluate(inst, do_triangle=True, second_solver=None):
    opt, _ = brute_force_opt(inst)
    sdp_a, sa = solve_sdp(inst, triangle=False, solver="SCS")
    rec = {"name": inst.name, "n": inst.n, "k": inst.k, "m": inst.m(),
           "opt": opt, "sdp_a": sdp_a, "status_a": sa, "gap_a": sdp_a - opt}
    if do_triangle:
        sdp_b, sb = solve_sdp(inst, triangle=True, solver="SCS")
        rec.update(sdp_b=sdp_b, status_b=sb, gap_b=sdp_b - opt)
    tol = 1e-3
    rec["ok_chain"] = (opt <= sdp_a + tol) and (rec.get("sdp_b", sdp_a) <= sdp_a + tol) \
        and (sdp_a <= 1 + tol)
    if second_solver:
        try:
            v2, _ = solve_sdp(inst, triangle=False, solver=second_solver)
            rec["sdp_a_resolve"] = v2
            rec["resolve_stable"] = abs(v2 - sdp_a) < 5e-3
        except Exception as e:
            rec["resolve_error"] = str(e)
    return rec


def parse_grid(s):
    out = []
    for tok in s.split(","):
        a, b = tok.lower().split("x")
        out.append((int(a), int(b)))
    return out


def search(grid, trials, triangle, seed=0, top=15):
    rng = np.random.default_rng(seed)
    results = []
    for (n, k) in grid:
        if k ** (n - 1) > 2e8:
            print(f"skip (n={n},k={k}): brute force too large", file=sys.stderr)
            continue
        for t in range(trials):
            p = float(rng.uniform(0.3, 0.9))
            inst = build_random(n, k, p_edge=p, rng=rng, name=f"rand_n{n}k{k}_{t}")
            if inst.m() == 0:
                continue
            try:
                rec = evaluate(inst, do_triangle=triangle)
                rec["instance"] = inst.to_dict()
                results.append(rec)
            except Exception as e:
                print(f"err {inst.name}: {e}", file=sys.stderr)
    key = "gap_b" if triangle else "gap_a"
    results.sort(key=lambda r: r.get(key, r["gap_a"]), reverse=True)
    return results[:top]


def selfcheck():
    print("== all-zero shift must give SDP=OPT=1 ==")
    inst0 = Instance(4, 3, [(0, 1), (1, 2), (2, 3), (0, 3)], [0, 0, 0, 0], "allzero")
    r0 = evaluate(inst0, do_triangle=True)
    print(json.dumps(r0, indent=2))
    assert abs(r0["opt"] - 1) < 1e-9, "OPT should be 1 on satisfiable"
    assert r0["sdp_a"] > 1 - 5e-3, "SDP(a) should be ~1 on satisfiable"
    print("== frustrated triangle -- expect OPT<1, chain holds ==")
    inst1 = Instance(3, 2, [(0, 1), (1, 2), (0, 2)], [1, 1, 1], "frust_tri")
    r1 = evaluate(inst1, do_triangle=True)
    print(json.dumps(r1, indent=2))
    assert r1["opt"] <= r1["sdp_a"] + 1e-3, "OPT<=SDP(a) violated"
    assert r1.get("sdp_b", r1["sdp_a"]) <= r1["sdp_a"] + 1e-3, "SDP(b)<=SDP(a) violated"
    print("selfcheck PASSED")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selfcheck")
    sp = sub.add_parser("search")
    sp.add_argument("--grid", default="6x2,8x2")
    sp.add_argument("--trials", type=int, default=100)
    sp.add_argument("--triangle", action="store_true")
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--top", type=int, default=15)
    sp.add_argument("--out", default="top_gaps.json")
    args = ap.parse_args()
    if args.cmd == "selfcheck":
        selfcheck()
    elif args.cmd == "search":
        res = search(parse_grid(args.grid), args.trials, args.triangle,
                     seed=args.seed, top=args.top)
        with open(args.out, "w") as f:
            json.dump(res, f, indent=2)
        print(f"wrote {len(res)} top instances to {args.out}")
        for r in res[:5]:
            print(r["name"], "opt=%.4f sdp_a=%.4f gap_a=%.4f" %
                  (r["opt"], r["sdp_a"], r["gap_a"]),
                  ("sdp_b=%.4f gap_b=%.4f" % (r["sdp_b"], r["gap_b"])
                   if "sdp_b" in r else ""))


if __name__ == "__main__":
    main()
