#!/usr/bin/env python3
"""S3 gap-search driver for the 4/3 conjecture (metric TSP subtour-LP integrality gap).

Strategy S3 from the frontier survey: hunt for the gap-record small metric instance
for a given n by searching the conjectured extremal class -- half-integral vertices of
the subtour polytope realized as shortest-path metrics -- and report the best instance
found so its gap can be independently re-verified by the exact gap harness.

BOUND DIRECTION (read carefully, it governs record claims)
----------------------------------------------------------
We compute, exactly:
  * OPT  -- the optimal TSP tour length, via Held-Karp dynamic programming.
  * B    -- a *certified lower bound* on the subtour-LP (Held-Karp LP) value, via
            Lagrangian 1-tree subgradient ascent, re-evaluated in exact rational
            arithmetic at the best potentials found. B <= LP always.
We report
  gap = OPT / B.
Because B <= LP, we have OPT/B >= OPT/LP = (true integrality gap). So

      gap = OPT/B  UPPER-BOUNDS the true integrality gap.

Consequences:
  * gap <= 4/3 is honest corroboration: the true gap is also <= 4/3.
  * gap  > 4/3 does NOT prove a counterexample -- it can be produced by a *loose*
    1-tree bound (B strictly below LP). Such a case is only a CANDIDATE and is
    flagged for exact-LP confirmation, never asserted as a record.

The driver is therefore a heuristic *hunter/ranker*: it ranks instances of the
extremal class by an optimistic (upper-bound) gap. On unit cubic graphs the 1-tree
bound is typically LP-tight, so the ranking is meaningful; genuine records require
the separate exact-LP confirm step.

SEARCH SPACE
------------
Cubic (3-regular) 3-edge-connected graphs on n vertices, taken with unit edge
lengths and turned into shortest-path metrics. Such a graph decomposes as a perfect
matching M (x=1) plus the complementary 2-factor (x=1/2): exactly the half-integral
extreme points of the subtour polytope. We realize the 2-factor as a Hamiltonian
cycle (which guarantees the graph is bridgeless) and add a random perfect matching
avoiding the cycle edges; 3-edge-connectivity is then checked exactly by global
min-cut over vertex subsets (n <= 11 makes this trivial). Cubic graphs need n even;
for odd n, and as a seeded-random perturbation fallback for even n, we fall back to
shortest-path metrics of random weighted connected graphs.

The candidate stream is a deterministic function of (n, seed, k) for k = cursor,
cursor+1, ..., so the search is fully resumable and reproducible.

CONTRACT
--------
  python3 gap_search.py < in.json > out.json
  python3 gap_search.py --selftest        # checks known gaps; exits nonzero on mismatch

Standard library only. Deterministic given (n, budget, seed, cursor). No network, no
file writes.
"""

import json
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from random import Random

N_MIN, N_MAX = 4, 11
FOUR_THIRDS = Fraction(4, 3)
LAGRANGIAN_ITERS = 400

# ---------------------------------------------------------------------------
# Exact optimum: Held-Karp DP  (O(n^2 2^n), integer distances)
# ---------------------------------------------------------------------------


def held_karp_opt(dist):
    """Exact optimal TSP tour length. dist is a symmetric integer matrix."""
    n = len(dist)
    if n == 1:
        return 0
    if n == 2:
        return dist[0][1] + dist[1][0]
    size = 1 << n
    full = size - 1
    # dp[mask][j] = min cost of a path from node 0 covering exactly `mask`, ending at j.
    dp = [[None] * n for _ in range(size)]
    dp[1][0] = 0  # start at node 0, having visited only node 0
    for mask in range(size):
        if not (mask & 1):  # every path starts at node 0
            continue
        row = dp[mask]
        for j in range(n):
            cur = row[j]
            if cur is None:
                continue
            dj = dist[j]
            for k in range(n):
                if mask & (1 << k):
                    continue
                nm = mask | (1 << k)
                nc = cur + dj[k]
                cell = dp[nm][k]
                if cell is None or nc < cell:
                    dp[nm][k] = nc
    best = None
    last = dp[full]
    for j in range(1, n):
        c = last[j]
        if c is None:
            continue
        tot = c + dist[j][0]
        if best is None or tot < best:
            best = tot
    return best


# ---------------------------------------------------------------------------
# Held-Karp lower bound: Lagrangian 1-tree subgradient ascent
# ---------------------------------------------------------------------------


def min_one_tree(n, w):
    """Minimum 1-tree cost and per-vertex degrees under symmetric weights `w`.

    A 1-tree = a spanning tree on vertices {1..n-1} plus the two cheapest edges
    incident to vertex 0. Prim builds the tree; costs may be int/float/Fraction.
    """
    deg = [0] * n
    total = 0
    if n >= 3:
        rest = list(range(1, n))
        intree = [False] * n
        start = rest[0]
        intree[start] = True
        key = {v: w[start][v] for v in rest if v != start}
        parent = {v: start for v in rest if v != start}
        added = 1
        while added < len(rest):
            best_v = None
            best_val = None
            for v in rest:
                if intree[v]:
                    continue
                kv = key.get(v)
                if kv is None:
                    continue
                if best_val is None or kv < best_val:
                    best_val = kv
                    best_v = v
            intree[best_v] = True
            total = total + best_val
            deg[best_v] += 1
            deg[parent[best_v]] += 1
            added += 1
            for v in rest:
                if intree[v]:
                    continue
                nw = w[best_v][v]
                if key.get(v) is None or nw < key[v]:
                    key[v] = nw
                    parent[v] = best_v
    # two cheapest edges at vertex 0
    node0 = sorted(((w[0][v], v) for v in range(1, n)), key=lambda t: t[0])
    for cost, v in node0[:2]:
        total = total + cost
        deg[0] += 1
        deg[v] += 1
    return total, deg


def one_tree_value(n, dist, pi):
    """Lagrangian value L(pi) = min-1-tree(c + pi_i + pi_j) - 2*sum(pi), and degrees.

    L(pi) <= LP value for every pi, so it is a valid lower bound. Works with float
    or Fraction potentials (integer dist)."""
    w = [[dist[i][j] + pi[i] + pi[j] for j in range(n)] for i in range(n)]
    total, deg = min_one_tree(n, w)
    bound = total - 2 * sum(pi)
    return bound, deg


def held_karp_lower_bound(n, dist, opt):
    """Certified rational lower bound on the subtour-LP value.

    Float subgradient ascent finds good potentials; the returned bound is the exact
    rational Lagrangian value at the best potentials found (and at pi=0), whichever
    is larger. Any rational pi yields a valid bound, so the max is valid and exact.
    """
    pi = [0.0] * n
    ub = float(opt)
    best_val = None
    best_pi = pi[:]
    lam = 2.0
    for t in range(LAGRANGIAN_ITERS):
        bound, deg = one_tree_value(n, dist, pi)
        if best_val is None or bound > best_val:
            best_val = bound
            best_pi = pi[:]
        g = [deg[v] - 2 for v in range(n)]
        gg = sum(x * x for x in g)
        if gg == 0:
            break  # 1-tree is a tour -> bound is optimal for this pi
        step = lam * (ub - bound) / gg
        pi = [pi[v] + step * g[v] for v in range(n)]
        if (t + 1) % 50 == 0:
            lam *= 0.5

    # exact rational re-evaluation at pi=0 and at the best pi found
    candidates = [
        [Fraction(0)] * n,
        [Fraction(x).limit_denominator(10**6) for x in best_pi],
    ]
    best_exact = None
    for p in candidates:
        b, _ = one_tree_value(n, dist, p)
        if best_exact is None or b > best_exact:
            best_exact = b
    return best_exact  # Fraction, <= LP value


# ---------------------------------------------------------------------------
# Metric construction: shortest-path metrics of the extremal class
# ---------------------------------------------------------------------------


def floyd_warshall(n, edges):
    """All-pairs shortest paths -> a metric (satisfies the triangle inequality)."""
    BIG = 1 << 60
    d = [[0 if i == j else BIG for j in range(n)] for i in range(n)]
    for u, v, w in edges:
        if w < d[u][v]:
            d[u][v] = w
            d[v][u] = w
    for k in range(n):
        dk = d[k]
        for i in range(n):
            dik = d[i][k]
            if dik >= BIG:
                continue
            di = d[i]
            for j in range(n):
                nd = dik + dk[j]
                if nd < di[j]:
                    di[j] = nd
    return d


def random_matching(n, forbidden, rng):
    """A random perfect matching avoiding `forbidden` edges, or None.

    Backtracking over n <= 11 vertices; partner order randomized by `rng`."""
    match = [-1] * n

    def backtrack():
        u = -1
        for x in range(n):
            if match[x] == -1:
                u = x
                break
        if u == -1:
            return True
        cands = [
            v
            for v in range(n)
            if v != u and match[v] == -1 and (min(u, v), max(u, v)) not in forbidden
        ]
        rng.shuffle(cands)
        for v in cands:
            match[u] = v
            match[v] = u
            if backtrack():
                return True
            match[u] = -1
            match[v] = -1
        return False

    if not backtrack():
        return None
    edges = set()
    for u in range(n):
        v = match[u]
        edges.add((min(u, v), max(u, v)))
    return edges


def edge_connectivity_at_least_3(n, adj):
    """Exact: is the graph 3-edge-connected? Global min cut over subsets S containing
    vertex 0 (every cut separates 0 from something). Trivial for n <= 11."""
    edges = list(adj)
    best = None
    for mask in range(1, 1 << n):
        if not (mask & 1):  # fix vertex 0 in S to enumerate each cut once
            continue
        if mask == (1 << n) - 1:  # S must be a proper subset
            continue
        cut = 0
        for u, v in edges:
            if ((mask >> u) & 1) != ((mask >> v) & 1):
                cut += 1
        if best is None or cut < best:
            best = cut
            if best < 3:
                return False
    return best is not None and best >= 3


def gen_structured(n, rng):
    """Unit-length shortest-path metric edges of a cubic 3-edge-connected graph, or None.

    2-factor = a random Hamiltonian cycle (x=1/2); perfect matching = random edges
    avoiding the cycle (x=1). Union is cubic and bridgeless by construction; we then
    require exact 3-edge-connectivity."""
    if n % 2 != 0:
        return None  # no 3-regular graph on an odd number of vertices
    for _ in range(60):
        perm = list(range(n))
        rng.shuffle(perm)
        cyc = set()
        for i in range(n):
            a, b = perm[i], perm[(i + 1) % n]
            cyc.add((min(a, b), max(a, b)))
        matching = random_matching(n, cyc, rng)
        if matching is None:
            continue
        adj = cyc | matching
        if len(adj) != (3 * n) // 2:  # cubic <=> exactly 3n/2 edges
            continue
        if not edge_connectivity_at_least_3(n, adj):
            continue
        return [(u, v, 1) for (u, v) in adj]
    return None


def gen_random_metric(n, rng):
    """Shortest-path metric of a random weighted connected graph (perturbation fallback).

    A random Hamiltonian cycle guarantees connectivity; extra random edges add variety.
    Small integer weights keep distances integral and the DP fast."""
    perm = list(range(n))
    rng.shuffle(perm)
    used = set()
    edges = []
    for i in range(n):
        a, b = perm[i], perm[(i + 1) % n]
        used.add((min(a, b), max(a, b)))
        edges.append((a, b, rng.randint(1, 3)))
    extra = rng.randint(0, n)
    for _ in range(extra):
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        e = (min(u, v), max(u, v))
        if e in used:
            continue
        used.add(e)
        edges.append((u, v, rng.randint(1, 3)))
    return floyd_warshall(n, edges)


def candidate(n, seed, k):
    """The k-th candidate metric for (n, seed): (dist, kind). Deterministic.

    Even n uses the structured extremal class, except every 4th index which uses the
    random perturbation fallback for variety; odd n always uses the fallback."""
    rng = Random("%d:%d" % (seed, k))
    dist = None
    kind = None
    if n % 2 == 0 and (k % 4 != 3):
        edges = gen_structured(n, rng)
        if edges is not None:
            dist = floyd_warshall(n, edges)
            kind = "structured"
    if dist is None:
        dist = gen_random_metric(n, rng)
        kind = "random"
    return dist, kind


# ---------------------------------------------------------------------------
# Search
# ---------------------------------------------------------------------------


def evaluate(n, dist):
    """(gap, opt, bound) for one metric. gap = OPT/B upper-bounds the true gap."""
    opt = held_karp_opt(dist)
    bound = held_karp_lower_bound(n, dist, opt)
    if bound <= 0:
        return None
    return Fraction(opt) / bound, opt, bound


def run_search(n, budget, seed, cursor):
    """Scan candidates [cursor, cursor+budget); return best (by upper-bound gap)."""
    best = None  # dict of the winning candidate
    tried = 0
    for k in range(cursor, cursor + budget):
        dist, kind = candidate(n, seed, k)
        tried += 1
        res = evaluate(n, dist)
        if res is None:
            continue
        gap, opt, bound = res
        if best is None or gap > best["gap"]:
            best = {
                "gap": gap,
                "opt": opt,
                "bound": bound,
                "dist": dist,
                "k": k,
                "kind": kind,
            }
    return best, tried, cursor + budget


# ---------------------------------------------------------------------------
# Formatting
# ---------------------------------------------------------------------------


def frac_to_decimal_str(fr, places=40):
    with localcontext() as ctx:
        ctx.prec = places
        d = Decimal(fr.numerator) / Decimal(fr.denominator)
        s = format(d, "f")
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s


def gap_repr(fr):
    return {
        "fraction": "%d/%d" % (fr.numerator, fr.denominator),
        "decimal": frac_to_decimal_str(fr),
    }


# ---------------------------------------------------------------------------
# Driver entry point
# ---------------------------------------------------------------------------


def run_from_request(req):
    n = int(req["n"])
    if not (N_MIN <= n <= N_MAX):
        raise ValueError("n must be in [%d, %d]" % (N_MIN, N_MAX))
    budget = int(req.get("budget", 0))
    if budget < 0:
        raise ValueError("budget must be >= 0")
    seed = int(req.get("seed", 0))
    cursor = int(req.get("cursor", 0))
    if cursor < 0:
        raise ValueError("cursor must be >= 0")

    best, tried, next_cursor = run_search(n, budget, seed, cursor)

    if best is None:
        summary = "n=%d: no evaluable instance in [%d,%d); cursor->%d." % (
            n,
            cursor,
            next_cursor,
            next_cursor,
        )
        return {
            "n": n,
            "best_gap": None,
            "best_instance": {"dist": []},
            "instances_tried": tried,
            "next_cursor": next_cursor,
            "outcome": "progress",
            "summary": summary,
            "state_update": {
                "n": n,
                "cursor": next_cursor,
                "best_gap": None,
                "best_dist": [],
            },
        }

    gap = best["gap"]
    gr = gap_repr(gap)
    exceeds = gap > FOUR_THIRDS
    outcome = "candidate_solution" if exceeds else "progress"
    if exceeds:
        tail = (
            "FLAG: upper-bound gap exceeds 4/3 -- most likely a LOOSE 1-tree bound, "
            "NOT a confirmed record; needs exact-LP confirmation before any claim."
        )
    else:
        tail = "within the conjectured 4/3, as expected."
    summary = (
        "n=%d: best upper-bound gap %s=%s from %s instance k=%d "
        "(OPT=%s, HK-lower-bound=%s); %d tried, cursor->%d; %s"
        % (
            n,
            gr["fraction"],
            gr["decimal"],
            best["kind"],
            best["k"],
            best["opt"],
            best["bound"],
            tried,
            next_cursor,
            tail,
        )
    )

    return {
        "n": n,
        "best_gap": gr,
        "best_instance": {"dist": best["dist"]},
        "instances_tried": tried,
        "next_cursor": next_cursor,
        "outcome": outcome,
        "summary": summary,
        "state_update": {
            "n": n,
            "cursor": next_cursor,
            "best_gap": gr,
            "best_dist": best["dist"],
        },
    }


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------


def petersen_metric():
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
    ]
    return floyd_warshall(10, [(u, v, 1) for (u, v) in edges])


def cycle_metric(n):
    return floyd_warshall(n, [(i, (i + 1) % n, 1) for i in range(n)])


def brute_tsp(dist):
    from itertools import permutations

    n = len(dist)
    best = None
    for perm in permutations(range(1, n)):
        tour = (0,) + perm
        c = sum(dist[tour[i]][tour[i + 1]] for i in range(n - 1)) + dist[tour[-1]][0]
        if best is None or c < best:
            best = c
    return best


def selftest():
    failures = []

    def check(cond, msg):
        if not cond:
            failures.append(msg)

    # 1. Petersen metric: OPT=11, HK bound=10, gap=11/10 (canonical documented case).
    dp = petersen_metric()
    opt_p = held_karp_opt(dp)
    b_p = held_karp_lower_bound(10, dp, opt_p)
    check(opt_p == 11, "Petersen OPT expected 11, got %s" % opt_p)
    check(b_p == Fraction(10), "Petersen HK bound expected 10, got %s" % b_p)
    check(
        Fraction(opt_p) / b_p == Fraction(11, 10),
        "Petersen gap expected 11/10, got %s" % (Fraction(opt_p) / b_p),
    )

    # 2. C6 metric: tour around the cycle is optimal, HK tight, gap=1.
    d6 = cycle_metric(6)
    opt6 = held_karp_opt(d6)
    b6 = held_karp_lower_bound(6, d6, opt6)
    check(opt6 == 6, "C6 OPT expected 6, got %s" % opt6)
    check(b6 == Fraction(6), "C6 HK bound expected 6, got %s" % b6)
    check(Fraction(opt6) / b6 == Fraction(1), "C6 gap expected 1")

    # 3. Exact DP agrees with brute force on several small instances.
    for s in range(6):
        dist, _ = candidate(5, s, s)
        check(
            held_karp_opt(dist) == brute_tsp(dist),
            "DP != brute force on candidate(5,%d,%d)" % (s, s),
        )
    dist6, _ = candidate(6, 3, 1)
    check(
        held_karp_opt(dist6) == brute_tsp(dist6),
        "DP != brute force on candidate(6,3,1)",
    )

    # 4. Structured candidates are proper metrics (shortest-path of a connected graph).
    dstruct, kind = candidate(6, 1, 0)
    check(kind == "structured", "even-n index 0 should be structured, got %s" % kind)
    n = len(dstruct)
    metric_ok = all(dstruct[i][i] == 0 for i in range(n)) and all(
        dstruct[i][j] == dstruct[j][i] and dstruct[i][j] > 0
        for i in range(n)
        for j in range(n)
        if i != j
    )
    tri = all(
        dstruct[i][j] <= dstruct[i][k] + dstruct[k][j]
        for i in range(n)
        for j in range(n)
        for k in range(n)
    )
    check(metric_ok and tri, "structured candidate is not a valid metric")

    # 5. Determinism: same (n, seed, k) -> identical candidate.
    check(candidate(6, 42, 3) == candidate(6, 42, 3), "candidate not deterministic")
    check(candidate(7, 9, 2) == candidate(7, 9, 2), "odd-n candidate not deterministic")

    # 6. Resumability: split scans compose to the same best and cursor as one scan.
    full, tried_full, nc_full = run_search(6, 8, 42, 0)
    a, ta, nca = run_search(6, 4, 42, 0)
    b, tb, ncb = run_search(6, 4, 42, 4)
    split_best = a if a["gap"] >= b["gap"] else b
    check(full["gap"] == split_best["gap"], "resumable search best gap mismatch")
    check(full["dist"] == split_best["dist"], "resumable search best instance mismatch")
    check(
        nc_full == 8 and nca == 4 and ncb == 8 and tried_full == 8 and ta == 4 and tb == 4,
        "cursor/tried accounting mismatch",
    )

    # 7. Bound direction: gap = OPT/B upper-bounds the true gap, so B <= OPT always.
    check(b_p <= opt_p and b6 <= opt6, "lower bound exceeded OPT (impossible)")

    # 8. Decimal formatting.
    check(frac_to_decimal_str(Fraction(11, 10)) == "1.1", "decimal 11/10 != '1.1'")
    check(frac_to_decimal_str(Fraction(6, 6)) == "1", "decimal 1 != '1'")

    if failures:
        print("selftest: FAIL")
        for f in failures:
            print("  - " + f)
        return 1
    print("selftest: OK")
    return 0


def main(argv):
    if "--selftest" in argv:
        return selftest()
    req = json.load(sys.stdin)
    result = run_from_request(req)
    json.dump(result, sys.stdout)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
