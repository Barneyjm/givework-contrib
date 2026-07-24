#!/usr/bin/env python3
"""gap_harness.py -- integrality-gap harness for the 4/3 conjecture (metric TSP).

Reads one instance as JSON on stdin, writes one JSON object on stdout:

    python3 gap_harness.py < instance.json > result.json

For instances of at most 13 cities it computes:

  * ``opt``       -- the exact optimal tour length, by Held-Karp dynamic
                     programming over subsets (O(n^2 * 2^n));
  * ``held_karp`` -- a certified lower bound on the Held-Karp bound, i.e. on the
                     optimum of the subtour-elimination LP, from a deterministic
                     Lagrangian 1-tree ascent (Held & Karp, 1970/71).  No LP
                     solver is involved;
  * ``gap``       -- ``opt / held_karp``.

Direction of the bound (read this before making any gap claim)
--------------------------------------------------------------
For every choice of node potentials pi, the minimum-1-tree bound L(pi) satisfies

        L(pi)  <=  max_pi L(pi)  =  LP  <=  OPT

(the middle equality is the Held-Karp theorem: the Lagrangian dual of the 1-tree
relaxation is exactly the subtour LP).  The ascent stops after a fixed number of
iterations, so what is reported is L(pi*) for the best pi it found: a *lower*
bound on the LP value, not the LP value.  Consequently

        reported gap = OPT / L(pi*)  >=  OPT / LP = the true integrality gap.

So a reported gap <= 4/3 is a rigorous certificate that the instance obeys the
conjecture, while a reported gap > 4/3 certifies *nothing* -- it may only mean
the ascent has not converged.  Such an instance must be re-checked with an exact
subtour-LP solve before any record claim is made.  This harness can refute a
claimed counterexample; it can never confirm one.

Arithmetic
----------
The ascent runs in floating point -- its only job is to *find* good potentials.
The bound finally reported is recomputed from those potentials in exact rational
arithmetic (fractions.Fraction) after snapping each potential to a multiple of
1/2**20.  ``held_karp`` is then rounded down to the nearest double and ``gap`` is
rounded up, so both stay on the safe side of the exact rationals, which are
echoed under ``diagnostics``.

If every entry of ``dist`` is an integer the whole computation -- OPT included --
is exact.  With float distances (always the case for ``points``, whose distances
are IEEE doubles) OPT is a floating-point sum and carries the usual rounding;
``diagnostics.exact_arithmetic`` says which regime you are in.

Standard library only.  Deterministic: same input bytes, same output bytes.  No
network access, no file writes.  Requires Python 3.9+ (math.nextafter).
"""

from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from itertools import permutations

# ---------------------------------------------------------------------------
# Tunables.  These are constants on purpose: the harness must produce the same
# number for the same instance today and in ten years.
# ---------------------------------------------------------------------------

MAX_N = 13  # hard cap on the exact DP: 2**12 masks x 12 x 12 transitions
MIN_N = 3  # a 1-tree (and a tour) needs at least three nodes to exist
ROOT = 0  # the distinguished node of the 1-tree; fixed, as in Held & Karp

ASCENT_ITERS = 2000  # fixed iteration count -- no convergence test, no randomness
ASCENT_PERIOD = 200  # halve the step multiplier every this many iterations
ASCENT_ALPHA0 = 2.0  # initial step multiplier of the Polyak subgradient rule

CERT_DENOM = 1 << 20  # potentials are snapped to multiples of 1/2**20 to certify
METRIC_TOL = 1e-9  # relative slack when checking symmetry / triangle inequality

VERSION = '1.0.0'

METHOD = (
    'held_karp = deterministic Lagrangian 1-tree ascent (Held & Karp 1970/71), root node 0, '
    '{iters} iterations, Polyak step t_k = alpha_k * (OPT - L(pi_k)) / ||deg - 2||^2 with '
    'alpha_0 = {alpha} halved every {period} iterations; the best potentials found are then '
    'snapped to multiples of 1/{denom} and the bound is re-evaluated in exact rational '
    'arithmetic. DIRECTION: the reported bound is a LOWER bound on the subtour-elimination LP '
    '(Held-Karp) optimum -- bound <= LP <= OPT -- because the ascent is truncated. Therefore '
    'gap = OPT / bound is an UPPER bound on the true integrality gap OPT/LP. A reported '
    'gap <= 4/3 rigorously certifies that the instance satisfies the conjecture; a reported '
    'gap > 4/3 does NOT certify a counterexample (the ascent may simply not have converged) '
    'and must be confirmed with an exact LP solve. opt = exact Held-Karp dynamic programming '
    'over subsets, so it is the true optimum, not a heuristic tour.'
).format(iters=ASCENT_ITERS, alpha=ASCENT_ALPHA0, period=ASCENT_PERIOD, denom=CERT_DENOM)


class HarnessError(Exception):
    """An error the contract knows how to report as {"error": ...}."""

    def __init__(self, code: str, detail: str):
        super().__init__(detail)
        self.code = code
        self.detail = detail


# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------


def _is_number(value) -> bool:
    # bool is a subclass of int; JSON true/false is not a distance.
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _matrix_from_dist(raw):
    if not isinstance(raw, list) or not raw:
        raise HarnessError('invalid_input', '"dist" must be a non-empty list of rows')
    n = len(raw)
    matrix = []
    for i, row in enumerate(raw):
        if not isinstance(row, list) or len(row) != n:
            raise HarnessError('invalid_input', f'"dist" row {i} is not a list of length {n}')
        for j, value in enumerate(row):
            if not _is_number(value):
                raise HarnessError('invalid_input', f'dist[{i}][{j}] is not a finite number')
        matrix.append(list(row))
    return matrix


def _matrix_from_points(raw):
    if not isinstance(raw, list) or not raw:
        raise HarnessError('invalid_input', '"points" must be a non-empty list of coordinates')
    dim = None
    points = []
    for i, point in enumerate(raw):
        if not isinstance(point, list) or not point:
            raise HarnessError('invalid_input', f'points[{i}] is not a non-empty coordinate list')
        if dim is None:
            dim = len(point)
        elif len(point) != dim:
            raise HarnessError(
                'invalid_input', f'points[{i}] has dimension {len(point)}, expected {dim}'
            )
        for k, coord in enumerate(point):
            if not _is_number(coord):
                raise HarnessError('invalid_input', f'points[{i}][{k}] is not a finite number')
        points.append([float(c) for c in point])
    n = len(points)
    matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = math.dist(points[i], points[j])
            matrix[i][j] = d
            matrix[j][i] = d
    return matrix


def build_distance_matrix(payload):
    """Return (dist, source) where source is 'dist' or 'points'."""
    if not isinstance(payload, dict):
        raise HarnessError('invalid_input', 'top-level JSON value must be an object')
    has_dist = 'dist' in payload
    has_points = 'points' in payload
    if has_dist == has_points:
        raise HarnessError('invalid_input', 'exactly one of "dist" or "points" must be given')
    if has_points:
        return _matrix_from_points(payload['points']), 'points'
    return _matrix_from_dist(payload['dist']), 'dist'


def validate_metric(dist):
    """Check zero diagonal, nonnegativity, symmetry and the triangle inequality.

    Comparisons carry a relative slack of METRIC_TOL so that distances produced
    by floating-point arithmetic (Euclidean ones, notably) are not rejected for
    rounding in the last bits.  Integer inputs are effectively checked exactly,
    since the slack is far below one unit.
    """
    n = len(dist)
    scale = max(abs(v) for row in dist for v in row)
    tol = METRIC_TOL * max(1.0, scale)

    for i in range(n):
        if abs(dist[i][i]) > tol:
            raise HarnessError('not_metric', f'dist[{i}][{i}] = {dist[i][i]} is not zero')
        for j in range(n):
            if dist[i][j] < -tol:
                raise HarnessError('not_metric', f'dist[{i}][{j}] = {dist[i][j]} is negative')
            if abs(dist[i][j] - dist[j][i]) > tol:
                raise HarnessError(
                    'not_metric',
                    f'asymmetric: dist[{i}][{j}] = {dist[i][j]} != dist[{j}][{i}] = {dist[j][i]}',
                )
    for i in range(n):
        for j in range(n):
            if j == i:
                continue
            for k in range(n):
                if k == i or k == j:
                    continue
                if dist[i][k] > dist[i][j] + dist[j][k] + tol:
                    raise HarnessError(
                        'not_metric',
                        f'triangle inequality fails: dist[{i}][{k}] = {dist[i][k]} > '
                        f'dist[{i}][{j}] + dist[{j}][{k}] = {dist[i][j] + dist[j][k]}',
                    )


# ---------------------------------------------------------------------------
# Exact optimum: Held-Karp dynamic programming over subsets
# ---------------------------------------------------------------------------


def held_karp_exact(dist):
    """Exact optimal tour by dynamic programming.  O(n^2 * 2^n) time and space.

    City 0 is pinned as the start of the tour, which is free: a tour is a cycle,
    so some rotation of it starts at 0.  ``dp[mask][j]`` is the cheapest path
    that starts at city 0, visits exactly the cities of ``mask`` (a subset of
    1..n-1, bit j standing for city j+1) and ends at city ``j+1``.

    Returns (opt, tour), with ``tour`` a list of city indices starting at 0 and
    *not* repeating it at the end: [0, 2, 1] denotes the cycle 0 -> 2 -> 1 -> 0.
    """
    n = len(dist)
    m = n - 1
    size = 1 << m
    inf = float('inf')

    dp = [[inf] * m for _ in range(size)]
    parent = [[-1] * m for _ in range(size)]
    for j in range(m):
        dp[1 << j][j] = dist[0][j + 1]

    # Masks are visited in increasing order and a transition only ever sets an
    # additional bit, so dp[mask] is final by the time the loop reaches it.
    for mask in range(size):
        row = dp[mask]
        for j in range(m):
            if not (mask >> j) & 1:
                continue
            cur = row[j]
            if cur == inf:
                continue
            from_j = dist[j + 1]
            for k in range(m):
                if (mask >> k) & 1:
                    continue
                nxt = mask | (1 << k)
                cand = cur + from_j[k + 1]
                if cand < dp[nxt][k]:
                    dp[nxt][k] = cand
                    parent[nxt][k] = j

    full = size - 1
    opt = inf
    last = -1
    for j in range(m):
        cand = dp[full][j] + dist[j + 1][0]
        if cand < opt:  # strict: ties resolve to the smallest index, deterministically
            opt = cand
            last = j

    tour = []
    mask, j = full, last
    while j != -1:
        tour.append(j + 1)
        prev = parent[mask][j]
        mask ^= 1 << j
        j = prev
    tour.append(0)
    tour.reverse()

    # Defensive: the reconstructed cycle must cost what the DP said it does.
    walked = 0
    for idx in range(n):
        walked += dist[tour[idx]][tour[(idx + 1) % n]]
    if abs(float(walked) - float(opt)) > 1e-9 * max(1.0, abs(float(opt))):
        raise HarnessError(
            'internal_error', f'tour reconstruction cost {walked} != dp optimum {opt}'
        )
    return opt, tour


def brute_force_opt(dist):
    """Reference optimum by enumerating permutations.  Used only by --selftest."""
    n = len(dist)
    best = None
    for perm in permutations(range(1, n)):
        cycle = (0,) + perm
        total = 0
        for idx in range(n):
            total += dist[cycle[idx]][cycle[(idx + 1) % n]]
        if best is None or total < best:
            best = total
    return best


# ---------------------------------------------------------------------------
# Minimum 1-tree and the Lagrangian bound
# ---------------------------------------------------------------------------


def min_one_tree(dist, pi):
    """Minimum 1-tree for the modified costs c'_uv = c_uv + pi_u + pi_v.

    A 1-tree rooted at ROOT is a spanning tree of the other nodes plus the two
    cheapest edges at ROOT.  Every Hamiltonian cycle is such a 1-tree, so the
    minimum 1-tree cost lower-bounds the optimal tour cost in modified costs.

    Works for any numeric type supporting +, * and < -- it is called with floats
    during the ascent and with Fractions for certification.

    Returns (cost, degrees): ``cost`` in modified costs, ``degrees`` the degree
    of every node in the chosen 1-tree.
    """
    n = len(dist)

    def cmod(u, v):
        return dist[u][v] + pi[u] + pi[v]

    others = [v for v in range(n) if v != ROOT]
    degrees = [0] * n
    total = 0

    # Prim's algorithm on the nodes other than ROOT; O(n^2), no heap.
    start = others[0]
    best_cost = {v: cmod(start, v) for v in others[1:]}
    best_from = {v: start for v in others[1:]}
    remaining = set(others[1:])
    while remaining:
        # Tie-break on the node index, so the tree depends on the costs alone
        # and not on set iteration order.
        v = min(remaining, key=lambda u: (best_cost[u], u))
        remaining.discard(v)
        total += best_cost[v]
        degrees[best_from[v]] += 1
        degrees[v] += 1
        for w in remaining:
            c = cmod(v, w)
            if c < best_cost[w]:
                best_cost[w] = c
                best_from[w] = v

    # The two cheapest edges at ROOT close the 1-tree.
    ranked = sorted(others, key=lambda v: (cmod(ROOT, v), v))
    for v in ranked[:2]:
        total += cmod(ROOT, v)
        degrees[ROOT] += 1
        degrees[v] += 1

    return total, degrees


def one_tree_bound(dist, pi):
    """L(pi) = (min 1-tree cost in modified costs) - 2 * sum(pi), and its degrees.

    Every tour has degree 2 everywhere, so its modified cost exceeds its true
    cost by exactly 2 * sum(pi); subtracting that keeps L(pi) <= OPT.
    """
    cost, degrees = min_one_tree(dist, pi)
    return cost - 2 * sum(pi), degrees


def lagrangian_ascent(dist, upper_bound):
    """Deterministic subgradient ascent on L(pi).

    Returns (best_pi, best_value, iterations_run, stop_reason).

    Step rule (Polyak, as in Held & Karp 1971): with g = deg - 2, a subgradient
    of L at pi,

        t_k    = alpha_k * (UB - L(pi_k)) / ||g||^2
        pi_k+1 = pi_k + t_k * g

    UB is the exact optimum, which the caller already knows; alpha_0 = 2 is
    halved every ASCENT_PERIOD iterations.  There is no randomness and no
    adaptive convergence test -- the loop runs a fixed number of iterations, and
    the two early exits only trigger when the bound provably cannot improve.

    Note that the step rule can only affect how *tight* the result is, never
    whether it is valid: L(pi_k) is a lower bound on OPT for every pi_k.
    """
    n = len(dist)
    fdist = [[float(x) for x in row] for row in dist]

    pi = [0.0] * n
    best_pi = pi[:]
    best_value = -math.inf
    alpha = ASCENT_ALPHA0
    reason = 'iteration_limit'
    iterations = 0

    for it in range(ASCENT_ITERS):
        iterations = it + 1
        value, degrees = one_tree_bound(fdist, pi)
        if value > best_value:
            best_value = value
            best_pi = pi[:]

        g = [degrees[v] - 2 for v in range(n)]
        norm2 = sum(x * x for x in g)
        if norm2 == 0:
            # Every degree is 2: the 1-tree *is* a tour, so L(pi) = OPT and the
            # subtour LP is integral on this instance.  Nothing left to gain.
            reason = 'one_tree_is_a_tour'
            break
        slack = upper_bound - value
        if slack <= 0.0:
            # The bound already meets OPT, so it also meets LP.  Done.
            reason = 'bound_met_upper_bound'
            break

        step = alpha * slack / norm2
        pi = [pi[v] + step * g[v] for v in range(n)]
        if (it + 1) % ASCENT_PERIOD == 0:
            alpha *= 0.5

    return best_pi, best_value, iterations, reason


# ---------------------------------------------------------------------------
# Exact certification of the bound
# ---------------------------------------------------------------------------


def certify_bound(dist_q, pi_float):
    """Re-evaluate L(pi) in exact rational arithmetic.

    The float potentials are snapped to multiples of 1/CERT_DENOM first, so the
    rationals stay small.  Snapping perturbs the bound negligibly and cannot
    invalidate it: L(pi) is a valid lower bound for *every* pi.
    """
    pi_q = [Fraction(round(p * CERT_DENOM), CERT_DENOM) for p in pi_float]
    value, _ = one_tree_bound(dist_q, pi_q)
    return value, pi_q


def float_floor(q: Fraction) -> float:
    """Largest double <= q."""
    f = float(q)
    if Fraction(f) > q:
        f = math.nextafter(f, -math.inf)
    return f


def float_ceil(q: Fraction) -> float:
    """Smallest double >= q."""
    f = float(q)
    if Fraction(f) < q:
        f = math.nextafter(f, math.inf)
    return f


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def solve(payload):
    """Full pipeline for one instance.  Raises HarnessError on contract errors."""
    dist, source = build_distance_matrix(payload)
    n = len(dist)
    if n > MAX_N:
        raise HarnessError('too_large', f'n = {n} exceeds the exact-DP cap of {MAX_N}')
    if n < MIN_N:
        raise HarnessError('invalid_input', f'n = {n} is below the minimum of {MIN_N}')
    validate_metric(dist)

    exact_arithmetic = all(isinstance(v, int) for row in dist for v in row)

    opt, tour = held_karp_exact(dist)
    best_pi, ascent_value, iterations, reason = lagrangian_ascent(dist, float(opt))

    # Fraction() is exact for both ints and IEEE doubles, so this conversion
    # loses nothing and the bound below is a theorem about the actual data.
    dist_q = [[Fraction(v) for v in row] for row in dist]
    bound_best, pi_q = certify_bound(dist_q, best_pi)
    bound_zero, _ = certify_bound(dist_q, [0.0] * n)  # pi = 0 is free and sometimes wins
    bound_q = bound_best if bound_best >= bound_zero else bound_zero

    opt_q = Fraction(opt)
    clamped = False
    if bound_q > opt_q:
        # Impossible with exact data; reachable only when opt is a rounded
        # floating-point sum.  Clamp rather than report a bound above opt.
        bound_q = opt_q
        clamped = True

    gap_q = opt_q / bound_q if bound_q > 0 else None

    return {
        'n': n,
        'held_karp': float_floor(bound_q),  # rounded down: still a valid lower bound
        'opt': float(opt),
        'gap': float_ceil(gap_q) if gap_q is not None else None,  # rounded up: still an upper bound
        'tour': tour,
        'method': METHOD,
        'diagnostics': {
            'version': VERSION,
            'input': source,
            'exact_arithmetic': exact_arithmetic,
            'held_karp_rational': str(bound_q),
            'opt_rational': str(opt_q),
            'gap_rational': str(gap_q) if gap_q is not None else None,
            'ascent_iterations': iterations,
            'ascent_stop_reason': reason,
            'ascent_float_value': ascent_value,
            'certified_potentials': [str(p) for p in pi_q],
            'bound_clamped_to_opt': clamped,
            'one_tree_root': ROOT,
        },
    }


def run(text: str):
    """Parse, solve, and return the result object.  Never raises HarnessError."""
    try:
        payload = json.loads(text)
    except ValueError as exc:
        return {'error': 'invalid_input', 'detail': f'stdin is not valid JSON: {exc}'}
    try:
        return solve(payload)
    except HarnessError as exc:
        return {'error': exc.code, 'detail': exc.detail}


# ---------------------------------------------------------------------------
# Fixtures and self-test
# ---------------------------------------------------------------------------


def _unit_triangle():
    return {'dist': [[0, 1, 1], [1, 0, 1], [1, 1, 0]]}


def _star_metric():
    """Shortest-path metric of the star K_{1,3}: centre 0, three unit-length legs."""
    return {'dist': [[0, 1, 1, 1], [1, 0, 2, 2], [1, 2, 0, 2], [1, 2, 2, 0]]}


def _cycle_metric(n):
    """Shortest-path metric of the n-cycle C_n."""
    return {'dist': [[min((i - j) % n, (j - i) % n) for j in range(n)] for i in range(n)]}


def _petersen_metric():
    """Shortest-path metric of the Petersen graph.

    Vertices 0..4 are the outer 5-cycle, 5..9 the inner pentagram, i -- i+5 the
    spokes.  The graph is cubic, bridgeless and non-Hamiltonian, so OPT = 11
    while the subtour LP equals 10 (x = 2/3 on all 15 edges is feasible and
    costs 10; all distances are at least 1 and the degrees sum to 20, so no
    feasible point costs less).  The true integrality gap is exactly 11/10.
    """
    n = 10
    edges = set()
    for i in range(5):
        edges.add((i, (i + 1) % 5))
        edges.add((i, i + 5))
        edges.add((i + 5, (i + 2) % 5 + 5))
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = [[0] * n for _ in range(n)]
    for src in range(n):  # BFS; unit edge weights
        seen = {src}
        frontier = [src]
        depth = 0
        while frontier:
            depth += 1
            nxt = []
            for u in frontier:
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w)
                        dist[src][w] = depth
                        nxt.append(w)
            frontier = nxt
    return {'dist': dist}


def _selftest():
    failures = []

    def check(name, condition, detail=''):
        status = 'ok  ' if condition else 'FAIL'
        print(f'[{status}] {name}{(" -- " + detail) if detail else ""}')
        if not condition:
            failures.append(name)

    def close(a, b, tol=1e-9):
        return a is not None and b is not None and abs(a - b) <= tol * max(1.0, abs(b))

    # Example 1: unit triangle.  The pi = 0 minimum 1-tree is the triangle
    # itself, so LP = OPT = 3 and the ascent stops on its first iteration.
    r1 = run(json.dumps(_unit_triangle()))
    check('unit triangle: n = 3', r1.get('n') == 3)
    check('unit triangle: opt = 3', close(r1.get('opt'), 3.0), str(r1.get('opt')))
    check('unit triangle: bound = 3', close(r1.get('held_karp'), 3.0), str(r1.get('held_karp')))
    check('unit triangle: gap = 1', close(r1.get('gap'), 1.0), str(r1.get('gap')))
    check('unit triangle: tour covers every city', sorted(r1.get('tour', [])) == [0, 1, 2])
    check(
        'unit triangle: stops on the tour test',
        r1['diagnostics']['ascent_stop_reason'] == 'one_tree_is_a_tour',
    )

    # Example 2: shortest-path metric of C6.  The cycle is optimal, and the
    # pi = 0 minimum 1-tree is that cycle, so the bound is exactly 6.
    r2 = run(json.dumps(_cycle_metric(6)))
    check('C6 metric: opt = 6', close(r2.get('opt'), 6.0), str(r2.get('opt')))
    check('C6 metric: bound = 6', close(r2.get('held_karp'), 6.0), str(r2.get('held_karp')))
    check('C6 metric: gap = 1', close(r2.get('gap'), 1.0), str(r2.get('gap')))
    check('C6 metric: tour covers every city', sorted(r2.get('tour', [])) == [0, 1, 2, 3, 4, 5])
    check('C6 metric: exact arithmetic', r2['diagnostics']['exact_arithmetic'] is True)

    # Example 3: Petersen graph metric.  OPT = 11, LP = 10, true gap = 11/10 --
    # and the pi = 0 bound already attains 10, so the harness reports the true
    # gap here.  The ascent cannot terminate early: no lower bound on the LP can
    # reach OPT = 11, and no 1-tree can be a tour (the graph metric would then
    # give a tour of cost <= 10 < OPT).
    r3 = run(json.dumps(_petersen_metric()))
    check('Petersen: opt = 11', close(r3.get('opt'), 11.0), str(r3.get('opt')))
    check('Petersen: bound = 10', close(r3.get('held_karp'), 10.0), str(r3.get('held_karp')))
    check('Petersen: gap = 11/10', close(r3.get('gap'), 1.1), str(r3.get('gap')))
    check('Petersen: gap is exact', r3['diagnostics']['gap_rational'] == '11/10')
    check(
        'Petersen: ran the full ascent',
        r3['diagnostics']['ascent_iterations'] == ASCENT_ITERS
        and r3['diagnostics']['ascent_stop_reason'] == 'iteration_limit',
        str(r3['diagnostics']['ascent_iterations']),
    )

    # Example 4: star metric.  The pi = 0 bound already equals OPT = 6 even
    # though the 1-tree is not a tour, which exercises the other early exit.
    r5 = run(json.dumps(_star_metric()))
    check('star K13: opt = 6', close(r5.get('opt'), 6.0), str(r5.get('opt')))
    check('star K13: bound = 6', close(r5.get('held_karp'), 6.0), str(r5.get('held_karp')))
    check('star K13: gap = 1', close(r5.get('gap'), 1.0), str(r5.get('gap')))
    check(
        'star K13: stops on meeting the upper bound',
        r5['diagnostics']['ascent_stop_reason'] == 'bound_met_upper_bound',
        str(r5['diagnostics']['ascent_stop_reason']),
    )

    # Euclidean input: the unit square.  OPT = 4 and the pi = 0 1-tree is the
    # perimeter, so the bound is exactly 4.
    r4 = run(json.dumps({'points': [[0, 0], [1, 0], [1, 1], [0, 1]]}))
    check('unit square: opt = 4', close(r4.get('opt'), 4.0), str(r4.get('opt')))
    check('unit square: bound = 4', close(r4.get('held_karp'), 4.0), str(r4.get('held_karp')))
    check('unit square: gap = 1', close(r4.get('gap'), 1.0), str(r4.get('gap')))
    check('unit square: input echoed', r4['diagnostics']['input'] == 'points')
    check('unit square: not flagged as exact', r4['diagnostics']['exact_arithmetic'] is False)

    # The DP optimum must agree with brute-force enumeration on pseudo-random
    # metrics.  A tiny explicit LCG keeps the fixtures reproducible without
    # importing anything, and the shortest-path closure makes each one metric.
    #
    # Only invariants that hold by construction are asserted here:
    #   * bound <= opt, since L(pi) <= OPT for every pi;
    #   * gap <= 2, since L(0) >= MST and OPT <= 2 * MST (the double-tree bound).
    # How close the truncated ascent gets to the LP value is instance-dependent
    # and is printed for information rather than asserted -- a loose bound is a
    # documented limitation of the method, not a defect of the harness.
    seed = 20240711
    for trial in range(6):
        n = 5 + trial % 4  # 5..8
        raw = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                seed = (1103515245 * seed + 12345) % (1 << 31)
                w = 1 + seed % 20
                raw[i][j] = w
                raw[j][i] = w
        for k in range(n):  # Floyd-Warshall closure -> guaranteed metric
            for i in range(n):
                for j in range(n):
                    if raw[i][k] + raw[k][j] < raw[i][j]:
                        raw[i][j] = raw[i][k] + raw[k][j]
        res = run(json.dumps({'dist': raw}))
        label = f'random metric #{trial} (n={n})'
        if 'error' in res:
            check(f'{label}: solved', False, str(res.get('detail')))
            continue
        ref = brute_force_opt(raw)
        check(
            f'{label}: DP opt = brute force',
            close(res.get('opt'), float(ref)),
            f'{res.get("opt")} vs {ref}',
        )
        check(f'{label}: bound <= opt', res['held_karp'] <= res['opt'] + 1e-9)
        check(f'{label}: gap in [1, 2]', 1.0 - 1e-9 <= res['gap'] <= 2.0 + 1e-9, str(res['gap']))
        print(
            f'       {label}: opt = {res["opt"]}, bound = {res["held_karp"]}, '
            f'gap <= {res["gap"]} (informational)'
        )

    # Error paths.
    e1 = run(json.dumps({'dist': [[0] * 14 for _ in range(14)]}))
    check('n = 14 -> too_large', e1.get('error') == 'too_large')
    e2 = run(json.dumps({'dist': [[0, 1, 9], [1, 0, 1], [9, 1, 0]]}))
    check('triangle violation -> not_metric', e2.get('error') == 'not_metric', str(e2.get('detail')))
    e3 = run(json.dumps({'dist': [[0, 2, 1], [1, 0, 1], [1, 1, 0]]}))
    check('asymmetry -> not_metric', e3.get('error') == 'not_metric', str(e3.get('detail')))
    e4 = run(json.dumps({'dist': [[0, -1, 1], [-1, 0, 1], [1, 1, 0]]}))
    check('negative entry -> not_metric', e4.get('error') == 'not_metric', str(e4.get('detail')))
    e5 = run(json.dumps({'dist': [[1, 1, 1], [1, 0, 1], [1, 1, 0]]}))
    check('nonzero diagonal -> not_metric', e5.get('error') == 'not_metric', str(e5.get('detail')))
    e6 = run('{not json')
    check('malformed JSON -> invalid_input', e6.get('error') == 'invalid_input')
    e7 = run(json.dumps({'dist': [[0, 1], [1, 0]]}))
    check('n = 2 -> invalid_input', e7.get('error') == 'invalid_input')
    e8 = run(json.dumps({'dist': [[0, 1, 1], [1, 0, 1], [1, 1, 0]], 'points': [[0, 0]]}))
    check('both dist and points -> invalid_input', e8.get('error') == 'invalid_input')
    e9 = run(json.dumps({'dist': [[0, 1, 1], [1, 0], [1, 1, 0]]}))
    check('ragged matrix -> invalid_input', e9.get('error') == 'invalid_input')
    e10 = run(json.dumps({'points': [[0, 0], [1, 0], [1, 1, 1]]}))
    check('mixed dimensions -> invalid_input', e10.get('error') == 'invalid_input')

    # Determinism: byte-identical output on a repeated run.
    payload = json.dumps(_petersen_metric())
    check(
        'deterministic output',
        json.dumps(run(payload), sort_keys=True) == json.dumps(run(payload), sort_keys=True),
    )

    print()
    if failures:
        print(f'SELFTEST FAILED: {len(failures)} check(s): {", ".join(failures)}')
        return 1
    print('SELFTEST PASSED')
    return 0


def main(argv):
    if len(argv) > 1:
        if argv[1] == '--selftest' and len(argv) == 2:
            return _selftest()
        sys.stderr.write(f'usage: {argv[0]} [--selftest]   (instance JSON on stdin)\n')
        return 2
    result = run(sys.stdin.read())
    json.dump(result, sys.stdout, indent=2, sort_keys=False)
    sys.stdout.write('\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
