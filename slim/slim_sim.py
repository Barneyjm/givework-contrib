#!/usr/bin/env python3
"""
slim_sim.py -- Slimness simulation for geodesic triangles in G(n, c/n).

Measures slim(Delta) for random geodesic triangles in the giant component
of Erdos-Renyi G(n, c/n) and compares against the theoretical scale
delta_n = floor((0.5 * ln n - 9 * ln ln n) / ln c) - M.

Requires Python 3.8+ (uses math.isqrt for exact integer square root).

Usage:
  python slim_sim.py [options]

Options:
  --n INT          graph size (default: 1000)
  --c FLOAT        c in G(n, c/n) (default: 4.0)
  --triangles INT  triangles to sample (default: 100)
  --M INT          offset for delta_n (default: 0)
  --seed INT       random seed (default: 42)
  --output FILE    write JSON to FILE (default: stdout)
  --batch          run n in {100,500,1000,5000,10000}, c in {2,4}
  --table-only     print delta_n table and exit
"""

import argparse
import json
import math
import random
import sys
from collections import deque


def generate_gnp(n, c, rng):
    """Generate G(n, c/n) adjacency list via geometric-skip sampling.

    Enumerates all n*(n-1)/2 potential edges in order (0,1),(0,2),...
    and uses geometric distribution to skip non-edges. O(n + m) time.
    """
    p = c / n
    adj = [[] for _ in range(n)]
    if p <= 0:
        return adj
    if p >= 1:
        for i in range(n):
            for k in range(i + 1, n):
                adj[i].append(k)
                adj[k].append(i)
        return adj

    log_1mp = math.log1p(-p)  # log(1-p), numerically stable for small p
    max_j = n * (n - 1) // 2

    j = -1
    while True:
        u = rng.random()
        if u == 0.0:
            break
        j += int(math.log(u) / log_1mp) + 1
        if j >= max_j:
            break
        row, col = _j_to_pair(j, n)
        if col >= n:
            break
        adj[row].append(col)
        adj[col].append(row)

    return adj


def _j_to_pair(j, n):
    """Convert linear upper-triangular index j to (row, col), 0 <= row < col < n.

    Edges ordered: (0,1),(0,2),...,(0,n-1),(1,2),...,(n-2,n-1).
    Cumulative count before row i: C(i) = i*(2n-1-i)//2.
    Quadratic formula: row = floor(((2n-1) - sqrt((2n-1)^2 - 8j)) / 2).
    Uses math.isqrt for exact integer arithmetic, no floating-point error.
    """
    disc = (2 * n - 1) ** 2 - 8 * j
    if disc < 0:
        return (n, n)
    row = ((2 * n - 1) - math.isqrt(disc)) // 2
    # Cumulative count for current row
    ci = row * (2 * n - 1 - row) // 2
    # Adjust downward if overshoot (floating-point rounding in isqrt)
    while ci > j and row > 0:
        row -= 1
        ci = row * (2 * n - 1 - row) // 2
    # Adjust upward if undershoot
    next_ci = (row + 1) * (2 * n - 2 - row) // 2
    while next_ci <= j and row + 1 < n:
        row += 1
        ci = next_ci
        next_ci = (row + 1) * (2 * n - 2 - row) // 2
    col = j - ci + row + 1
    return (row, col)


def find_giant_component(adj, n):
    """Find the largest connected component by BFS. Returns list of node ids."""
    visited = [False] * n
    best = []
    for start in range(n):
        if visited[start]:
            continue
        comp = []
        q = deque([start])
        visited[start] = True
        while q:
            v = q.popleft()
            comp.append(v)
            for u in adj[v]:
                if not visited[u]:
                    visited[u] = True
                    q.append(u)
        if len(comp) > len(best):
            best = comp
    return best


def bfs_dist(adj, source, n):
    """BFS from source. Returns dist array of length n; -1 = unreachable."""
    dist = [-1] * n
    dist[source] = 0
    q = deque([source])
    while q:
        v = q.popleft()
        for u in adj[v]:
            if dist[u] < 0:
                dist[u] = dist[v] + 1
                q.append(u)
    return dist


def multi_bfs(adj, sources, n):
    """Multi-source BFS. Returns dist array; -1 = unreachable."""
    dist = [-1] * n
    q = deque()
    for s in sources:
        if dist[s] < 0:
            dist[s] = 0
            q.append(s)
    while q:
        v = q.popleft()
        for u in adj[v]:
            if dist[u] < 0:
                dist[u] = dist[v] + 1
                q.append(u)
    return dist


def sample_geodesic(adj, s, t, dist_s, dist_t, rng):
    """Sample a uniformly random shortest s-t path.

    At step d from s, picks uniformly among neighbors y of current node x
    with dist_s[y] = d+1 and dist_t[y] = dist_s[t] - d - 1.
    Returns path as list of nodes, or None if path cannot be completed.
    """
    d_st = dist_s[t]
    if d_st < 0:
        return None
    path = [s]
    cur = s
    for d in range(d_st):
        remaining = d_st - d - 1
        cands = [
            u for u in adj[cur]
            if dist_s[u] == d + 1 and dist_t[u] == remaining
        ]
        if not cands:
            return None
        cur = rng.choice(cands)
        path.append(cur)
    return path


def triangle_slimness(adj, u, v, w, n, rng):
    """Measure slimness of a random geodesic triangle with vertices u, v, w.

    Algorithm:
    1. BFS from each vertex to get distances du, dv, dw.
    2. Sample random geodesics path_uv, path_uw, path_vw.
    3. Multi-source BFS from each path to get distances to each side.
    4. slimness = max over three sides of max-over-path of min-dist-to-other-two-sides.

    Returns (slimness_int, (len_uv, len_uw, len_vw)) or (None, None) on failure.
    """
    du = bfs_dist(adj, u, n)
    dv = bfs_dist(adj, v, n)
    dw = bfs_dist(adj, w, n)

    if du[v] < 0 or du[w] < 0 or dv[w] < 0:
        return None, None

    puv = sample_geodesic(adj, u, v, du, dv, rng)
    puw = sample_geodesic(adj, u, w, du, dw, rng)
    pvw = sample_geodesic(adj, v, w, dv, dw, rng)

    if puv is None or puw is None or pvw is None:
        return None, None

    d_uv = multi_bfs(adj, puv, n)
    d_uw = multi_bfs(adj, puw, n)
    d_vw = multi_bfs(adj, pvw, n)

    INF = n + 1

    def side_slim(path, da, db):
        result = 0
        for node in path:
            a = da[node] if da[node] >= 0 else INF
            b = db[node] if db[node] >= 0 else INF
            result = max(result, min(a, b))
        return result

    slim = max(
        side_slim(puv, d_uw, d_vw),
        side_slim(puw, d_uv, d_vw),
        side_slim(pvw, d_uv, d_uw),
    )
    return slim, (du[v], du[w], dv[w])


def compute_delta_n(n, c, M=0):
    """delta_n = floor((0.5 * ln n - 9 * ln ln n) / ln c) - M."""
    if n <= math.e or c <= 1:
        return None
    ln_n = math.log(n)
    if ln_n <= 1:
        return None
    ln_ln_n = math.log(ln_n)
    return math.floor((0.5 * ln_n - 9.0 * ln_ln_n) / math.log(c)) - M


def run_one(n, c, num_tri, M, seed):
    """Simulate one (n, c) instance. Returns results dict."""
    rng = random.Random(seed)
    print(f"  Generating G({n}, {c}/{n})...", file=sys.stderr)
    adj = generate_gnp(n, c, rng)

    print(f"  Finding giant component...", file=sys.stderr)
    giant = find_giant_component(adj, n)
    gs = len(giant)

    dn = compute_delta_n(n, c, M)
    print(f"  delta_n={dn}, giant={gs}/{n}={gs/n:.3f}", file=sys.stderr)
    print(f"  Sampling {num_tri} triangles...", file=sys.stderr)

    slims = []
    attempts = 0
    max_att = num_tri * 20
    while len(slims) < num_tri and attempts < max_att:
        attempts += 1
        if gs < 3:
            break
        u, v, w = rng.sample(giant, 3)
        s, _ = triangle_slimness(adj, u, v, w, n, rng)
        if s is not None:
            slims.append(s)

    if not slims:
        return {"n": n, "c": c, "M": M, "error": "no valid triangles sampled"}

    total = len(slims)
    mean = sum(slims) / total
    var = sum((x - mean) ** 2 for x in slims) / total

    hist = {}
    for s in slims:
        hist[s] = hist.get(s, 0) + 1
    slim_max = max(slims)

    p_gt = {str(k): round(sum(1 for s in slims if s > k) / total, 4)
            for k in range(slim_max + 2)}

    p_gt_dn = (round(sum(1 for s in slims if s > dn) / total, 4)
               if dn is not None else None)

    note = ""
    if dn is not None and dn < 0:
        note = (f"delta_n={dn}<0, so P(slim>delta_n)=1 trivially: "
                f"slimness is always >=0 and always exceeds this threshold")

    return {
        "n": n, "c": c, "M": M, "seed": seed,
        "delta_n": dn,
        "giant_size": gs,
        "giant_fraction": round(gs / n, 4),
        "num_triangles_sampled": total,
        "num_attempts": attempts,
        "slim_mean": round(mean, 4),
        "slim_std": round(var ** 0.5, 4),
        "slim_min": min(slims),
        "slim_max": slim_max,
        "slim_histogram": {str(k): v for k, v in sorted(hist.items())},
        "P_slim_gt_k": p_gt,
        "P_slim_gt_delta_n": p_gt_dn,
        "note": note,
    }


def make_dn_table(n_vals, c_vals, M=0):
    """Tabulate delta_n for selected n and c values."""
    rows = []
    for n in n_vals:
        for c in c_vals:
            dn = compute_delta_n(n, c, M)
            half_ln = 0.5 * math.log(n) if n > 1 else None
            nine_lln = 9 * math.log(math.log(n)) if n > math.e else None
            rows.append({
                "n": n,
                "c": c,
                "M": M,
                "delta_n": dn,
                "half_ln_n": round(half_ln, 4) if half_ln is not None else None,
                "nine_ln_ln_n": round(nine_lln, 4) if nine_lln is not None else None,
                "sign": ("negative" if dn is not None and dn < 0
                         else "nonneg" if dn is not None else "undef"),
            })
    return rows


def main():
    ap = argparse.ArgumentParser(
        description="Slimness simulation for geodesic triangles in G(n, c/n)")
    ap.add_argument("--n", type=int, default=1000,
                    help="graph size (default: 1000)")
    ap.add_argument("--c", type=float, default=4.0,
                    help="c in G(n, c/n) (default: 4.0)")
    ap.add_argument("--triangles", type=int, default=100,
                    help="triangles to sample (default: 100)")
    ap.add_argument("--M", type=int, default=0,
                    help="offset for delta_n (default: 0)")
    ap.add_argument("--seed", type=int, default=42,
                    help="random seed (default: 42)")
    ap.add_argument("--output", type=str, default=None,
                    help="output JSON file (default: stdout)")
    ap.add_argument("--batch", action="store_true",
                    help="run n in {100,500,1000,5000,10000}, c in {2,4}")
    ap.add_argument("--table-only", action="store_true",
                    help="print delta_n table and exit")
    args = ap.parse_args()

    table_ns = [10**3, 10**4, 10**5, 10**6, 10**8, 10**10,
                10**15, 10**20, 10**25, 10**30, 10**34, 10**40]
    table = make_dn_table(table_ns, [2, 4], M=args.M)

    if args.table_only:
        print(json.dumps({"delta_n_table": table}, indent=2))
        return

    if args.batch:
        batch_ns = [100, 500, 1000, 5000, 10000]
        batch_cs = [2.0, 4.0]
        results = []
        for n in batch_ns:
            for c in batch_cs:
                print(f"\nRunning n={n}, c={c}...", file=sys.stderr)
                results.append(run_one(n, c, args.triangles, args.M, args.seed))
        out = {"simulation_results": results, "delta_n_table": table}
    else:
        print(f"\nRunning n={args.n}, c={args.c}...", file=sys.stderr)
        result = run_one(args.n, args.c, args.triangles, args.M, args.seed)
        out = {"simulation_result": result, "delta_n_table": table}

    text = json.dumps(out, indent=2)
    if args.output:
        with open(args.output, "w") as f:
            f.write(text)
        print(f"Written to {args.output}", file=sys.stderr)
    else:
        print(text)


if __name__ == "__main__":
    main()
