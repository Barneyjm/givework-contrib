#!/usr/bin/env python3
"""
slim_sim.py -- G(n, c/n) geodesic triangle slimness simulation.

Platform delivers chunk input as a JSON object on stdin:
  {"n": 1000, "c": 2, "num_samples": 100, "M": 0, "seed": 42}
Falls back to argv flags (--n, --c, --num_samples, --M, --seed) when
stdin is empty or not valid JSON. Unknown stdin keys are ignored.
Emits a single JSON object on stdout.

Analytical note:
  delta_n = floor((ln(n)/2 - 9*ln(ln(n))) / ln(c)) - M
  is negative for all n <= 10^6:
    c=2, n=10^6: delta_n = -25
    c=4, n=10^6: delta_n = -13
  so P(slim > delta_n) = 1 trivially throughout the simulation range.
  The threshold n* where delta_n first reaches 0 is approx e^78.55 ~ 1.6e34.

Runtime note: each BFS is O(n + E) ~ O(c*n). Two BFS per sample.
For n=10^6 and 100 samples, expect ~5-30 seconds in CPython.
"""

import sys
import json
import math
import random
import argparse
import collections


def parse_input():
    """Read JSON from stdin if available; otherwise parse argv flags."""
    if not sys.stdin.isatty():
        try:
            raw = sys.stdin.read().strip()
            if raw:
                d = json.loads(raw)
                return (
                    int(d.get("n", 1000)),
                    float(d.get("c", 4.0)),
                    int(d.get("num_samples", 100)),
                    int(d.get("M", 0)),
                    int(d.get("seed", 42)),
                )
        except (json.JSONDecodeError, ValueError, TypeError):
            pass  # fall through to argv
    ap = argparse.ArgumentParser(description="Slim triangle slimness simulation")
    ap.add_argument("--n", type=int, default=1000, help="Number of vertices")
    ap.add_argument("--c", type=float, default=4.0, help="Edge density c (p = c/n)")
    ap.add_argument("--num_samples", type=int, default=100, help="Triangle samples")
    ap.add_argument("--M", type=int, default=0, help="Shift M in delta_n formula")
    ap.add_argument("--seed", type=int, default=42, help="Random seed")
    a = ap.parse_args()
    return a.n, a.c, a.num_samples, a.M, a.seed


def build_gnp(n, c, rng):
    """Build G(n, c/n) adjacency list via geometric skip (Batagelj-Brandes)."""
    p = c / n
    adj = [[] for _ in range(n)]
    if p <= 0:
        return adj
    lq = math.log(1.0 - p)
    v, w = 0, -1
    while v < n:
        r = rng.random()
        if r == 0.0:
            break
        w += 1 + int(math.floor(math.log(r) / lq))
        while w >= v:
            w -= v
            v += 1
            if v >= n:
                break
        if v < n:
            adj[v].append(w)
            adj[w].append(v)
    return adj


def largest_component(adj, n):
    """Return (node_list, restricted_adj_dict) of the largest connected component."""
    vis = [-1] * n
    best, best_sz = [], 0
    cid = 0
    for s in range(n):
        if vis[s] >= 0:
            continue
        q = collections.deque([s])
        vis[s] = cid
        comp = [s]
        while q:
            u = q.popleft()
            for nb in adj[u]:
                if vis[nb] < 0:
                    vis[nb] = cid
                    comp.append(nb)
                    q.append(nb)
        if len(comp) > best_sz:
            best_sz = len(comp)
            best = comp
        cid += 1
    in_giant = set(best)
    g = {u: [v for v in adj[u] if v in in_giant] for u in best}
    return best, g


def bfs_dist(g, src):
    """BFS distances from src in adjacency dict g."""
    dist = {src: 0}
    q = collections.deque([src])
    while q:
        u = q.popleft()
        du = dist[u]
        for v in g[u]:
            if v not in dist:
                dist[v] = du + 1
                q.append(v)
    return dist


def compute_delta_n(n, c, M):
    """
    delta_n = floor((ln(n)/2 - 9*ln(ln(n))) / ln(c)) - M
    Returns an integer (negative for all n <= 10^6 at c >= 2, M=0).
    """
    if n <= 2 or c <= 1.0:
        return -M
    ln_n = math.log(n)
    return math.floor((0.5 * ln_n - 9.0 * math.log(ln_n)) / math.log(c)) - M


def triangle_slim(d_uv, d_vw, d_uw):
    """
    Slimness of a geodesic triangle = inradius
      = (d_uv + d_vw + d_uw)/2 - max(d_uv, d_vw, d_uw)
      = (sum - 2*max) // 2  for integer distances.
    This equals the minimum Gromov product over the three base points.
    For a tree triangle, this is 0; for a hexagonal cycle triangle, this is 1.
    """
    return (d_uv + d_vw + d_uw - 2 * max(d_uv, d_vw, d_uw)) // 2


def simulate(n, c, num_samples, M, seed):
    rng = random.Random(seed)
    adj = build_gnp(n, c, rng)
    nodes, g = largest_component(adj, n)
    gsz = len(nodes)
    dn = compute_delta_n(n, c, M)

    slims = []
    if gsz >= 3:
        att = 0
        max_att = num_samples * 5
        while len(slims) < num_samples and att < max_att:
            att += 1
            u, v, w = rng.sample(nodes, 3)
            du = bfs_dist(g, u)
            if v not in du or w not in du:
                continue
            dv = bfs_dist(g, v)
            if w not in dv:
                continue
            slims.append(triangle_slim(du[v], dv[w], du[w]))

    hist = {}
    for s in slims:
        k = str(s)
        hist[k] = hist.get(k, 0) + 1

    ns = len(slims)
    return {
        "n": n,
        "c": c,
        "M": M,
        "seed": seed,
        "giant_size": gsz,
        "giant_fraction": round(gsz / n, 6),
        "delta_n": dn,
        "num_samples_requested": num_samples,
        "num_samples_actual": ns,
        "p_slim_gt_delta_n": round(sum(1 for s in slims if s > dn) / ns, 6) if ns else None,
        "slimness_mean": round(sum(slims) / ns, 4) if ns else None,
        "slimness_max": max(slims) if ns else None,
        "slimness_histogram": hist,
    }


if __name__ == "__main__":
    n, c, num_samples, M, seed = parse_input()
    print(json.dumps(simulate(n, c, num_samples, M, seed)))
