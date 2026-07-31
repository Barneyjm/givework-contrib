#!/usr/bin/env python3
"""Verify a candidate counterexample to the Erdos-Gyarfas conjecture.

The conjecture: every graph with minimum degree >= 3 contains a cycle whose
length is a power of two. A witness disproves it iff min degree >= 3 AND no
cycle of length 4, 8, 16, 32, ... exists. Only lengths <= n are possible at
all, so the search is over a short, explicit list of target lengths.

Protocol (Givework work unit):
  stdin : JSON {"n": int, "edges": [[u,v], ...]}
          Vertices are 0..n-1. Edges are undirected, no self-loops, no
          multi-edges (any edge present is checked at most once regardless).
  stdout: JSON {"outcome": "candidate_solution"|"progress", ...}
          candidate_solution iff the witness genuinely disproves the
          conjecture; the platform's built-in `erdos_gyarfas` checker
          (src/verify.ts on givework.dev) independently re-verifies before
          flipping the target's status.

Method: for each vertex, min degree is a single pass over the adjacency list.
For each candidate length L in the powers of two up to n, existence of an
L-cycle is decided by bounded DFS: fix a start vertex s, search for a simple
path of exactly L-1 further edges back to s using only vertices >= s (the
standard trick to avoid re-discovering the same cycle from a different start
or direction). This only ever asks "does an L-cycle exist", never enumerates
all cycles, so it stays cheap even though general cycle enumeration is
exponential -- the search space per length is bounded by degree^(L-1) with
heavy pruning from the vertex >= s constraint and from cutting a branch the
moment it cannot reach length L.
"""

import json
import sys


def min_degree(n, adj):
    if n == 0:
        return 0
    return min(len(adj[v]) for v in range(n))


def has_cycle_of_length(n, adj, length, start):
    """True iff a simple cycle of exactly `length` edges through `start`
    exists, using only vertices >= start (the canonical root of the cycle,
    so each cycle is discovered from exactly one starting vertex: its own
    minimum). dfs(v, d) means d edges have been taken so far and v is the
    current vertex; the closing edge back to `start` is checked explicitly
    on the final step, never through the general "visit a neighbour" branch
    (which must otherwise always exclude `start` to avoid closing early)."""
    if length < 3:
        return False
    visited = [False] * n
    visited[start] = True

    def dfs(current, depth):
        if depth == length - 1:
            return start in adj[current]  # exactly one edge left: must close here
        for nxt in adj[current]:
            if nxt == start:
                continue  # closing now would give a shorter cycle, not this one
            if nxt < start:
                continue  # only explore vertices >= start, per the canonical root
            if visited[nxt]:
                continue
            visited[nxt] = True
            if dfs(nxt, depth + 1):
                visited[nxt] = False
                return True
            visited[nxt] = False
        return False

    return dfs(start, 0)


def powers_of_two_up_to(n):
    out = []
    p = 4
    while p <= n:
        out.append(p)
        p *= 2
    return out


def check(n, edges):
    if n <= 0:
        return {"valid": False, "reason": "n must be positive"}
    adj = [set() for _ in range(n)]
    for e in edges:
        if not (isinstance(e, list) and len(e) == 2):
            return {"valid": False, "reason": "each edge must be [u, v]"}
        u, v = e
        if not (isinstance(u, int) and isinstance(v, int)):
            return {"valid": False, "reason": "edge endpoints must be integers"}
        if not (0 <= u < n and 0 <= v < n):
            return {"valid": False, "reason": "edge endpoint out of range [0, n)"}
        if u == v:
            return {"valid": False, "reason": "self-loop is not a simple graph"}
        adj[u].add(v)
        adj[v].add(u)
    adj = [sorted(s) for s in adj]

    deg = min_degree(n, adj)
    targets = powers_of_two_up_to(n)
    found = []
    for length in targets:
        # a cycle's minimum vertex can be any vertex, so try every start --
        # cheap because targets is short (O(log n) entries) and the search
        # per start is pruned hard by the vertex >= start rule.
        for s in range(n):
            if len(adj[s]) < 2:
                continue
            if has_cycle_of_length(n, adj, length, s):
                found.append(length)
                break

    return {
        "valid": True,
        "n": n,
        "edge_count": sum(len(a) for a in adj) // 2,
        "min_degree": deg,
        "power_of_two_lengths_checked": targets,
        "power_of_two_lengths_found": found,
        "disproves": deg >= 3 and len(found) == 0,
    }


def main():
    req = json.loads(sys.stdin.read())
    n = int(req["n"])
    edges = req["edges"]

    result = check(n, edges)

    if not result.get("valid", False):
        out = {
            "outcome": "progress",
            "summary": "invalid witness: %s" % result.get("reason", "unknown"),
            "valid": False,
        }
    elif result["disproves"]:
        out = {
            "outcome": "candidate_solution",
            "summary": (
                "n=%d, min_degree=%d, no cycle length in %s found -- disproves the conjecture"
                % (result["n"], result["min_degree"], result["power_of_two_lengths_checked"])
            ),
            "n": result["n"],
            "edges": edges,
            "min_degree": result["min_degree"],
            "power_of_two_lengths_checked": result["power_of_two_lengths_checked"],
        }
    else:
        reason = (
            "min_degree=%d < 3" % result["min_degree"]
            if result["min_degree"] < 3
            else "contains cycle(s) of length %s" % result["power_of_two_lengths_found"]
        )
        out = {
            "outcome": "progress",
            "summary": "not a counterexample: %s" % reason,
            "n": result["n"],
            "min_degree": result["min_degree"],
            "power_of_two_lengths_found": result["power_of_two_lengths_found"],
        }

    sys.stdout.write(json.dumps(out))


if __name__ == "__main__":
    main()
