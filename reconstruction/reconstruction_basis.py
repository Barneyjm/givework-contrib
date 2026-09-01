#!/usr/bin/env python3
"""
reconstruction_basis.py
=======================
Deliverable 1 for "Reconstruction as hom-count injectivity".

For each n, this program:
  (1) enumerates all non-isomorphic n-vertex graphs (via nauty `geng`, read as graph6);
  (2) enumerates all "motifs" F on 1..n-1 vertices (also via `geng`, all sizes/densities);
  (3) computes for every G the integer vector v(G) = ( ind(F,G) )_F  of INDUCED-subgraph
      counts over the motifs -- this vector is linearly equivalent (invertible triangular
      transforms, none raising vertex count) to the deck and to (hom(F,G): |F|<=n-1), so
      injectivity of G |-> v(G) is EXACTLY reconstruction at n;
  (4) verifies injectivity (all v(G) distinct);
  (5) builds the pair-distinguishing incidence matrix M[pair, motif] = (counts differ?) and
      solves MIN SET COVER of all pairs by motifs -- greedily, then to optimality with an ILP
      (PuLP/CBC) -- to extract a MINIMAL reconstruction basis B(n);
  (6) reports |B(n)|, the load-bearing motifs (by graph6 + size), and writes a CSV so
      recurrence of motifs across n can be tracked.

Re-checkability: re-run injectivity using ONLY the motifs in B(n); the program asserts the
restricted vector is still injective (this is the exact re-verification the task asks for).

Requirements: nauty `geng` on PATH; python3 with `networkx` and `pulp`.
Run:  python3 reconstruction_basis.py --nmin 4 --nmax 8 --geng geng --out results/
Scaling: n<=7 quick; n=8 (12346 graphs, ~7.6e7 pairs) is heavy -- run as its own chunk.
"""
import argparse, itertools, subprocess, os, csv
from collections import defaultdict

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

try:
    import pulp
    HAVE_PULP = True
except Exception:
    HAVE_PULP = False


def geng_graphs(k, geng="geng"):
    """Yield all non-isomorphic graphs on k vertices as networkx Graphs via nauty geng."""
    if k == 0:
        yield nx.empty_graph(0)
        return
    proc = subprocess.run([geng, "-q", str(k)], capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line:
            yield nx.from_graph6_bytes(line.encode())


def induced_count(G, F):
    """Number of INDUCED subgraphs of G isomorphic to F."""
    gm = GraphMatcher(G, F)
    seen = set()
    for iso in gm.subgraph_isomorphisms_iter():   # induced subgraph isos of F inside G
        seen.add(frozenset(iso.keys()))
    return len(seen)


def build_motifs(n, geng):
    motifs = []
    for k in range(1, n):        # |F| = 1 .. n-1
        for F in geng_graphs(k, geng=geng):
            label = nx.to_graph6_bytes(F, header=False).strip().decode()
            motifs.append((f"{k}:{label}", F))
    return motifs


def run_for_n(n, geng, outdir):
    graphs = list(geng_graphs(n, geng=geng))
    motifs = build_motifs(n, geng)
    vecs = [tuple(induced_count(G, F) for _, F in motifs) for G in graphs]

    assert len(set(vecs)) == len(vecs), (
        f"NON-INJECTIVE at n={n}: two n-vertex graphs share the full induced-count vector "
        f"-> a counterexample to reconstruction (or a bug). Investigate.")
    print(f"[n={n}] injectivity CONFIRMED over {len(motifs)} motifs, {len(graphs)} graphs.")

    pairs = []
    for i in range(len(graphs)):
        for j in range(i + 1, len(graphs)):
            diff = frozenset(m for m in range(len(motifs)) if vecs[i][m] != vecs[j][m])
            assert diff
            pairs.append(diff)

    # greedy set cover
    motif_covers = defaultdict(set)
    for pidx, diff in enumerate(pairs):
        for m in diff:
            motif_covers[m].add(pidx)
    uncovered = set(range(len(pairs)))
    chosen = []
    while uncovered:
        best_m = max(motif_covers, key=lambda m: len(motif_covers[m] & uncovered))
        chosen.append(best_m)
        uncovered -= motif_covers[best_m]
    greedy_B = sorted(chosen)
    print(f"[n={n}] greedy basis size = {len(greedy_B)}")

    ilp_B = greedy_B
    if HAVE_PULP:
        prob = pulp.LpProblem("min_recon_basis", pulp.LpMinimize)
        x = {m: pulp.LpVariable(f"x_{m}", cat="Binary") for m in range(len(motifs))}
        prob += pulp.lpSum(x.values())
        for diff in pairs:
            prob += pulp.lpSum(x[m] for m in diff) >= 1
        prob.solve(pulp.PULP_CBC_CMD(msg=0))
        ilp_B = sorted(m for m in x if x[m].value() and x[m].value() > 0.5)
        print(f"[n={n}] ILP-optimal basis size = {len(ilp_B)}")

    restricted = [tuple(v[m] for m in ilp_B) for v in vecs]
    assert len(set(restricted)) == len(restricted), "restricted basis FAILED to separate!"
    print(f"[n={n}] re-verified: basis of {len(ilp_B)} motifs is injective.")

    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, f"basis_n{n}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["n", "motif_index", "motif_label", "k", "load_bearing"])
        bset = set(ilp_B)
        for m, (label, F) in enumerate(motifs):
            w.writerow([n, m, label, F.number_of_nodes(), int(m in bset)])
    return {"n": n, "num_graphs": len(graphs), "num_motifs": len(motifs),
            "greedy": len(greedy_B), "optimal": len(ilp_B),
            "basis_labels": [motifs[m][0] for m in ilp_B]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmin", type=int, default=4)
    ap.add_argument("--nmax", type=int, default=7)
    ap.add_argument("--geng", default="geng")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    summary = [run_for_n(n, a.geng, a.out) for n in range(a.nmin, a.nmax + 1)]
    print("\n=== SUMMARY (|B| growth, recurrence via basis_labels) ===")
    for s in summary:
        print(s)


if __name__ == "__main__":
    main()
