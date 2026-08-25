#!/usr/bin/env python3
"""
verify_pair.py - independent, solver-free verifier for hypomorphy / shared-deck claims.

Given two graphs G and H (graph6 strings or the simple 'n:u-v,u-v' edge-list format), this:
  1. confirms G and H are NON-isomorphic (else the pair is trivial),
  2. recomputes both DECKS from scratch (the n vertex-deleted subgraphs / cards),
  3. matches cards up to isomorphism via EXACT VF2 (networkx.is_isomorphic),
  4. reports the number of COMMON CARDS as a maximum bipartite matching,
  5. declares a genuine counterexample iff #common cards == n (full hypomorphy) and G !~ H.

No SAT solver and no nauty are trusted: isomorphism is decided exactly by VF2, so this is an
INDEPENDENT check of any candidate from the SAT/CEGAR pipeline. Requires networkx.
"""
import sys, argparse
import networkx as nx


def parse_graph(spec):
    spec = spec.strip()
    if ":" in spec and "-" in spec.split(":", 1)[1] or (":" in spec and spec.split(":",1)[1].strip()==""):
        head, rest = spec.split(":", 1)
        n = int(head)
        G = nx.Graph()
        G.add_nodes_from(range(n))
        rest = rest.strip()
        if rest:
            for tok in rest.replace(";", ",").split(","):
                tok = tok.strip()
                if not tok:
                    continue
                a, b = tok.split("-")
                G.add_edge(int(a), int(b))
        return G
    return nx.from_graph6_bytes(spec.encode())


def cards(G):
    nodes = list(G.nodes())
    return [G.subgraph([u for u in nodes if u != v]).copy() for v in nodes]


def common_card_count(G, H):
    cg, ch = cards(G), cards(H)
    n = len(cg)
    if len(ch) != n:
        raise ValueError("G and H must have the same number of vertices")
    B = nx.Graph()
    L = [("g", i) for i in range(n)]
    R = [("h", j) for j in range(n)]
    B.add_nodes_from(L, bipartite=0)
    B.add_nodes_from(R, bipartite=1)
    for i in range(n):
        for j in range(n):
            if nx.is_isomorphic(cg[i], ch[j]):
                B.add_edge(("g", i), ("h", j))
    match = nx.bipartite.maximum_matching(B, top_nodes=L)
    size = sum(1 for key in match if key in set(L))
    return size, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("G")
    ap.add_argument("H")
    args = ap.parse_args()
    G = parse_graph(args.G)
    H = parse_graph(args.H)
    n = G.number_of_nodes()
    iso = nx.is_isomorphic(G, H)
    common, n2 = common_card_count(G, H)
    print("n = %d" % n)
    print("|E(G)| = %d   |E(H)| = %d" % (G.number_of_edges(), H.number_of_edges()))
    print("G isomorphic to H : %s" % iso)
    print("common cards      : %d / %d" % (common, n2))
    if not iso and common == n:
        print("RESULT: GENUINE HYPOMORPHIC NON-ISOMORPHIC PAIR -- reconstruction counterexample.")
        return 0
    if not iso:
        print("RESULT: non-isomorphic pair sharing %d cards (candidate common-card record; not a counterexample)." % common)
        return 0
    print("RESULT: G and H are isomorphic -- trivial, not a valid witness.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
