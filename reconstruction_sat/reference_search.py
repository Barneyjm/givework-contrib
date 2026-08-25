#!/usr/bin/env python3
"""
reference_search.py - brute-force-with-invariant-pruning shared-card search over a class list.

Reads a file of graph6 lines (one graph per line) produced externally by nauty for the desired
structured class, e.g.:
    geng 12 -c        (connected graphs on 12 vertices; huge -- use a subclass!)
    gentreeg 16       (trees on 16 vertices)
    genreg / geng ... (k-regular)
    genbg             (bipartite)
Groups graphs by a cheap DECK SIGNATURE (sorted multiset of per-card Weisfeiler-Lehman hashes
plus edge count); only non-isomorphic pairs sharing a signature bucket are candidates, and each
candidate is confirmed EXACTLY with verify_pair.common_card_count. Reports the maximum number of
common cards found among non-isomorphic pairs -- the record to benchmark against the
Bowler-Brown-Fenner-Myrvold common-card bounds -- and flags any full hypomorphic pair.

This is the classical enumeration that SAT is meant to outrun; it validates the whole pipeline
and handles small n directly. Requires networkx. NOT executed by the author.
"""
import sys, argparse, collections
import networkx as nx
import verify_pair


def deck_signature(G):
    sig = []
    for c in verify_pair.cards(G):
        sig.append(nx.weisfeiler_lehman_graph_hash(c, iterations=3))
    return (G.number_of_edges(), tuple(sorted(sig)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("graph6_file")
    ap.add_argument("--min-report", type=int, default=0,
                    help="only print pairs sharing at least this many cards")
    args = ap.parse_args()

    graphs = []
    with open(args.graph6_file, "rb") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            graphs.append(nx.from_graph6_bytes(line))
    print("loaded %d graphs" % len(graphs))

    buckets = collections.defaultdict(list)
    for idx, G in enumerate(graphs):
        buckets[deck_signature(G)].append(idx)

    best = -1
    best_pair = None
    checked = 0
    for sig, idxs in buckets.items():
        if len(idxs) < 2:
            continue
        for a in range(len(idxs)):
            for b in range(a + 1, len(idxs)):
                G, H = graphs[idxs[a]], graphs[idxs[b]]
                if nx.is_isomorphic(G, H):
                    continue
                checked += 1
                common, n = verify_pair.common_card_count(G, H)
                if common >= args.min_report:
                    print("non-iso pair (%d,%d): %d/%d common cards"
                          % (idxs[a], idxs[b], common, n))
                if common > best:
                    best = common; best_pair = (idxs[a], idxs[b], n)
                if common == n:
                    print("*** FULL HYPOMORPHIC NON-ISOMORPHIC PAIR -> COUNTEREXAMPLE ***")
                    print("G:", nx.to_graph6_bytes(G, header=False).strip())
                    print("H:", nx.to_graph6_bytes(H, header=False).strip())
    print("candidate pairs exactly checked: %d" % checked)
    if best_pair:
        print("best non-iso pair: indices %d,%d share %d/%d cards"
              % (best_pair[0], best_pair[1], best, best_pair[2]))
    else:
        print("no non-isomorphic candidate pairs (every signature bucket was iso-collapsed)")


if __name__ == "__main__":
    main()
