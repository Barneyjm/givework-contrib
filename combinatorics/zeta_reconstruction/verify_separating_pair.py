#!/usr/bin/env python3
"""Standalone re-verification of the crown-jewel separating pair.

Claim: K_{1,4} (star, a tree) and C4 + K1 (4-cycle plus isolated vertex) are
adjacency-COSPECTRAL (same characteristic polynomial x^3 (x^2 - 4)) yet are
separated by the number of closed non-backtracking walks N_4 = tr(B^4):
  N_4(star)=0 (tree => B nilpotent),  N_4(C4+K1)=8 (cycle C_k gives tr(B^L)=2k if k|L).
Since 4 = n-1 with n=5, N_4 is in the PROVABLY deck-reconstructible baseline, so a
reconstructible invariant strictly refines the characteristic polynomial.

Deps: numpy, networkx.  (Not executed in the authoring run.)
"""
import numpy as np
import networkx as nx


def hashimoto(G):
    dirs = []
    for u, v in G.edges():
        dirs += [(u, v), (v, u)]
    idx = {e: i for i, e in enumerate(dirs)}
    B = np.zeros((len(dirs), len(dirs)))
    for (a, b) in dirs:
        for (c, d) in dirs:
            if b == c and d != a:
                B[idx[(a, b)], idx[(c, d)]] = 1.0
    return B


def report(name, G):
    A = nx.to_numpy_array(G)
    cp = np.round(np.poly(A), 6)
    B = hashimoto(G)
    if B.size:
        N4 = int(round(np.trace(np.linalg.matrix_power(B, 4)).real))
    else:
        N4 = 0
    ev = np.round(np.sort(np.linalg.eigvals(A).real), 4)
    print('%-12s spectrum=%s charpoly=%s  N4=%d' % (name, ev, cp, N4))
    return tuple(cp), N4


def main():
    star = nx.star_graph(4)                       # K_{1,4}, 5 vertices
    c4 = nx.cycle_graph(4)
    c4.add_node(4)                                # C4 + isolated vertex
    cp1, n1 = report('K_{1,4}', star)
    cp2, n2 = report('C4 + K1', c4)
    print()
    print('same characteristic polynomial :', cp1 == cp2)
    print('N4 differs (NB walks separate)  :', n1 != n2, '(', n1, 'vs', n2, ')')
    assert cp1 == cp2, 'expected cospectral'
    assert n1 != n2, 'expected NB separation'
    print('VERIFIED: cospectral pair split by a reconstructible NB invariant.')


if __name__ == '__main__':
    main()
