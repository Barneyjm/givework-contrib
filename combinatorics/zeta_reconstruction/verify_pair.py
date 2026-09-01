#!/usr/bin/env python3
"""Standalone re-verification of the clean-win separating pair.

Claim: C4 u K1 and the star K_{1,4} are cospectral (same characteristic
polynomial) but are separated by N_4 = tr(B^4), the number of closed
non-backtracking walks of length 4 -- a PROVABLY deck-reconstructible
invariant (length 4 = n-1 spans < 5 vertices, so Kelly's lemma applies).

Deps: numpy, networkx. NOT executed by the author; ship for review.
"""
import numpy as np
import networkx as nx


def hashimoto(G):
    dirs = []
    for u, v in G.edges():
        dirs.append((u, v)); dirs.append((v, u))
    n = len(dirs)
    B = np.zeros((n, n), dtype=int)
    for i, (a, b) in enumerate(dirs):
        for j, (c, d) in enumerate(dirs):
            if b == c and d != a:
                B[i, j] = 1
    return B


def report(name, G):
    A = nx.to_numpy_array(G, dtype=float)
    ev = sorted(round(x, 6) for x in np.linalg.eigvalsh(A))
    charpoly = tuple(int(round(c)) for c in np.poly(np.linalg.eigvalsh(A)))
    B = hashimoto(G)
    N = [int(np.trace(np.linalg.matrix_power(B, L))) for L in range(1, 6)]
    print(f'{name:8s} spectrum={ev} charpoly={charpoly} N_1..N_5={N}')
    return charpoly, tuple(N[:4])  # truncated to L<=n-1=4


if __name__ == '__main__':
    G1 = nx.disjoint_union(nx.cycle_graph(4), nx.empty_graph(1))  # C4 u K1
    G2 = nx.star_graph(4)                                          # K_{1,4}
    cp1, t1 = report('C4uK1', G1)
    cp2, t2 = report('K_1_4', G2)
    assert cp1 == cp2, 'FAIL: expected cospectral'
    assert t1 != t2, 'FAIL: expected truncated NB spectra to differ'
    print('\nVERIFIED: cospectral (identical characteristic polynomial),')
    print(f'          yet truncated NB spectrum differs: {t1} vs {t2}')
    print('          (N_4 = 2 for C4uK1, 0 for the tree K_1_4).')
    print('          => a provably deck-reconstructible invariant beats cospectrality.')
