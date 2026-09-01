#!/usr/bin/env python3
"""Census: are non-backtracking / Ihara-zeta invariants deck-reconstructible,
and do they refine the characteristic polynomial (beat cospectrality)?

Enumerate all simple graphs on n vertices (nauty geng), group by deck
(hypomorphy classes) via labelg-canonical vertex-deleted subgraphs, then for a
menu of walk/zeta invariants test:
  (1) reconstructibility  -- constant within every hypomorphy class?
  (2) separating power    -- partition refinement vs characteristic polynomial.

Invariants:
  * ihara_bass   : coeffs of P(u) = det(I - uA + u^2 (D-I))          (vertex side)
  * bartholdi    : coeffs of det(I - uA + u^2 (D - (1-t) I)) treated as
                   bivariate polynomial in (u,t) (Bartholdi 2-variable zeta core)
  * hashimoto    : sorted eigenvalues of the 2m x 2m non-backtracking matrix B
  * nbwalks_full : N_L = tr(B^L) for L = 1..2m  (full closed NB-walk sequence)
  * nbwalks_trunc: N_L for L = 1..n-1  -- PROVABLY reconstructible baseline
                   (each such walk spans < n vertices => proper-subgraph count).

Deps: numpy, networkx, and nauty's `geng` and `labelg` on PATH.
NOTE: this file is shipped for human review; it has not been executed here.
"""
import sys, subprocess, itertools
from collections import defaultdict
import numpy as np
import networkx as nx

# ---------- nauty helpers ----------

def geng_graphs(n, extra=None):
    """Yield networkx graphs for all simple graphs on n vertices via geng."""
    cmd = ['geng', '-q', str(n)]
    if extra:
        cmd += extra
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in p.stdout.split('\n'):
        line = line.strip()
        if line:
            yield nx.from_graph6_bytes(line.encode())


def canon_g6(G):
    """Canonical graph6 string via nauty labelg (isomorphism certificate)."""
    g6 = nx.to_graph6_bytes(G, header=False).strip()
    p = subprocess.run(['labelg', '-q'], input=g6, capture_output=True, check=True)
    return p.stdout.strip()


def deck_signature(G):
    """Sorted multiset of canonical g6 of all vertex-deleted subgraphs G-v.
    Two graphs are hypomorphic iff they share this signature."""
    cards = []
    for v in list(G.nodes()):
        H = G.copy(); H.remove_node(v)
        cards.append(canon_g6(H))
    return tuple(sorted(cards))

# ---------- linear algebra: matrices ----------

def matrices(G):
    nodes = list(G.nodes())
    A = nx.to_numpy_array(G, nodelist=nodes)
    D = np.diag(A.sum(axis=1))
    return A, D


def hashimoto(G):
    """Non-backtracking (Hashimoto) matrix B on the 2m directed edges.
    B[(a->b),(c->d)] = 1 iff b==c and d!=a."""
    dirs = []
    for u, v in G.edges():
        dirs.append((u, v)); dirs.append((v, u))
    idx = {e: i for i, e in enumerate(dirs)}
    m2 = len(dirs)
    B = np.zeros((m2, m2))
    for (a, b) in dirs:
        for (c, d) in dirs:
            if b == c and d != a:
                B[idx[(a, b)], idx[(c, d)]] = 1.0
    return B

# ---------- invariants ----------

def poly_from_matrixfunc(coeff_matrices, deg, npts=None):
    """Given M(u) = sum_k coeff_matrices[k] u^k (list of matrices), return the
    coefficient vector of det M(u), a polynomial of degree <= deg, by evaluating
    det at deg+1 nodes and interpolating exactly (integer/float)."""
    if npts is None:
        npts = deg + 1
    xs = np.arange(npts, dtype=float) - npts // 2
    ys = []
    for x in xs:
        M = sum(cm * (x ** k) for k, cm in enumerate(coeff_matrices))
        ys.append(np.linalg.det(M))
    c = np.polyfit(xs, ys, deg)          # highest degree first
    return np.round(c[::-1], 6)          # return low->high, rounded


def inv_ihara_bass(G):
    A, D = matrices(G)
    n = A.shape[0]
    I = np.eye(n)
    # M(u) = I - uA + u^2 (D - I)
    coeffs = [I, -A, (D - I)]
    return tuple(poly_from_matrixfunc(coeffs, deg=2 * n).tolist())


def inv_bartholdi(G, tvals=(0.0, 1.0, 2.0)):
    """Bartholdi 2-variable core: det(I - uA + u^2 (D - (1-t) I)) as a function
    of t; fingerprint = tuple of the u-coefficient vectors at several t values."""
    A, D = matrices(G)
    n = A.shape[0]
    I = np.eye(n)
    fp = []
    for t in tvals:
        coeffs = [I, -A, (D - (1.0 - t) * I)]
        fp.append(tuple(poly_from_matrixfunc(coeffs, deg=2 * n).tolist()))
    return tuple(fp)


def inv_hashimoto_spec(G):
    B = hashimoto(G)
    if B.shape[0] == 0:
        return ()
    ev = np.linalg.eigvals(B)
    ev = np.round(np.sort_complex(ev), 6)
    return tuple(complex(z) for z in ev)


def nb_walks(G, Lmax):
    B = hashimoto(G)
    out = []
    if B.shape[0] == 0:
        return [0] * Lmax
    P = np.eye(B.shape[0])
    for _ in range(Lmax):
        P = P @ B
        out.append(int(round(np.trace(P).real)))
    return out


def inv_nbwalks_full(G):
    m2 = 2 * G.number_of_edges()
    return tuple(nb_walks(G, max(m2, 1)))


def inv_nbwalks_trunc(G, n):
    return tuple(nb_walks(G, max(n - 1, 1)))


def inv_charpoly(G):
    A, _ = matrices(G)
    c = np.poly(A)                       # char poly of adjacency
    return tuple(np.round(c, 6).tolist())

# ---------- self-check: Ihara-Bass identity ----------

def selfcheck(trials=20, seed=0):
    rng = np.random.default_rng(seed)
    ok = True
    for _ in range(trials):
        n = int(rng.integers(3, 8))
        p = float(rng.uniform(0.3, 0.8))
        G = nx.gnp_random_graph(n, p, seed=int(rng.integers(1 << 30)))
        if G.number_of_edges() == 0:
            continue
        A, D = matrices(G)
        m = G.number_of_edges()
        B = hashimoto(G)
        for u in (0.11, 0.23, -0.37):
            lhs = np.linalg.det(np.eye(2 * m) - u * B)
            rhs = (1 - u * u) ** (m - n) * np.linalg.det(
                np.eye(n) - u * A + u * u * (D - np.eye(n)))
            if abs(lhs - rhs) > 1e-6:
                ok = False
                print('MISMATCH n=%d u=%.3f lhs=%.6g rhs=%.6g' % (n, u, lhs, rhs))
    print('SELFCHECK Ihara-Bass identity:', 'PASS' if ok else 'FAIL')
    return ok

# ---------- census ----------

INVARIANTS = {
    'charpoly':       lambda G, n: inv_charpoly(G),
    'nbwalks_trunc':  lambda G, n: inv_nbwalks_trunc(G, n),   # PROVEN reconstructible
    'nbwalks_full':   lambda G, n: inv_nbwalks_full(G),
    'ihara_bass':     lambda G, n: inv_ihara_bass(G),
    'bartholdi':      lambda G, n: inv_bartholdi(G),
    'hashimoto_spec': lambda G, n: inv_hashimoto_spec(G),
}


def run_census(n):
    graphs = list(geng_graphs(n))
    print('n=%d : %d graphs' % (n, len(graphs)))

    # precompute invariants + canonical id + deck signature
    recs = []
    for G in graphs:
        cid = canon_g6(G)
        deck = deck_signature(G)
        vals = {name: f(G, n) for name, f in INVARIANTS.items()}
        recs.append((cid, deck, vals, G))

    # (1) reconstructibility: within each deck class, is invariant constant?
    by_deck = defaultdict(list)
    for r in recs:
        by_deck[r[1]].append(r)
    print('  hypomorphy classes:', len(by_deck),
          ' non-singleton:', sum(1 for v in by_deck.values() if len(v) > 1))
    for name in INVARIANTS:
        witnesses = []
        for deck, members in by_deck.items():
            distinct = {repr(m[2][name]) for m in members}
            if len(distinct) > 1:
                witnesses.append([m[0].decode() for m in members])
        status = 'RECONSTRUCTIBLE (constant on all decks)' if not witnesses \
                 else 'NOT reconstructible; %d witness class(es), e.g. %s' % (
                     len(witnesses), witnesses[0])
        print('  [recon] %-15s : %s' % (name, status))

    # (2) separating power: partition refinement vs charpoly and vs iso
    def ncells(name):
        return len({repr(r[2][name]) for r in recs})
    base = ncells('charpoly')
    iso = len({r[0] for r in recs})
    print('  cells: iso=%d  charpoly=%d' % (iso, base))
    for name in INVARIANTS:
        c = ncells(name)
        print('  [refine] %-15s : %d cells  (%+d vs charpoly)' % (name, c, c - base))

    # explicit cospectral pair split by NB walks, if present (n=5 highlight)
    by_cp = defaultdict(list)
    for r in recs:
        by_cp[repr(r[2]['charpoly'])].append(r)
    for cp, members in by_cp.items():
        if len(members) > 1:
            nbset = {repr(m[2]['nbwalks_trunc']) for m in members}
            if len(nbset) > 1:
                print('  [split] cospectral class of size %d split by nbwalks_trunc: %s'
                      % (len(members), [m[0].decode() for m in members]))


def main(argv):
    if '--selfcheck' in argv:
        selfcheck()
        return
    if len(argv) < 2:
        print('usage: zeta_census.py [--selfcheck] N'); return
    run_census(int(argv[1]))


if __name__ == '__main__':
    main(sys.argv)
