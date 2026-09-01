#!/usr/bin/env python3
"""Census: are non-backtracking / Ihara-zeta invariants deck-reconstructible,
and do they refine the characteristic polynomial (beat cospectrality)?

Enumerate all simple graphs on n vertices (nauty geng), group by vertex-deleted
deck (hypomorphy classes) via labelg-canonical cards, then for a menu of
walk/zeta invariants test:
  (1) reconstructibility  -- constant within every hypomorphy class?
                             (For n<=9 all classes are singletons because the
                              Reconstruction Conjecture holds for <=11 vertices,
                              so this test is VACUOUS; the truncated-walk
                              baseline below is instead PROVEN reconstructible.)
  (2) separating power    -- partition refinement vs characteristic polynomial.

Invariants:
  * charpoly     : integer coeffs of det(uI - A)              (baseline)
  * ihara_bass   : integer coeffs of P(u)=det(I - uA + u^2 (D-I))  (vertex zeta)
  * bartholdi    : coeffs of det(I - uA + u^2 (D - (1-t) I)) as a bivariate
                   polynomial in (u,t) (Bartholdi 2-variable zeta core; t=0 -> Ihara)
  * hashimoto    : sorted rounded eigenvalues of the 2m x 2m NB matrix B
  * nbwalks_full : N_L = tr(B^L) for L=1..2m   (full closed NB-walk sequence)
  * nbwalks_trunc: N_L for L=1..n-1  -- PROVABLY reconstructible baseline
                   (each such walk spans < n vertices => proper-subgraph count).

Deps: numpy, sympy, networkx, and nauty's `geng` and `labelg` on PATH.
NOTE: shipped for human review; NOT executed by the author.
"""
import sys, subprocess, argparse, random
from collections import defaultdict
import numpy as np
import networkx as nx
import sympy as sp

# ---------------- nauty helpers ----------------

def geng_graphs(n):
    """Yield networkx graphs for all simple graphs on n vertices via geng."""
    p = subprocess.run(['geng', '-q', str(n)], capture_output=True, check=True)
    for line in p.stdout.split(b'\n'):
        line = line.strip()
        if line:
            yield nx.from_graph6_bytes(line)


def canon_g6(G):
    """Canonical graph6 (isomorphism certificate) via nauty labelg."""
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

# ---------------- matrices ----------------

def matrices(G):
    nodes = list(G.nodes())
    A = nx.to_numpy_array(G, nodelist=nodes, dtype=float)
    d = A.sum(axis=1)
    return A, np.diag(d)


def hashimoto_matrix(G):
    """Non-backtracking (Hashimoto) matrix B on the 2m directed edges.
    B[(a->b),(c->d)] = 1 iff b==c and d!=a.  Returns integer numpy array."""
    dirs = []
    for u, v in G.edges():
        dirs.append((u, v)); dirs.append((v, u))
    m2 = len(dirs)
    B = np.zeros((m2, m2), dtype=object)  # python ints -> exact powers
    for i, (a, b) in enumerate(dirs):
        for j, (c, d) in enumerate(dirs):
            if b == c and d != a:
                B[i, j] = 1
    return B

# ---------------- invariants ----------------

def charpoly_coeffs(A):
    """Integer coefficients of det(uI - A) (graphs => integer char poly)."""
    ev = np.linalg.eigvalsh(A)
    c = np.poly(ev)                 # monic, descending powers
    return tuple(int(round(x)) for x in c)


def _int_matrix(M):
    return sp.Matrix([[int(round(M[i, j])) for j in range(M.shape[1])]
                      for i in range(M.shape[0])])


def ihara_bass_coeffs(A, D):
    """Integer coeffs of P(u)=det(I - uA + u^2 (D-I)) via exact sympy determinant."""
    n = A.shape[0]
    u = sp.symbols('u')
    I = sp.eye(n)
    Am = _int_matrix(A); Dm = _int_matrix(D)
    M = I - u * Am + u**2 * (Dm - I)
    P = sp.expand(M.det())
    poly = sp.Poly(P, u)
    # coeffs indexed by degree 0..2n for a canonical, hashable signature
    return tuple(int(poly.coeff_monomial(u**k)) for k in range(2 * n + 1))


def bartholdi_coeffs(A, D):
    """Coeffs of det(I - uA + u^2 (D - (1-t) I)) as bivariate poly in (u,t)."""
    n = A.shape[0]
    u, t = sp.symbols('u t')
    I = sp.eye(n)
    Am = _int_matrix(A); Dm = _int_matrix(D)
    M = I - u * Am + u**2 * (Dm - (1 - t) * I)
    P = sp.expand(M.det())
    poly = sp.Poly(P, u, t)
    return tuple(sorted((tuple(mono), int(co)) for mono, co in poly.terms()))


def hashimoto_spectrum(B):
    Bf = np.array(B, dtype=float)
    ev = np.linalg.eigvals(Bf)
    key = sorted((round(z.real, 6), round(z.imag, 6)) for z in ev)
    return tuple(key)


def nbwalks(B, Lmax):
    """N_L = tr(B^L) for L=1..Lmax, exact integers."""
    out = []
    P = np.eye(B.shape[0], dtype=object)
    for _ in range(Lmax):
        P = P.dot(B)
        out.append(int(sum(P[i, i] for i in range(B.shape[0]))))
    return tuple(out)

# ---------------- sanity: two zeta computations agree ----------------

def zeta_agreement_ok(G, tol=1e-6):
    """Check det(I-uB) == (1-u^2)^(m-n) * det(I - uA + u^2(D-I)) at random u."""
    A, D = matrices(G)
    B = hashimoto_matrix(G)
    n = G.number_of_nodes(); m = G.number_of_edges()
    Bf = np.array(B, dtype=float)
    for _ in range(5):
        u = random.uniform(-0.4, 0.4)
        lhs = np.linalg.det(np.eye(Bf.shape[0]) - u * Bf)
        rhs = (1 - u * u) ** (m - n) * np.linalg.det(
            np.eye(n) - u * A + u * u * (D - np.eye(n)))
        if abs(lhs - rhs) > tol * (1 + abs(rhs)):
            return False
    return True

# ---------------- driver ----------------

INVARIANTS = ['charpoly', 'ihara_bass', 'bartholdi', 'hashimoto',
              'nbwalks_full', 'nbwalks_trunc']


def invariants_of(G):
    A, D = matrices(G)
    B = hashimoto_matrix(G)
    n = G.number_of_nodes()
    m2 = B.shape[0]
    Nfull = nbwalks(B, m2) if m2 else tuple()
    Ntrunc = Nfull[:max(n - 1, 0)]
    return {
        'charpoly': charpoly_coeffs(A),
        'ihara_bass': ihara_bass_coeffs(A, D),
        'bartholdi': bartholdi_coeffs(A, D),
        'hashimoto': hashimoto_spectrum(B) if m2 else tuple(),
        'nbwalks_full': Nfull,
        'nbwalks_trunc': Ntrunc,
    }


def run_census(nmax):
    for n in range(2, nmax + 1):
        graphs = list(geng_graphs(n))
        iso = [canon_g6(G) for G in graphs]
        decks = [deck_signature(G) for G in graphs]
        invs = [invariants_of(G) for G in graphs]

        # hypomorphy classes
        by_deck = defaultdict(list)
        for i, dk in enumerate(decks):
            by_deck[dk].append(i)
        nonsingleton = [g for g in by_deck.values() if len(g) > 1]

        print(f'\n=== n={n}: {len(graphs)} graphs, '
              f'{len(set(iso))} iso classes, '
              f'{len(nonsingleton)} non-singleton hypomorphy classes ===')
        if not nonsingleton:
            print('  (all deck classes singletons -> within-class '
                  'reconstructibility test is vacuous at this n)')

        char_parts = defaultdict(list)
        for i, inv in enumerate(invs):
            char_parts[inv['charpoly']].append(i)
        ncharparts = len(char_parts)

        for name in INVARIANTS:
            # reconstructibility: variation within any hypomorphy class
            recon_ok = True
            for grp in nonsingleton:
                vals = {invs[i][name] for i in grp}
                if len(vals) > 1:
                    recon_ok = False
                    print(f'  [!] {name}: VARIES within a hypomorphy class '
                          f'-> NOT reconstructible (counterexample found)')
                    break
            parts = defaultdict(list)
            for i, inv in enumerate(invs):
                parts[inv[name]].append(i)
            nparts = len(parts)
            status = ('proven-reconstructible' if name in
                      ('charpoly', 'nbwalks_trunc') else
                      ('empirically-constant' if recon_ok else 'COUNTEREXAMPLE'))
            refines = nparts >= ncharparts and name != 'charpoly'
            print(f'  {name:14s} status={status:22s} '
                  f'parts={nparts:4d} (charpoly={ncharparts})'
                  f'{"  REFINES char poly" if nparts>ncharparts else ""}')
            # enumerate cospectral pairs this invariant splits
            if nparts > ncharparts:
                for cp, members in char_parts.items():
                    subvals = defaultdict(list)
                    for i in members:
                        subvals[invs[i][name]].append(i)
                    if len(subvals) > 1:
                        reps = [iso[grp[0]].decode() for grp in subvals.values()]
                        print(f'      splits cospectral class '
                              f'{[iso[i].decode() for i in members]} into '
                              f'{len(subvals)} parts: {reps}')


def selfcheck():
    # C4 u K1  vs  star K_{1,4}: cospectral, split by N_4.
    G1 = nx.disjoint_union(nx.cycle_graph(4), nx.empty_graph(1))
    G2 = nx.star_graph(4)  # K_{1,4}, 5 vertices
    for name, G in [('C4uK1', G1), ('K_1_4', G2)]:
        inv = invariants_of(G)
        print(name, 'charpoly=', inv['charpoly'],
              ' nbwalks_trunc(N_1..N_4)=', inv['nbwalks_trunc'])
    assert invariants_of(G1)['charpoly'] == invariants_of(G2)['charpoly'], \
        'expected cospectral'
    assert invariants_of(G1)['nbwalks_trunc'] != invariants_of(G2)['nbwalks_trunc'], \
        'truncated NB spectrum should split the pair'
    for _ in range(20):
        G = nx.gnp_random_graph(random.randint(3, 7), 0.5)
        assert zeta_agreement_ok(G), 'Ihara-Bass vs Hashimoto disagreement'
    print('selfcheck OK: pair split by N_4, and IB<->Hashimoto agree.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--nmax', type=int, default=9)
    ap.add_argument('--selfcheck', action='store_true')
    args = ap.parse_args()
    if args.selfcheck:
        selfcheck()
    run_census(args.nmax)
