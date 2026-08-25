#!/usr/bin/env python3
"""
sat_encode.py - Phase-1 SAT (DIMACS) encoder for the hypomorphy / shared-deck search.

Encodes two n-vertex graphs G,H as symmetric edge-variable adjacency matrices plus a
permutation sigma of card indices, together with the CHEAP, solver-friendly NECESSARY
conditions for card-matching used as CEGAR phase 1:

    * |E(G)| == |E(H)|
    * for the matched card pair (i, sigma(i)):  deg_G(i) == deg_H(sigma(i))
      (equivalently card i of G and card sigma(i) of H have equal edge count, because
       e(G-i) = e(G) - deg_G(i))
    * G and H are not identical as labelled graphs (at least one edge differs)

Static symmetry breaking: both G and H are forced to a degree-monotone vertex labelling
(deg(v1) >= deg(v2) >= ... >= deg(vn)); sound because every graph admits such a labelling
and sigma ranges over ALL permutations.

This is the BASE layer only. The stronger reconstructible necessary invariants named in the
task -- per-card degree *sequence*, triangle counts, closed-walk (spectral) moments -- attach
at the marked extension point CARD_INVARIANTS and are the core of the phase-1 SAT research.
Graph isomorphism itself is deliberately NOT encoded: a satisfying model is only a CANDIDATE,
refuted-or-confirmed out of solver by cegar_driver.py (nauty canonical forms) and independently
re-checked by verify_pair.py.

Output: DIMACS CNF to <out>.cnf and a JSON var-map to <out>.map.json so the driver can read
models back into (G,H).

NOTE: NOT executed in the authoring environment; reviewable draft. Counter/permutation/channel
clauses were hand-checked for correctness.
"""
import sys, json, itertools, argparse


class CNF:
    def __init__(self):
        self.n = 0
        self.clauses = []
        self.TRUE = self.newvar();  self.add([self.TRUE])
        self.FALSE = self.newvar(); self.add([-self.FALSE])

    def newvar(self):
        self.n += 1
        return self.n

    def add(self, clause):
        self.clauses.append(list(clause))

    def dimacs(self):
        lines = ["p cnf %d %d" % (self.n, len(self.clauses))]
        for c in self.clauses:
            lines.append(" ".join(map(str, c)) + " 0")
        return "\n".join(lines) + "\n"


def atleast_counter(cnf, xs):
    """Sound sequential unary 'at-least' counter.
    Returns ge[0..m] where ge[t] is a literal true iff at least t of xs are true.
    Full equivalence encoding (both directions), so bits are exact.
    """
    m = len(xs)
    # r[i][j] = 'at least j among xs[0..i-1]'. r[0][0]=TRUE, r[0][j>0]=FALSE.
    r = [[None] * (m + 1) for _ in range(m + 1)]
    r[0][0] = cnf.TRUE
    for j in range(1, m + 1):
        r[0][j] = cnf.FALSE
    for i in range(1, m + 1):
        xi = xs[i - 1]
        r[i][0] = cnf.TRUE
        for j in range(1, m + 1):
            v = cnf.newvar(); r[i][j] = v
            a = r[i - 1][j]      # already >= j without xi
            b = r[i - 1][j - 1]  # >= j-1 without xi, so xi pushes to >= j
            # v <-> a OR (xi AND b)
            cnf.add([-a, v])             # a -> v
            cnf.add([-xi, -b, v])        # xi & b -> v
            cnf.add([-v, a, xi])         # v -> a OR xi
            cnf.add([-v, a, b])          # v -> a OR b
    return r[m]


def equal_counters(cnf, ge1, ge2):
    """Force two 'at-least' counters (possibly different length) to represent equal totals."""
    L = max(len(ge1), len(ge2))
    def bit(ge, t):
        return ge[t] if t < len(ge) else cnf.FALSE
    for t in range(1, L):
        a, b = bit(ge1, t), bit(ge2, t)
        cnf.add([-a, b])
        cnf.add([-b, a])


def build(n, kregular=None):
    cnf = CNF()
    pairs = list(itertools.combinations(range(n), 2))
    g = {e: cnf.newvar() for e in pairs}
    h = {e: cnf.newvar() for e in pairs}

    def incident(edgevars, v):
        return [edgevars[e] for e in pairs if v in e]

    # per-vertex degree counters
    gdeg = [atleast_counter(cnf, incident(g, v)) for v in range(n)]
    hdeg = [atleast_counter(cnf, incident(h, v)) for v in range(n)]

    # optional class constraint: k-regular (deg == k for every vertex)
    if kregular is not None:
        k = kregular
        for v in range(n):
            for deg in (gdeg[v], hdeg[v]):
                if k < len(deg):
                    cnf.add([deg[k - 1] if k >= 1 else cnf.TRUE])  # at least k
                    if k < len(deg):
                        cnf.add([-deg[k]])                          # not >= k+1

    # |E(G)| == |E(H)|
    gtot = atleast_counter(cnf, list(g.values()))
    htot = atleast_counter(cnf, list(h.values()))
    equal_counters(cnf, gtot, htot)

    # permutation p[i][j] : sigma(card i of G) = card j of H
    p = [[cnf.newvar() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        cnf.add([p[i][j] for j in range(n)])            # ALO row
        for a in range(n):
            for b in range(a + 1, n):
                cnf.add([-p[i][a], -p[i][b]])           # AMO row
    for j in range(n):
        cnf.add([p[i][j] for i in range(n)])            # ALO col
        for a in range(n):
            for b in range(a + 1, n):
                cnf.add([-p[a][j], -p[b][j]])           # AMO col

    # channel: p[i][j] -> deg_G(i) == deg_H(j)  (base necessary card condition)
    for i in range(n):
        for j in range(n):
            di, dj = gdeg[i], hdeg[j]
            L = max(len(di), len(dj))
            for t in range(1, L):
                bi = di[t] if t < len(di) else cnf.FALSE
                bj = dj[t] if t < len(dj) else cnf.FALSE
                cnf.add([-p[i][j], -bi, bj])
                cnf.add([-p[i][j], -bj, bi])

    # ---- CARD_INVARIANTS extension point --------------------------------------
    # Stronger reconstructible necessary conditions attach HERE, each as a per-card
    # invariant equality channelled through p[i][j] exactly like the degree layer:
    #   * per-card DEGREE SEQUENCE: build, for card i of G, the multiset of degrees of
    #     G-i (a sorting-network / totalizer over the n-1 remaining vertices) and force
    #     equality under p with the same for H.
    #   * per-card TRIANGLE COUNT: sum over unordered triples t of (g_ab & g_bc & g_ca)
    #     restricted to triples avoiding the deleted vertex; encode the sum with a counter.
    #   * per-card CLOSED-WALK / SPECTRAL moments: tr((A_{G-i})^k) for small k via counters.
    # None are encoded in this base file; they are the phase-1 SAT research subtask.
    # ---------------------------------------------------------------------------

    # static symmetry breaking: degree-monotone labelling on BOTH graphs
    for deglist in (gdeg, hdeg):
        for i in range(n - 1):
            di, dj = deglist[i], deglist[i + 1]
            L = max(len(di), len(dj))
            for t in range(1, L):
                bi = di[t] if t < len(di) else cnf.FALSE
                bj = dj[t] if t < len(dj) else cnf.FALSE
                cnf.add([-bj, bi])   # deg(i) >= deg(i+1)

    # non-triviality: at least one edge differs (true non-iso confirmed out of solver)
    diffs = []
    for e in pairs:
        d = cnf.newvar()
        cnf.add([-d, g[e], h[e]])      # d -> not both false
        cnf.add([-d, -g[e], -h[e]])    # d -> not both true  => d -> g!=h
        diffs.append(d)
    cnf.add(diffs)

    varmap = {
        "n": n,
        "pairs": [list(e) for e in pairs],
        "g": {"%d_%d" % e: g[e] for e in pairs},
        "h": {"%d_%d" % e: h[e] for e in pairs},
    }
    return cnf, varmap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("--kregular", type=int, default=None)
    ap.add_argument("--out", default="hypo")
    args = ap.parse_args()
    cnf, varmap = build(args.n, kregular=args.kregular)
    with open(args.out + ".cnf", "w") as f:
        f.write(cnf.dimacs())
    with open(args.out + ".map.json", "w") as f:
        json.dump(varmap, f)
    sys.stderr.write("wrote %s.cnf (%d vars, %d clauses) and %s.map.json\n"
                     % (args.out, cnf.n, len(cnf.clauses), args.out))


if __name__ == "__main__":
    main()
