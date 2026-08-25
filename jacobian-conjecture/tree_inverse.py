#!/usr/bin/env python3
"""
tree_inverse.py

Rooted-tree (Bass-Connell-Wright / Wright) expansion of the formal inverse of
F = X + H, with H a homogeneous *cubic* map given by a symmetric trilinear form,
together with an independent order-by-order series inversion used as a GATE, and
scaffolding to search for a sign-reversing involution / vanishing statistic in the
high-degree tree blocks when JH is nilpotent.

Everything is exact (Fraction). No third-party dependencies. Pure Python 3.

------------------------------------------------------------------------------
MATH
------------------------------------------------------------------------------
F(X) = X + H(X), H(X) = H(X,X,X) with H(.,.,.) symmetric trilinear.
The inverse G = F^{-1} satisfies the fixed point   G = Y - H(G,G,G).
Unrolling gives EXACTLY the ordered-ternary-tree expansion

    G = sum over finite ordered ternary trees T of  Value(T),
    Value(Leaf)          = Y                       (the identity map, degree 1)
    Value(Node(a,b,c))   = -H(Value(a),Value(b),Value(c))

A tree with N internal nodes contributes in total degree 2N+1.  Because the tree
sum is structurally identical to the recursion, comparing it against an
INDEPENDENT order-by-order inversion detects implementation errors (the GATE,
step (b) of the task): they must agree exactly.

JH(X) = 3*H(X,X,-) as a matrix.  JH nilpotent of index r  <=>  M(X)^r = 0 where
M(X)v = H(X,X,v), for all X.  For a strictly-upper-triangular ("triangular HNP")
cubic H the tree sum TERMINATES and G is a polynomial -- these are the controls.
------------------------------------------------------------------------------
"""

from fractions import Fraction


def p_zero():
    return {}


def p_add(a, b):
    out = dict(a)
    for m, c in b.items():
        nc = out.get(m, Fraction(0)) + c
        if nc == 0:
            out.pop(m, None)
        else:
            out[m] = nc
    return out


def p_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return {}
    return {m: c * s for m, c in a.items()}


def p_mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            nc = out.get(m, Fraction(0)) + ca * cb
            if nc == 0:
                out.pop(m, None)
            else:
                out[m] = nc
    return out


def p_deg_part(a, d):
    return {m: c for m, c in a.items() if sum(m) == d}


def v_add(u, w):
    return tuple(p_add(a, b) for a, b in zip(u, w))


def v_deg_part(u, d):
    return tuple(p_deg_part(a, d) for a in u)


def v_is_zero(u):
    return all(len(a) == 0 for a in u)


def v_eq(u, w):
    return all(a == b for a, b in zip(u, w))


def identity_vector(n):
    """Y = (X_0, ..., X_{n-1})."""
    out = []
    for i in range(n):
        e = [0] * n
        e[i] = 1
        out.append({tuple(e): Fraction(1)})
    return tuple(out)


def _perms3(j, k, l):
    return [(j, k, l), (j, l, k), (k, j, l), (k, l, j), (l, j, k), (l, k, j)]


def apply_H(S, n, u, v, w):
    """H(u,v,w)_i = sum over ORDERED (j,k,l) of S[i][sorted(j,k,l)] u_j v_k w_l."""
    out = []
    for i in range(n):
        acc = p_zero()
        Si = S[i]
        for (j, k, l), c in Si.items():
            for (a, b, d) in set(_perms3(j, k, l)):
                term = p_scale(p_mul(p_mul(u[a], v[b]), w[d]), c)
                acc = p_add(acc, term)
        out.append(acc)
    return tuple(out)


def triangular_example(n, monos):
    """Strictly-upper-triangular symmetric cubic: i < min(j,k,l) required."""
    S = [dict() for _ in range(n)]
    for (i, (j, k, l), c) in monos:
        assert i < min(j, k, l), "not strictly upper triangular: node %d" % i
        key = tuple(sorted((j, k, l)))
        S[i][key] = S[i].get(key, Fraction(0)) + Fraction(c)
    return S


def default_examples():
    ex = {}
    # n=3:  H_0 = X_1 X_2^2 , H_1 = X_2^3 , H_2 = 0
    ex["n3_a"] = (3, triangular_example(3, [
        (0, (1, 2, 2), 1),
        (1, (2, 2, 2), 1),
    ]))
    # n=4:  H_0 = X_1 X_2 X_3, H_1 = X_2 X_3^2, H_2 = X_3^3, H_3 = 0
    ex["n4_a"] = (4, triangular_example(4, [
        (0, (1, 2, 3), 1),
        (1, (2, 3, 3), 1),
        (2, (3, 3, 3), 1),
    ]))
    return ex


def gen_trees(N):
    """All ordered ternary trees with exactly N internal nodes."""
    if N == 0:
        yield None
        return
    for a in range(N):
        for b in range(N - a):
            c = N - 1 - a - b
            for t1 in gen_trees(a):
                for t2 in gen_trees(b):
                    for t3 in gen_trees(c):
                        yield (t1, t2, t3)


def tree_value(tree, S, n, Y, cache):
    if tree in cache:
        return cache[tree]
    if tree is None:
        cache[tree] = Y
        return Y
    a = tree_value(tree[0], S, n, Y, cache)
    b = tree_value(tree[1], S, n, Y, cache)
    c = tree_value(tree[2], S, n, Y, cache)
    val = tuple(p_scale(x, -1) for x in apply_H(S, n, a, b, c))
    cache[tree] = val
    return val


def tree_depth(tree):
    if tree is None:
        return 0
    return 1 + max(tree_depth(tree[0]), tree_depth(tree[1]), tree_depth(tree[2]))


def direct_inverse(S, n, maxdeg):
    """Independent order-by-order inversion of G = Y - H(G,G,G)."""
    Y = identity_vector(n)
    G = Y
    d = 3
    while d <= maxdeg:
        HG = apply_H(S, n, G, G, G)
        Gd = tuple(p_scale(p_deg_part(x, d), -1) for x in HG)
        G = v_add(G, Gd)
        d += 2
    return G


def _matrix_MX(S, n, X):
    M = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for (j, k, l), c in S[i].items():
            for (a, b, d) in set(_perms3(j, k, l)):
                M[i][d] += c * X[a] * X[b]
    return M


def _matmul(A, B, n):
    C = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k]:
                for j in range(n):
                    C[i][j] += A[i][k] * B[k][j]
    return C


def _is_zero_matrix(A, n):
    return all(A[i][j] == 0 for i in range(n) for j in range(n))


def nilpotency_index(S, n, tries=4):
    import random
    random.seed(12345)
    best = 0
    for _ in range(tries):
        X = [Fraction(random.randint(-3, 3)) for _ in range(n)]
        M = _matrix_MX(S, n, X)
        P = [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
        r = None
        for k in range(1, n + 2):
            P = _matmul(P, M, n)
            if _is_zero_matrix(P, n):
                r = k
                break
        if r is None:
            return None
        best = max(best, r)
    return best


def v_sum(vs):
    if not vs:
        return None
    out = vs[0]
    for v in vs[1:]:
        out = v_add(out, v)
    return out


def report_involution(deg, lst):
    remaining = [(t, v) for (t, v) in lst if not v_is_zero(v)]

    def key(v):
        return tuple(sorted((i, m, str(c)) for i, poly in enumerate(v)
                            for m, c in poly.items()))

    def negkey(v):
        return tuple(sorted((i, m, str(-c)) for i, poly in enumerate(v)
                            for m, c in poly.items()))

    used = [False] * len(remaining)
    kmap = {}
    for idx, (t, v) in enumerate(remaining):
        kmap.setdefault(key(v), []).append(idx)
    pairs = 0
    for idx, (t, v) in enumerate(remaining):
        if used[idx]:
            continue
        for j in kmap.get(negkey(v), []):
            if j != idx and not used[j]:
                used[idx] = used[j] = True
                pairs += 1
                break
    residual = v_sum([v for k, (t, v) in enumerate(remaining) if not used[k]])
    res_zero = residual is None or v_is_zero(residual)
    print("    deg %2d : %d nonzero trees, %d sign-reversing pairs, residual %s"
          % (deg, len(remaining), pairs,
             "== 0" if res_zero else "!= 0 (genuine block)"))


def run(name, n, S, max_nodes=6):
    Y = identity_vector(n)
    maxdeg = 2 * max_nodes + 1
    print("=" * 70)
    print("EXAMPLE %s   n=%d   trees up to %d nodes (degree %d)"
          % (name, n, max_nodes, maxdeg))

    cache = {}
    treesum = tuple(p_zero() for _ in range(n))
    by_degree = {}
    for N in range(0, max_nodes + 1):
        deg = 2 * N + 1
        lst = []
        for t in gen_trees(N):
            v = tree_value(t, S, n, Y, cache)
            treesum = v_add(treesum, v)
            lst.append((t, v))
        by_degree[deg] = lst
        print("  degree %2d : %6d ordered trees" % (deg, len(lst)))

    G = direct_inverse(S, n, maxdeg)
    ok = all(v_eq(v_deg_part(treesum, d), v_deg_part(G, d))
             for d in range(1, maxdeg + 1))
    print("  GATE tree-sum == direct inverse up to deg %d : %s" % (maxdeg, ok))
    assert ok, "GATE FAILED -- tree formula and direct inversion disagree"

    r = nilpotency_index(S, n)
    print("  nilpotency index r of JH (M(X)=H(X,X,-)) : %s" % r)

    if r is not None:
        counter = 0
        for deg, lst in by_degree.items():
            for t, v in lst:
                if tree_depth(t) >= r and not v_is_zero(v):
                    counter += 1
        print("  naive rule 'depth>=r => value 0' : %s (%d counterexamples)"
              % (counter == 0, counter))

    for deg, lst in by_degree.items():
        if deg < 5:
            continue
        report_involution(deg, lst)


if __name__ == "__main__":
    for name, (n, S) in default_examples().items():
        run(name, n, S, max_nodes=6)
