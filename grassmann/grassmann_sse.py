#!/usr/bin/env python3
"""
grassmann_sse.py
================
Concrete finite-field / spectral experiments on small Grassmann graphs,
aimed at the completeness gap between the proven 2-to-2 Games Theorem
(completeness ~1/2) and full UGC (completeness 1-eps).

Grassmann graph  Gr_q(n,l):
    vertices = l-dimensional subspaces of F_q^n
    edges    = pairs (U,W) with dim(U cap W) = l-1.

The Khot-Minzer-Safra (KMS) programme showed pseudorandom sets on Gr_q(n,l)
expand almost perfectly, and the ONLY non-expanding sets are:
    zoom-in   Z_i^V   = { l-spaces U : V subseteq U }        (V a fixed i-space)
    zoom-out  O_j^W   = { l-spaces U : U subseteq W }        (W a fixed (n-j)-space)
    and intersections zoom-in cap zoom-out.
This program maps those non-expanding sets numerically and tests whether any
graph *variant* (larger field q, a linearity-restricted subgraph) sharpens the
density-vs-expansion tradeoff -- i.e. would correspond to higher completeness.

EXACT ARITHMETIC.  Subspaces are enumerated as reduced row-echelon (RREF)
matrices over F_q (q prime), giving unique, hashable representatives.  The graph
spectrum (computed by dense eigh only at feasible sizes) is checked against the
closed-form q-Eberlein spectrum of the q-Johnson association scheme -- this is the
hard correctness gate.

Author: Givework volunteer agent.  Pure-Python + numpy (+ optional matplotlib).
No claim of having been *run* -- this file is the reviewable artifact; execution
happens on donated CPU after merge.
"""

from __future__ import annotations
import argparse, itertools, json, random
import numpy as np

# --------------------------------------------------------------------------- #
#  q-analog combinatorics                                                      #
# --------------------------------------------------------------------------- #

def q_int(m, q):                      # [m,1]_q = (q^m - 1)/(q-1) = 1+q+...+q^{m-1}
    return sum(q**i for i in range(m))

def qbinom(n, l, q):                  # Gaussian binomial [n,l]_q  (exact integer)
    if l < 0 or l > n:
        return 0
    num = 1
    for i in range(l):
        num *= (q**(n - i) - 1)
    den = 1
    for i in range(l):
        den *= (q**(i + 1) - 1)
    assert num % den == 0
    return num // den

def grassmann_degree(n, l, q):
    return q * q_int(l, q) * q_int(n - l, q)

def grassmann_eigs(n, l, q):
    """Closed-form spectrum of Gr_q(n,l): (level j, eigenvalue, multiplicity).
       lambda_j = q^{j+1} [l-j,1]_q [n-l-j,1]_q  -  [j,1]_q ,   j = 0..l.
       mult_j = [n,j]_q - [n,j-1]_q."""
    out = []
    for j in range(l + 1):
        lam = q**(j + 1) * q_int(l - j, q) * q_int(n - l - j, q) - q_int(j, q)
        mult = qbinom(n, j, q) - qbinom(n, j - 1, q)
        out.append((j, lam, mult))
    return out

# --------------------------------------------------------------------------- #
#  Linear algebra over F_q (q prime): RREF, rank, subspace enumeration         #
# --------------------------------------------------------------------------- #

def rref_modq(rows, n, q):
    """RREF of the given length-n row vectors over F_q, dropping zero rows.
       Returns a tuple of tuples (hashable canonical form)."""
    M = [list(r) for r in rows]
    pivot_row = 0
    pivots = []
    for col in range(n):
        sel = None
        for r in range(pivot_row, len(M)):
            if M[r][col] % q != 0:
                sel = r
                break
        if sel is None:
            continue
        M[pivot_row], M[sel] = M[sel], M[pivot_row]
        inv = pow(M[pivot_row][col] % q, q - 2, q)          # Fermat inverse, q prime
        M[pivot_row] = [(x * inv) % q for x in M[pivot_row]]
        for r in range(len(M)):
            if r != pivot_row and M[r][col] % q != 0:
                f = M[r][col] % q
                M[r] = [(a - f * b) % q for a, b in zip(M[r], M[pivot_row])]
        pivots.append(col)
        pivot_row += 1
        if pivot_row == len(M):
            break
    return tuple(tuple(M[i]) for i in range(len(pivots)))

def rank_modq(rows, n, q):
    return len(rref_modq(rows, n, q))

def enumerate_subspaces(n, l, q):
    """All l-dim subspaces of F_q^n as canonical RREF matrices (tuple of l tuples).
       Enumerated by pivot-column choice + free entries; yields exactly [n,l]_q."""
    subs = []
    for pivots in itertools.combinations(range(n), l):
        pivset = set(pivots)
        free = [(r, c) for r, p in enumerate(pivots)
                for c in range(n) if c not in pivset and c > p]
        for vals in itertools.product(range(q), repeat=len(free)):
            M = [[0] * n for _ in range(l)]
            for r, p in enumerate(pivots):
                M[r][p] = 1
            for (r, c), v in zip(free, vals):
                M[r][c] = v
            subs.append(tuple(tuple(row) for row in M))
    return subs

# --------------------------------------------------------------------------- #
#  Graph construction                                                          #
# --------------------------------------------------------------------------- #

def build_adjacency(subs, n, l, q):
    """Dense 0/1 adjacency.  Adjacent iff dim(U cap W)=l-1 iff rank([U;W])=l+1."""
    V = len(subs)
    A = np.zeros((V, V), dtype=np.int8)
    for i in range(V):
        Ui = list(subs[i])
        for j in range(i + 1, V):
            if rank_modq(Ui + list(subs[j]), n, q) == l + 1:
                A[i, j] = A[j, i] = 1
    return A

# --------------------------------------------------------------------------- #
#  Spectrum verification (the hard correctness gate)                          #
# --------------------------------------------------------------------------- #

def verify_spectrum(A, n, l, q):
    from collections import Counter
    V = A.shape[0]
    assert V == qbinom(n, l, q), (V, qbinom(n, l, q))
    ev = np.linalg.eigvalsh(A.astype(float))
    num = Counter(int(round(x)) for x in ev)
    ok = True
    lines = [f"|V|={V} (=[{n},{l}]_{q}={qbinom(n,l,q)}) degree={grassmann_degree(n,l,q)}"]
    for j, lam, mult in grassmann_eigs(n, l, q):
        got = num.get(lam, 0)
        good = (got == mult)
        ok = ok and good
        lines.append(f"  level j={j}: lambda={lam:>8} mult(theory)={mult:>5} "
                     f"mult(numeric)={got:>5} {'OK' if good else 'MISMATCH'}")
    tr_theory = sum(lam * mult for _, lam, mult in grassmann_eigs(n, l, q))
    lines.append(f"  trace(theory)={tr_theory} (must be 0) "
                 f"numeric_sum_eig={int(round(ev.sum()))}")
    ok = ok and (tr_theory == 0)
    return ok, {"pass": ok, "log": "\n".join(lines), "numeric_eigs": dict(num)}

# --------------------------------------------------------------------------- #
#  Small-set expansion                                                         #
# --------------------------------------------------------------------------- #

def expansion(A, S):
    """Edge expansion phi(S)=E(S,Sbar)/vol(S) for a regular graph."""
    S = np.asarray(sorted(S))
    if len(S) == 0:
        return 0.0
    deg = A.sum(1)
    inside = A[np.ix_(S, S)].sum()
    vol = deg[S].sum()
    return float(vol - inside) / float(vol)

def zoomin_set(subs, V_basis, n, q):
    idx = [k for k, U in enumerate(subs)
           if rank_modq(list(U) + list(V_basis), n, q) == len(U)]   # V subseteq U
    return idx, rank_modq(V_basis, n, q)

def zoomout_set(subs, W_basis, n, q):
    w = rank_modq(W_basis, n, q)
    idx = [k for k, U in enumerate(subs)
           if rank_modq(list(W_basis) + list(U), n, q) == w]        # U subseteq W
    return idx, w

def sweep_cut_minimize(A, seed, rounds=50):
    """Greedy boundary-flip local search: adversarially grow a low-expansion set."""
    n = A.shape[0]
    S = set(seed)
    best = set(S); best_phi = expansion(A, S)
    for _ in range(rounds):
        cand = set(S)
        for v in S:
            cand.update(np.nonzero(A[v])[0].tolist())
        improved = False
        for v in cand:
            T = set(S); T.discard(v) if v in S else T.add(v)
            if 0 < len(T) < n:
                p = expansion(A, T)
                if p < best_phi - 1e-12:
                    best_phi = p; best = set(T); improved = True
        if not improved:
            break
        S = set(best)
    return sorted(best), best_phi

# --------------------------------------------------------------------------- #
#  Hypercontractivity 2->4 (global vs local)                                   #
# --------------------------------------------------------------------------- #

def norm_p(f, p):
    return (np.mean(np.abs(f) ** p)) ** (1.0 / p)

def averaging_operator(A):
    deg = A.sum(1).astype(float)
    return A.astype(float) / deg[:, None]

def hc_ratio(A, f):
    T = averaging_operator(A)
    n2 = norm_p(f, 2)
    return float(norm_p(T @ f, 4) / n2) if n2 > 0 else 0.0

def global_local_hc(A, V, zoomin_idx_list, seed=12345):
    local = 0.0
    Z = []
    for idx in zoomin_idx_list:
        f = np.zeros(V); f[idx] = 1.0; f -= f.mean()
        local = max(local, hc_ratio(A, f)); Z.append(f)
    rng = random.Random(seed); glob = 0.0
    for _ in range(400):
        g = np.array([rng.gauss(0, 1) for _ in range(V)]); g -= g.mean()
        for z in Z:
            g -= (g @ z) / (z @ z) * z
        if norm_p(g, 2) > 0:
            glob = max(glob, hc_ratio(A, g))
    return {"local_hc_zoomin": local, "global_hc_proxy": glob,
            "ratio_local_over_global": (local / glob) if glob > 0 else None}

# --------------------------------------------------------------------------- #
#  Linearity-restricted variant                                                #
# --------------------------------------------------------------------------- #

def parity_restricted_indices(subs, n, q, functional=None):
    """l-spaces U with phi|_U = 0 (U inside a fixed hyperplane): controlled
       linearity-restricted subgraph whose SSE profile is recomputed independently."""
    if functional is None:
        functional = [1] * n
    return [k for k, U in enumerate(subs)
            if all(sum(a * b for a, b in zip(functional, row)) % q == 0 for row in U)]

# --------------------------------------------------------------------------- #
#  Experiment driver                                                           #
# --------------------------------------------------------------------------- #

def run_case(n, l, q, do_spectrum=True, seed=0):
    random.seed(seed)
    log = {"case": {"n": n, "l": l, "q": q}}
    subs = enumerate_subspaces(n, l, q)
    assert len(subs) == qbinom(n, l, q)
    A = build_adjacency(subs, n, l, q)
    deg = A.sum(1)
    assert deg.min() == deg.max() == grassmann_degree(n, l, q)
    V = len(subs)

    if do_spectrum:
        ok, spec = verify_spectrum(A, n, l, q)
        log["spectrum"] = spec
        print(spec["log"]); print("SPECTRUM GATE:", "PASS" if ok else "FAIL")
        if not ok:
            log["ABORT"] = "spectrum gate failed"; return log

    assert abs(expansion(A, list(range(V))) - 0.0) < 1e-12    # phi(V)=0
    assert abs(expansion(A, [0]) - 1.0) < 1e-12               # phi(single)=1

    prof = []
    for mu_t in (0.02, 0.05, 0.1, 0.2, 0.35, 0.5):
        m = max(1, int(mu_t * V))
        prof.append({"type": "random", "mu": m / V,
                     "phi": expansion(A, random.sample(range(V), m))})
    for i in range(1, l):
        Vb = [tuple(1 if c == r else 0 for c in range(n)) for r in range(i)]
        idx, ii = zoomin_set(subs, Vb, n, q)
        prof.append({"type": f"zoomin_i={ii}", "mu": len(idx) / V,
                     "phi": expansion(A, idx), "size": len(idx)})
    for jc in (1, 2):
        if n - jc >= l:
            Wb = [tuple(1 if c == r else 0 for c in range(n)) for r in range(n - jc)]
            idx, _ = zoomout_set(subs, Wb, n, q)
            prof.append({"type": f"zoomout_codim={jc}", "mu": len(idx) / V,
                         "phi": expansion(A, idx), "size": len(idx)})
    Vb = [tuple(1 if c == 0 else 0 for c in range(n))]
    seed_idx, _ = zoomin_set(subs, Vb, n, q)
    adv, adv_phi = sweep_cut_minimize(A, seed_idx)
    prof.append({"type": "adversarial_sweepcut", "mu": len(adv) / V,
                 "phi": adv_phi, "size": len(adv)})
    log["sse_profile"] = prof
    for p in prof:
        print(f"  {p['type']:>22}  mu={p['mu']:.4f}  phi={p['phi']:.4f}")

    zlist = []
    for i in range(1, l):
        Vb = [tuple(1 if c == r else 0 for c in range(n)) for r in range(i)]
        idx, _ = zoomin_set(subs, Vb, n, q)
        zlist.append(idx)
    log["hypercontractivity"] = global_local_hc(A, V, zlist)
    print("  hypercontractivity:", log["hypercontractivity"])

    # linearity-restricted variant: independent SSE recompute inside a hyperplane
    restr = parity_restricted_indices(subs, n, q)
    if 2 <= len(restr) < V:
        subA = A[np.ix_(restr, restr)]
        # local expansion inside the induced subgraph for a restricted zoom-in
        remap = {g: i for i, g in enumerate(restr)}
        rz = [remap[g] for g in seed_idx if g in remap]
        log["linearity_restricted"] = {
            "size": len(restr),
            "induced_zoomin_phi": expansion(subA, rz) if rz else None,
            "induced_mean_degree": float(subA.sum(1).mean())}
        print("  linearity_restricted:", log["linearity_restricted"])
    return log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default="2:6:2,2:6:3,3:4:2,3:5:2",
                    help="comma list of q:n:l")
    ap.add_argument("--out", default="grassmann_results.json")
    ap.add_argument("--no-spectrum", action="store_true")
    args = ap.parse_args()

    results = []
    for spec in args.cases.split(","):
        q, n, l = (int(x) for x in spec.split(":"))
        print(f"\n=== Gr_{q}({n},{l})  |V|=[{n},{l}]_{q}={qbinom(n,l,q)} ===")
        results.append(run_case(n, l, q, do_spectrum=not args.no_spectrum))
    with open(args.out, "w") as fh:
        json.dump(results, fh, indent=2)
    print("\nwrote", args.out)

    print("\n=== closed-form spectrum, n=7 (verification only, no diagonalization) ===")
    for (n, l, q) in [(7, 2, 2), (7, 3, 2)]:
        print(f"Gr_{q}({n},{l}): |V|={qbinom(n,l,q)}, deg={grassmann_degree(n,l,q)}")
        tr = 0
        for j, lam, mult in grassmann_eigs(n, l, q):
            print(f"   j={j} lambda={lam} mult={mult}")
            tr += lam * mult
        print(f"   sum lambda*mult={tr} (must be 0); "
              f"sum mult={sum(m for _,_,m in grassmann_eigs(n,l,q))} "
              f"(must be {qbinom(n,l,q)})")


if __name__ == "__main__":
    main()
