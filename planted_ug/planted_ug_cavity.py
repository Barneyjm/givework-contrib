"""
planted_ug_cavity.py
====================

Statistical-inference view of planted Unique Label Cover over Z_k
(a.k.a. planted Max-2-Lin(Z_k) / Z_k synchronization / censored labeled SBM),
attacked with the physicists' cavity method (belief propagation) plus spectral
and (optional) SDP baselines, to hunt for an ALGORITHMIC hard phase.

Model
-----
Variables x_i in Z_k. Each edge (i,j) carries a constraint x_j - x_i = c_ij (mod k).
Planting: draw x* uniform in Z_k^n; for each edge set c_ij = (x*_j - x*_i) mod k with
prob (1-eta), else c_ij = uniform in Z_k (edge noise / censoring). The Bayes-optimal
edge likelihood factor is
    psi_ij(a,b) = a_w if (b-a) mod k == c_ij else b_w,
with a_w = (1-eta) + eta/k, b_w = eta/k.

This file is intended to be RUN on CPU (numpy required; networkx and cvxpy optional).
Nothing here was executed by the author who wrote it; the __main__ block runs the
sanity gates and a small demo sweep and prints JSON. See run_sweep.py for the full sweep.

License: MIT.
"""

from __future__ import annotations
import argparse
import itertools
import json
import math
from dataclasses import dataclass, field
from typing import Dict, List, Tuple, Optional

import numpy as np

# --------------------------------------------------------------------------------------
# Edge factor
# --------------------------------------------------------------------------------------

def factor_weights(eta: float, k: int) -> Tuple[float, float]:
    """Bayes-optimal (consistent, inconsistent) edge weights for censored Z_k."""
    a_w = (1.0 - eta) + eta / k
    b_w = eta / k
    return a_w, b_w


# --------------------------------------------------------------------------------------
# Graph ensembles  (each returns (n, edges) with edges a list of (i, j), i < j)
# --------------------------------------------------------------------------------------

def er_graph(n: int, c: float, rng: np.random.Generator) -> Tuple[int, List[Tuple[int, int]]]:
    """Erdos-Renyi G(n, p) with average degree c: p = c/(n-1)."""
    p = c / (n - 1)
    iu = np.triu_indices(n, k=1)
    mask = rng.random(iu[0].shape[0]) < p
    edges = list(zip(iu[0][mask].tolist(), iu[1][mask].tolist()))
    return n, edges


def random_regular(n: int, d: int, rng: np.random.Generator,
                   max_tries: int = 200) -> Tuple[int, List[Tuple[int, int]]]:
    """Configuration-model random d-regular graph (rejects self/multi-edges)."""
    if (n * d) % 2 != 0:
        raise ValueError("n*d must be even")
    for _ in range(max_tries):
        stubs = np.repeat(np.arange(n), d)
        rng.shuffle(stubs)
        edges = set()
        ok = True
        for a, b in stubs.reshape(-1, 2):
            a, b = int(a), int(b)
            if a == b:
                ok = False; break
            e = (a, b) if a < b else (b, a)
            if e in edges:
                ok = False; break
            edges.add(e)
        if ok:
            return n, sorted(edges)
    raise RuntimeError("random_regular failed to build a simple graph; retry with new seed")


def hypercube_cayley(m: int) -> Tuple[int, List[Tuple[int, int]]]:
    """Z_2^m hypercube Cayley graph: n = 2^m vertices, low small-set expansion.
    A canonical NON-EXPANDER family with rising threshold rank as m grows."""
    n = 1 << m
    edges = set()
    for v in range(n):
        for b in range(m):
            w = v ^ (1 << b)
            e = (v, w) if v < w else (w, v)
            edges.add(e)
    return n, sorted(edges)


def torus_2d(L: int) -> Tuple[int, List[Tuple[int, int]]]:
    """L x L periodic 2D grid (4-regular, poor expansion / small spectral gap)."""
    n = L * L
    idx = lambda r, cc: (r % L) * L + (cc % L)
    edges = set()
    for r in range(L):
        for cc in range(L):
            v = idx(r, cc)
            for (dr, dc) in ((0, 1), (1, 0)):
                w = idx(r + dr, cc + dc)
                e = (v, w) if v < w else (w, v)
                if v != w:
                    edges.add(e)
    return n, sorted(edges)


def two_cluster(n: int, c_in: float, c_out: float,
                rng: np.random.Generator) -> Tuple[int, List[Tuple[int, int]]]:
    """Planted-dense-cluster ensemble: two equal blocks, dense inside, sparse across.
    Low conductance between blocks -> small spectral gap / high threshold rank."""
    half = n // 2
    block = np.array([0] * half + [1] * (n - half))
    iu = np.triu_indices(n, k=1)
    same = block[iu[0]] == block[iu[1]]
    pin = c_in / (n - 1)
    pout = c_out / (n - 1)
    prob = np.where(same, pin, pout)
    mask = rng.random(prob.shape[0]) < prob
    edges = list(zip(iu[0][mask].tolist(), iu[1][mask].tolist()))
    return n, edges


# --------------------------------------------------------------------------------------
# Planting
# --------------------------------------------------------------------------------------

@dataclass
class Instance:
    n: int
    k: int
    eta: float
    edges: List[Tuple[int, int]]
    c: np.ndarray
    xstar: np.ndarray
    adj: List[List[int]] = field(default_factory=list)
    einc: List[List[int]] = field(default_factory=list)


def plant(n: int, edges: List[Tuple[int, int]], k: int, eta: float,
          rng: np.random.Generator) -> Instance:
    xstar = rng.integers(0, k, size=n)
    E = len(edges)
    c = np.empty(E, dtype=np.int64)
    flip = rng.random(E) < eta
    rnd = rng.integers(0, k, size=E)
    for idx, (i, j) in enumerate(edges):
        true_diff = (xstar[j] - xstar[i]) % k
        c[idx] = rnd[idx] if flip[idx] else true_diff
    adj = [[] for _ in range(n)]
    einc = [[] for _ in range(n)]
    for idx, (i, j) in enumerate(edges):
        adj[i].append(j); adj[j].append(i)
        einc[i].append(idx); einc[j].append(idx)
    return Instance(n=n, k=k, eta=eta, edges=edges, c=c, xstar=xstar, adj=adj, einc=einc)


# --------------------------------------------------------------------------------------
# Overlap metrics (up to a global shift in Z_k)
# --------------------------------------------------------------------------------------

def overlap_shift(x: np.ndarray, xstar: np.ndarray, k: int) -> Tuple[float, int]:
    best, bs = -1.0, 0
    for s in range(k):
        frac = float(np.mean(((x + s) % k) == xstar))
        if frac > best:
            best, bs = frac, s
    return best, bs


def normalized_overlap(frac: float, k: int) -> float:
    return (frac - 1.0 / k) / (1.0 - 1.0 / k)


# --------------------------------------------------------------------------------------
# Belief propagation (cavity method)
# --------------------------------------------------------------------------------------

@dataclass
class BPResult:
    marginals: np.ndarray
    x_round: np.ndarray
    bethe_logZ: float
    converged: bool
    iters: int
    overlap_frac: float
    overlap_norm: float


def _normalize_rows(M: np.ndarray) -> np.ndarray:
    s = M.sum(axis=1, keepdims=True)
    s[s == 0] = 1.0
    return M / s


def bp_run(inst: Instance, max_iter: int = 500, tol: float = 1e-8,
           damping: float = 0.0, seed: int = 0, init: str = "random") -> BPResult:
    """Iterate BP to a fixed point on a planted Z_k instance.

    For undirected edge idx=(i,j) with i<j and constraint x_j - x_i = c:
        m_{i->j}(x_j) = b + (a-b) * h_{i->j}((x_j - c) mod k)
        m_{j->i}(x_i) = b + (a-b) * h_{j->i}((x_i + c) mod k)
    where h is the normalized product of the OTHER incoming messages at the sender.
    The message already sums to 1 because psi is a proper likelihood (k*b + (a-b) = 1).
    """
    n, k, E = inst.n, inst.k, len(inst.edges)
    a_w, b_w = factor_weights(inst.eta, k)
    rng = np.random.default_rng(seed)
    if init == "uniform":
        msg_ij = np.full((E, k), 1.0 / k)
        msg_ji = np.full((E, k), 1.0 / k)
    else:
        msg_ij = _normalize_rows(rng.random((E, k)) + 1e-3)
        msg_ji = _normalize_rows(rng.random((E, k)) + 1e-3)
    edges = inst.edges
    cc = inst.c

    incoming = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        incoming[j].append((e, 0))  # node j receives msg_ij
        incoming[i].append((e, 1))  # node i receives msg_ji

    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        logprod = np.zeros((n, k))
        for v in range(n):
            acc = np.zeros(k)
            for (e, role) in incoming[v]:
                msg = msg_ij[e] if role == 0 else msg_ji[e]
                acc += np.log(np.clip(msg, 1e-300, None))
            logprod[v] = acc
        new_ij = msg_ij.copy(); new_ji = msg_ji.copy()
        max_delta = 0.0
        xj = np.arange(k)
        for e, (i, j) in enumerate(edges):
            c = int(cc[e])
            hi_log = logprod[i] - np.log(np.clip(msg_ji[e], 1e-300, None))
            hi = np.exp(hi_log - hi_log.max()); hi /= hi.sum()
            hj_log = logprod[j] - np.log(np.clip(msg_ij[e], 1e-300, None))
            hj = np.exp(hj_log - hj_log.max()); hj /= hj.sum()
            mij = b_w + (a_w - b_w) * hi[(xj - c) % k]
            mji = b_w + (a_w - b_w) * hj[(xj + c) % k]
            mij /= mij.sum(); mji /= mji.sum()
            if damping > 0:
                mij = damping * msg_ij[e] + (1 - damping) * mij
                mji = damping * msg_ji[e] + (1 - damping) * mji
                mij /= mij.sum(); mji /= mji.sum()
            new_ij[e] = mij; new_ji[e] = mji
            max_delta = max(max_delta, float(np.abs(mij - msg_ij[e]).max()),
                            float(np.abs(mji - msg_ji[e]).max()))
        msg_ij, msg_ji = new_ij, new_ji
        if max_delta < tol:
            converged = True; break

    marg = np.zeros((n, k))
    for v in range(n):
        acc = np.zeros(k)
        for (e, role) in incoming[v]:
            msg = msg_ij[e] if role == 0 else msg_ji[e]
            acc += np.log(np.clip(msg, 1e-300, None))
        acc -= acc.max()
        p = np.exp(acc); p /= p.sum()
        marg[v] = p
    x_round = marg.argmax(axis=1)
    logZ = bethe_free_entropy(inst, msg_ij, msg_ji, a_w, b_w)
    frac, _ = overlap_shift(x_round, inst.xstar, k)
    return BPResult(marginals=marg, x_round=x_round, bethe_logZ=logZ,
                    converged=converged, iters=it,
                    overlap_frac=frac, overlap_norm=normalized_overlap(frac, k))


def bethe_free_entropy(inst: Instance, msg_ij: np.ndarray, msg_ji: np.ndarray,
                       a_w: float, b_w: float) -> float:
    """log Z_Bethe = sum_i log z_i - sum_(ij) log z_ij (validate vs brute force)."""
    n, k = inst.n, inst.k
    edges = inst.edges; cc = inst.c
    incoming = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        incoming[j].append((e, 0)); incoming[i].append((e, 1))
    logprod = np.zeros((n, k)); z_site = 0.0
    for v in range(n):
        acc = np.zeros(k)
        for (e, role) in incoming[v]:
            msg = msg_ij[e] if role == 0 else msg_ji[e]
            acc += np.log(np.clip(msg, 1e-300, None))
        logprod[v] = acc
        m = acc.max()
        z_site += m + math.log(np.exp(acc - m).sum())
    z_edge = 0.0
    xi = np.arange(k)
    for e, (i, j) in enumerate(edges):
        c = int(cc[e])
        hi_log = logprod[i] - np.log(np.clip(msg_ji[e], 1e-300, None))
        hi = np.exp(hi_log - hi_log.max()); hi /= hi.sum()
        hj_log = logprod[j] - np.log(np.clip(msg_ij[e], 1e-300, None))
        hj = np.exp(hj_log - hj_log.max()); hj /= hj.sum()
        match = float(np.sum(hi * hj[(xi + c) % k]))
        z_ij = b_w + (a_w - b_w) * match
        z_edge += math.log(max(z_ij, 1e-300))
    return z_site - z_edge


# --------------------------------------------------------------------------------------
# Brute-force partition function (validation only, tiny instances)
# --------------------------------------------------------------------------------------

def brute_force_logZ(inst: Instance) -> float:
    n, k = inst.n, inst.k
    a_w, b_w = factor_weights(inst.eta, k)
    logterms = []
    for assign in itertools.product(range(k), repeat=n):
        x = np.array(assign); lw = 0.0
        for e, (i, j) in enumerate(inst.edges):
            consistent = ((x[j] - x[i]) % k) == inst.c[e]
            lw += math.log(a_w if consistent else b_w)
        logterms.append(lw)
    m = max(logterms)
    return m + math.log(sum(math.exp(t - m) for t in logterms))


# --------------------------------------------------------------------------------------
# Spectral baseline (Z_k synchronization, character-1)
# --------------------------------------------------------------------------------------

def spectral_zk(inst: Instance) -> Tuple[np.ndarray, float]:
    """Top eigenvector of Hermitian H with H[i,j]=omega^{-c_ij} (i<j), omega=e^{2pi i/k}.
    Round each phase to Z_k, align by best global shift."""
    n, k = inst.n, inst.k
    omega = np.exp(2j * np.pi / k)
    H = np.zeros((n, n), dtype=complex)
    for e, (i, j) in enumerate(inst.edges):
        val = omega ** (-int(inst.c[e]))
        H[i, j] = val; H[j, i] = np.conjugate(val)
    w, V = np.linalg.eigh(H)
    v = V[:, -1]
    x = np.round(np.angle(v) / (2 * np.pi / k)).astype(int) % k
    frac, _ = overlap_shift(x, inst.xstar, k)
    return x, normalized_overlap(frac, k)


# --------------------------------------------------------------------------------------
# SDP baseline (optional; needs cvxpy). Basic Z_k-sync SDP relaxation.
# --------------------------------------------------------------------------------------

def sdp_zk(inst: Instance) -> Optional[Tuple[np.ndarray, float, float]]:
    """Basic synchronization SDP: max <C,X>, X>=0 (Hermitian), diag(X)=1.
    C[i,j]=omega^{-c_ij}. Rank-1 rounding via top eigenvector. Returns
    (x_round, ov_norm, sdp_value) or None if cvxpy unavailable."""
    try:
        import cvxpy as cp
    except Exception:
        return None
    n, k = inst.n, inst.k
    omega = np.exp(2j * np.pi / k)
    C = np.zeros((n, n), dtype=complex)
    for e, (i, j) in enumerate(inst.edges):
        val = omega ** (-int(inst.c[e]))
        C[i, j] = val; C[j, i] = np.conjugate(val)
    X = cp.Variable((n, n), hermitian=True)
    constraints = [X >> 0] + [X[i, i] == 1 for i in range(n)]
    prob = cp.Problem(cp.Maximize(cp.real(cp.trace(C @ X))), constraints)
    prob.solve()
    Xv = X.value
    w, V = np.linalg.eigh(Xv)
    v = V[:, -1]
    x = np.round(np.angle(v) / (2 * np.pi / k)).astype(int) % k
    frac, _ = overlap_shift(x, inst.xstar, k)
    return x, normalized_overlap(frac, k), float(prob.value)


# --------------------------------------------------------------------------------------
# Threshold references
# --------------------------------------------------------------------------------------

def ks_threshold_regular_z2(d: int) -> float:
    """Kesten-Stigum / censored-SBM detection threshold for Z_2 on d-regular graphs:
    detection possible iff d*(1-2*eta)^2 > 1, i.e. eta < (1 - 1/sqrt(d))/2."""
    return (1 - 1 / math.sqrt(d)) / 2


# --------------------------------------------------------------------------------------
# One full evaluation on an instance
# --------------------------------------------------------------------------------------

def evaluate_instance(inst: Instance, bp_inits: int = 3, run_sdp: bool = False) -> Dict:
    best_bp = None
    for s in range(bp_inits):
        res = bp_run(inst, seed=1000 + s, init="random")
        if best_bp is None or res.overlap_norm > best_bp.overlap_norm:
            best_bp = res
    _, sp_ov = spectral_zk(inst)
    out = {
        "n": inst.n, "k": inst.k, "eta": inst.eta, "n_edges": len(inst.edges),
        "avg_deg": 2 * len(inst.edges) / inst.n,
        "bp_overlap_norm": best_bp.overlap_norm,
        "bp_overlap_frac": best_bp.overlap_frac,
        "bp_converged": best_bp.converged, "bp_iters": best_bp.iters,
        "bethe_logZ_per_node": best_bp.bethe_logZ / inst.n,
        "spectral_overlap_norm": sp_ov,
    }
    if run_sdp:
        sd = sdp_zk(inst)
        if sd is not None:
            out["sdp_overlap_norm"] = sd[1]; out["sdp_value"] = sd[2]
    return out


# --------------------------------------------------------------------------------------
# Sanity gates
# --------------------------------------------------------------------------------------

def sanity_gates() -> Dict:
    report = {}
    rng = np.random.default_rng(0)
    # Gate 1: eta=0 perfect recovery on tree-like d-regular
    g_n, edges = random_regular(60, 3, rng)
    inst = plant(g_n, edges, 3, 0.0, rng)
    res = bp_run(inst, seed=1, init="random")
    report["gate1_eta0_regular_overlap"] = res.overlap_frac
    # Gate 2: Bethe vs brute force on tiny instance
    _, e2 = er_graph(8, 1.6, rng)
    inst2 = plant(8, e2, 3, 0.25, rng)
    res2 = bp_run(inst2, seed=2, init="random", max_iter=2000, damping=0.3)
    bf = brute_force_logZ(inst2)
    report["gate2_bethe_logZ"] = res2.bethe_logZ
    report["gate2_bruteforce_logZ"] = bf
    report["gate2_abs_err"] = abs(res2.bethe_logZ - bf)
    # Gate 3: Z_2 detection threshold near KS on d-regular
    d3 = 5; eta_c = ks_threshold_regular_z2(d3)
    report["gate3_ks_eta_c_d5"] = eta_c
    grid = {}
    for eta in [max(0.0, eta_c - 0.08), eta_c, min(0.5, eta_c + 0.08)]:
        ovs = []
        for rep in range(4):
            gg_n, ee = random_regular(400, d3, rng)
            ins = plant(gg_n, ee, 2, eta, rng)
            ovs.append(bp_run(ins, seed=10 + rep, init="random").overlap_norm)
        grid[round(eta, 4)] = float(np.mean(ovs))
    report["gate3_bp_overlap_by_eta"] = grid
    # Gate 4: fixed-point stability across inits
    gg_n, ee = random_regular(200, 4, rng)
    ins = plant(gg_n, ee, 3, 0.1, rng)
    ovs = [bp_run(ins, seed=s, init="random").overlap_norm for s in range(5)]
    report["gate4_overlap_std_over_inits"] = float(np.std(ovs))
    report["gate4_overlap_mean"] = float(np.mean(ovs))
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sanity", action="store_true")
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--sdp", action="store_true")
    args = ap.parse_args()
    out = {}
    if args.sanity or not args.demo:
        out["sanity"] = sanity_gates()
    if args.demo:
        rng = np.random.default_rng(7)
        rows = []
        for (name, mkG) in [("regular_d5", lambda: random_regular(400, 5, rng)),
                            ("hypercube_m8", lambda: hypercube_cayley(8)),
                            ("torus_L20", lambda: torus_2d(20))]:
            for eta in [0.05, 0.15, 0.25]:
                gn, edges = mkG()
                inst = plant(gn, edges, 3, eta, rng)
                r = evaluate_instance(inst, bp_inits=2, run_sdp=args.sdp)
                r["ensemble"] = name; rows.append(r)
        out["demo_sweep"] = rows
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
