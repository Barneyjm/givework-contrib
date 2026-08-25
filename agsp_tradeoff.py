#!/usr/bin/env python3
"""
agsp_tradeoff.py
================
Measure the gap-amplification vs locality-blowup tradeoff for the AALV
detectability-lemma AGSP (approximate ground-space projector).

We treat the AALV detectability operator DL as a linear map on operator space and,
for several families of *frustration-free* local Hamiltonians H = (1/m) sum_i Pi_i,
measure per amplification round t:
    - amplified relative gap   g_t = 1 - sigma2_t
      (sigma2_t = top singular value of the amplified AGSP restricted to P0^perp),
    - effective-locality cost:
        (a) operator Schmidt rank of the amplified operator across a balanced cut,
        (b) total Pauli weight above threshold in its Pauli expansion (small n only).

Then it fits   locality_cost ~ (1/Delta)^alpha   across rounds/families and reports
alpha; alpha < 2 <=> the AGSP criterion R*Delta^2 < 1 <=> composable engine.

HONESTY: this file has NOT been executed by its author. Run `python agsp_tradeoff.py`
(numpy only). Dense exact diagonalization limits n <~ 12; Pauli expansion limits n <~ 8.
"""
import itertools
import json
import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = {"I": I2, "X": X, "Y": Y, "Z": Z}


def kron_list(ops):
    out = np.array([[1.0 + 0j]])
    for op in ops:
        out = np.kron(out, op)
    return out


def pauli_string_op(s):
    return kron_list([PAULI[c] for c in s])


def embed(op, sites, n):
    """Embed a 2^k x 2^k operator on ordered `sites` into n qubits."""
    k = len(sites)
    assert op.shape == (2 ** k, 2 ** k)
    full = np.kron(op, np.eye(2 ** (n - k), dtype=complex))
    perm = list(sites) + [q for q in range(n) if q not in sites]
    full = full.reshape([2] * (2 * n))
    inv = np.argsort(perm)
    axes = list(inv) + list(inv + n)
    full = np.transpose(full, axes)
    return full.reshape(2 ** n, 2 ** n)


def _greedy_layers(supports):
    """Partition term indices into layers with pairwise-disjoint supports (greedy)."""
    layers = []
    for i, sup in enumerate(supports):
        placed = False
        for layer in layers:
            if all(not (set(sup) & set(supports[j])) for j in layer):
                layer.append(i)
                placed = True
                break
        if not placed:
            layers.append([i])
    return layers


def family_mps_parent(n, bond=2, seed=0):
    """Random MPS on n qubits (bond dim `bond`) with its 2-site parent-Hamiltonian
    projectors Pi_i = I - support(rho_{i,i+1}). Generically NON-commuting,
    frustration-free, exact MPS ground state. Headline family."""
    rng = np.random.default_rng(seed)
    D = bond
    A = rng.normal(size=(2, D, D)) + 1j * rng.normal(size=(2, D, D))
    carry = np.zeros((1, D, D), dtype=complex)
    carry[0] = np.eye(D, dtype=complex)
    phys = 1
    for _ in range(n):
        new = np.einsum('pab,sbc->psac', carry, A).reshape(phys * 2, D, D)
        carry = new
        phys *= 2
    psi = np.einsum('paa->p', carry)  # periodic trace
    nrm = np.linalg.norm(psi)
    if nrm < 1e-12:
        v = rng.normal(size=D) + 1j * rng.normal(size=D)
        carry = v.reshape(1, D)
        phys = 1
        for _ in range(n):
            carry = np.einsum('pa,sab->psb', carry, A).reshape(phys * 2, D)
            phys *= 2
        w = rng.normal(size=D) + 1j * rng.normal(size=D)
        psi = carry @ w
        nrm = np.linalg.norm(psi)
    psi = psi / nrm
    projs, supports = [], []
    for i in range(n - 1):
        sites = [i, i + 1]
        v = psi.reshape([2] * n)
        others = [q for q in range(n) if q not in sites]
        vp = np.transpose(v, sites + others).reshape(4, -1)
        rho = vp @ vp.conj().T
        w_, U = np.linalg.eigh(rho)
        keep = U[:, w_ > 1e-9]
        supp = keep @ keep.conj().T
        pi_local = np.eye(4, dtype=complex) - supp
        projs.append(embed(pi_local, sites, n))
        supports.append(sites)
    return dict(name=f"mps_parent(n={n},D={bond},s={seed})", projs=projs,
                supports=supports, layers=_greedy_layers(supports), g=2,
                psi=psi, commuting=False)


def _css_hamiltonian(name, n, stab_strings):
    """Stabilizer Hamiltonian: Pi_i=(I-S_i)/2. Commuting baseline family."""
    ops = [pauli_string_op(s) for s in stab_strings]
    Id = np.eye(2 ** n, dtype=complex)
    for a in range(len(ops)):
        for b in range(a + 1, len(ops)):
            assert np.allclose(ops[a] @ ops[b], ops[b] @ ops[a], atol=1e-9), \
                f"stabilizers {a},{b} do not commute"
    projs, supports = [], []
    for s, op in zip(stab_strings, ops):
        projs.append((Id - op) / 2.0)
        supports.append([q for q, c in enumerate(s) if c != "I"])
    return dict(name=name, projs=projs, supports=supports,
                layers=_greedy_layers(supports),
                g=max(len(s) for s in supports), psi=None, commuting=True)


def family_steane():
    xs = ["IIIXXXX", "IXXIIXX", "XIXIXIX"]
    zs = ["IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"]
    return _css_hamiltonian("steane[[7,1,3]]", 7, xs + zs)


def family_random_frustrated(n, m=None, k=3, seed=1):
    """Random k-local rank-1 projectors -> generically FRUSTRATED control family."""
    rng = np.random.default_rng(seed)
    m = m or n
    projs, supports = [], []
    for _ in range(m):
        sites = sorted(rng.choice(n, size=k, replace=False).tolist())
        v = rng.normal(size=2 ** k) + 1j * rng.normal(size=2 ** k)
        v = v / np.linalg.norm(v)
        projs.append(embed(np.outer(v, v.conj()), sites, n))
        supports.append(sites)
    return dict(name=f"random_frustrated(n={n},k={k},s={seed})", projs=projs,
                supports=supports, layers=_greedy_layers(supports), g=k,
                psi=None, commuting=False)


def hamiltonian(fam):
    return sum(fam["projs"]) / len(fam["projs"])


def ground_projector(fam, tol=1e-8):
    H = hamiltonian(fam)
    w, U = np.linalg.eigh(H)
    e0 = w[0]
    gs = U[:, w <= e0 + tol]
    P0 = gs @ gs.conj().T
    higher = w[w > e0 + tol]
    gap = float(higher[0] - e0) if higher.size else None
    return P0, float(e0), gap, w


def detectability_operator(fam):
    n = int(np.log2(fam["projs"][0].shape[0]))
    Id = np.eye(2 ** n, dtype=complex)
    DL = Id.copy()
    for layer in fam["layers"]:
        block = Id.copy()
        for i in layer:
            block = block @ (Id - fam["projs"][i])
        DL = DL @ block
    return DL


def top_sv_on_complement(op, P0):
    n = op.shape[0]
    Q = np.eye(n, dtype=complex) - P0
    w, U = np.linalg.eigh(Q)
    B = U[:, w > 0.5]
    if B.shape[1] == 0:
        return 0.0
    M = B.conj().T @ op @ B
    s = np.linalg.svd(M, compute_uv=False)
    return float(s[0]) if s.size else 0.0


def operator_schmidt_rank(op, n, tol=1e-8):
    a = n // 2
    b = n - a
    T = op.reshape(2 ** a, 2 ** b, 2 ** a, 2 ** b)
    T = np.transpose(T, (0, 2, 1, 3)).reshape(2 ** (2 * a), 2 ** (2 * b))
    s = np.linalg.svd(T, compute_uv=False)
    smax = s[0] if s.size else 0.0
    return int(np.sum(s > tol * max(smax, 1e-30))), s.tolist()


def pauli_weight_above(op, n, thresh, wmax_n=8):
    if n > wmax_n:
        return None
    total, count, norm = 0.0, 0, 2 ** n
    for combo in itertools.product("IXYZ", repeat=n):
        c = np.trace(pauli_string_op("".join(combo)).conj().T @ op) / norm
        if abs(c) > thresh:
            total += abs(c)
            count += 1
    return dict(weight=float(total), n_terms=int(count))


def amplify_power(DL, t):
    return np.linalg.matrix_power(DL, t)


def amplify_random_sequential(fam, t, seed=0):
    rng = np.random.default_rng(seed)
    n = int(np.log2(fam["projs"][0].shape[0]))
    Id = np.eye(2 ** n, dtype=complex)
    op = Id.copy()
    m = len(fam["projs"])
    for _ in range(t):
        for i in rng.permutation(m):
            op = (Id - fam["projs"][i]) @ op
    return op


def aalv_check(fam, DL, P0, gap):
    fixes = np.allclose(DL @ P0, P0, atol=1e-6)
    s_perp = top_sv_on_complement(DL, P0)
    bound = ok = None
    if gap is not None and not fam["commuting"] and fam.get("psi") is not None:
        bound = (1.0 + gap / fam["g"]) ** (-0.5)
        ok = bool(s_perp <= bound + 1e-6)
    return dict(fixes_ground=bool(fixes), sv_perp=s_perp, aalv_bound=bound, bound_ok=ok)


def run_family(fam, rounds=4, map_kind="power", pauli_thresh=1e-3):
    n = int(np.log2(fam["projs"][0].shape[0]))
    P0, e0, gap, spec = ground_projector(fam)
    DL = detectability_operator(fam)
    check = aalv_check(fam, DL, P0, gap)
    rows = []
    for t in range(1, rounds + 1):
        op = amplify_power(DL, t) if map_kind == "power" else amplify_random_sequential(fam, t)
        sv2 = top_sv_on_complement(op, P0)
        rank, _ = operator_schmidt_rank(op, n)
        rows.append(dict(t=t, rel_gap=1.0 - sv2, sv2=sv2, schmidt_rank=rank,
                         pauli=pauli_weight_above(op, n, pauli_thresh)))
    r1 = rows[0]
    for r in rows:
        r["gap_factor"] = (r["rel_gap"] / r1["rel_gap"]) if r1["rel_gap"] > 1e-12 else None
        r["loc_factor"] = (r["schmidt_rank"] / r1["schmidt_rank"]) if r1["schmidt_rank"] else None
    return dict(name=fam["name"], n=n, ground_energy=e0, spectral_gap=gap,
                interaction_degree=fam["g"], commuting=fam["commuting"],
                aalv=check, rounds=rows)


def fit_alpha(all_rows):
    xs, ys = [], []
    for fam in all_rows:
        for r in fam["rounds"]:
            if r["sv2"] and 0 < r["sv2"] < 1 and r["schmidt_rank"] > 1:
                xs.append(np.log(1.0 / r["sv2"]))
                ys.append(np.log(r["schmidt_rank"]))
    xs, ys = np.array(xs), np.array(ys)
    if xs.size < 3:
        return None
    A = np.vstack([xs, np.ones_like(xs)]).T
    coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
    alpha, c = coef
    yhat = A @ coef
    dof = max(1, xs.size - 2)
    sigma2 = float(np.sum((ys - yhat) ** 2) / dof)
    cov = sigma2 * np.linalg.inv(A.T @ A)
    se = float(np.sqrt(cov[0, 0]))
    return dict(alpha=float(alpha), se=se,
                ci95=[float(alpha - 1.96 * se), float(alpha + 1.96 * se)],
                n_points=int(xs.size), composable_if_alpha_lt_2=bool(alpha < 2))


def main():
    families = []
    for n in (6, 8):
        for seed in (0, 1, 2):
            families.append(family_mps_parent(n, bond=2, seed=seed))
    families.append(family_steane())
    for seed in (1, 2):
        families.append(family_random_frustrated(6, k=3, seed=seed))
    results = []
    for fam in families:
        for map_kind in ("power", "random_seq"):
            res = run_family(fam, rounds=4, map_kind=map_kind)
            res["map"] = map_kind
            results.append(res)
    fit = fit_alpha([r for r in results if r["map"] == "power"])
    print(json.dumps(dict(results=results, alpha_fit_power_map=fit),
                     indent=2, default=lambda o: None))


if __name__ == "__main__":
    main()
