"""Machine-verifiable checker for the degree-2 ncSoS integrality-gap lemma.

Model: antiferromagnetic Heisenberg  H = sum_{(i,j) in E} (X_iX_j + Y_iY_j + Z_iZ_j).

Degree-2 ncSoS = pseudo-expectation whose moment matrix is indexed by degree-<=1
Pauli monomials  [I] + [X_i,Y_i,Z_i for each qubit i]  (size 1+3n).
A 2-local term X_iX_j appears as the off-diagonal entry M[X_i, X_j] = <X_iX_j>.

The script (numpy only for the core):
  1. builds H on a graph and exact-diagonalizes lambda_min,
  2. builds the explicit witness moment matrix,
  3. checks Hermitian / PSD / all degree-2 linear constraints,
  4. verifies pseudo-energy == claimed lambda_SoS,
  5. optional: re-solves the degree-2 SDP with cvxpy to confirm the optimum.

Expected (all proved analytically in the companion lemma):
  single edge K_2 : lambda_min=-3, lambda_SoS=-3, gap 0
  path P_3        : lambda_min=-4, lambda_SoS=-6, gap 2 (density 1)
  triangle K_3    : lambda_min=-3, lambda_SoS=-4.5, gap 1.5 (density 0.5)
"""
import itertools
import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = {0: X, 1: Y, 2: Z}          # 0->X, 1->Y, 2->Z
NAME = {0: 'X', 1: 'Y', 2: 'Z'}


def op_on(n, i, P):
    """Pauli P on qubit i, identity elsewhere, as a 2^n x 2^n matrix."""
    mats = [I2] * n
    mats[i] = P
    out = mats[0]
    for M in mats[1:]:
        out = np.kron(out, M)
    return out


def heisenberg(n, edges):
    H = np.zeros((2 ** n, 2 ** n), dtype=complex)
    for (i, j) in edges:
        for a in (0, 1, 2):
            H += op_on(n, i, PAULI[a]) @ op_on(n, j, PAULI[a])
    return H


def exact_lambda_min(n, edges):
    H = heisenberg(n, edges)
    w = np.linalg.eigvalsh(H)
    return float(w[0])


# ---- degree-2 moment-matrix indexing ----------------------------------------
# index 0 = I ; index 1+3*i+a = Pauli a on qubit i  (a in {0:X,1:Y,2:Z})
def idx(i, a):
    return 1 + 3 * i + a


def build_witness(n, edges, U):
    """Explicit degree-2 witness.
    U is an n x n real symmetric matrix of same-sector correlations <a_i a_j>
    (identical across the three Pauli sectors); single expectations = 0,
    cross-sector (a!=b) entries = 0, within-qubit off-diagonals = 0.
    Returns the (1+3n) x (1+3n) Hermitian moment matrix M.
    """
    d = 1 + 3 * n
    M = np.zeros((d, d), dtype=complex)
    M[0, 0] = 1.0
    for i in range(n):
        for a in (0, 1, 2):
            M[idx(i, a), idx(i, a)] = 1.0          # P^2 = I
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            for a in (0, 1, 2):
                M[idx(i, a), idx(j, a)] = U[i, j]  # <a_i a_j>
    return M


def pseudo_energy(M, edges):
    val = 0.0
    for (i, j) in edges:
        for a in (0, 1, 2):
            val += M[idx(i, a), idx(j, a)].real
    return val


def check_witness(n, edges, M, tol=1e-9):
    problems = []
    if not np.allclose(M, M.conj().T, atol=tol):
        problems.append('not Hermitian')
    w = np.linalg.eigvalsh((M + M.conj().T) / 2)
    if w[0] < -tol:
        problems.append(f'not PSD (min eig {w[0]:.3e})')
    if abs(M[0, 0] - 1) > tol:
        problems.append('<I> != 1')
    for i in range(n):
        for a in (0, 1, 2):
            if abs(M[idx(i, a), idx(i, a)] - 1) > tol:
                problems.append(f'diag {NAME[a]}{i} != 1')
    # within-qubit algebra: X_iY_i = iZ_i => M[X_i,Y_i] = i*<Z_i>=i*M[0,Z_i]
    for i in range(n):
        rel = [((0, 1), 2), ((1, 2), 0), ((2, 0), 1)]  # (a,b)->c with a b = i c
        for (a, b), c in rel:
            lhs = M[idx(i, a), idx(i, b)]
            rhs = 1j * M[0, idx(i, c)]
            if abs(lhs - rhs) > tol:
                problems.append(f'algebra {NAME[a]}{i}{NAME[b]}{i}')
    return problems


def solve_sdp_degree2(n, edges):
    """Optional: solve the degree-2 ncSoS SDP from scratch with cvxpy.
    Returns lambda_SoS or None if cvxpy is unavailable."""
    try:
        import cvxpy as cp
    except Exception as e:  # pragma: no cover
        print('  [cvxpy not available: %s]' % e)
        return None
    d = 1 + 3 * n
    M = cp.Variable((d, d), hermitian=True)
    cons = [M >> 0, M[0, 0] == 1]
    for i in range(n):
        for a in (0, 1, 2):
            cons.append(M[idx(i, a), idx(i, a)] == 1)
            cons.append(cp.imag(M[0, idx(i, a)]) == 0)  # <P> real
    for i in range(n):
        rel = [((0, 1), 2), ((1, 2), 0), ((2, 0), 1)]
        for (a, b), c in rel:
            cons.append(M[idx(i, a), idx(i, b)] == 1j * M[0, idx(i, c)])
    for i in range(n):
        for j in range(n):
            if i < j:
                for a in (0, 1, 2):
                    for b in (0, 1, 2):
                        cons.append(cp.imag(M[idx(i, a), idx(j, b)]) == 0)
    obj = 0
    for (i, j) in edges:
        for a in (0, 1, 2):
            obj += cp.real(M[idx(i, a), idx(j, a)])
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve()
    return float(prob.value) if prob.value is not None else None


def neel_U(n, edges):
    """Rank-1 Neel correlation matrix U=s s^T for a bipartite graph via BFS 2-colour."""
    color = {0: 1}
    adj = {i: [] for i in range(n)}
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    stack = [0]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in color:
                color[v] = -color[u]
                stack.append(v)
    for i in range(n):
        color.setdefault(i, 1)
    s = np.array([color[i] for i in range(n)], dtype=float)
    return np.outer(s, s)


def run_case(name, n, edges, U, claimed_sos):
    print(f'=== {name}  (n={n}, m={len(edges)} terms) ===')
    lmin = exact_lambda_min(n, edges)
    M = build_witness(n, edges, U)
    probs = check_witness(n, edges, M)
    pe = pseudo_energy(M, edges)
    print(f'  lambda_min (exact diag)      = {lmin:+.6f}')
    print(f'  witness pseudo-energy        = {pe:+.6f}   (claimed lambda_SoS = {claimed_sos:+.3f})')
    print(f'  witness feasibility problems = {probs if probs else "NONE (all deg-2 constraints ok)"}')
    assert not probs, probs
    assert abs(pe - claimed_sos) < 1e-9
    assert pe <= lmin + 1e-9, 'lambda_SoS must be <= lambda_min'
    m = len(edges)
    print(f'  integrality gap              = {lmin - pe:+.6f}   density = {(lmin - pe)/m:+.4f}/term')
    sos = solve_sdp_degree2(n, edges)
    if sos is not None:
        print(f'  cvxpy degree-2 SDP optimum   = {sos:+.6f}')
        assert abs(sos - claimed_sos) < 1e-4, (sos, claimed_sos)
    print()


if __name__ == '__main__':
    # single edge K_2: witness U = -1 off-diagonal (Neel), gap 0
    run_case('single edge K_2', 2, [(0, 1)],
             np.array([[1., -1.], [-1., 1.]]), -3.0)

    # path P_3: Neel rank-1 U from v=(1,-1,1); gap density 1
    run_case('path P_3', 3, [(0, 1), (1, 2)],
             neel_U(3, [(0, 1), (1, 2)]), -6.0)

    # triangle K_3 (non-bipartite): U off-diagonals = -1/2; gap density 1/2
    U_tri = np.full((3, 3), -0.5)
    np.fill_diagonal(U_tri, 1.0)
    run_case('triangle K_3', 3, [(0, 1), (1, 2), (2, 0)], U_tri, -4.5)

    print('All witness checks and gap assertions passed.')
