"""
clifford_adversary.py
=====================
Variational Clifford (and small-n exact) adversary against the SOUNDNESS bound of
CSS quantum locally-testable codes (target: Cross-He-Natarajan-Szegedy-Zhu 2024
"check product" qLTCs).

Load-bearing claim under test:   energy(psi) >= s * dist(psi, codespace) / n .

What is EXACT and trustworthy here
-----------------------------------
* Stabilizer-state Pauli expectations via Aaronson-Gottesman generator conjugation.
  => E(Clifford brickwork circuit on |0..0>) is computed EXACTLY for n up to hundreds.
* CSS penalty Hamiltonian  H = (1/m) * sum_i (I - S_i)/2  over all X- and Z-type checks.
  Energy = weighted fraction of violated checks, in [0,1].
* Exact diagonalization control for small n.

What MUST be validated before trusting a falsification (see inline TODOs)
------------------------------------------------------------------------
* build_hgp_css() is a PLAIN hypergraph product of two classical codes (toric-like).
  The CHNSZZ "check product" is NOT this; substitute the paper-faithful construction
  and its explicit soundness slope s(n) into soundness_line() before drawing conclusions.
* dist(psi, codespace) for the soundness inequality is the QUANTUM distance to the code,
  not syndrome weight. syndrome_weight() is a proxy only; for stabilizer states the
  min-weight logical-coset representative should be used (TODO: min_weight_distance()).

This file was NOT executed by its author; it is for human review and sandboxed execution.
No number this module can print is a "result" until it is actually run and cross-checked.
"""

from __future__ import annotations
import numpy as np

# ----------------------------------------------------------------------------
# Pauli algebra (n-qubit Paulis as (x, z) bit-vectors, phase = power of i in {0..3})
# ----------------------------------------------------------------------------

def pauli_mult(x1, z1, ph1, x2, z2, ph2):
    """Multiply P1*P2 in (x|z) i^phase form. Returns (x, z, phase mod 4)."""
    x = x1 ^ x2
    z = z1 ^ z2
    g = ph1 + ph2
    g += int(np.sum(x1 & z1))   # P1 -> XZ form (Y = i XZ)
    g += int(np.sum(x2 & z2))   # P2 -> XZ form
    g += 2 * int(np.sum(z1 & x2))  # commute Z^z1 past X^x2
    g -= int(np.sum(x & z))     # reconvert product to (x|z) i^phase form
    return x, z, g % 4


# ----------------------------------------------------------------------------
# Stabilizer state: n generators evolved by conjugation from |0..0> (start Z_i)
# each generator (x[n], z[n], phase in {0,2} -> +/-1)
# ----------------------------------------------------------------------------

class Stab:
    def __init__(self, n):
        self.n = n
        self.x = np.zeros((n, n), dtype=np.int8)
        self.z = np.eye(n, dtype=np.int8)
        self.ph = np.zeros(n, dtype=np.int8)  # power of i

    def h(self, q):
        self.ph = (self.ph + 2 * (self.x[:, q] & self.z[:, q])) % 4
        tmp = self.x[:, q].copy()
        self.x[:, q] = self.z[:, q]
        self.z[:, q] = tmp

    def s(self, q):
        self.ph = (self.ph + 2 * (self.x[:, q] & self.z[:, q])) % 4
        self.z[:, q] ^= self.x[:, q]

    def cx(self, c, t):
        self.ph = (self.ph + 2 * (self.x[:, c] & self.z[:, t] &
                                  (self.x[:, t] ^ self.z[:, c] ^ 1))) % 4
        self.x[:, t] ^= self.x[:, c]
        self.z[:, c] ^= self.z[:, t]

    def expect(self, px, pz):
        """Exact <psi|P|psi> in {-1,0,+1}. Nonzero iff P (mod phase) is in the GF(2)
        row-span of the stabilizers; value is the accumulated sign of that product."""
        n = self.n
        M = np.concatenate([self.x, self.z], axis=1).astype(np.int8) % 2
        combo = np.eye(n, dtype=np.int8)
        target = np.concatenate([px, pz]).astype(np.int8) % 2
        pivots = []
        r = 0
        for col in range(2 * n):
            piv = None
            for rr in range(r, n):
                if M[rr, col]:
                    piv = rr
                    break
            if piv is None:
                continue
            M[[r, piv]] = M[[piv, r]]
            combo[[r, piv]] = combo[[piv, r]]
            for rr in range(n):
                if rr != r and M[rr, col]:
                    M[rr] ^= M[r]
                    combo[rr] ^= combo[r]
            pivots.append(col)
            r += 1
            if r == n:
                break
        used = np.zeros(n, dtype=np.int8)
        t = target.copy()
        for i, col in enumerate(pivots):
            if t[col]:
                t ^= M[i]
                used ^= combo[i]
        if t.any():
            return 0
        ax = np.zeros(n, dtype=np.int8)
        az = np.zeros(n, dtype=np.int8)
        aph = 0
        for i in range(n):
            if used[i]:
                ax, az, aph = pauli_mult(ax, az, aph, self.x[i] % 2, self.z[i] % 2,
                                         int(self.ph[i]))
        if aph % 2 != 0:
            return 0  # guard: commuting stabilizers should give real phase
        return 1 if aph % 4 == 0 else -1


def _clone(s):
    c = Stab(s.n)
    c.x = s.x.copy(); c.z = s.z.copy(); c.ph = s.ph.copy()
    return c


# ----------------------------------------------------------------------------
# CSS energy of a stabilizer state
# ----------------------------------------------------------------------------

def css_energy(state, Hx, Hz):
    n = state.n
    m = len(Hx) + len(Hz)
    tot = 0.0
    zero = np.zeros(n, dtype=np.int8)
    for row in Hx:
        tot += (1 - state.expect(np.array(row, dtype=np.int8), zero)) / 2
    for row in Hz:
        tot += (1 - state.expect(zero, np.array(row, dtype=np.int8))) / 2
    return tot / m


def syndrome_weight(state, Hx, Hz):
    """Violated-check count. PROXY for dist(psi, codespace), NOT the true quantum
    distance. TODO: replace with min-weight logical-coset representative."""
    n = state.n
    zero = np.zeros(n, dtype=np.int8)
    w = 0
    for row in Hx:
        w += int(state.expect(np.array(row, dtype=np.int8), zero) != 1)
    for row in Hz:
        w += int(state.expect(zero, np.array(row, dtype=np.int8)) != 1)
    return w


# ----------------------------------------------------------------------------
# Code construction -- PLAIN hypergraph product FALLBACK (toric-like).
# TODO(reviewer): replace with CHNSZZ 2024 check-product; set soundness_line() to s(n).
# ----------------------------------------------------------------------------

def repetition_H(L):
    H = np.zeros((L - 1, L), dtype=np.int8)
    for i in range(L - 1):
        H[i, i] = 1
        H[i, i + 1] = 1
    return H


def build_hgp_css(H1, H2):
    H1 = np.array(H1, dtype=np.int8); H2 = np.array(H2, dtype=np.int8)
    r1, n1 = H1.shape; r2, n2 = H2.shape
    I_n1 = np.eye(n1, dtype=np.int8); I_n2 = np.eye(n2, dtype=np.int8)
    I_r1 = np.eye(r1, dtype=np.int8); I_r2 = np.eye(r2, dtype=np.int8)
    Hx = np.concatenate([np.kron(H1, I_n2), np.kron(I_r1, H2.T)], axis=1) % 2
    Hz = np.concatenate([np.kron(I_n1, H2), np.kron(H1.T, I_r2)], axis=1) % 2
    nq = n1 * n2 + r1 * r2
    assert Hx.shape[1] == nq and Hz.shape[1] == nq
    assert not (Hx @ Hz.T % 2).any(), "CSS commutation failed"
    return [list(map(int, row)) for row in Hx], [list(map(int, row)) for row in Hz], nq


def soundness_line(n):
    """PLACEHOLDER. Return CHNSZZ explicit constant s(n): claim is energy >= s*dist/n."""
    return None  # force callers to supply the real bound


# ----------------------------------------------------------------------------
# Greedy Clifford brickwork adversary
# ----------------------------------------------------------------------------

def brickwork_pairs(n, layer):
    off = layer % 2
    return [(q, q + 1) for q in range(off, n - 1, 2)]


def greedy_clifford_adversary(Hx, Hz, n, depth, single_gate_rounds=2):
    st = Stab(n)
    ops = []
    def energy(s):
        return css_energy(s, Hx, Hz)
    def try_single(s):
        improved = True
        while improved:
            improved = False
            for q in range(n):
                base = energy(s)
                best = ('I', base)
                for g in ('h', 's'):
                    trial = _clone(s)
                    getattr(trial, g)(q)
                    e = energy(trial)
                    if e < best[1] - 1e-12:
                        best = (g, e)
                if best[0] != 'I':
                    getattr(s, best[0])(q)
                    ops.append((best[0].upper(), q))
                    improved = True
    for _ in range(single_gate_rounds):
        try_single(st)
    for layer in range(depth):
        for (a, b) in brickwork_pairs(n, layer):
            base = energy(st)
            best = ('I', base)
            for (c, t) in ((a, b), (b, a)):
                trial = _clone(st)
                trial.cx(c, t)
                e = energy(trial)
                if e < best[1] - 1e-12:
                    best = ((c, t), e)
            if best[0] != 'I':
                c, t = best[0]
                st.cx(c, t)
                ops.append(('CX', c, t))
        try_single(st)
    return energy(st), ops


# ----------------------------------------------------------------------------
# Exact diagonalization (small n) + control Hamiltonian
# ----------------------------------------------------------------------------

_I = np.array([[1, 0], [0, 1]], dtype=complex)
_X = np.array([[0, 1], [1, 0]], dtype=complex)
_Z = np.array([[1, 0], [0, -1]], dtype=complex)


def _kron_op(n, positions_val):
    ops = [_I] * n
    for q, mat in positions_val.items():
        ops[q] = mat
    out = ops[0]
    for k in range(1, n):
        out = np.kron(out, ops[k])
    return out


def css_hamiltonian_dense(Hx, Hz, n):
    dim = 2 ** n
    H = np.zeros((dim, dim), dtype=complex)
    m = len(Hx) + len(Hz)
    Id = np.eye(dim, dtype=complex)
    for row in Hx:
        pos = {q: _X for q in range(n) if row[q]}
        H += (Id - _kron_op(n, pos)) / 2
    for row in Hz:
        pos = {q: _Z for q in range(n) if row[q]}
        H += (Id - _kron_op(n, pos)) / 2
    return H / m


def ground_energy(H):
    return float(np.linalg.eigvalsh(H)[0])


def control_hamiltonian(n):
    """H_control = (1/n) sum_i (I - Z_i)/2 ; product ground state |0..0>, E=0.
    Certify the optimizer reaches ~0 here before trusting any observed hardness."""
    Hz = [[1 if j == i else 0 for j in range(n)] for i in range(n)]
    return [], Hz


# ----------------------------------------------------------------------------
# Self-check scaffold (run ONLY in a sandbox with CPU budget)
# ----------------------------------------------------------------------------

def _selfcheck():
    n = 6
    Hx_c, Hz_c = control_hamiltonian(n)
    e_ctrl, _ = greedy_clifford_adversary(Hx_c, Hz_c, n, depth=1)
    print("control greedy energy (want ~0):", e_ctrl)
    Hx, Hz, nq = build_hgp_css(repetition_H(2), repetition_H(2))
    print("HGP n_qubits:", nq, "checks:", len(Hx) + len(Hz))
    Hdense = css_hamiltonian_dense(Hx, Hz, nq)
    print("ED ground energy (codewords -> 0):", ground_energy(Hdense))
    e_adv, ops = greedy_clifford_adversary(Hx, Hz, nq, depth=3)
    print("greedy Clifford adversary energy:", e_adv, "depth-3 ops:", len(ops))


if __name__ == "__main__":
    _selfcheck()
