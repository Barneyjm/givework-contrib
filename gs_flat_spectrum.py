#!/usr/bin/env python3
"""
gs_flat_spectrum.py
===================
Spin-glass / flat-combined-spectrum solver for Goethals-Seidel four-sequence
families, aimed at Hadamard order 4n (n=167 -> order 668, smallest open order).

Object sought: four circulant sequences A,B,C,D in {+1,-1}^n whose combined
periodic autocorrelation vanishes for every non-zero lag:

    S(k) = PA_A(k)+PA_B(k)+PA_C(k)+PA_D(k) = 0   for k = 1..n-1
    PA_x(k) = sum_i x_i * x_{(i+k) mod n}

Equivalently the four circulant matrices satisfy  A A^T + B B^T + C C^T + D D^T
= 4n I_n, and by Wiener-Khinchin the *combined* power spectrum is flat = 4n at
every DFT frequency (including j=0).  Feeding A,B,C,D into the Goethals-Seidel
array gives a Hadamard matrix H of order 4n with H H^T = 4n I.

Energy (Bernasconi/LABS style): E = sum_{k=1..n-1} S(k)^2 >= 0; E=0 is a soln.

KEY IDENTITY (why we only sum k>=1): P(0) = sum_x (sum_i x_i)^2 =
sum_{k=0}^{n-1} S(k) = 4n + sum_{k>=1} S(k).  At the ground state all S(k)=0, so
P(j)=4n for EVERY j automatically, including j=0.  The j=0 constraint
sum_x(rowsum)^2 = 4n is therefore a *necessary* condition (== sum_{k>=1}S(k)=0),
used here as a cheap pruning invariant, not an independent hard constraint.

All autocorrelation arithmetic is exact Python int.  Any candidate is validated
two independent ways (see `validate`).

Solvers:
  * parallel tempering (replica-exchange Metropolis) with O(n) single-flip moves
  * memetic steepest-descent + kick
  * multiplier-symmetric restricted scan (H a subgroup of (Z/n)*)

No third-party deps except numpy (only for the 4n x 4n verification matmul).
Run `python3 gs_flat_spectrum.py` to execute the self-test / regression suite.
"""
from __future__ import annotations
import math
import random
import time
from typing import List, Tuple, Optional


# ----------------------------------------------------------------------------
# Exact autocorrelation primitives
# ----------------------------------------------------------------------------
def periodic_autocorr(x: List[int], k: int) -> int:
    n = len(x)
    return sum(x[i] * x[(i + k) % n] for i in range(n))


def pa_vector(x: List[int]) -> List[int]:
    """Full PA vector, indices 0..n-1 (index 0 == n for +-1 sequences)."""
    n = len(x)
    return [periodic_autocorr(x, k) for k in range(n)]


def combined_S(seqs: List[List[int]]) -> List[int]:
    n = len(seqs[0])
    pav = [pa_vector(s) for s in seqs]
    return [sum(pav[m][k] for m in range(4)) for k in range(n)]


def energy_from_S(S: List[int]) -> int:
    return sum(S[k] * S[k] for k in range(1, len(S)))


# ----------------------------------------------------------------------------
# Incremental single-flip state (O(n) per flip)
# ----------------------------------------------------------------------------
class FlipState:
    """Mutable four-sequence state with O(n) single-spin-flip energy updates."""

    def __init__(self, seqs: List[List[int]]):
        self.n = len(seqs[0])
        assert all(len(s) == self.n for s in seqs) and len(seqs) == 4
        self.seqs = [list(s) for s in seqs]
        self.pa = [pa_vector(s) for s in self.seqs]      # per-seq PA vectors
        self.S = [sum(self.pa[m][k] for m in range(4)) for k in range(self.n)]
        self.E = energy_from_S(self.S)

    def delta(self, m: int, p: int) -> Tuple[List[int], int]:
        """Return (d[0..n-1], dE) for flipping seq m position p; does NOT apply.
        d[k] is the change to PA_m(k) and to S(k)."""
        n = self.n
        x = self.seqs[m]
        xp = x[p]
        d = [0] * n
        dE = 0
        S = self.S
        for k in range(1, n):
            dk = -2 * xp * (x[(p + k) % n] + x[(p - k) % n])
            d[k] = dk
            if dk:
                dE += 2 * S[k] * dk + dk * dk
        return d, dE

    def apply(self, m: int, p: int, d: List[int], dE: int) -> None:
        pa_m = self.pa[m]
        S = self.S
        for k in range(1, self.n):
            dk = d[k]
            if dk:
                pa_m[k] += dk
                S[k] += dk
        self.seqs[m][p] = -self.seqs[m][p]
        self.E += dE

    def flip(self, m: int, p: int) -> int:
        d, dE = self.delta(m, p)
        self.apply(m, p, d, dE)
        return dE

    def clone(self) -> "FlipState":
        c = FlipState.__new__(FlipState)
        c.n = self.n
        c.seqs = [list(s) for s in self.seqs]
        c.pa = [list(p) for p in self.pa]
        c.S = list(self.S)
        c.E = self.E
        return c


def random_state(n: int, rng: random.Random) -> FlipState:
    return FlipState([[rng.choice((1, -1)) for _ in range(n)] for _ in range(4)])


# ----------------------------------------------------------------------------
# Solvers
# ----------------------------------------------------------------------------
def steepest_descent(st: FlipState, max_passes: int = 1000) -> FlipState:
    """Greedy: repeatedly apply the single best-improving flip until a local min."""
    n = st.n
    for _ in range(max_passes):
        best = (0, -1, -1, None)  # dE, m, p, d
        for m in range(4):
            for p in range(n):
                d, dE = st.delta(m, p)
                if dE < best[0]:
                    best = (dE, m, p, d)
        if best[1] < 0:
            break
        st.apply(best[1], best[2], best[3], best[0])
        if st.E == 0:
            break
    return st


def memetic(st: FlipState, rng: random.Random, iters: int = 200,
            kick: int = 6, deadline: Optional[float] = None) -> FlipState:
    """Steepest descent then random kick, keeping the best state seen."""
    steepest_descent(st)
    best = st.clone()
    for _ in range(iters):
        if st.E == 0 or (deadline and time.time() > deadline):
            break
        for _ in range(kick):
            st.flip(rng.randrange(4), rng.randrange(st.n))
        steepest_descent(st)
        if st.E < best.E:
            best = st.clone()
    return best


def parallel_tempering(n: int, rng: random.Random,
                       n_replicas: int = 12, t_min: float = 0.3,
                       t_max: float = 12.0, sweeps: int = 4000,
                       deadline: Optional[float] = None) -> FlipState:
    """Replica-exchange Metropolis with O(n) single-flip moves."""
    temps = [t_min * (t_max / t_min) ** (i / (n_replicas - 1))
             for i in range(n_replicas)]
    reps = [random_state(n, rng) for _ in range(n_replicas)]
    best = min(reps, key=lambda s: s.E).clone()
    flips_per_sweep = 4 * n
    for sweep in range(sweeps):
        if best.E == 0 or (deadline and time.time() > deadline):
            break
        for ri, st in enumerate(reps):
            beta = 1.0 / temps[ri]
            for _ in range(flips_per_sweep):
                m = rng.randrange(4)
                p = rng.randrange(n)
                d, dE = st.delta(m, p)
                if dE <= 0 or rng.random() < math.exp(-beta * dE):
                    st.apply(m, p, d, dE)
            if st.E < best.E:
                best = st.clone()
                if best.E == 0:
                    return best
        # adjacent replica swaps
        for ri in range(n_replicas - 1):
            b1, b2 = 1.0 / temps[ri], 1.0 / temps[ri + 1]
            arg = (b1 - b2) * (reps[ri].E - reps[ri + 1].E)
            if arg >= 0 or rng.random() < math.exp(arg):
                reps[ri], reps[ri + 1] = reps[ri + 1], reps[ri]
    return best


# ----------------------------------------------------------------------------
# Multiplier-symmetry restricted scan (unproven ansatz, separate dimension)
# ----------------------------------------------------------------------------
def multiplier_orbits(n: int, g: int) -> List[List[int]]:
    """Orbits of {0..n-1} under i -> (g*i) mod n."""
    seen = [False] * n
    orbits = []
    for start in range(n):
        if seen[start]:
            continue
        orb = []
        i = start
        while not seen[i]:
            seen[i] = True
            orb.append(i)
            i = (g * i) % n
        orbits.append(orb)
    return orbits


def expand_symmetric(orbit_vals: List[int], orbits: List[List[int]], n: int) -> List[int]:
    x = [0] * n
    for val, orb in zip(orbit_vals, orbits):
        for i in orb:
            x[i] = val
    return x


def symmetric_search(n: int, g: int, rng: random.Random,
                     restarts: int = 40, sweeps: int = 3000,
                     deadline: Optional[float] = None
                     ) -> Tuple[int, Optional[List[List[int]]]]:
    """Simulated annealing over H-invariant sequences (orbit values), full
    recompute per orbit-flip.  Returns (min_E, best_seqs_or_None)."""
    orbits = multiplier_orbits(n, g)
    K = len(orbits)
    best_E = None
    best_seqs = None
    for _ in range(restarts):
        if deadline and time.time() > deadline:
            break
        ovals = [[rng.choice((1, -1)) for _ in range(K)] for _ in range(4)]
        seqs = [expand_symmetric(ovals[m], orbits, n) for m in range(4)]
        E = energy_from_S(combined_S(seqs))
        T = 6.0
        for sweep in range(sweeps):
            T *= 0.999
            beta = 1.0 / max(T, 1e-3)
            m = rng.randrange(4)
            j = rng.randrange(K)
            ovals[m][j] *= -1
            nseqs = [expand_symmetric(ovals[mm], orbits, n) for mm in range(4)]
            nE = energy_from_S(combined_S(nseqs))
            if nE <= E or rng.random() < math.exp(-beta * (nE - E)):
                E, seqs = nE, nseqs
            else:
                ovals[m][j] *= -1  # revert
            if best_E is None or E < best_E:
                best_E, best_seqs = E, [list(s) for s in seqs]
                if best_E == 0:
                    return best_E, best_seqs
    return best_E, best_seqs


# ----------------------------------------------------------------------------
# Goethals-Seidel assembly + two-way validation
# ----------------------------------------------------------------------------
def circulant(a: List[int]):
    import numpy as np
    n = len(a)
    return np.array([[a[(j - i) % n] for j in range(n)] for i in range(n)], dtype=np.int64)


def back_diag(n: int):
    import numpy as np
    R = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        R[i, n - 1 - i] = 1
    return R


def goethals_seidel(A, B, C, D):
    """Standard Goethals-Seidel array (Seberry, Orthogonal Designs).
    R = back-diagonal; X.T is matrix transpose.  Blocks:
      [  A     B R    C R    D R  ]
      [ -B R    A   -D^T R  C^T R ]
      [ -C R  D^T R    A   -B^T R ]
      [ -D R -C^T R  B^T R    A   ]
    """
    import numpy as np
    n = A.shape[0]
    R = back_diag(n)
    BR, CR, DR = B @ R, C @ R, D @ R
    DtR, CtR, BtR = D.T @ R, C.T @ R, B.T @ R
    rows = [
        [A, BR, CR, DR],
        [-BR, A, -DtR, CtR],
        [-CR, DtR, A, -BtR],
        [-DR, -CtR, BtR, A],
    ]
    return np.block(rows)


def validate(seqs: List[List[int]], verbose: bool = True) -> bool:
    """Two independent exact checks. Returns True iff both pass."""
    import numpy as np
    n = len(seqs[0])
    # Check 1: integer combined PA sums identically 0 for all k=1..n-1
    S = combined_S(seqs)
    check1 = all(S[k] == 0 for k in range(1, n))
    # Necessary j=0 invariant
    rowsum_sq = sum(sum(s) ** 2 for s in seqs)
    j0_ok = (rowsum_sq == 4 * n)
    # Check 2: assemble GS matrix, verify H H^T == 4n I exactly
    A, B, C, D = (circulant(s) for s in seqs)
    H = goethals_seidel(A, B, C, D)
    HHt = H @ H.T
    N = 4 * n
    check2 = bool(np.array_equal(HHt, (4 * n) * np.eye(N, dtype=np.int64)))
    pm1 = bool(np.all(np.abs(H) == 1))
    if verbose:
        print(f"  n={n}: combined-PA-zero={check1}  j0(sum rowsum^2={rowsum_sq}"
              f"=={4*n})={j0_ok}  entries+-1={pm1}  HHt==4nI={check2}")
    return check1 and check2 and pm1


# ----------------------------------------------------------------------------
# Regression fixtures (exact, E=0) from small four-complementary families
# ----------------------------------------------------------------------------
FIXTURES = {
    1: [[1], [1], [1], [1]],                       # order 4
    3: [[1, 1, 1], [1, 1, -1], [1, 1, -1], [1, 1, -1]],  # order 12
}


def run_regression() -> None:
    print("== Regression fixtures (known E=0 four-complementary sets) ==")
    for n, seqs in FIXTURES.items():
        E = energy_from_S(combined_S(seqs))
        assert E == 0, f"fixture n={n} not E=0 (E={E})"
        ok = validate(seqs)
        assert ok, f"fixture n={n} failed GS validation"
        print(f"  fixture n={n}: E=0 confirmed, GS Hadamard order {4*n} OK")
    print("All fixtures pass.\n")


def demo_search(n: int = 13, budget_s: float = 20.0) -> None:
    """Small live demo: try to (re)discover an E=0 quadruple at modest n."""
    print(f"== Demo unrestricted search at n={n} (budget {budget_s}s) ==")
    rng = random.Random(12345)
    deadline = time.time() + budget_s
    best = parallel_tempering(n, rng, deadline=deadline)
    b2 = memetic(random_state(n, rng), rng, deadline=deadline)
    if b2.E < best.E:
        best = b2
    print(f"  best E found = {best.E}")
    if best.E == 0:
        print("  E=0 FOUND -> validating")
        validate(best.seqs)
    else:
        S = best.S
        print(f"  sum_{{k>=1}} S(k) = {sum(S[1:])} (j0 invariant target 0)")


if __name__ == "__main__":
    run_regression()
    demo_search(n=13, budget_s=15.0)
    print("\nFor n=167 (order 668): run parallel_tempering(167, ...) and")
    print("symmetric_search(167, g, ...) with g a generator of a subgroup of")
    print("(Z/167)* across many seeds on donated CPU; report min E per class.")
