# qLTC soundness adversary (unverified starter)

Stress-tests the soundness inequality `energy(psi) >= s * dist(psi, codespace) / n`
for CSS quantum locally-testable codes. Target family: Cross-He-Natarajan-Szegedy-Zhu
(2024) **check-product** qLTCs (hypergraph product of a quantum code with a repetition code).

**This is local testability / soundness, NOT NLTS.** NLTS is already a theorem
(Anshu-Breuckmann-Nirkhe 2022) for good qLDPC codes.

## What the code gives you (exact)
- `Stab`: stabilizer simulator, generators conjugated by H/S/CX from `|0..0>` (Aaronson-Gottesman).
- `Stab.expect(px,pz)`: exact `<psi|P|psi>` in `{-1,0,+1}` for any Pauli, via GF(2) span membership.
- `css_energy`: exact energy of `H = (1/m) sum_i (I - S_i)/2` on a stabilizer state (fraction of violated checks).
- `greedy_clifford_adversary`: greedy depth-d brickwork adversary (the honest large-n method).
- `css_hamiltonian_dense` / `ground_energy`: exact diagonalization for small n.
- `control_hamiltonian`: product-ground-state control to certify optimizer convergence.

## Before you trust ANY output (mandatory reviewer TODOs)
1. **Cross-check `Stab.expect`** against brute-force statevector expectations on random short
   Clifford circuits (n<=10). Phase bookkeeping in `pauli_mult` is the most bug-prone part.
2. **Replace `build_hgp_css`** with the paper-faithful CHNSZZ check-product construction; the
   shipped plain HGP is a toric-like *placeholder* to make the harness runnable.
3. **Set `soundness_line(n)`** to the paper's explicit constant soundness `s(n)`.
4. **Replace `syndrome_weight`** with a true min-weight logical-coset distance-to-codespace;
   the soundness inequality is about quantum distance, not raw syndrome weight.
5. Run `_selfcheck()`: control energy must be ~0, and the L=2xL=2 HGP ED ground energy must be 0.

## Falsification protocol
A depth-d Clifford (or NQS) state with `E < s * dist / n`, or a constant-depth family whose
energy density stays below threshold as n grows, is a candidate witness. Verify by re-extracting
the explicit circuit, recomputing energy and syndrome from scratch, confirming depth, then escalate.
MPS/low-bond-dimension methods are INVALID here (expander connectivity) -- use exact/stabilizer/NQS.

The author could not execute this file. Nothing here is a computed result until you run it.
