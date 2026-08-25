# Degree-2 ncSoS integrality-gap witness checker

Verifies the hand-proved lemma: the degree-2 non-commutative Sum-of-Squares (quantum
Lasserre / NPA level-1) relaxation of the antiferromagnetic Heisenberg Hamiltonian has a
constant-density integrality gap driven by term OVERLAP (monogamy of correlations).

`H = sum_{(i,j) in E} (X_iX_j + Y_iY_j + Z_iZ_j)`.

## Proved results reproduced here

| instance          | lambda_min | lambda_SoS (deg-2) | gap density |
|-------------------|-----------:|-------------------:|------------:|
| single edge K_2   |     -3     |        -3          |   0         |
| path P_3          |     -4     |        -6          |   1         |
| triangle K_3      |     -3     |        -4.5        |   0.5       |

## General lemma (bipartite)

For AFM Heisenberg on ANY bipartite graph `G=(V,E)`, degree-2 ncSoS certifies exactly
`lambda_SoS = -3|E|` (the classical Neel bound). Upper bound: Neel rank-1 correlation
matrix `U = s s^T` per Pauli sector. Lower bound: each edge/sector 2x2 principal minor
forces the correlation `>= -1`. Since `lambda_min > -3|E|` whenever a qubit is shared by
two terms (monogamy), the gap density is a positive constant that persists as n grows
(e.g. the open chain P_n: gap density -> ~1.23).

## Explicit P_3 witness (10x10 moment matrix)

`M = [1] (+) (I_3 (x) N)`, `N = [[1,-1,1],[-1,1,-1],[1,-1,1]] = v v^T`, `v=(1,-1,1)`.
PSD, satisfies every degree-2 constraint, pseudo-energy `-6`. Degree-2 has no constraint
tying `<X1X3>` (=+1 here) to `<X1X2>,<X2X3>` (=-1) — that linkage first appears at
degree-4 — which is exactly why the relaxation is fooled.

## Run

```
python ncsos_degree2_gap_check.py
```

numpy is required; cvxpy is optional (adds a from-scratch SDP re-solve of the same optima).
