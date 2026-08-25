# Tiny-instance Unique-Games integrality-gap hunter

`ug_gap.py` measures, for TINY Max-2-Lin(Z_k) instances, the gap between an SDP relaxation
value and the true optimum of Unique Label Cover, to test whether Khot-Vishnoi-style motifs
are extremal at small scale.

## Model
Constraint x(v)-x(u)=c_{uv} (mod k), i.e. pi_{uv}(a)=a+c mod k. VALUE = max fraction of
satisfied edges.

## What it computes
- **Exact OPT**: brute force with global-shift symmetry (x[0]=0), guard k^(n-1) <= 2e8.
  Reachable grid: (n=14,k=3), (n=10,k=5), (n=18,k=2). (n=14,k=5) is refused (6e9).
- **SDP (a)**: basic UG vector SDP (orthogonality, cross-vertex nonnegativity, per-vertex
  and per-pair mass normalization).
- **SDP (b)**: (a) + ell_2^2 triangle inequalities. Kept strictly separate from (a): KV-style
  extremizers are gaps against (b); the Raghavendra-Steurer SDP-gap-curve=UG-hardness-curve
  statement concerns (a). Both are recorded, never conflated.

## Invariants asserted every run
`OPT <= SDP(b) <= SDP(a) <= 1`; all-zero shifts give OPT=SDP=1; optional second-solver
re-solve confirms SDP value stability.

## Usage
```
pip install numpy cvxpy scs
python ug_gap.py selfcheck                 # must print: selfcheck PASSED
python ug_gap.py search --grid 10x3,18x2 --trials 300 --triangle --out top.json
```

## Motif builders
`build_random`, `build_cayley_z2m` / `build_noisy_hypercube` (Cayley on Z_2^m), and
`build_cayley_zk` (natural Max-2-Lin lift on Z_n). Extend the search loop to sweep these
motif families and record top-gap instances per (n,k).

## Note
The author could not execute this code; all reported behavior is by construction. Run
`selfcheck` first to validate the invariants before trusting any search output.
