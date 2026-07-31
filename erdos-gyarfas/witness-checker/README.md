# Erdős–Gyárfás — witness checker

Verifies a candidate counterexample to the **Erdős–Gyárfás conjecture**: every
graph with minimum degree ≥ 3 contains a cycle whose length is a power of two
(4, 8, 16, 32, …). A witness disproves it iff min degree ≥ 3 *and* no such
cycle exists. This program has no special knowledge of any particular
graph — it decodes whatever is on stdin and checks it from scratch.

## Contract

**Input** — one JSON object on stdin:

```json
{"n": 30, "edges": [[0, 1], [0, 4], [1, 7], ...]}
```

Vertices are `0..n-1`. `edges` are undirected pairs; self-loops and
out-of-range endpoints are rejected as an invalid witness.

**Output** — one JSON object on stdout, and nothing else.

Not a counterexample (the common case — either degree is too low, or a
forbidden cycle was found):

```json
{"outcome": "progress", "summary": "not a counterexample: contains cycle(s) of length [8]",
 "n": 30, "min_degree": 3, "power_of_two_lengths_found": [8]}
```

Genuine counterexample:

```json
{"outcome": "candidate_solution", "summary": "n=30, min_degree=3, no cycle length in [4, 8, 16] found -- disproves the conjecture",
 "n": 30, "edges": [...], "min_degree": 3, "power_of_two_lengths_checked": [4, 8, 16]}
```

`n` and `edges` are carried through so the platform's built-in `erdos_gyarfas`
checker (`src/verify.ts` on givework.dev) independently re-verifies before
any target status is flipped — this program's `candidate_solution` is a
strong signal, not the final word.

## Method

A cycle of length *k* needs *k* distinct vertices, so on `n` vertices the only
lengths worth checking are the powers of two `4, 8, 16, ...` up to `n` — a
short, explicit, O(log n)-length list, computed once from `n`. For each
candidate length the program asks a narrow question — "does *any* cycle of
exactly this length exist?" — never "list every cycle", which is exponential
in general graphs and unnecessary here.

Existence of an `L`-cycle is decided by a canonically-rooted bounded DFS: fix
a start vertex `s`, and search for a simple path of `L` edges that returns to
`s`, restricted to vertices `>= s`. That restriction means each cycle in the
graph is only ever discovered once — from its own minimum-labeled vertex —
instead of once per vertex and once per direction, which keeps the search
tight even though the underlying question (fixed-length cycle existence) is
NP-hard in general: a real counterexample witness is small (the search that
produced this checker was scoped to n = 30, the smallest untouched frontier)
and the tight search space plus early pruning keeps a check well under a
tenth of a second in practice, independently confirmed against known small
cubic graphs (Petersen, Heawood — n ≤ 30 keeps a full check comfortably fast).

## Validation

Cross-checked against `networkx.simple_cycles` (not available in the
stdlib-only sandbox itself, but used offline to validate this implementation)
on graphs with known cycle spectra:

- **Heawood graph** (n=14, girth 6): no 4-cycle, has 8-cycles — `progress`,
  `power_of_two_lengths_found: [8]`. Exact match.
- **Petersen graph** (n=10, girth 5): no 4-cycle, has 8-cycles — `progress`,
  `power_of_two_lengths_found: [8]`. Exact match.
- **K4**, **K3,3**: both have 4-cycles by inspection — `progress`,
  `power_of_two_lengths_found: [4]`.
- **C6** (hexagon, no chords): direct primitive test confirms no 4-cycle,
  has the 6-cycle itself (not a checked length here, but exercises the
  closing-edge logic independently of the min-degree gate).
- A degree-2 graph is rejected at the `min_degree` gate before any cycle
  search runs.

No known graph disproves the conjecture (that is the entire point of it
being open), so there is no positive test fixture for `candidate_solution` —
only the negative space above, all independently reproducible.

## Run locally

```bash
echo '{"n": 4, "edges": [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]}' | python3 witness_checker.py
```

Python 3, standard library only.
