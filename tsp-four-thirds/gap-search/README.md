# tsp-four-thirds / gap-search (strategy S3)

Search driver for the **4/3 conjecture**: the integrality gap of the metric-TSP
subtour-elimination (Held-Karp) LP is conjectured to be exactly `4/3`. Strategy S3
from the frontier survey hunts, for a fixed `n`, the small metric instance with the
largest gap in the conjectured extremal class, and reports it so its gap can be
independently re-verified by the exact gap harness.

## Contract

```
python3 gap_search.py < in.json > out.json
python3 gap_search.py --selftest      # known-gap checks; exits nonzero on mismatch
```

**Input** (`in.json`):

```json
{ "n": 10, "budget": 200, "seed": 1, "cursor": 0 }
```

* `n` — number of points, `4..11` (Held-Karp DP cap).
* `budget` — number of candidate instances to try this call.
* `seed` — deterministic search seed.
* `cursor` — resume index (default `0`); this call scans `[cursor, cursor+budget)`.

**Output** (`out.json`): keys `n`, `best_gap`, `best_instance`, `instances_tried`,
`next_cursor`, `outcome`, `summary`, `state_update`.

* `best_gap` — object `{ "fraction": "p/q", "decimal": "..." }` (exact rational plus a
  high-precision decimal string); `null` if nothing was evaluable.
* `best_instance` — `{ "dist": [[...]] }`, the integer distance matrix, ready for the
  exact gap harness to re-verify.
* `next_cursor` — pass back as `cursor` to continue the search.
* `outcome` — `"candidate_solution"` **iff** `best_gap > 4/3`, else `"progress"`.
* `state_update` — `{ n, cursor, best_gap, best_dist }` for the resumable log.

## Bound direction (this governs record claims)

We compute, exactly:

* `OPT` — optimal tour length, via **Held-Karp dynamic programming** (`O(n^2 2^n)`).
* `B` — a **certified lower bound** on the subtour-LP value, via **Lagrangian 1-tree
  subgradient ascent**, re-evaluated in exact rational arithmetic at the best
  potentials found (and at `pi = 0`). Any rational `pi` gives a valid Lagrangian
  lower bound, so `B <= LP` always.

We report `gap = OPT / B`. Because `B <= LP`,

```
    gap = OPT/B  >=  OPT/LP  =  (true integrality gap)
```

so **`gap` UPPER-bounds the true gap**. Therefore:

* `gap <= 4/3` is honest corroboration — the true gap is also `<= 4/3`.
* `gap  > 4/3` does **not** prove a counterexample: it can be produced by a *loose*
  1-tree bound (`B` strictly below `LP`). Such a case is only a **candidate**
  (`outcome = "candidate_solution"`) and is flagged in `summary` for **exact-LP
  confirmation**. The driver never asserts a record on its own.

The driver is thus a heuristic *hunter/ranker*: it ranks extremal-class instances by
an optimistic (upper-bound) gap. On unit cubic graphs the 1-tree bound is typically
LP-tight (e.g. exactly `10` on the Petersen metric), so the ranking is meaningful.

## Search space

The conjectured extremal points are the **half-integral vertices of the subtour
polytope**: the support is a **cubic (3-regular) 3-edge-connected graph**, with
`x = 1` on a perfect matching `M` and `x = 1/2` on the complementary 2-factor
(`cubic = matching + 2-factor`). We realize these as **unit shortest-path metrics**:

* 2-factor = a random Hamiltonian cycle (this alone makes the graph **bridgeless**),
* `M` = a random perfect matching avoiding the cycle edges,
* exact **3-edge-connectivity** is then checked by global min-cut over vertex
  subsets (trivial for `n <= 11`).

Cubic graphs require `n` even. For odd `n`, and as a **seeded-random perturbation
fallback** for even `n` (every 4th index), the driver instead uses the shortest-path
metric of a random weighted connected graph. The candidate at index `k` is a pure
function of `(n, seed, k)`, so the search is fully deterministic and resumable.

## Determinism & constraints

Python 3 **standard library only**; no network, no file writes. Given identical
`(n, budget, seed, cursor)` the output is byte-for-byte identical. Distances are
integers, so `OPT` and `B` are exact.

## Selftest

`python3 gap_search.py --selftest` verifies:

* **Petersen** metric → `OPT = 11`, `B = 10`, `gap = 11/10` (the canonical example).
* **C6** cycle metric → `OPT = 6`, `B = 6`, `gap = 1`.
* Exact DP `OPT` agrees with brute-force permutation search on small instances.
* Structured candidates are valid metrics; candidates are deterministic; a split scan
  (`0..3` then `4..7`) composes to the same best/cursor as a single scan (`0..7`).
* Decimal formatting (`11/10 -> "1.1"`, `1 -> "1"`).

It prints `selftest: OK` and exits `0` on success, or prints each failure and exits
`1` on any mismatch.
