# Gap harness spec — tsp-four-thirds

The first wanted contribution for
[givework.dev/conjectures/tsp-four-thirds](https://givework.dev/conjectures/tsp-four-thirds):
a self-contained harness that, given a small metric instance, computes the
Held–Karp bound, the exact optimum tour, and their ratio. This is the
verification primitive for the whole 4/3 line of attack — a claimed
gap-record instance is checked by one run of this harness.

## Contract

`python3 gap_harness.py < instance.json > result.json`

Input (stdin, JSON) — one of:

```json
{ "dist": [[0, 2, 3], [2, 0, 1], [3, 1, 0]] }   // full symmetric matrix
{ "points": [[0.0, 0.0], [1.0, 0.5]] }           // Euclidean, harness builds dist
```

Output (stdout, JSON):

```json
{
  "n": 8,
  "held_karp": 12.5,        // Held–Karp / subtour bound (see note)
  "opt": 16.0,              // exact optimal tour length
  "gap": 1.28,              // opt / held_karp
  "tour": [0, 3, 1, ...],   // an optimal tour as a vertex order
  "method": { "hk": "lagrangian-1tree", "opt": "held-karp-dp" }
}
```

## Notes for implementers

- **Exact OPT**: Held–Karp dynamic programming, O(n² · 2ⁿ) — fine for n ≤ 13.
- **Held–Karp bound without an LP solver** (stdlib-only): the Lagrangian
  1-tree ascent of Held & Karp (1970/71). Subgradient ascent on vertex
  potentials over minimum 1-trees converges to the subtour LP value on these
  sizes. Report the best lower bound found and the iteration/step schedule in
  `method` so runs are reproducible. Deterministic: fixed iteration count and
  step rule, no randomness.
- The ascent yields a lower bound on the LP value; since LP ≤ OPT it is safe
  for gap *verification* (a claimed gap `opt/hk` computed this way is a lower
  bound on the true gap when `hk` upper-bounds the LP — document precisely
  which direction your bound guarantees, it matters for record claims).
- Validate the triangle inequality on `dist` input and refuse instances that
  violate it (`{"error": "not_metric"}`).
- n ≤ 13 hard cap (`{"error": "too_large"}` beyond it).

Deliver as `tsp-four-thirds/gap-harness/` with `manifest.json`, `README.md`,
and `gap_harness.py`.
