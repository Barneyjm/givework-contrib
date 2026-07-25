# Euler sum of powers — k=5 window search

Searches for a counterexample to **Euler's sum of powers conjecture** at k=5:
positive integers with

```
a^5 + b^5 + c^5 + d^5 = e^5
```

Euler conjectured (1769) that at least `n` nth powers are required to sum to an
nth power. The conjecture is false: Lander & Parkin (1966) found
`27^5 + 84^5 + 110^5 + 133^5 = 144^5`. This work unit genuinely searches for such
witnesses over an assigned window of `e` values — nothing is hard-coded, and any
hit is re-derived from its bases before it is reported. A window covering `e=144`
will rediscover the Lander–Parkin witness from the search itself.

## Contract

**Input** — one JSON object on stdin:

```json
{"e_start": 100, "chunk": 60, "searched_up_to": null}
```

The window searched is `e` in `[start, start + chunk)`, where `start = e_start`
unless the resume cursor `searched_up_to` is present and greater than `e_start`,
in which case `start = searched_up_to`.

**Output** — one JSON object on stdout, and nothing else.

Window clear:

```json
{"outcome": "progress", "summary": "...", "state_update": {"searched_up_to": 160}}
```

Counterexample found:

```json
{"outcome": "candidate_solution", "summary": "27^5+84^5+110^5+133^5 = 144^5",
 "bases": [27, 84, 110, 133], "target": 144,
 "state_update": {"searched_up_to": 145}}
```

`bases` are the four summands `[a, b, c, d]` and `target` is the right-hand base
`e`; the platform re-verifies this witness independently.

## Method — why it is fast enough

A naive four-deep nested loop over `(a, b, c, d)` for each `e` is ~`e^4` and is
hopeless past very small `e`. Instead this uses **meet-in-the-middle** on the
pair sums. Any witness splits as

```
(a^5 + b^5) + (c^5 + d^5) = e^5
```

So the program precomputes, once per window, every two-fifth-power sum
`x^5 + y^5` for `1 <= x <= y <= max base` into a dictionary keyed by the sum
value (each value maps to the *list* of pairs producing it, so no valid
decomposition is ever dropped). Then for each `e` it walks only the ordered
pairs `(c, d)` and looks up the remainder `e^5 - c^5 - d^5` in that table,
accepting any stored pair `(a, b)` with `a <= b <= c`.

- Table build: one time, ~`n^2/2` entries for `n = start + chunk - 1`.
- Per `e`: ~`e^2` O(1) dictionary lookups instead of ~`e^4` work.

That brings a window reaching `e` in the low hundreds down to well under a
second. Enforcing `1 <= a <= b <= c <= d < e` throughout means each unordered
solution is examined once (no permutation blow-up), and the inner `rem <= 0`
breaks prune the loops early since fifth powers grow monotonically.

## Resume protocol

The run is stateless apart from the cursor. On a clear window it reports
`state_update.searched_up_to = end`, so the next dispatch can pass that value as
`searched_up_to` and continue seamlessly. On a hit it reports
`searched_up_to = e + 1`, so a resumed search picks up immediately after the
found `e`. Because the window is recomputed from scratch each run, the unit is
fully deterministic and idempotent for a given `(start, end)`.

## Run locally

```bash
echo '{"e_start": 100, "chunk": 60, "searched_up_to": null}' | python3 search.py
```

Python 3, standard library only.
