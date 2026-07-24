# TSP 4/3 gap harness

Verification harness for the **4/3 conjecture** on the subtour-elimination LP of
metric TSP: that for every metric instance

```
OPT / LP  <=  4/3
```

where `OPT` is the optimal tour length and `LP` is the optimum of the subtour
relaxation (equivalently, the Held-Karp bound).

Python 3 standard library only. Deterministic: the same input bytes always
produce the same output bytes. No network access, no file writes. Requires
Python 3.9 or newer (for `math.nextafter`).

## I/O contract

```
python3 gap_harness.py < instance.json > result.json
python3 gap_harness.py --selftest
```

One JSON object in on stdin, one JSON object out on stdout.

### Input

Exactly one of `dist` or `points` must be present. Any other top-level key is
ignored.

```json
{ "dist": [[0, 1, 1], [1, 0, 1], [1, 1, 0]] }
```

`dist` is an `n x n` matrix of finite numbers. It is validated: zero diagonal,
nonnegative entries, symmetry, and the triangle inequality `d[i][k] <= d[i][j] +
d[j][k]` for all distinct `i, j, k`. Comparisons carry a relative slack of
`1e-9` so that distances that were themselves produced by floating-point
arithmetic are not rejected for rounding in the last bits.

```json
{ "points": [[0, 0], [1, 0], [1, 1], [0, 1]] }
```

`points` is a list of coordinate vectors of equal dimension (any dimension, not
just 2). Distances are the Euclidean ones, computed as IEEE doubles; the
resulting matrix is metric by construction and is validated anyway.

### Output

```json
{
  "n": 3,
  "held_karp": 3.0,
  "opt": 3.0,
  "gap": 1.0,
  "tour": [0, 2, 1],
  "method": "...",
  "diagnostics": { "...": "..." }
}
```

| field | meaning |
| --- | --- |
| `n` | number of cities |
| `held_karp` | lower bound on the subtour-LP optimum (see **Direction of the bound**) |
| `opt` | exact optimal tour length |
| `gap` | `opt / held_karp`; `null` when `held_karp` is zero (degenerate all-zero metric) |
| `tour` | node indices of one optimal tour, starting at `0`, the start **not** repeated at the end: `[0, 2, 1]` denotes the cycle `0 -> 2 -> 1 -> 0` |
| `method` | prose describing both algorithms and the direction of the bound |
| `diagnostics` | exact rationals, ascent trace, provenance (see below) |

`diagnostics` carries `version`, `input` (`dist` or `points`),
`exact_arithmetic`, `held_karp_rational` / `opt_rational` / `gap_rational` (the
unrounded values as exact fraction strings), `ascent_iterations`,
`ascent_stop_reason`, `ascent_float_value`, `certified_potentials`,
`bound_clamped_to_opt` and `one_tree_root`. It is informational; the six fields
above are the contract.

### Errors

A contract error is reported as a JSON object on stdout and the process still
exits `0` - the presence of the `error` key is the signal, not the exit status.
(`--selftest` exits `1` on failure and a bad command line exits `2`.)

```json
{ "error": "not_metric", "detail": "triangle inequality fails: dist[0][2] = 9 > dist[0][1] + dist[1][2] = 2" }
```

| code | when |
| --- | --- |
| `too_large` | `n > 13`; the exact DP is capped there |
| `not_metric` | nonzero diagonal, negative entry, asymmetry, or a triangle-inequality violation |
| `invalid_input` | stdin is not JSON, neither/both of `dist` and `points`, ragged or non-numeric data, or `n < 3` (a 1-tree needs at least three nodes) |
| `internal_error` | the reconstructed tour does not cost what the DP said; should never fire |

## Algorithms

**`opt` - exact, by Held-Karp dynamic programming over subsets.** `dp[mask][j]`
is the cheapest path that starts at city 0, visits exactly the cities of `mask`
and ends at `j`. `O(n^2 * 2^n)` time and space, which is why `n <= 13` is a hard
cap. Ties are broken toward the smallest index, so the returned tour is a
function of the instance alone.

**`held_karp` - a Lagrangian 1-tree ascent, no LP solver.** A *1-tree* rooted at
city 0 is a spanning tree of the other cities plus the two cheapest edges at
city 0. Every tour is such a 1-tree, so for node potentials `pi` and modified
costs `c'_uv = c_uv + pi_u + pi_v`,

```
L(pi) = (min 1-tree cost under c')  -  2 * sum(pi)   <=   OPT
```

(a tour has degree 2 everywhere, so its modified cost exceeds its true cost by
exactly `2 * sum(pi)`). Held and Karp proved that `max_pi L(pi)` is exactly the
subtour LP optimum. The harness climbs `L` with a fixed, deterministic
subgradient rule: with `g = deg - 2` the degree vector of the current minimum
1-tree,

```
t_k    = alpha_k * (OPT - L(pi_k)) / ||g||^2
pi_k+1 = pi_k + t_k * g
```

for **2000 iterations**, `alpha_0 = 2.0` halved every **200** iterations, starting
from `pi = 0`. There is no randomness, no line search and no convergence test;
the only early exits are the two cases where the bound provably cannot improve
(the 1-tree is already a tour, or `L(pi)` has met `OPT`). Note that the step
rule can only affect how *tight* the answer is, never whether it is valid: every
`L(pi_k)` is a lower bound for every `pi_k`, whatever the steps do.

The minimum spanning tree is Prim's algorithm, `O(n^2)`, with ties broken on the
node index.

## Direction of the bound - read this before making a gap claim

Because the ascent is truncated at a fixed iteration count, what it returns is
`L(pi*)` for the best `pi*` it found, and

```
reported bound = L(pi*)  <=  max_pi L(pi)  =  LP  <=  OPT
```

So **the reported `held_karp` is a lower bound on the LP value, not the LP
value**, and consequently

```
reported gap = OPT / L(pi*)  >=  OPT / LP = the true integrality gap.
```

The reported gap is an **upper bound** on the truth. That asymmetry decides what
this harness can and cannot certify:

* A reported `gap <= 4/3` **is** a rigorous certificate that the instance obeys
  the conjecture, since the true gap is no larger.
* A reported `gap > 4/3` certifies **nothing**. It may only mean the ascent has
  not converged on this instance. Such an instance must be re-checked with an
  exact subtour-LP solve before any record claim is made.

In short: this harness can *refute* a claimed counterexample, and can never
*confirm* one. Treat a large reported gap as a lead, not a result.

## Arithmetic and rounding

The ascent runs in floating point - its only job is to *find* good potentials.
The bound that is finally reported is then recomputed from those potentials in
exact rational arithmetic (`fractions.Fraction`), after snapping each potential
to a multiple of `1/2**20`; snapping perturbs the bound negligibly and cannot
invalidate it, since `L(pi)` is valid for *every* `pi`. The exact bound at
`pi = 0` is computed as well and the better of the two is reported.

`held_karp` is rounded **down** to the nearest double and `gap` is rounded **up**,
so the printed floats stay on the safe side of the exact values; the unrounded
rationals are in `diagnostics`.

If every entry of `dist` is an integer, the whole computation - `opt` included -
is exact, and `diagnostics.exact_arithmetic` is `true`. With float distances
(always the case for `points`) `opt` is a floating-point sum and carries the
usual rounding. **For instances that back a claim, supply an integer `dist`
matrix.**

## Worked examples

In each, `method` and the remaining `diagnostics` fields are elided for brevity;
every value shown is exactly what the harness prints.

### 1. Unit triangle - LP is integral, gap 1

```json
{ "dist": [[0, 1, 1], [1, 0, 1], [1, 1, 0]] }
```

```json
{
  "n": 3,
  "held_karp": 3.0,
  "opt": 3.0,
  "gap": 1.0,
  "tour": [0, 2, 1],
  "diagnostics": {
    "exact_arithmetic": true,
    "held_karp_rational": "3",
    "opt_rational": "3",
    "gap_rational": "1",
    "ascent_iterations": 1,
    "ascent_stop_reason": "one_tree_is_a_tour"
  }
}
```

The minimum 1-tree at `pi = 0` is already the triangle itself, so the ascent
stops on its first iteration with the bound equal to `OPT`.

### 2. Shortest-path metric of the 6-cycle - LP is integral, gap 1

`dist[i][j] = min((i - j) mod 6, (j - i) mod 6)`:

```json
{ "dist": [[0,1,2,3,2,1],
           [1,0,1,2,3,2],
           [2,1,0,1,2,3],
           [3,2,1,0,1,2],
           [2,3,2,1,0,1],
           [1,2,3,2,1,0]] }
```

```json
{
  "n": 6,
  "held_karp": 6.0,
  "opt": 6.0,
  "gap": 1.0,
  "tour": [0, 5, 4, 3, 2, 1],
  "diagnostics": {
    "exact_arithmetic": true,
    "held_karp_rational": "6",
    "opt_rational": "6",
    "gap_rational": "1",
    "ascent_iterations": 1,
    "ascent_stop_reason": "one_tree_is_a_tour"
  }
}
```

The cycle itself is the optimal tour, and again the `pi = 0` 1-tree is that
cycle. `[0, 5, 4, 3, 2, 1]` is the reverse orientation of `0 -> 1 -> ... -> 5`;
both cost 6 and the index tie-break picks this one.

### 3. Shortest-path metric of the Petersen graph - the textbook gap above 1

The Petersen graph is 3-regular, bridgeless and non-Hamiltonian. Its metric has
`OPT = 11` (no Hamiltonian cycle exists, and a closed spanning walk of 11 edges
does) and `LP = 10` (put `2/3` on each of the 15 edges: every degree is 2, every
cut of a bridgeless cubic graph has at least 3 edges so every subtour constraint
holds, and the cost is `15 * 2/3 = 10`; conversely all distances are at least 1
and the degrees sum to 20, so `LP >= 10`). The true gap is exactly `11/10`.

Input (vertices 0-4 the outer 5-cycle, 5-9 the inner pentagram, `i -- i+5` the
spokes):

```json
{ "dist": [[0,1,2,2,1,1,2,2,2,2],
           [1,0,1,2,2,2,1,2,2,2],
           [2,1,0,1,2,2,2,1,2,2],
           [2,2,1,0,1,2,2,2,1,2],
           [1,2,2,1,0,2,2,2,2,1],
           [1,2,2,2,2,0,2,1,1,2],
           [2,1,2,2,2,2,0,2,1,1],
           [2,2,1,2,2,1,2,0,2,1],
           [2,2,2,1,2,1,1,2,0,2],
           [2,2,2,2,1,2,1,1,2,0]] }
```

```json
{
  "n": 10,
  "held_karp": 10.0,
  "opt": 11.0,
  "gap": 1.1,
  "tour": [0, "...", "one optimal 10-city tour"],
  "diagnostics": {
    "exact_arithmetic": true,
    "held_karp_rational": "10",
    "opt_rational": "11",
    "gap_rational": "11/10",
    "ascent_iterations": 2000,
    "ascent_stop_reason": "iteration_limit"
  }
}
```

Here the bound happens to be exactly tight - the minimum 1-tree at `pi = 0`
already costs 10 - so the reported gap `1.1` *is* the true integrality gap, and
it is comfortably below `4/3`. The ascent runs the full 2000 iterations because
it can never reach the upper bound `OPT = 11`: no potential can push a lower
bound on the LP above `LP = 10`. This is the standard small witness that the
subtour LP is not integral, and the largest known gap for a cubic graph metric.

### 4. An error

```json
{ "dist": [[0, 1, 9], [1, 0, 1], [9, 1, 0]] }
```

```json
{ "error": "not_metric", "detail": "triangle inequality fails: dist[0][2] = 9 > dist[0][1] + dist[1][2] = 2" }
```

## Self-test

```
python3 gap_harness.py --selftest
```

Prints one line per check and exits nonzero if any fails. It covers the three
examples above, a Euclidean unit square via `points`, the star metric of
`K_{1,3}` (which exercises the path where the bound meets `OPT` without the
1-tree being a tour), six deterministic pseudo-random metrics whose DP optimum
is cross-checked against brute-force enumeration of all permutations, every
error path, and byte-identical output across a repeated run.

The hard assertions are deliberately restricted to properties that hold by
construction: exactness of `opt`, `held_karp <= opt`, and `1 <= gap <= 2` (the
upper end follows from `L(0) >= MST` and `OPT <= 2 * MST`, the double-tree
bound). How *tight* the truncated ascent gets on an arbitrary instance is
instance-dependent and is reported as information, not asserted - a loose bound
is a documented limitation of the method, not a defect of the harness. The four
hand-derived examples do pin their bounds exactly, because on each of them the
ascent provably terminates on its first iteration with an exact value.

## References

* M. Held and R. M. Karp, *The traveling-salesman problem and minimum spanning
  trees*, Operations Research 18 (1970) 1138-1162.
* M. Held and R. M. Karp, *The traveling-salesman problem and minimum spanning
  trees: Part II*, Mathematical Programming 1 (1971) 6-25.
