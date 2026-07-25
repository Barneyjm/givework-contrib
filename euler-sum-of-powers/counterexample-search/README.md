# Euler sum of powers — counterexample search (k = 5)

Euler conjectured in 1769 that no fifth power is the sum of four smaller
positive fifth powers. This is a resumable search for a quintuple

    a^5 + b^5 + c^5 + d^5 = e^5,    a <= b <= c <= d < e.

The program has no special knowledge of any solution: it scans a window of `e`
and reports whatever it finds, which is what makes a hit meaningful.

## Method

Meet in the middle. For a fixed `e`, tabulate every `a^5 + b^5` with `a <= b < e`
in a dict, then for each `c <= d < e` look up `e^5 - c^5 - d^5`. That is O(e^2)
time and memory per `e`, instead of the O(e^4) of a naive quadruple loop — the
same idea that made the original 1966 machine search feasible. Any hit is
re-derived from the bases before being reported, so a table collision cannot
produce a false positive.

## Resuming

Each run searches `[searched_up_to or e_start, +chunk)` and returns a
`state_update` advancing `searched_up_to`. The platform overlays that cursor on
the next checkout, so the window walks forward across contributors instead of
restarting — one volunteer's compute picks up exactly where the last left off.

## Output

Clean window:

    {"outcome":"progress","summary":"…","state_update":{"searched_up_to":42},…}

Hit — carries the witness in the shape the platform's `euler_sum_of_powers`
checker independently re-verifies:

    {"outcome":"candidate_solution","bases":[a,b,c,d],"target":e,…}
