#!/usr/bin/env python3
"""Window search for a k=5 counterexample to Euler's sum of powers conjecture.

Reads one JSON object on stdin, writes one JSON object on stdout. See README.md
for the method, the contract, and the resume protocol.
"""
import json
import sys


def search_window(start, end):
    """Search e in [start, end) for a^5+b^5+c^5+d^5 = e^5, 1<=a<=b<=c<=d<e.

    Meet-in-the-middle: a witness splits as (a^5+b^5)+(c^5+d^5)=e^5. Precompute
    every two-fifth-power sum x^5+y^5 (1<=x<=y<=max base) once into a dict keyed
    by the sum value, then for each e only walk ordered pairs (c,d) and look up
    the remainder e^5-c^5-d^5. That turns a ~e^4 four-deep loop into a one-time
    ~n^2 table build plus ~e^2 O(1) lookups per e.

    Returns (a, b, c, d, e) for the first witness found, else None.
    """
    if end <= start:
        return None
    max_base = end - 1  # largest e examined; every base is strictly below its e

    p5 = [b ** 5 for b in range(max_base + 1)]

    # two_sum[value] -> list of pairs (x, y), x<=y, with x^5 + y^5 == value.
    # A list (not a single pair) so no valid decomposition is ever discarded.
    two_sum = {}
    for x in range(1, max_base + 1):
        px = p5[x]
        for y in range(x, max_base + 1):
            two_sum.setdefault(px + p5[y], []).append((x, y))

    for e in range(start, end):
        target = p5[e]
        # (c, d) is the larger ordered pair; d ranges over bases below e and
        # c<=d. The (a, b) pair comes from the table with a<=b<=c, giving the
        # canonical order a<=b<=c<=d<e and killing permutation duplicates.
        for d in range(1, e):
            after_d = target - p5[d]
            if after_d <= 0:
                break
            for c in range(1, d + 1):
                rem = after_d - p5[c]
                if rem <= 0:
                    break  # c^5 only grows; no smaller c can help either
                pairs = two_sum.get(rem)
                if not pairs:
                    continue
                for a, b in pairs:
                    if b <= c:
                        return (a, b, c, d, e)
    return None


def main():
    req = json.loads(sys.stdin.read())
    e_start = int(req["e_start"])
    chunk = int(req["chunk"])
    searched_up_to = req.get("searched_up_to")

    start = e_start
    if searched_up_to is not None and int(searched_up_to) > start:
        start = int(searched_up_to)  # honour the platform's resume cursor
    end = start + chunk

    hit = search_window(start, end)

    if hit is None:
        out = {
            "outcome": "progress",
            "summary": "No k=5 counterexample for e in [%d, %d)." % (start, end),
            "state_update": {"searched_up_to": end},
        }
    else:
        a, b, c, d, e = hit
        # Re-derive the equation from the bases alone before reporting it.
        if a ** 5 + b ** 5 + c ** 5 + d ** 5 != e ** 5:
            raise AssertionError("internal error: reported witness does not verify")
        out = {
            "outcome": "candidate_solution",
            "summary": "%d^5+%d^5+%d^5+%d^5 = %d^5" % (a, b, c, d, e),
            "bases": [a, b, c, d],
            "target": e,
            "state_update": {"searched_up_to": e + 1},
        }

    sys.stdout.write(json.dumps(out))


if __name__ == "__main__":
    main()
