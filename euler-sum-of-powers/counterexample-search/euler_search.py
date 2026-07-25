"""Search for a counterexample to Euler's sum of powers conjecture at k=5:
positive integers a<=b<=c<=d and e with a^5 + b^5 + c^5 + d^5 = e^5.

Euler (1769) conjectured no such quintuple exists. This is a plain, resumable
search — it knows nothing about any particular solution; it scans a window of e
and reports whatever it finds.

Protocol (Givework work unit):
  stdin : JSON {"e_start": int, "chunk": int, "searched_up_to": int|null}
          searched_up_to is the live cursor overlaid from the target's state, so
          a re-picked task continues instead of restarting.
  stdout: JSON contribution. On a clean window, outcome "progress" with a
          state_update advancing the cursor; on a hit, outcome
          "candidate_solution" carrying the witness {bases, target} in the exact
          shape the platform's euler_sum_of_powers checker re-verifies.

Method: meet in the middle. For a fixed e, tabulate every a^5 + b^5 (a<=b<e) in
a dict, then for each c<=d<e look up e^5 - c^5 - d^5. That is O(e^2) work and
memory per e instead of the O(e^4) of a naive quadruple loop.
"""

import json
import sys


def search_window(lo, hi):
    """Scan e in [lo, hi) for a^5+b^5+c^5+d^5 = e^5. Returns (bases, e) or None."""
    for e in range(max(lo, 2), hi):
        e5 = e**5
        # sums of two fifth powers below e, smallest pair kept for determinism
        two = {}
        for a in range(1, e):
            a5 = a**5
            if a5 >= e5:
                break
            for b in range(a, e):
                s = a5 + b**5
                if s >= e5:
                    break
                if s not in two:
                    two[s] = (a, b)
        for c in range(1, e):
            c5 = c**5
            if c5 >= e5:
                break
            for d in range(c, e):
                rest = e5 - c5 - d**5
                if rest <= 0:
                    break
                hit = two.get(rest)
                if hit is not None:
                    a, b = hit
                    bases = sorted([a, b, c, d])
                    # re-derive rather than trust the table
                    if sum(x**5 for x in bases) == e5:
                        return bases, e
    return None


def main():
    raw = sys.stdin.read() or "{}"
    cfg = json.loads(raw)
    e_start = int(cfg.get("e_start", 2))
    chunk = max(1, int(cfg.get("chunk", 40)))
    cursor = cfg.get("searched_up_to")
    lo = int(cursor) if isinstance(cursor, int) and cursor > e_start else e_start
    hi = lo + chunk

    found = search_window(lo, hi)

    if found is None:
        out = {
            "outcome": "progress",
            "summary": (
                f"searched e in [{lo},{hi}): no counterexample; "
                f"cursor advanced to {hi}"
            ),
            "state_update": {"searched_up_to": hi},
            "window": [lo, hi],
            "found": False,
        }
    else:
        bases, e = found
        out = {
            "outcome": "candidate_solution",
            "summary": (
                f"counterexample found at e={e}: "
                f"{'^5 + '.join(str(b) for b in bases)}^5 = {e}^5"
            ),
            # the witness shape the platform checker re-verifies independently
            "bases": bases,
            "target": e,
            "state_update": {"searched_up_to": e + 1, "counterexample": {"bases": bases, "e": e}},
            "window": [lo, hi],
            "found": True,
            "identity": f"{' + '.join(f'{b}^5' for b in bases)} = {e}^5",
            "lhs": sum(b**5 for b in bases),
            "rhs": e**5,
        }
    json.dump(out, sys.stdout)


if __name__ == "__main__":
    main()
