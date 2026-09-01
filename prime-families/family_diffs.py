#!/usr/bin/env python3
"""Build a thin prime family (Beatty or Piatetski-Shapiro) and tabulate the even
differences that recur most robustly between family members.

Step (1) deliverable for the Givework task 'Stress-test whether a thin prime
family breaks the naming barrier'.  Pure standard library, no dependencies.

Examples:
  python3 family_diffs.py --family beatty --alpha 1.6180339887 --beta 0 --N 40
  python3 family_diffs.py --family beatty --alpha 10.5 --beta 0.5 --N 2000000
  python3 family_diffs.py --family ps --c 1.1 --N 2000000 --top 40

Sanity: beatty alpha=phi,beta=0 -> first terms = lower Wythoff A000201.
"""
import argparse, json, math
from collections import Counter


def sieve_primes(limit):
    """Return bytearray bs with bs[n]==1 iff n is prime, for 0<=n<=limit."""
    bs = bytearray([1]) * (limit + 1)
    bs[0] = 0
    if limit >= 1:
        bs[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * len(bs[i * i::i])
    return bs


def beatty(alpha, beta, N):
    """{floor(alpha n + beta) : 1<=n<=N}; strictly increasing for alpha>1."""
    return [int(math.floor(alpha * n + beta)) for n in range(1, N + 1)]


def piatetski_shapiro(c, N):
    """{floor(n^c) : 1<=n<=N}, de-duplicated (safe for c near 1)."""
    out = []
    last = -1
    for n in range(1, N + 1):
        v = int(math.floor(n ** c))
        if v != last:
            out.append(v)
            last = v
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", choices=["beatty", "ps"], required=True)
    ap.add_argument("--alpha", type=float, default=1.6180339887)
    ap.add_argument("--beta", type=float, default=0.0)
    ap.add_argument("--c", type=float, default=1.1)
    ap.add_argument("--N", type=int, default=200000)
    ap.add_argument("--window", type=int, default=300,
                    help="max even difference to tabulate in windowed mode")
    ap.add_argument("--top", type=int, default=40)
    args = ap.parse_args()

    if args.family == "beatty":
        fam = beatty(args.alpha, args.beta, args.N)
        params = {"family": "beatty", "alpha": args.alpha, "beta": args.beta,
                  "N": args.N, "floor_alpha": math.floor(args.alpha),
                  "ceil_alpha": math.ceil(args.alpha)}
    else:
        fam = piatetski_shapiro(args.c, args.N)
        params = {"family": "ps", "c": args.c, "N": args.N}

    fam = [m for m in fam if m >= 2]
    if not fam:
        print(json.dumps({"error": "empty family"}))
        return
    limit = fam[-1]
    primes = sieve_primes(limit)
    fam_primes = [m for m in fam if primes[m]]

    consec = Counter()
    for i in range(1, len(fam_primes)):
        d = fam_primes[i] - fam_primes[i - 1]
        if d % 2 == 0 and d <= args.window:
            consec[d] += 1

    windowed = Counter()
    for i in range(len(fam_primes)):
        j = i + 1
        while j < len(fam_primes) and fam_primes[j] - fam_primes[i] <= args.window:
            d = fam_primes[j] - fam_primes[i]
            if d % 2 == 0:
                windowed[d] += 1
            j += 1

    out = {
        "params": params,
        "num_family_terms": len(fam),
        "num_family_primes": len(fam_primes),
        "relative_prime_density": (len(fam_primes) / len(fam)) if fam else None,
        "first_family_terms": fam[:20],
        "first_family_primes": fam_primes[:20],
        "top_consecutive_even_diffs": consec.most_common(args.top),
        "top_windowed_even_diffs": windowed.most_common(args.top),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
