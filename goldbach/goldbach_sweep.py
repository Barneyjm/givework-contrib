#!/usr/bin/env python3
"""
goldbach_sweep.py - Goldbach conjecture verifier

For each even n in [start, end], finds the minimal prime p such that n - p
is also prime (the smallest-component Goldbach partition). Reports:
  - Per-decade minimum: the smallest 'min_p' seen across all even n in that decade
  - Total verified count and any failures (counterexamples; expected: none)

Usage:
    python goldbach_sweep.py <start> <end>

    start : first even integer to check (default 4)
    end   : last  even integer to check (default 10000000)

Output (JSON to stdout):
    range_start       : int
    range_end         : int
    verified_count    : int  -- even n for which a Goldbach partition was found
    failed_count      : int  -- even n with NO Goldbach partition (counterexamples)
    failed            : list[int]
    decade_min_primes : list[{decade, representative_n, min_p}]
                        one entry per decade, sorted by decade;
                        min_p = minimum across all minimal partition primes in that decade
"""

import sys
import json
import math


def build_sieve(limit: int) -> bytearray:
    """Sieve of Eratosthenes; returns bytearray where entry i is 1 iff i is prime."""
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(math.isqrt(limit)) + 1):
        if sieve[i]:
            # Zero out multiples of i starting at i^2
            sieve[i * i :: i] = bytearray(len(range(i * i, limit + 1, i)))
    return sieve


def sweep_range(start: int, end: int, is_prime: bytearray) -> dict:
    """
    For each even n in [start, end], find the minimal prime p <= n//2
    such that n - p is also prime.

    Decade = floor(n / 10) * 10.  We record, per decade, the entry whose
    min_p is the smallest (i.e. where Goldbach partitions use the tiniest prime).
    """
    # Clamp start to even >= 4
    if start < 4:
        start = 4
    if start % 2 == 1:
        start += 1

    # All primes up to end // 2, in ascending order, for minimal-partition search
    half = end // 2
    small_primes = [p for p in range(2, half + 1) if is_prime[p]]

    failed: list[int] = []
    decade_records: dict[int, dict] = {}  # decade -> best record so far
    verified_count = 0

    for n in range(start, end + 1, 2):
        min_p = None
        # Iterate primes in ascending order; first hit is the minimal partition prime
        for p in small_primes:
            if p > n // 2:
                break
            if is_prime[n - p]:
                min_p = p
                break

        if min_p is None:
            failed.append(n)
        else:
            verified_count += 1
            decade = (n // 10) * 10
            rec = decade_records.get(decade)
            if rec is None or min_p < rec["min_p"]:
                decade_records[decade] = {"decade": decade, "representative_n": n, "min_p": min_p}

    decade_min_primes = sorted(decade_records.values(), key=lambda r: r["decade"])

    return {
        "range_start": start,
        "range_end": end,
        "verified_count": verified_count,
        "failed_count": len(failed),
        "failed": failed,
        "decade_min_primes": decade_min_primes,
    }


def main() -> None:
    start = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    end   = int(sys.argv[2]) if len(sys.argv) > 2 else 10_000_000

    print(f"Building prime sieve up to {end:,}...", file=sys.stderr)
    is_prime = build_sieve(end)
    prime_count = sum(is_prime)
    print(f"Sieve done ({prime_count:,} primes). Sweeping [{start:,}, {end:,}]...",
          file=sys.stderr)

    result = sweep_range(start, end, is_prime)

    print(json.dumps(result, indent=2))

    print(
        f"Sweep complete. Verified: {result['verified_count']:,}, "
        f"Failed: {result['failed_count']:,}, "
        f"Decades recorded: {len(result['decade_min_primes']):,}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
