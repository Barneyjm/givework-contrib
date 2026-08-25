"""Build the prime dataset: exact f(p) and D(p) up to --exact-cap; features for all.

Usage:
  python3 build_dataset.py --exact-cap 1000000 --out data.csv [--dcap 10000000]

With --dcap > --exact-cap, primes in (exact-cap, dcap] get D(p) only (cheap label)
and f_p is left blank. Chunk this by passing --lo/--hi to run slices in a sandbox.
"""
import argparse
import csv
from sympy import primerange
from count_solutions import count_f
from features import features


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=int, default=2)
    ap.add_argument("--hi", type=int, required=True)
    ap.add_argument("--exact-cap", type=int, default=10**6)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = []
    header = None
    for p in primerange(args.lo, args.hi + 1):
        feat = features(p)
        if p <= args.exact_cap:
            fp, Dp = count_f(p, want_D=True)
        else:
            # cheap label: D via bounded search only (still exact D here via count_f is O(p);
            # replace with a Type I/II bounded searcher for the 10^7 tier if needed)
            fp, Dp = None, count_f(p, want_D=True)[1]
        feat["f_p"] = fp
        feat["D_p"] = Dp
        if header is None:
            header = list(feat.keys())
        rows.append(feat)

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
