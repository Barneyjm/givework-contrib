#!/usr/bin/env python3
"""Render max-q vs log10(c) frontier from a results CSV produced by
abc_smooth_sieve.py (columns: q,c,a,b,rad,shape,above_1e18).

Usage: python plot_frontier.py results.csv frontier.png

Bins triples by log10(c), plots the running max q, and marks the exhaustive
brute-force frontier at c=1e18. Points with c>1e18 are highlighted as the only
region where a NEW record can live.
"""
import csv, sys, math

def main():
    if len(sys.argv) < 3:
        print("usage: plot_frontier.py results.csv out.png"); sys.exit(1)
    xs, ys, above = [], [], []
    with open(sys.argv[1]) as fh:
        for row in csv.DictReader(fh):
            c = int(row["c"]); q = float(row["q"])
            xs.append(math.log10(c)); ys.append(q)
            above.append(row["above_1e18"] == "1")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    lo = [(x, y) for x, y, a in zip(xs, ys, above) if not a]
    hi = [(x, y) for x, y, a in zip(xs, ys, above) if a]
    if lo:
        ax.scatter(*zip(*lo), s=14, label="c < 1e18 (known region)")
    if hi:
        ax.scatter(*zip(*hi), s=28, marker="^",
                   label="c > 1e18 (frontier / candidate records)")
    ax.axvline(18, linestyle="--", label="brute-force frontier c=1e18")
    ax.axhline(1.4, linestyle=":", label="q=1.4 threshold")
    ax.set_xlabel("log10(c)"); ax.set_ylabel("quality q = ln c / ln rad(abc)")
    ax.set_title("abc smooth-perfect-power frontier: max q vs magnitude")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(sys.argv[2], dpi=140)
    print("wrote", sys.argv[2])

if __name__ == "__main__":
    main()
