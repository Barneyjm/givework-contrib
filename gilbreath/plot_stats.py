#!/usr/bin/env python3
"""Plot Z(k) and B_d(k) from gilbreath_strip output against the two CHT danger thresholds.

Usage:  ./gilbreath_strip 0 4000 5000 5 1 > out.txt
        python3 plot_stats.py out.txt N   # N = largest prime value used (for (log N) thresholds)

Thresholds (Chase-Hunter-Tao, arXiv 2607.08712):
  (A) 0-run danger:      ~ (log N)^10
  (B) {0,d}-block danger at depth k: ~ exp((log N)^(1/10)) * k
The sub-conjecture E-d predicts B_d(k)=O(log k) for even d>=4, i.e. it should sit far BELOW (B).
Requires matplotlib; degrades to a text table if unavailable.
"""
import sys, math

def main():
    if len(sys.argv) < 3:
        print("usage: plot_stats.py <out.txt> <N>"); return 1
    path, N = sys.argv[1], float(sys.argv[2])
    logN = math.log(N)
    thrA = logN ** 10
    rows = []
    with open(path) as f:
        for line in f:
            if not line.startswith("#CSV "):
                continue
            body = line[5:].strip()
            if body.startswith("k,"):
                continue
            p = body.split(",")
            if len(p) < 11:
                continue
            k = int(p[0]); Z = int(p[4]); B2 = int(p[5]); B4 = int(p[6]); B6 = int(p[7]); Bge8 = int(p[8])
            rows.append((k, Z, B2, B4, B6, Bge8))
    if not rows:
        print("no #CSV rows found"); return 1
    ks = [r[0] for r in rows]
    thrB = [math.exp(logN ** 0.1) * k for k in ks]
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(9, 9))
        ax[0].plot(ks, [r[1] for r in rows], label="Z(k) max 0-run")
        ax[0].axhline(thrA, ls="--", label="(A) ~(log N)^10")
        ax[0].set_yscale("log"); ax[0].set_xlabel("depth k"); ax[0].legend(); ax[0].set_title("0-run vs threshold A")
        ax[1].plot(ks, [r[2] for r in rows], label="B2 (walls)")
        ax[1].plot(ks, [r[3] for r in rows], label="B4")
        ax[1].plot(ks, [r[4] for r in rows], label="B6")
        ax[1].plot(ks, [r[5] for r in rows], label="B>=8")
        ax[1].plot(ks, thrB, ls="--", label="(B) exp((logN)^.1)*k")
        ax[1].plot(ks, [math.log2(max(k, 2)) for k in ks], ls=":", label="log2 k (Conj E-d)")
        ax[1].set_yscale("log"); ax[1].set_xlabel("depth k"); ax[1].legend(); ax[1].set_title("{0,d}-blocks vs threshold B")
        fig.tight_layout(); fig.savefig("gilbreath_stats.png", dpi=120)
        print("wrote gilbreath_stats.png")
    except Exception as e:
        print("matplotlib unavailable (%s); text summary:" % e)
        print("k\tZ\tB2\tB4\tB6\tBge8\tthrB")
        for (k, Z, B2, B4, B6, Bge8), tb in list(zip(rows, thrB))[::max(1, len(rows)//40)]:
            print("%d\t%d\t%d\t%d\t%d\t%d\t%.3g" % (k, Z, B2, B4, B6, Bge8, tb))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
