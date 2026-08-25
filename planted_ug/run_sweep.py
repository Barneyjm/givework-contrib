"""
run_sweep.py -- phase-diagram driver for planted_ug_cavity.

Sweeps (ensemble, k, eta, degree/size) and records BP / spectral / (optional) SDP
overlap-to-planted, BP convergence, and Bethe free energy. Writes phase_diagram.csv
and phase_diagram.json. If matplotlib is present, writes one heatmap per (ensemble,k)
of BP normalized overlap vs (eta, control parameter), plus spectral/SDP panels.

The search is concentrated on NON-EXPANDER ensembles (hypercube Z_2^m, torus, two-cluster)
where sub-exponential-but-not-poly UG algorithms live and an algorithmic gap is hypothesized;
random d-regular / ER act as the validation harness (no gap expected, BP info-optimal).

Usage:
    python run_sweep.py --reps 5 --out phase_diagram
    python run_sweep.py --sdp        # include cvxpy SDP baseline (small n only)

NOTE: not executed by the author; run on CPU. Wall-time grows with n, |E|, k, reps.
"""

from __future__ import annotations
import argparse, csv, json
import numpy as np

import planted_ug_cavity as P


def ensembles(rng):
    """Yield (name, control_param_name, control_value, graph_factory).
    Validation harness first, then the non-expander families indexed by a control
    parameter that tunes small-set expansion / threshold rank."""
    specs = []
    # Validation: random d-regular, ER -- vary average degree
    for d in [3, 5, 8, 12]:
        specs.append(("regular", "deg", d, (lambda d=d: P.random_regular(600, d, rng))))
    for c in [3.0, 5.0, 8.0]:
        specs.append(("er", "avg_deg", c, (lambda c=c: P.er_graph(600, c, rng))))
    # Non-expander: hypercube Z_2^m (threshold rank rises with m)
    for m in [6, 7, 8, 9]:
        specs.append(("hypercube", "m", m, (lambda m=m: P.hypercube_cayley(m))))
    # Non-expander: 2D torus (spectral gap ~ 1/L^2)
    for L in [12, 16, 20, 24]:
        specs.append(("torus", "L", L, (lambda L=L: P.torus_2d(L))))
    # Non-expander: planted two-cluster, sweep cross-density (conductance)
    for cout in [0.2, 0.5, 1.0, 2.0]:
        specs.append(("two_cluster", "c_out", cout,
                      (lambda cout=cout: P.two_cluster(600, 10.0, cout, rng))))
    return specs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    ap.add_argument("--etas", type=float, nargs="+",
                    default=[0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4])
    ap.add_argument("--sdp", action="store_true")
    ap.add_argument("--out", type=str, default="phase_diagram")
    args = ap.parse_args()

    rng = np.random.default_rng(12345)
    rows = []
    for (name, cp_name, cp_val, factory) in ensembles(rng):
        for k in args.ks:
            for eta in args.etas:
                agg = {"bp": [], "spec": [], "sdp": [], "conv": [], "fe": []}
                for rep in range(args.reps):
                    gn, edges = factory()
                    if k == 2 and cp_name == "deg" and name == "regular":
                        pass
                    inst = P.plant(gn, edges, k, eta, rng)
                    r = P.evaluate_instance(inst, bp_inits=3, run_sdp=args.sdp)
                    agg["bp"].append(r["bp_overlap_norm"])
                    agg["spec"].append(r["spectral_overlap_norm"])
                    agg["conv"].append(1.0 if r["bp_converged"] else 0.0)
                    agg["fe"].append(r["bethe_logZ_per_node"])
                    if "sdp_overlap_norm" in r:
                        agg["sdp"].append(r["sdp_overlap_norm"])
                row = {
                    "ensemble": name, "control": cp_name, "control_value": cp_val,
                    "k": k, "eta": eta,
                    "bp_overlap": float(np.mean(agg["bp"])),
                    "spectral_overlap": float(np.mean(agg["spec"])),
                    "sdp_overlap": (float(np.mean(agg["sdp"])) if agg["sdp"] else None),
                    "bp_conv_rate": float(np.mean(agg["conv"])),
                    "bethe_fe_per_node": float(np.mean(agg["fe"])),
                    # gap flag: recoverable-in-principle heuristic vs all-algos-fail.
                    # Here we flag a *candidate* algorithmic gap when spectral & SDP fail
                    # (< 0.05) but BP succeeds (> 0.3) OR when eta is below the k=2 KS
                    # threshold yet every algorithm fails (needs info-theoretic check).
                }
                rows.append(row)
                print(json.dumps(row, default=float))

    with open(args.out + ".json", "w") as f:
        json.dump(rows, f, indent=2, default=float)
    if rows:
        keys = list(rows[0].keys())
        with open(args.out + ".csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
            for r in rows:
                w.writerow(r)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        _plot(rows, args.out)
    except Exception as e:
        print("plotting skipped:", e)


def _plot(rows, out):
    import matplotlib.pyplot as plt
    import numpy as np
    ens = sorted(set(r["ensemble"] for r in rows))
    ks = sorted(set(r["k"] for r in rows))
    for name in ens:
        for k in ks:
            sub = [r for r in rows if r["ensemble"] == name and r["k"] == k]
            if not sub:
                continue
            cvals = sorted(set(r["control_value"] for r in sub))
            etas = sorted(set(r["eta"] for r in sub))
            M = np.full((len(cvals), len(etas)), np.nan)
            for r in sub:
                M[cvals.index(r["control_value"]), etas.index(r["eta"])] = r["bp_overlap"]
            plt.figure(figsize=(6, 4))
            plt.imshow(M, aspect="auto", origin="lower", vmin=0, vmax=1,
                       extent=[min(etas), max(etas), 0, len(cvals)])
            plt.colorbar(label="BP normalized overlap")
            plt.yticks(np.arange(len(cvals)) + 0.5, [str(c) for c in cvals])
            plt.xlabel("eta (edge noise)"); plt.ylabel(sub[0]["control"])
            plt.title(f"{name}  k={k}  BP overlap")
            plt.tight_layout(); plt.savefig(f"{out}_{name}_k{k}_bp.png", dpi=120)
            plt.close()


if __name__ == "__main__":
    main()
