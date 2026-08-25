"""Pre-registered modeling: xgboost + SHAP + permutation importance.

Protocol (fixed BEFORE looking at importances):
  * feature list = every column except p, f_p, D_p, and the binary label
  * TRAIN on p < 5e6, VALIDATE on 5e6 < p < 1e7
  * targets: (a) regression on f_p, (b) regression on log D_p, (c) binary 'hard'
  * thresholds for 'hard' fixed at the 10th percentile of f_p (few solutions)
    and 90th percentile of D_p on the TRAIN split only.
  * report: gain importance, permutation importance on VAL, SHAP mean-abs on VAL,
    and a bootstrap 95% CI for the top feature's validation effect size.
Null-model check: residue-mod-840 + Legendre features MUST rank at the top or the
pipeline is not seeing the known signal and any 'new' feature is untrustworthy.
"""
import argparse
import numpy as np
import pandas as pd

TRAIN_MAX = 5_000_000
VAL_MAX = 10_000_000
EXCLUDE = {"p", "f_p", "D_p", "hard"}


def load(path):
    df = pd.read_csv(path)
    df = df.dropna(subset=["D_p"]).copy()
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--target", choices=["f_p", "logD", "hard"], default="hard")
    args = ap.parse_args()

    import xgboost as xgb
    from sklearn.inspection import permutation_importance
    try:
        import shap
    except Exception:
        shap = None

    df = load(args.data)
    tr = df[df.p < TRAIN_MAX].copy()
    va = df[(df.p >= TRAIN_MAX) & (df.p < VAL_MAX)].copy()

    if args.target == "hard":
        f_thr = tr["f_p"].dropna().quantile(0.10)
        d_thr = tr["D_p"].quantile(0.90)
        for d in (tr, va):
            d["hard"] = (((d["f_p"] <= f_thr) | (d["D_p"] >= d_thr))).astype(int)
        y_tr, y_va = tr["hard"], va["hard"]
        model = xgb.XGBClassifier(n_estimators=400, max_depth=5, learning_rate=0.05,
                                  subsample=0.8, colsample_bytree=0.8, eval_metric="auc")
    elif args.target == "logD":
        y_tr = np.log(tr["D_p"]); y_va = np.log(va["D_p"])
        model = xgb.XGBRegressor(n_estimators=400, max_depth=5, learning_rate=0.05)
    else:
        tr = tr.dropna(subset=["f_p"]); va = va.dropna(subset=["f_p"])
        y_tr, y_va = tr["f_p"], va["f_p"]
        model = xgb.XGBRegressor(n_estimators=400, max_depth=5, learning_rate=0.05)

    feats = [c for c in df.columns if c not in EXCLUDE]
    X_tr, X_va = tr[feats].fillna(-1), va[feats].fillna(-1)
    model.fit(X_tr, y_tr)

    gain = pd.Series(model.feature_importances_, index=feats).sort_values(ascending=False)
    print("=== gain importance (top 20) ===")
    print(gain.head(20))

    perm = permutation_importance(model, X_va, y_va, n_repeats=10, random_state=0)
    perm_s = pd.Series(perm.importances_mean, index=feats).sort_values(ascending=False)
    print("=== permutation importance on VALIDATION (top 20) ===")
    print(perm_s.head(20))

    if shap is not None:
        expl = shap.TreeExplainer(model)
        sv = expl.shap_values(X_va)
        mean_abs = pd.Series(np.abs(sv).mean(axis=0), index=feats).sort_values(ascending=False)
        print("=== SHAP mean|value| on VALIDATION (top 20) ===")
        print(mean_abs.head(20))

    print("\nNULL-MODEL CHECK: confirm p_mod_840 / square_class_840 / legendre_* are near the top.")


if __name__ == "__main__":
    main()
