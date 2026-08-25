# Erdős–Straus f(p) hardness-mining pipeline

Mines a hidden arithmetic predictor of the solution count `f(p)` of
`4/n = 1/x + 1/y + 1/z` (x<=y<=z), the Erdős–Straus equation.

## Files
- `count_solutions.py` — exact `f(n)` and `D(n)` (min max-denominator) via the
  divisor identity `(Ay-B)(Az-B)=B^2` with a **single** congruence check, plus an
  independent brute-force verifier. Run `python3 count_solutions.py` for the
  self-test (`fast==brute` on n<=400 and `f(121)=24`).
- `features.py` — pre-registered arithmetic features (residues incl. mod 840,
  Legendre symbols, least QNR, class numbers via PARI, p±1 structure, small-prime
  splitting, binary-quadratic-form representability).
- `build_dataset.py` — builds a CSV over a prime range; chunk with `--lo/--hi`.
- `train_model.py` — xgboost + SHAP + permutation importance under a fixed
  train(`p<5e6`)/validation(`5e6<p<1e7`) split and pre-registered thresholds.

## Protocol (anti p-hacking)
1. Self-test `count_solutions.py`.
2. Build dataset (exact `f,D` for `p<=1e6`; cheap `D` label up to `1e7`).
3. Train; **first** confirm the KNOWN predictors (mod-840 square classes, the
   Legendre/QR conditions) top the importance — the null-model check.
4. Only then treat a high-importance unexpected feature as a candidate invariant;
   validate its effect size + bootstrap CI on the held-out range before conjecturing.

## Dependencies
`pip3 install --user sympy pandas numpy xgboost scikit-learn shap` and optionally
`cypari2` or a `gp` binary for class numbers.
