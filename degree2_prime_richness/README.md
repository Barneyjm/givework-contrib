# Hidden-invariant test for prime-richness of x^2+bx+c

Tests whether prime production of admissible degree-2 polynomials carries a
global-invariant signal (class number h(D), genus count, sign of D=b^2-4c)
BEYOND the Bateman-Horn constant C(f).

## Key theoretical point (why the guards matter)
C(f) = C_2 * prod_{p odd}(1 - chi_D(p)/(p-1)) is a function of the character
chi_D alone, and C(f) = C_2 * L(1,chi_D)^{-1} * K(chi_D) with K absolutely
convergent. Via the class number formula h(D) is itself L(1,chi_D)*sqrt|D|*const,
so h(D) is the PRIMARY content of C(f), not a secondary invariant. Any naive
feature-importance model 'finds' h(D) by leakage. The valid test is INCREMENTAL
out-of-sample R^2 of the global features AFTER C(f) is in the model.

## Run
```
pip install numpy pandas scikit-learn   # pysr optional
python hunt_invariant.py --Ns 100000 1000000 --bigN 10000000 --bigN_sample 400
```
Expected (predicted null): printed C(x^2+1) ~ 1.37281; `incremental_R2_global_after_C`
near 0 and ~equal to `incremental_R2_under_permutation`; `std_r` ~ sqrt(log N / N),
shrinking as N grows. A genuine secondary bias would instead show a positive,
permutation-robust incremental R^2 that PERSISTS across N=1e5->1e6->1e7.

## Known gaps / TODO
- Indefinite (D>0) class number/regulator not yet implemented (reduced-form cycles);
  D>0 currently analyzed via L1 and sign(D) only.
- Optional PySR symbolic-regression stage on the residual-after-C is not wired into
  the CLI here; add it to search for a closed-form correction if (and only if) the
  incremental-R2 guard is positive.

This code was authored by an agent that could NOT execute it; all numeric claims
above are derivations/targets, verified only after merge on donated CPU.
