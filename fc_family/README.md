# FC-family certificate toolkit (exact rational arithmetic)

Tools for the Frankl union-closed conjecture: certify that a family `A` on ground set `[n]`
is an **FC-family** (every union-closed `F ⊇ A` has an element in ≥ half its members), using a
rigorous rational weight certificate, and cross-check it by brute force.

## The certificate theorem (sufficiency, self-contained proof)

Ground set `[n]`. For a probability weight `w` (rationals `w_x ≥ 0`, `Σ w_x = 1`) write
`w(B) = Σ_{x∈B} w_x` and `δ_w(B) = 1 − 2 w(B)`. Define

```
D(w) = max over union-closed F with A ⊆ F ⊆ 2^[n] of  Σ_{B∈F} δ_w(B).
```

**Theorem.** If some rational probability weight `w` has `D(w) ≤ 0`, then `A` is an FC-family.

*Proof.* `D(w) ≤ 0` means every union-closed `F ⊇ A` satisfies `Σ_{B∈F} w(B) ≥ |F|/2`. But
`Σ_{B∈F} w(B) = Σ_x w_x · a_x(F) = E_{x∼w}[a_x(F)]` where `a_x(F) = #{B∈F : x∈B}`. A weighted
mean `≥ |F|/2` forces some `x` in the support with `a_x(F) ≥ |F|/2` — an abundant element. ∎

The **converse** (FC ⇒ such `w` exists) and the reduction of `D(w) ≤ 0` to a finite per-subset
LP are due to Poonen, *Union-closed families*, JCTA 1992. This toolkit does not rely on Poonen's
exact per-subset inequality: `D(w)` is computed directly and exactly by the max-extension
oracle in `fc_certify.py`, so any certificate is verifiable on its own.

## Why the oracle is correct

The optimal `F` is `closure(A ∪ G)` for some subset `G` of the *light* sets
`L = {B : δ_w(B) > 0, B ∉ A}`: in any union-closed family a *heavy* join-irreducible member
(`δ_w < 0`, not a union of two other members) can be removed while staying union-closed and
strictly increasing `Σ δ_w`, so heavy members appear only as forced unions of light generators.
Branch-and-bound over `L` with the admissible bound *current value + Σ of positive `δ_w` over
undecided lights* (forced unions only lower the value) computes `D(w)` exactly.

## Files
- `fc_certify.py` — exact `D(w)` oracle and `is_certified_fc(A, w, n)`.
- `fc_bruteforce.py` — independent FC check by enumerating union-closed extensions over `[n]`,
  `[n+1]`, `[n+2]`; must agree with the certificate.
- `fc_search.py` — guess-and-verify search: a float LP proposes `w`, which is rationalized and
  **re-verified exactly**; feasibility is only ever asserted from the exact check.

## Validation gate to run after merge
1. Any `A` with a member of size `≤ 2` is certified FC (find `w` with `D(w) ≤ 0`); cross-check
   with `fc_bruteforce`.
2. Reproduce a Morris 3-set FC-family together with its rational `w`, and print the exact
   per-inequality check via `fc_certify.verify_certificate_report`.
3. A known non-FC single 3-set `A = {{0,1,2}}`: `fc_search` returns no `w` and `fc_bruteforce`
   returns a union-closed extension with **no** abundant element. The two must agree.

## Search program (part 4)
Sweep `n = 4, 5, 6` for **minimal** FC-families (families no proper subfamily of which is FC)
not subsumed by the small catalogue, and — the structural question — decide whether some
minimal FC-family provably requires a member of size `≥ k`. An exhaustive *infeasibility*
result over a well-defined region (e.g. all candidate families on `[6]` with every member of
size `≥ k`) is a valid negative deliverable.

> These scripts were **not executed by the author** (no interpreter was available at authoring
> time). Run them to obtain results; report actual output, never assumed output.
