# Non-backtracking / Ihara-zeta reconstructibility census

Tests, over all simple graphs on `n <= 9` vertices (nauty `geng`), a menu of
walk/zeta invariants for **deck-reconstructibility** and **separating power vs
the characteristic polynomial** (does it beat cospectrality?).

## Headline result (proved, no census needed)

The **truncated non-backtracking closed-walk spectrum** `{N_1, ..., N_{n-1}}`
with `N_L = tr(B^L)` (`B` = Hashimoto edge matrix) is:

1. **Provably deck-reconstructible.** A closed walk of length `L` visits at most
   `L` vertices, so for `L <= n-1` it spans `< n` vertices; `N_L` is therefore a
   fixed linear combination of counts of *proper* induced subgraphs, which are
   reconstructible by **Kelly's lemma**.
2. **Strictly finer than the characteristic polynomial.** The smallest
   cospectral pair `C4 u K1` and the star `K_{1,4}` share char. poly
   `u^5 - 4u^3`, but `N_4 = 2` for `C4 u K1` (the 4-cycle, two orientations) and
   `N_4 = 0` for the tree `K_{1,4}`. Since `4 = n-1`, the split is inside the
   reconstructible window. Run `python3 verify_pair.py`.

## Important caveat the census cannot escape

The Reconstruction Conjecture is verified for all graphs on `<= 11` vertices, so
for `n <= 9` **every deck class is a singleton**. The "invariant constant within
each hypomorphy class" test is therefore *vacuously true for every invariant*,
including the full Ihara/Bartholdi zeta -- it cannot falsify full-zeta
reconstructibility. The census's informative output is the **refinement counts**
and the **enumerated cospectral pairs each invariant splits**; the guaranteed
reconstructibility result is the truncated-walk baseline above.

## Usage

```
python3 zeta_census.py --selfcheck        # verify the pair + zeta cross-check
python3 zeta_census.py --nmax 9           # full census (needs geng, labelg)
```
Deps: `numpy`, `sympy`, `networkx`, and nauty's `geng`+`labelg` on `PATH`.

## Sanity check

Each zeta is computed two independent ways and confirmed to satisfy
`det(I - uB) = (1-u^2)^(m-n) * det(I - uA + u^2 (D - I))` on random small graphs
before the census is trusted.
