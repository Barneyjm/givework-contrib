# Reconstruction-conjecture SAT/CEGAR harness

Recasts the Kelly-Ulam reconstruction conjecture as Boolean satisfiability to hunt for
**shared-deck twins**: non-isomorphic graphs that are hypomorphic (share all cards), or that
share a record number of common cards, inside a *structured* class beyond the brute-force
frontier.

## Frontier (do not redo)
McKay 1997, *Small graphs are reconstructible*, Australas. J. Combin. 15:123-126: every graph
on **n <= 11** vertices is reconstructible. A SAT attack must therefore target **n >= 12** and a
restricted class (prescribed degree sequence, forests/unicyclic, k-regular, bipartite,
bounded-treewidth). Digraphs are excluded (Stockmeyer 1977 gives non-reconstructible families).

## Pipeline
1. `sat_encode.py n [--kregular k] --out hypo` -> `hypo.cnf` + `hypo.map.json`.
   Encodes edge vars for G,H, a card-bijection permutation, the cheap **necessary** conditions
   (|E(G)|=|E(H)|, per-card degree equality) via a sound sequential unary counter, degree-monotone
   **static symmetry breaking** on both graphs, and a non-triviality clause. Graph isomorphism is
   deliberately NOT encoded.
2. `cegar_driver.py hypo.cnf hypo.map.json --solver cadical` runs the **CEGAR** loop: solve,
   read (G,H), check exactly out of solver (networkx VF2 + card matching), accept a genuine
   hypomorphic non-isomorphic pair or add a blocking clause and re-solve. UNSAT => the class is
   reconstructible at that n under the encoded conditions.
3. `verify_pair.py G H` is the **independent, solver-free, exact** verifier every candidate must
   pass: it recomputes both decks, matches cards by exact VF2, counts common cards via maximum
   bipartite matching, and confirms non-isomorphism.
4. `reference_search.py class.g6` runs the classical enumeration (with invariant pruning) over a
   nauty class list -- a correctness canary (trees must yield no hypomorphic pair) and a way to
   find record common-card pairs where enumeration is still feasible.

## Strengthening phase 1 (the research core)
The encoder ships only the degree layer. The `CARD_INVARIANTS` extension point in `sat_encode.py`
is where the stronger reconstructible necessary conditions attach, each channelled through the
permutation exactly like the degree layer: per-card **degree sequence**, per-card **triangle
count**, per-card **closed-walk / spectral moments** tr((A_{G-i})^k). More invariants -> fewer
spurious CEGAR models -> convergence at larger n.

## Symmetry breaking
Static degree-monotone labelling on both G and H (sound: sigma ranges over all permutations).
Upgrade path: lex-leader / nauty-canonical vertex order (Schreier-Sims-derived), and blocking the
full nauty isomorphism class of each spurious model instead of a single labelling.

## Honesty
The author could not execute any of this (no solver, no nauty, no interpreter). Encoder clauses
were hand-checked; the verifier logic is exact. Real UNSAT certificates or SAT counterexamples
require running the merged code on donated CPU.

Requires: python3 + networkx; the driver additionally needs a DIMACS solver (cadical/minisat/
kissat) and, for canonical forms at scale, nauty.
