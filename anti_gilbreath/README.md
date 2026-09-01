# anti_gilbreath

Search anti-Gilbreath (2-then-odds) sequences and test a prime-gap predicate.

`python3 anti_gilbreath.py` runs a self-test on the hand-verified library, a DFS
for deepest-failing prime-like {2,4,6} gap words, and a prime-gap scan.

Key theorems implemented: T1 parity, T2 front recursion, T3 halved-gap reduction
(`reduced_leading`), T4 no-failure-in-{2,4}. Every constructed failure is
re-verified by an independent full triangle build (`first_failure_depth`), and the
two failure detectors (`first_failure_depth` vs `front_fails_via_reduction`) are
cross-checked to agree. Not executed by the author.
