# ESC covering-identity synthesizer

Disproving/attacking the Erdos-Straus conjecture's residual difficulty by *synthesizing*
Mordell-style covering identities with an SMT solver instead of by hand.

## Background
It suffices to prove ESC (4/n = 1/x+1/y+1/z) for primes p. Mordell's rational-function
identities cover every prime except the six hard square classes mod 840:

    p == 1, 121, 169, 289, 361, 529 (mod 840)

which are {1,11,13,17,19,23}^2 mod 840 (squares of the residues coprime to
840 = 8*3*5*7). For these, a solution forces a Legendre non-residue
(-u_i/u_j | p) = -1 (Bright-Loughran Cor. 1.3; Yamamoto; Elsholtz-Tao) that no fixed
congruence on p can pin -- so no finite *known* family covers them. Refining to modulus
840*k, or letting a parameter be a divisor of a quadratic in p, resolves many
sub-progressions; this tool searches that space automatically.

## What it does
For a slice (a mod 840*k, budget B, degree, denominator D) it encodes:

* **exact identity** 4*X*Y*Z == p*(X*Y+Y*Z+Z*X) with all coefficients of p zero;
* **integrality** numerator(a+m*t) == 0 (mod D) over one period;
* **positivity** structurally (each linear factor c*p+e has c>0, c*a+e>0);

solves with Z3, then **re-verifies the hit exactly in sympy** (the real certificate),
brute-checks the first ~1e4 primes, checks the Legendre condition, and prints the added
natural density.

## Run
    pip install z3-solver sympy
    python3 esc_identity_synth.py --a 1 --k 4 --B 10 --deg 2

`--a` must lie in a hard class mod 840. Increase `--k` (finer modulus), `--B` (budget),
or `--deg` (factor count) to widen the search. UNSAT on a slice with maxed bounds is
itself a result: a bounded-complexity non-existence fact for that residue.

## Caveat
The author of this contribution could not execute the program. A reported identity is
correct iff the sympy exact re-verification (`exact identity: OK`) passes at run time;
do not trust a Z3 model that fails that check (the code rejects it).
