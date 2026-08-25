# Thin-band Goldbach comet stress-tester

`thin_band_stress.py` probes the numbers most likely to violate the binary
Goldbach conjecture: the low-S(n) 'thinnest band' of the Goldbach comet, where
the Hardy-Littlewood partition count r(n) ~ 2*C2*(n/ln^2 n)*S(n) is near its floor
(S(n)=prod_{p|n,p>2}(p-1)/(p-2), =1 iff n is a power of two). A random even n is
astronomically far above the H-L floor, so we test only:

- powers of two `2^k` (S(n)=1, the floor),
- `n = 2p`, p prime,
- `n = 2^j * p` with 3 not dividing n (single large odd prime factor).

For each candidate it reports the minimal prime `p(n)` (OEIS A020481), the number
of representations with smaller prime `p <= B(n) = K*ln^2 n`, and the ratio to the
H-L prediction. It flags a **near miss** (no partition with `p <= 8*B`) for
re-verification.

## Primality

- Deterministic Miller-Rabin over `{2,3,5,7,11,13,17,19,23,29,31,37}` for
  `n < 3.317e24` (proven deterministic bound).
- Baillie-PSW (strong MR base-2 + strong Lucas, Selfridge parameters) above that.
- `verify_prime()` cross-checks any headline decision with the full 12-base MR AND
  BPSW independently -- use it (plus, for enormous addends, an external ECPP prover)
  before making any anomaly claim.

## Usage

```
python3 thin_band_stress.py pow2 --start 62 --count 200 --K 40
python3 thin_band_stress.py 2p  --start 1000000000000000000 --count 64
python3 thin_band_stress.py 2jp --j 3 --start 1000000000000000000 --count 64
```

Stdout is CSV: `n,S,B,p_min,reps_upto_B,hl_predicted,ratio,near_miss`.
Stderr carries RECORD / NEAR-MISS annotations for the frontier.

## Expected minimal-prime law

Heuristically the typical minimal prime is
`p(n) ~ (ln n * ln ln n) / (2*C2*S(n))`, while the extremal (record) band grows
like `p(n) ~ K*ln^2 n` -- which is what `B(n)` is sized to catch. Cross-check the
fitted law and the size-ranking of minimal primes against arXiv:2510.21870, and
rep counts against OEIS A002375 (with A020481/A020482 for smallest/largest prime).

## Honesty note

The author of this contribution could not execute it (no interpreter in that run).
The primality routines are standard but untested here; run under review before any
headline claim, and re-run every record/near-miss decision under a second
independent implementation.
