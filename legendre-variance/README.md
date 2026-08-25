# Legendre-interval prime counts vs the short-interval variance law

Tests whether anchoring a short interval at a perfect square perturbs the count of
primes in `(n^2, (n+1)^2)` — a window of exactly `2n` consecutive integers.

## Analytical anchor (why mean is expected null)
For every prime `p <= 2n` the `2n` consecutive offsets cover residues mod `p`
uniformly, so the square-specific singular series collapses to `prod (1-1/p)`,
identical to any interval of the same width. No first-order small-prime mean bias.
The tempting "forced-composite deficit" is illusory: `~4*sqrt(n)` integers in the
interval have a near-central factorization, but a generic width-`2n` interval at
height `n^2` carries the same `~4*sqrt(n)` on average.

## The crux prediction (variance)
From Montgomery–Soundararajan, `Var(psi(x+H)-psi(x)) ~ H log(X/H)`, giving for the
unweighted count `Var(C) ~ H log(x/H)/(log x)^2`, `E(C) ~ H/log x`, hence

    Var(R) = Var(C)/E(C) ~ log(x/H)/log x.

With `H = 2n+1 ~ 2*sqrt(x)`, `x = n^2`:

    Var(R(n)) -> 1/2 - ln2/(2 ln n)   (approaches 1/2 from below).

Primes here are under-dispersed vs Poisson (`Var/E ~ 1/2`). The open, measurable
question: does square-anchoring split `Var(R)` from the random-control value at
second order? A real effect must survive range-doubling (not shrink like
`1/sqrt(range)`).

## Build & run
```
cc -O3 -o legendre_variance legendre_variance.c -lm
./legendre_variance 2 100000 4 12345 > out.csv     # per-n CSV + sanity comments
./legendre_variance 2 100000 4 12345 --check       # independent pi cross-check
python3 analyze.py out.csv                          # tests (2),(3),(4) + sanity
```

## Chunked execution (large n)
Each chunk is independent: `./legendre_variance n_lo n_hi 4 <seed>` sieves
`[n_lo^2, (n_hi+1)^2]`. Slice `n` geometrically so each chunk sieves ~`2e10`
integers, concatenate CSVs, then run `analyze.py` on all of them.
