# Consecutive-gap invariant hunt (Polignac / Brent-Wolf)

Two pieces:

1. `c/segmented_gap_sieve.c` — segmented odd-only Eratosthenes sieve to `N`
   (default 1e10). Tracks **consecutive** prime gaps `p_{k+1}-p_k` and stores
   the cumulative count `C_d(x)` for even `d <= MAXD` at `NCHK` log-spaced
   checkpoints. Emits `x,d,count` CSV; prints the twin (gap-2) total to stderr.

   ```sh
   cc -O3 -o gapsieve c/segmented_gap_sieve.c -lm
   ./gapsieve 1000000000  > chk_1e9.csv   # stderr must say twin total = 3424506
   ./gapsieve 10000000000 > chk_1e10.csv  # stderr must say twin total = 27412679
   ```

2. `python/analyze_gaps.py` — reads that CSV and computes the correctly
   **normalized** `R_d(x)`.

   ```sh
   python3 python/analyze_gaps.py chk_1e10.csv > report.txt
   ```

## Why the normalization matters (soundness)

The Hardy-Littlewood singular series `S(d) = 2 C_2 * prod_{p|d,p>2} (p-1)/(p-2)`
predicts counts of prime **pairs** at distance `d` (p and p+d both prime, no
condition on the interior). That is **not** the count of **consecutive** gaps.
For `d >> log x` almost every such pair has a prime strictly inside, so the pair
formula massively over-counts consecutive gaps. This is a KNOWN, non-anomalous
effect. The analyzer models it with a Brent-Wolf consecutive prediction and then
**empirically calibrates** a per-checkpoint baseline from a basket of generic
even `d` so calibrated `R_d ~ 1`. The null hypothesis is *"R_d stays near its
calibrated baseline"*, and an anomaly is *"R_d trends toward 0 beyond the
bootstrapped fluctuation band of comparable d"* — a candidate for a disjoint
recount, **never** a disproof of an infinitely-often statement.

## Validation gates (must pass before trusting any output)

- twin(gap 2) below 1e9  == 3,424,506
- twin(gap 2) below 1e10 == 27,412,679
- `R_2(x) ~ 1` across all checkpoints (pair == consecutive for `d=2`).

## Parallel execution note

Consecutive-gap counting is sequential (each range needs the prime just below
its start). The correct first run is one process over `[0, 1e10]`. Per-slice
fanout requires preceding-prime seeding per chunk and is a separate phase.
