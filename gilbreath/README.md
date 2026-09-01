# Gilbreath even-d obstruction hunter

Exact-integer search over the prime Gilbreath (Proth) absolute-difference triangle, targeting the
even-d>=4 obstruction that Chase-Hunter-Tao (arXiv 2607.08712) can only rule out under an
unproven joint-independence assumption.

## Triangle
Row 0 = primes 2,3,5,7,...; `T[k][i] = |T[k-1][i+1] - T[k-1][i]|`. Gilbreath: `T[k][0]=1` for k>=1.

## Key facts the tool exploits
- **Locality**: `T[k][i]` depends only on primes `p_{i+1..i+k+1}`, so a column strip `[start,start+cols)`
  is computable from a local base and distinct strips are independent -> parallel chunks.
- **{0,d} closure**: `{0,d}` is closed under absolute differencing, so a run of entries all in `{0,d}`
  (a "block") self-perpetuates. d=2 = protective walls; even d>=4 = the danger regime; odd d is killed
  by an elementary parity argument.

## Build & smoke test
```
cc -O2 -o gilbreath_strip gilbreath_strip.c -lm
./gilbreath_strip 0 2000 700 5 1 > out.txt
```
Expected in `out.txt`: every `#CSV` line has `leadok=1`; the `#ROW635` line is `1` then only `0`/`2`;
the final `#JSON` has `lead_fail_count:0` and `recompute_ok:1`. Program exits nonzero if any sanity
check fails.

## Statistics recorded per row k
- leading entry (Gilbreath check when start=0)
- `Z(k)` max run of consecutive 0s
- `B_d(k)` max run of consecutive entries in `{0,d}` for every even d (walls d=2 vs rare d>=4)
- log of d>=4 blocks `(k,len,d)`; `{0,2}` wall balance (running |#0-#2|, flagged if linear).

## Sub-conjecture under test
`B_d(k) <= c_d * log2(k)` for every even d>=4 (blocks only logarithmically long, exponentially below
the CHT danger threshold `exp((log N)^{1/10})*k`). `plot_stats.py` overlays B_d(k) on both thresholds
and on `log2 k`.

## Parallel search
Run strip `start=0` deep for the leading/wall behaviour; run survey strips at increasing `start`
offsets (all independent) to accumulate d>=4 block statistics and test spatial anti-correlation and
large-gap seeding.
