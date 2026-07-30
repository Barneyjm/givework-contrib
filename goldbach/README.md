# Goldbach Sweep Verifier

Verifies that every even integer in `[start, end]` is the sum of two primes
(Goldbach's conjecture), and records the minimal Goldbach partition prime per decade.

## Usage

```
python goldbach_sweep.py <start> <end>
```

Defaults: `start=4`, `end=10000000`.

## Output

JSON to stdout:

| Field | Type | Meaning |
|---|---|---|
| `range_start` | int | First even integer swept |
| `range_end` | int | Last even integer swept |
| `verified_count` | int | Even integers with a Goldbach partition found |
| `failed_count` | int | Counterexamples (expected 0) |
| `failed` | list[int] | Counterexample values |
| `decade_min_primes` | list[record] | Per-decade summary (see below) |

Each `decade_min_primes` record:
```json
{"decade": 10, "representative_n": 12, "min_p": 5}
```
`min_p` is the minimum, across all even n in that decade, of the smallest prime
in any Goldbach partition of n.

## Reproducing the full sweep

```bash
python goldbach_sweep.py 4 10000000 > results.json
```

Expected output stats (from prior verification literature):
- `verified_count`: 4,999,999 (all even integers in [4, 10^7])
- `failed_count`: 0

## Chunk execution

For parallel execution, split the range and merge results:

```bash
python goldbach_sweep.py 4       2000000  > chunk1.json
python goldbach_sweep.py 2000002 4000000  > chunk2.json
python goldbach_sweep.py 4000002 6000000  > chunk3.json
python goldbach_sweep.py 6000002 8000000  > chunk4.json
python goldbach_sweep.py 8000002 10000000 > chunk5.json
```

Merge `verified_count` and `failed` across chunks; merge `decade_min_primes`
by keeping the record with the smaller `min_p` for shared decades.
