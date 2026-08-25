# RST independence heuristic stress-test toolkit

Tests whether the Robert-Stewart-Tenenbaum (2014) refined-abc mean-field
assumption -- that the powerful-part structures of coprime a, b, c=a+b behave
independently -- holds in the bulk but breaks in the high-quality tail.

## Key reductions this toolkit exploits (both exact)
1. For coprime a+b=c the legs a,b,c are **pairwise coprime**, so
   `rad(abc)=rad(a)rad(b)rad(c)` exactly.
2. With `n=P(n)*f(n)` (P = powerful/squarefull part), `g(n)=log(n/rad(n))=log(P/rad P)`
   depends **only on the powerful part**. Total gain `G=g(a)+g(b)+g(c)` and
   `q=log c/(log(abc)-G)`. So RST independence is EXACTLY `I(g(a);g(b);g(c))=0`.

## Run order
```
cc -O2 -o sieve_rad sieve_rad.c -lm
# chunk n<=1e9 (e.g. 1e8 per chunk) and concatenate to rad.bin
for lo in 1 100000001 200000001 ... ; do ./sieve_rad $lo $((lo+100000000)) chunk_$lo.bin ; done
cat chunk_*.bin > rad.bin
python3 model.py rad.bin 1e9      # independence-model frontier + C_model
python3 measure.py rad.bin 1e9    # calibration, MI, tail ratio R(c)
python3 frontier_plot.py out.npz  # overlay plot
```

## Calibration GATE (must pass before trusting any tail claim)
`measure.py` prints the bulk fraction of triples with rad(abc)<c and mean
quality; these must match the model within sampling error. Only then are the
MI and tail-ratio R(c) numbers meaningful.

## What to look for
- MI ~ 0 in bulk, MI > 0 when conditioned on high G -> independence breaks in tail.
- R(c)=observed/independence-null count of q>1.3 spiking on champion-dense c-ranges
  and collapsing to ~1 once perfect-power-driven (q>=1.4) triples are excluded ->
  the 'condensate' mechanism: champions are an algebraic, measure-zero structure
  the mean-field model cannot represent.

## NOT executed
The author shipped this code without running it (no interpreter available).
All calibration/tail/MI numbers must be produced by an actual run.

## Constant caveat
RST frontier form: c < rad(abc) exp(C sqrt(log k/log log k)), k=rad(abc).
C often quoted as 4*sqrt(3); VERIFY against the paper. Only the functional
form sqrt(log k/log log k) is load-bearing here.
