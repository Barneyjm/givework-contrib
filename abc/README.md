# LLL smooth-neighbor abc sieve

Attack on the structured 'smooth perfect-power' slice of high-quality abc
triples, aimed explicitly beyond the exhaustive brute-force frontier c=1e18.

## Files
- `abc_smooth_sieve.py` — the sieve + exact verifier.
- `plot_frontier.py` — max-q vs log10(c) frontier plot from a results CSV.

## Quick start
```
python abc_smooth_sieve.py --demo
```
Smoke test. Must print (hand-verified):
```
2 + 3^10*109 = 23^5: c=6436343 rad=15042 q=1.62991
1 + 2*3^7 = 5^4*7: c=4375 rad=210 q=1.56790
```

## Rediscovery (validate the method against the known list)
```
python abc_smooth_sieve.py --validate --qmin 1.5 --cmax 1e12 > small.csv
```
Exact enumeration of the smooth slice; should recover the published q>=1.5
triples with c<1e12.

## Frontier search (the real prize; needs fpylll)
```
ppython abc_smooth_sieve.py --frontier --min-c 1e18 --qmin 1.4 \
    --cmax 1e30 --window 1e9 > frontier.csv
python plot_frontier.py frontier.csv frontier.png
```
CVP on the scaled log-prime lattice seeds P-smooth neighbors of each smooth
perfect power; every candidate is verified exactly with two independent
factorizations before it is emitted. Only c>1e18 or new power-shapes count.

## Method
1. Prime basis P = first N primes; smoothness bound y (implicit via P).
2. Generate P-smooth perfect powers m^k.
3. Find y-smooth neighbors: exact enumeration (small c) or LLL/CVP (frontier).
4. Exact bignum verify: a+b=c, gcd(a,b)=1, rad and q recomputed with
   sympy.factorint AND an independent Miller-Rabin/Pollard-rho factorizer;
   both must agree.
5. Frey dual-check (disc/conductor anomaly) is documented but not yet coded.

## Caveats
- Author could not execute this code; the two demo triples are hand-verified,
  the arithmetic helpers are standard, but the pipeline is untested end-to-end.
- Goal (b) — a genuine c>1e18, q>1.4 triple — is an open search with low
  per-slice hit probability; run it as many small pinned sandbox chunks.
