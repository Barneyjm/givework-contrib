# Sym^n Sato-Tate moment inversion (E = 11a1)

Recover the lowest nontrivial-zero height gamma_1 of L(Sym^n E, s), n=1..6, by inverting the
effective-Sato-Tate explicit formula from the oscillation of the Chebyshev moments

    M_n(X) = (1/pi(X)) * sum_{p<=X, good} U_n(cos theta_p),   cos theta_p = a_p / (2 sqrt p),
    U_n(cos t) = sin((n+1) t) / sin t   (character of Sym^n of SU(2)).

## Model (get this right or the fit is meaningless)
With t = log X, the explicit formula (after removing the prime-sum log-weight and dividing by
pi(X) ~ X/log X) gives

    M_n(t) ~ sum_j A_j * e^{(beta_j - 1) t} * cos(gamma_j t + phi_j) + lower-order tail,   A_j ~ 1/|rho_j|.

Under GRH beta_j = 1/2 for all zeros, so e^{-t/2} is a COMMON envelope and does not encode a single
zero's real part; the recoverable quantity is the FREQUENCY gamma_j. Set g_n(t) = e^{t/2} M_n(t) ~
sum_j A_j cos(gamma_j t + phi_j): a multi-frequency fit. gamma_1(n) = lowest significant peak.

## Curve
11a1: y^2 + y = x^3 - x^2 - 10x - 20; PARI ellinit [0,-1,1,-10,-20]; non-CM; N=11; split
multiplicative reduction at 11 (skip p=11 in the good-prime sum).

## Files
- conductor.py  : analytic conductor C_n and mean-spacing scale 2*pi/log C_n (sanity anchor).
- synthetic.py  : planted-zero signal; VALIDATE inversion here FIRST.
- moments.py    : chunkable moment computation over a prime slice [p_lo, p_hi).
- merge.py      : accumulate chunk partials -> cumulative M_n(X).
- fit.py        : periodogram + NLS multi-frequency fit, bootstrap error bars, GRH envelope probe.

## Workflow
1. python conductor.py                      # print scale anchor for n=1..6
2. python synthetic.py --out synth.npz      # build planted signal
3. python fit.py --input synth.npz          # confirm recovery + spurious-peak rejection
4. python moments.py --plo 2 --phi 100000000 --tmax <log phi> --nbins 4000 --out chunk_000.npz
   (fan out many slices; on donated CPU push --phi to 1e9)
5. python merge.py chunk_*.npz --out moments.npz
6. python fit.py --input moments.npz --lmfdb-n1 6.36   # fill gamma_1(n) table

## Sanity checks
- Synthetic recovery of planted gamma_1 before touching real data.
- n=1: compare gamma_1 to LMFDB lowest zero of L(11.a) (~6.36; verify exact digits).
- Scale: gamma_1(n) must sit at the ORDER of 2*pi/log C_n from conductor.py (low conductor => the
  first zero is several mean-spacings up); orders-of-magnitude off => normalization bug.
- gamma_1(n) should trend DOWN with n (11^n raises zero density).

NOT YET EXECUTED. Numeric heights are produced by running the above, not asserted here.
