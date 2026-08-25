#!/usr/bin/env sage
r"""
curve_st_moments.sage  --  empirical Sato-Tate moment pipeline for genus-3 curves over Q.

Given a genus-3 curve C/Q (hyperelliptic y^2 = f(x), deg f in {7,8}), this computes, over all
good primes p <= N, the normalized linear L-polynomial coefficient
        a1(p) = trace(Frob_p) / sqrt(p)   in  [-6, 6]
and accumulates the empirical moments  m_k = mean_p a1(p)^k  for k = 1..10, plus a histogram.
Comparing the rounded empirical moments to a target group's EXACT integer signature
(M_k = mult. of the trivial rep in the k-th tensor power of the standard 6-dim rep) identifies
the Sato-Tate group: because the M_k are exact integers, agreement across ~8 moments over
>=1e5 primes is decisive (FKS, arXiv:2106.13759; Sutherland's moment-identification method).

Point counting: hyperelliptic curves use Sage's frobenius_polynomial() (Kedlaya / hypellfrob).
For serious runs (N ~ 2^26) swap in smalljac / Harvey-Sutherland hgm (hyperelliptic) or Costa's
controlledreduction (smooth plane quartics); this script is the reference / small-N cross-check.

USAGE (inside sage):
    load(\"curve_st_moments.sage\")
    R.<x> = QQ[]
    res = st_moments(x^8 + x^4 + 1, N=2^18)
    print_report(res, target_signature=USp6_PARTIAL)

Validate on an FKS curve realizing a known maximal group before trusting any new hit.
"""

def _good_frobenius_trace(f, p):
    r"""trace(Frob_p) for y^2=f(x) at a good odd prime p, else None."""
    if p == 2:
        return None
    Fp = GF(p)
    fp = f.change_ring(Fp)
    if fp.degree() < f.degree():        # leading coeff vanished mod p -> bad reduction of model
        return None
    if gcd(fp, fp.derivative()).degree() > 0:   # not squarefree -> singular reduction
        return None
    try:
        H = HyperellipticCurve(fp)
        L = H.frobenius_polynomial()    # char poly of Frobenius, degree 2g = 6, monic
    except Exception:
        return None
    if L.degree() != 6:
        return None
    coeffs = L.list()                   # [c0,...,c6], c6 = 1
    return Integer(-coeffs[5])          # sum of roots = -(coeff of T^5)


def st_moments(f, N=2**18, kmax=10, verbose=True):
    r"""Empirical Sato-Tate moments of y^2=f(x) over good primes p<=N."""
    from sage.all import prime_range, RR
    disc = f.discriminant()
    disc_bad = set(disc.numerator().prime_factors()) if disc != 0 else set()
    moments = [RR(0) for _ in range(kmax + 1)]
    hist = {}
    n_used = 0
    for p in prime_range(3, N + 1):
        if p in disc_bad:
            continue
        tr = _good_frobenius_trace(f, p)
        if tr is None:
            continue
        a1 = RR(tr) / RR(p).sqrt()      # normalized linear coefficient in [-6,6]
        n_used += 1
        pw = RR(1)
        for k in range(kmax + 1):
            moments[k] += pw
            pw *= a1
        b = int(floor(a1 / 0.25))
        hist[b] = hist.get(b, 0) + 1
    if n_used == 0:
        raise RuntimeError(\"no good primes counted; check the model / range\")
    moments = [m / n_used for m in moments]
    if verbose:
        print(\"primes used: %d  (N=%d)\" % (n_used, N))
    return {\"f\": f, \"N\": N, \"n_primes\": n_used, \"moments\": moments, \"hist\": hist}


def print_report(res, target_signature=None):
    r"""Print empirical moments next to an optional exact integer target signature."""
    m = res[\"moments\"]
    print(\"k :   empirical      rounded    target\")
    for k in range(len(m)):
        emp = float(m[k]); rnd = round(emp)
        tgt = \"\" if target_signature is None else str(target_signature.get(k, \"?\"))
        flag = \"\"
        if target_signature is not None and k in target_signature:
            flag = \"  <-- MATCH\" if abs(emp - target_signature[k]) < 0.15 else \"  (off)\"
        print(\"%2d: %12.5f   %8d    %6s%s\" % (k, emp, rnd, tgt, flag))
    print(\"\\na1 histogram (0.25-wide bins):\")
    hist = res[\"hist\"]
    if hist:
        mx = max(hist.values())
        for b in range(-24, 25):
            c = hist.get(b, 0)
            print(\"%+5.2f | %s\" % (b * 0.25, \"*\" * int(60 * c / mx)))


# USp(6) baseline: odd moments 0; M0=1,M2=1,M4=3,M6=15 (M8<105 needs GAP/Sage Brauer correction).
USp6_PARTIAL = {0: 1, 1: 0, 2: 1, 3: 0, 4: 3, 5: 0, 6: 15}

if __name__ == \"__main__\":
    R = PolynomialRing(QQ, \"x\"); x = R.gen()
    res = st_moments(x**7 - x, N=2**16)
    print_report(res, target_signature=USp6_PARTIAL)
