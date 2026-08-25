"""Exact enumeration of f(n) = number of (x,y,z), x<=y<=z>0, with 4/n = 1/x+1/y+1/z.

Method
------
Smallest denominator x satisfies n/4 < x <= 3n/4.
For fixed x set A0=4x-n, B0=n*x, g=gcd(A0,B0), A=A0/g, B=B0/g (so gcd(A,B)=1).
Then 1/y+1/z = A/B  <=>  (A y - B)(A z - B) = B^2.
With d1 = A y - B (a positive divisor of B^2), y<=z <=> d1 <= B.
y = (d1 + B)/A is an integer  <=>  d1 ≡ -B (mod A).
Lemma (used to check only ONE congruence): since gcd(A,B)=1, whenever
d1 ≡ -B (mod A) the cofactor d2 = B^2/d1 also ≡ -B (mod A), so z is automatically
integral. Proof: d1*d2 = B^2 ≡ 0 (mod A); with d1 ≡ -B, (-B)*d2 ≡ B^2, i.e.
B*(d2+B) ≡ 0 (mod A); gcd(A,B)=1 => A | (d2+B).  QED.
Finally impose y >= x for the ordering x<=y.

Complexity: O(sum over x of d(B^2)); B = n*x/g, factored from n and x.  For n prime
this is fast because factorint(n*x)=factorint(x) with the prime n adjoined.
"""
from math import gcd
try:
    from sympy import factorint
except Exception as e:  # pragma: no cover
    raise SystemExit("needs sympy: pip3 install --user sympy")


def _divisors_le(fac, limit):
    """Yield divisors <= limit of the integer whose factorization is `fac` (dict p->e)."""
    divs = [1]
    for p, e in fac.items():
        new = []
        pe = 1
        powers = []
        for _ in range(e + 1):
            powers.append(pe)
            pe *= p
        for d in divs:
            for w in powers:
                dw = d * w
                if dw <= limit:
                    new.append(dw)
        divs = new
    return divs


def _square_factorization(n_fac):
    return {p: 2 * e for p, e in n_fac.items()}


def count_f(n, want_D=False):
    """Return f(n); if want_D, return (f(n), D(n)) where D(n)=min max-denominator z.

    D(n) is None if f(n)==0.
    """
    total = 0
    Dmin = None
    xmin = n // 4 + 1
    xmax = (3 * n) // 4
    for x in range(xmin, xmax + 1):
        A = 4 * x - n
        B = n * x
        g = gcd(A, B)
        A //= g
        B //= g
        Bfac = factorint(B)
        sq = _square_factorization(Bfac)  # factorization of B^2
        rB = (-B) % A
        for d1 in _divisors_le(sq, B):
            if A == 1 or d1 % A == rB:
                y = (d1 + B) // A
                if y >= x:
                    total += 1
                    if want_D:
                        d2 = (B * B) // d1
                        z = (d2 + B) // A
                        if Dmin is None or z < Dmin:
                            Dmin = z
    return (total, Dmin) if want_D else total


def count_f_bruteforce(n):
    """Independent O(n^2)-ish reference solver for cross-checking small n."""
    total = 0
    xmin = n // 4 + 1
    xmax = (3 * n) // 4
    for x in range(xmin, xmax + 1):
        # 1/y + 1/z = 4/n - 1/x = (4x-n)/(n x); with x<=y<=z:
        num = 4 * x - n
        den = n * x
        if num <= 0:
            continue
        # y ranges: 1/y >= half of A/B  and 1/y < A/B and y>=x
        ymin = max(x, den // num + 1)
        ymax = (2 * den) // num
        for y in range(ymin, ymax + 1):
            # 1/z = num/den - 1/y = (num*y - den)/(den*y)
            zn = num * y - den
            if zn <= 0:
                continue
            zd = den * y
            if zd % zn == 0:
                z = zd // zn
                if z >= y:
                    total += 1
    return total


if __name__ == "__main__":
    # Cross-check fast vs brute force on all n<=400.
    bad = []
    for n in range(2, 401):
        a = count_f(n)
        b = count_f_bruteforce(n)
        if a != b:
            bad.append((n, a, b))
    assert not bad, f"mismatch: {bad[:10]}"
    # Known value from the task statement.
    assert count_f(121) == 24, count_f(121)
    print("OK: fast==brute for n<=400, f(121)=24")
