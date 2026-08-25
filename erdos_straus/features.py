"""Arithmetic feature engineering for a prime p. Pre-registered feature set.

Class numbers h(-p), h(-4p) use PARI/GP (qfbclassno) if available (cypari2 or the
`gp` binary); otherwise those columns are emitted as None so downstream code can drop
them rather than silently fabricating values.
"""
from math import gcd
from sympy import factorint
from sympy.ntheory.residue_ntheory import legendre_symbol, is_quad_residue

SMALL_A = [-1, 2, -2, 3, -3, 5, -5, 7, -7, 13, 17, 21, -21]
SQUARE_CLASSES_840 = {1, 121, 169, 289, 361, 529}


def _classno_via_pari(disc):
    """h(disc) for negative fundamental-ish discriminant via PARI; None if unavailable."""
    try:
        import cypari2
        pari = cypari2.Pari()
        return int(pari.qfbclassno(disc))
    except Exception:
        pass
    try:
        import subprocess
        out = subprocess.run(["gp", "-q"], input=f"print(qfbclassno({disc}))\n",
                             capture_output=True, text=True, timeout=10)
        s = out.stdout.strip()
        return int(s) if s else None
    except Exception:
        return None


def _least_qnr(p):
    a = 2
    while a < p:
        if not is_quad_residue(a, p):
            return a
        a += 1
    return 0


def _v(q, m):
    k = 0
    while m % q == 0:
        m //= q
        k += 1
    return k


def _rep_by_form(a, b, p, bound=None):
    """1 if p = a*u^2 + b*v^2 has a solution, else 0 (small brute search)."""
    import math
    umax = int(math.isqrt(p // a)) + 1
    for u in range(umax + 1):
        rem = p - a * u * u
        if rem < 0:
            break
        if rem % b == 0:
            t = rem // b
            r = int(math.isqrt(t))
            if r * r == t:
                return 1
    return 0


def features(p):
    f = {"p": p}
    for m in (2, 3, 4, 5, 7, 8, 12, 24, 120, 840):
        f[f"p_mod_{m}"] = p % m
    f["square_class_840"] = int((p % 840) in SQUARE_CLASSES_840)
    for a in SMALL_A:
        try:
            f[f"legendre_{a}"] = legendre_symbol(a % p, p) if gcd(a, p) == 1 else 0
        except Exception:
            f[f"legendre_{a}"] = 0
    f["least_qnr"] = _least_qnr(p)
    f["v2_pm1"] = _v(2, p - 1)
    f["v3_pm1"] = _v(3, p - 1)
    f["v2_pp1"] = _v(2, p + 1)
    f["v3_pp1"] = _v(3, p + 1)
    fm = factorint(p - 1)
    fp = factorint(p + 1)
    f["ndiv_pm1"] = 1
    for e in fm.values():
        f["ndiv_pm1"] *= (e + 1)
    f["ndiv_pp1"] = 1
    for e in fp.values():
        f["ndiv_pp1"] *= (e + 1)
    f["lpf_pm1"] = max(fm) if fm else 1
    f["lpf_pp1"] = max(fp) if fp else 1
    for q in (2, 3, 5, 7):
        # does q split in Q(sqrt(-p)): (-p | q)
        try:
            f[f"split_{q}"] = legendre_symbol((-p) % q, q) if q != 2 else int(((-p) % 8) in (1, 7))
        except Exception:
            f[f"split_{q}"] = 0
    f["rep_x2_y2"] = _rep_by_form(1, 1, p)
    f["rep_x2_2y2"] = _rep_by_form(1, 2, p)
    f["rep_x2_3y2"] = _rep_by_form(1, 3, p)
    f["rep_x2_7y2"] = _rep_by_form(1, 7, p)
    f["h_minus_p"] = _classno_via_pari(-p) if p % 4 == 3 else _classno_via_pari(-p)
    f["h_minus_4p"] = _classno_via_pari(-4 * p)
    return f


if __name__ == "__main__":
    import json
    print(json.dumps(features(1009), indent=2, default=str))
