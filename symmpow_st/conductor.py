"""Analytic-conductor scale anchor for L(Sym^n E, s), E of conductor N with multiplicative
reduction at the prime(s) dividing N. Prints log C_n and the mean-spacing scale 2*pi/log C_n.

Model: finite conductor N_n = prod_{p|N} p^{n} (Sym^n of special rep sp(2) is sp(n+1), exponent n).
Archimedean: Hodge pairs (n-k,k) -> Gamma_C(s + (n-2k)/2), k=0..floor((n-1)/2); plus a Gamma_R for
n even. Gamma_C(s+mu) = Gamma_R(s+mu) Gamma_R(s+mu+1). Rough analytic conductor (Iwaniec-Kowalski):
C_n = N_n * prod_j (|1/2 + mu_j| + 3), mu_j the Gamma_R shifts, evaluated at central point.
"""
import math

def gamma_shifts(n):
    """Return the list of Gamma_R shifts mu_j (each Gamma_C contributes mu and mu+1)."""
    shifts = []
    for k in range(0, (n + 1) // 2):          # k = 0 .. floor((n-1)/2)
        mu = (n - 2 * k) / 2.0                 # Gamma_C(s + mu)
        shifts += [mu, mu + 1.0]
    if n % 2 == 0:                             # middle (n/2,n/2) Hodge -> one Gamma_R
        shifts += [0.0]                        # a in {0,1}; choose 0 (parity detail, minor for scale)
    return shifts

def analytic_conductor(n, N=11):
    Nn = float(N) ** n                         # exponent n at each multiplicative prime (here N prime)
    arch = 1.0
    for mu in gamma_shifts(n):
        arch *= (abs(0.5 + mu) + 3.0)
    return Nn * arch, Nn, arch

def main():
    print("n |  log N_n | log arch | log C_n | 2*pi/log C_n  (mean-spacing scale)")
    for n in range(1, 7):
        Cn, Nn, arch = analytic_conductor(n)
        lc = math.log(Cn)
        print("%d | %8.3f | %8.3f | %7.3f | %8.4f"
              % (n, math.log(Nn), math.log(arch), lc, 2 * math.pi / lc))
    print("\nNote: low conductor => first zero sits several mean-spacings up (cf. zeta gamma_1=14.13).")
    print("n=1 LMFDB anchor: lowest zero of L(11.a) ~ 6.36. Expect gamma_1(n) to DECREASE with n.")

if __name__ == '__main__':
    main()
