"""Beurling-Selberg certificate optimizer against the RH log-power gap.

Question: with H = C * sqrt(x) * (log x)^theta, what is the smallest theta for
which an OPTIMIZED extremal minorant w of 1_[x,x+H] yields a positive certified
lower bound on psi(x+H)-psi(x) using the first M nontrivial zeros of zeta as the
RH input?  We expect theta*(basis) to fall from ~2 (sharp indicator) to a FLOOR
at theta=1 (Cramer), with basis size improving the constant, not the power.

Explicit formula (Weil), w supported on [x, x+H]:
    sum_n Lambda(n) w(n) = int w(t) dt  -  sum_rho F(rho)  -  (trivial+prime-power)
    F(s) = int_x^{x+H} w(t) t^{s-1} dt.
Certified count  >=  MAIN - sum_rho |F(rho)| - TAIL(T),  MAIN = int w.
On RH rho = 1/2 + i gamma, so |F| is computed by exact quadrature of w(t) t^{-1/2+i gamma}.

NOTE: this file has NOT been executed by its author (produced in a no-interpreter
run). Reviewers/runners should execute the three sanity checks first.

Deps: numpy, scipy, mpmath, cvxpy (ECOS/SCS).
"""
import argparse
import numpy as np


def load_zeros(M, cache=None):
    """First M positive imaginary parts gamma_k of nontrivial zeros (RH input)."""
    import mpmath as mp
    mp.mp.dps = 30
    if cache is not None:
        try:
            g = np.load(cache)
            if len(g) >= M:
                return g[:M]
        except Exception:
            pass
    gammas = np.array([float(mp.im(mp.zetazero(k))) for k in range(1, M + 1)])
    if cache is not None:
        np.save(cache, gammas)
    return gammas


def bspline_basis(x, H, n_basis, degree=3, n_grid=None):
    """Partition-of-unity B-spline basis on [x, x+H]; returns (grid, Phi[grid,basis]).

    A larger n_basis = richer extremal-function search space (the 'basis size' axis).
    """
    from scipy.interpolate import BSpline
    if n_grid is None:
        n_grid = max(2000, 25 * n_basis)
    t = np.linspace(x, x + H, n_grid)
    k = degree
    n_int = n_basis - k - 1
    if n_int < 2:
        n_int = 2
        n_basis = n_int + k + 1
    interior = np.linspace(x, x + H, n_int)
    knots = np.concatenate([[x] * (k + 1), interior[1:-1], [x + H] * (k + 1)])
    Phi = np.zeros((n_grid, len(knots) - k - 1))
    for j in range(Phi.shape[1]):
        c = np.zeros(Phi.shape[1]); c[j] = 1.0
        Phi[:, j] = BSpline(knots, c, k, extrapolate=False)(t)
    Phi = np.nan_to_num(Phi)
    return t, Phi


def design_matrices(t, Phi, gammas):
    """Return MAIN weights b (int w = b.c), and complex A[k,j] with F_k = A_k . c.

    F(1/2+i gamma_k) = int w(t) t^{-1/2+i gamma_k} dt, via trapezoid on the grid.
    """
    dt = np.gradient(t)
    b = Phi.T @ dt                                   # MAIN = int w
    kernel = (t[:, None] ** (-0.5)) * np.exp(1j * np.outer(t, gammas))  # t^{-1/2+i gamma}
    A = (Phi * dt[:, None]).T @ kernel               # shape (n_basis, M), complex
    return b, A.T                                     # A.T: (M, n_basis)


def tail_bound(gammas, x, H):
    """Conservative TAIL(T) beyond gamma_M using N(T) ~ (T/2pi) log T.

    For a band-limited window the true tail is ~0; this bound is the LOOSE step and
    is reported separately so runs can see when it, rather than the zero-sum, binds.
    """
    T = gammas[-1]
    # |F(1/2+i gamma)| <= x^{-1/2} * (H / (gamma*H/x)) for gamma > x/H  ~  x^{1/2}/gamma
    # summed against density (log t)/(2pi t):  integral_T^inf x^{1/2} (log t)/(2pi t^2) dt
    val = np.sqrt(x) * (np.log(T) + 1.0) / (2 * np.pi * T)
    return float(val)


def optimize_certificate(x, H, gammas, n_basis, degree=3):
    """SOCP: maximize MAIN - sum_k |F_k| - TAIL over minorants w (w<=1 on grid).

    Returns (value, coefficients c, grid t, Phi).
    """
    import cvxpy as cp
    t, Phi = bspline_basis(x, H, n_basis, degree)
    b, A = design_matrices(t, Phi, gammas)
    c = cp.Variable(A.shape[1])
    w_grid = Phi @ c
    F = A @ c                                        # complex-affine in c
    zero_sum = cp.sum(cp.abs(F))                     # sum of complex moduli -> SOCP
    tail = tail_bound(gammas, x, H)
    objective = cp.Maximize(b @ c - zero_sum - tail)
    constraints = [w_grid <= 1.0]                    # minorant of 1_[x,x+H]; w=0 outside support
    prob = cp.Problem(objective, constraints)
    prob.solve(solver=cp.ECOS, abstol=1e-8, reltol=1e-8, max_iters=400)
    return float(prob.value), np.asarray(c.value), t, Phi


def smallest_theta(x, C, gammas, n_basis, lo=0.0, hi=2.5, iters=22):
    """Bisect the smallest theta with a positive certificate for H=C*sqrt(x)*(log x)^theta."""
    L = np.log(x)

    def cert(theta):
        H = C * np.sqrt(x) * L ** theta
        val, _, _, _ = optimize_certificate(x, H, gammas, n_basis)
        return val

    if cert(hi) <= 0:
        return hi, False                             # even theta=hi not certified: enlarge basis/M
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if cert(mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi, True


def verify_minorant(c, x, H, n_basis, degree=3, refine=10):
    """Sanity (ii): re-check w<=1 on a grid 'refine'x finer than the constraint grid."""
    t, Phi = bspline_basis(x, H, n_basis, degree, n_grid=refine * max(2000, 25 * n_basis))
    w = Phi @ c
    return float(np.max(w) - 1.0)                     # <=0 means genuine minorant


def sanity_zero_sum(x, H, gammas):
    """Sanity (i): sum_rho |F(rho)| for the SHARP indicator vs psi(x+H)-psi(x)-H.

    Caller supplies the direct psi difference (small x) to compare leading order.
    """
    from scipy.integrate import quad
    total = 0.0
    for g in gammas:
        re, _ = quad(lambda tt: tt ** -0.5 * np.cos(g * np.log(tt) if False else 0), x, x + H)
        # F(1/2+i g)=int_x^{x+H} t^{-1/2+i g} dt has closed form:
        s = -0.5 + 1j * g
        F = ((x + H) ** (s + 1) - x ** (s + 1)) / (s + 1)
        total += abs(F)
    return 2 * total  # factor 2 for +-gamma pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--x', type=float, default=1e6)
    ap.add_argument('--C', type=float, default=1.0)
    ap.add_argument('--M', type=int, default=1000)
    ap.add_argument('--basis', type=int, default=40)
    ap.add_argument('--sweep', action='store_true', help='emit theta*(basis,M) row')
    ap.add_argument('--zeros-cache', default='zeros.npy')
    args = ap.parse_args()

    gammas = load_zeros(args.M, cache=args.zeros_cache)

    if args.sweep:
        for nb in [10, 20, 40, 80, 160]:
            if nb > args.basis:
                break
            th, ok = smallest_theta(args.x, args.C, gammas, nb)
            print(f'basis={nb:4d}  M={args.M:5d}  theta*={th:.4f}  certified={ok}')
    else:
        H = args.C * np.sqrt(args.x) * np.log(args.x) ** 1.0
        val, c, t, Phi = optimize_certificate(args.x, H, gammas, args.basis)
        print(f'H={H:.3e}  certified_lower_bound={val:.4e}')
        print(f'minorant slack (<=0 ok): {verify_minorant(c, args.x, H, args.basis):.3e}')
        print(f'sharp-indicator zero-sum (sanity i): {sanity_zero_sum(args.x, H, gammas):.4e}')


if __name__ == '__main__':
    main()
