"""Build a SYNTHETIC M_n(t) from planted zeros to validate the inversion BEFORE real data.

Signal: M(t) = sum_j (1/|rho_j|) * e^{-t/2} * cos(gamma_j t + phi_j) + tail(t),  rho_j = 1/2 + i gamma_j,
with a realistic slowly-varying lower-order tail and a little numeric noise. fit.py run on this must
recover the planted LOWEST gamma and reject spurious peaks.
"""
import argparse
import numpy as np


def build(gammas, phis, tmin=3.0, tmax=20.0, npts=4000, tail_amp=0.02, noise=1e-4, seed=0):
    rng = np.random.default_rng(seed)
    t = np.linspace(tmin, tmax, npts)
    M = np.zeros_like(t)
    for g, ph in zip(gammas, phis):
        rho = abs(complex(0.5, g))
        M += (1.0 / rho) * np.exp(-t / 2.0) * np.cos(g * t + ph)
    # lower-order tail: gentle e^{-t} drift (secondary terms, prime-power corrections)
    M += tail_amp * np.exp(-t) * np.cos(0.7 * t + 0.3)
    M += noise * rng.standard_normal(t.shape)
    return t, M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--gammas', default='6.36,9.1,12.0')
    ap.add_argument('--phis', default='0.4,1.1,2.0')
    args = ap.parse_args()
    gammas = [float(x) for x in args.gammas.split(',')]
    phis = [float(x) for x in args.phis.split(',')]
    t, M = build(gammas, phis)
    # store as a single-column M to mimic merge.py output (n=1 slot)
    Mmat = np.zeros((len(t), 6))
    Mmat[:, 0] = M
    np.savez(args.out, t=t, M=Mmat, planted_gammas=np.array(gammas))
    print('planted gammas:', gammas, '-> lowest', min(gammas))


if __name__ == '__main__':
    main()
