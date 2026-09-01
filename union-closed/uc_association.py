"""
uc_association.py

Test correlation structure of Uniform(F) for union-closed families F on [n],
in the context of Gilmer's entropy attack on the union-closed sets conjecture
and the (3-sqrt5)/2 ~= 0.381966 barrier.

It checks, over union-closed families:
  (i)   whether the coordinate indicators are POSITIVELY associated (naive FKG guess);
  (ii)  whether they are NEGATIVELY associated;
  (iii) whether the uniform measure satisfies the FKG lattice condition
        (log-supermodularity), equivalently F being intersection-closed;
  (iv)  the correlation-monotonicity conjecture  C(X u Y) <= C(X),
        where C(.) is total correlation (multi-information). This is the term
        Gilmer's independent-coordinate argument discards; if it has a usable
        sign it could push the optimal constant above 0.382.

CALIBRATION: with the correlation term forced to 0 the modified functional
reduces to the independent one whose optimum is (3-sqrt5)/2 (Sawin; Chase-Lovett).
That is NOT re-derived here; this script isolates the correlation term the
derivation keeps.

Exhaustive enumeration is built in for n<=4 (2^(2^n) scan). For n=5 a naive scan
is 2^32; supply Moore families or use --sample. The author did not execute this.
"""
import argparse
import math
from math import log2


def all_sets(n):
    return list(range(1 << n))


def is_union_closed(fam):
    fset = set(fam)
    for a in fam:
        for b in fam:
            if (a | b) not in fset:
                return False
    return True


def union_closure(gens):
    fam = set(gens)
    changed = True
    while changed:
        changed = False
        cur = list(fam)
        for a in cur:
            for b in cur:
                u = a | b
                if u not in fam:
                    fam.add(u)
                    changed = True
    return frozenset(fam)


def enumerate_uc_bruteforce(n):
    """All nonempty union-closed families as subsets of 2^[n]. Feasible n<=4."""
    sets = all_sets(n)
    m = len(sets)  # = 2^n
    for mask in range(1 << m):
        fam = [sets[i] for i in range(m) if (mask >> i) & 1]
        if not fam:
            continue
        if is_union_closed(fam):
            yield tuple(fam)


def enumerate_uc(n):
    if n <= 4:
        seen = set()
        for fam in enumerate_uc_bruteforce(n):
            fs = frozenset(fam)
            if fs not in seen:
                seen.add(fs)
                yield tuple(sorted(fs))
    else:
        raise NotImplementedError(
            "n=5 exhaustive: supply Moore families (intersection-closed, biject to "
            "UC via complementation) or use --sample.")


def sample_uc(n, trials, rng):
    sets = all_sets(n)
    for _ in range(trials):
        k = rng.randint(1, min(6, len(sets)))
        gens = rng.sample(sets, k)
        yield tuple(sorted(union_closure(gens)))


def marginals(fam, n):
    N = len(fam)
    p = [0.0] * n
    for s in fam:
        for i in range(n):
            if (s >> i) & 1:
                p[i] += 1.0
    return [x / N for x in p]


def h(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * log2(x) - (1 - x) * log2(1 - x)


def joint_entropy(dist):
    e = 0.0
    for pr in dist:
        if pr > 0:
            e -= pr * log2(pr)
    return e


def total_correlation_uniform(fam, n):
    p = marginals(fam, n)
    HX = log2(len(fam))  # uniform
    return sum(h(pi) for pi in p) - HX


def union_distribution(fam):
    N = len(fam)
    d = {}
    w = 1.0 / (N * N)
    for a in fam:
        for b in fam:
            z = a | b
            d[z] = d.get(z, 0.0) + w
    return d


def total_correlation_union(fam, n):
    d = union_distribution(fam)
    q = [0.0] * n
    for z, pr in d.items():
        for i in range(n):
            if (z >> i) & 1:
                q[i] += pr
    HZ = joint_entropy(d.values())
    return sum(h(qi) for qi in q) - HZ


def covariance_matrix(fam, n):
    N = len(fam)
    p = marginals(fam, n)
    cov = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            pij = 0.0
            for s in fam:
                if (s >> i) & 1 and (s >> j) & 1:
                    pij += 1.0
            pij /= N
            cov[i][j] = pij - p[i] * p[j]
    return cov


def fkg_lattice_ok(fam):
    """Uniform(F) log-supermodular <=> F intersection-closed (given union-closed)."""
    fs = set(fam)
    for a in fam:
        for b in fam:
            if (a & b) not in fs:
                return False
    return True


def analyze(fam, n):
    cov = covariance_matrix(fam, n)
    if n >= 2:
        offdiag = [cov[i][j] for i in range(n) for j in range(i + 1, n)]
        mincov, maxcov = min(offdiag), max(offdiag)
    else:
        mincov = maxcov = 0.0
    CX = total_correlation_uniform(fam, n)
    CZ = total_correlation_union(fam, n)
    return {
        "fam": fam, "n": n, "size": len(fam),
        "min_offdiag_cov": mincov, "max_offdiag_cov": maxcov,
        "fkg_lattice": fkg_lattice_ok(fam),
        "C_X": CX, "C_XY": CZ, "C_diff": CX - CZ,  # conjecture C2: C_diff >= 0
    }


def sets_str(fam):
    def s2(s):
        return "{" + ",".join(str(i + 1) for i in range(16) if (s >> i) & 1) + "}"
    return "[" + ",".join(s2(s) for s in fam) + "]"


def fmt(r):
    return ("F=%s minCov=%.4f maxCov=%.4f C_X=%.4f C_XY=%.4f"
            % (sets_str(r["fam"]), r["min_offdiag_cov"], r["max_offdiag_cov"],
               r["C_X"], r["C_XY"]))


def run(n, use_sample, trials, seed):
    import random
    rng = random.Random(seed)
    src = sample_uc(n, trials, rng) if use_sample else enumerate_uc(n)
    pos_assoc_fail = neg_assoc_fail = fkg_fail = corr_mono_fail = None
    worst_cdiff = math.inf
    count = 0
    seen = set()
    for fam in src:
        if fam in seen:
            continue
        seen.add(fam)
        count += 1
        r = analyze(fam, n)
        if r["min_offdiag_cov"] < -1e-12 and pos_assoc_fail is None:
            pos_assoc_fail = r
        if r["max_offdiag_cov"] > 1e-12 and neg_assoc_fail is None:
            neg_assoc_fail = r
        if not r["fkg_lattice"] and fkg_fail is None:
            fkg_fail = r
        if r["C_diff"] < worst_cdiff:
            worst_cdiff = r["C_diff"]
        if r["C_diff"] < -1e-12 and corr_mono_fail is None:
            corr_mono_fail = r
    print("n=%d  families examined=%d  (sample=%s)" % (n, count, use_sample))
    print("  positive-association counterexample (some Cov<0): %s"
          % ("FOUND " + fmt(pos_assoc_fail) if pos_assoc_fail else "none"))
    print("  negative-association counterexample (some Cov>0): %s"
          % ("FOUND " + fmt(neg_assoc_fail) if neg_assoc_fail else "none"))
    print("  FKG-lattice-condition counterexample: %s"
          % ("FOUND " + fmt(fkg_fail) if fkg_fail else "none"))
    print("  correlation-monotonicity C(XuY)<=C(X): %s"
          % ("VIOLATED " + fmt(corr_mono_fail) if corr_mono_fail
             else "holds on all examined"))
    print("  min over families of C(X)-C(XuY) = %.6f (>=0 supports C2)"
          % worst_cdiff)


def selftest():
    A = tuple(sorted([0b01, 0b10, 0b11]))          # {1},{2},{1,2}
    rA = analyze(A, 2)
    assert rA["min_offdiag_cov"] < 0, rA
    assert not rA["fkg_lattice"]
    B = tuple(sorted([0b000, 0b001, 0b010, 0b101, 0b110, 0b011, 0b111]))
    rB = analyze(B, 3)  # {empty,{1},{2},{1,3},{2,3},{1,2},{1,2,3}}
    assert rB["min_offdiag_cov"] < 0, rB
    C = tuple(sorted([0b00, 0b11]))                # {empty,{1,2}}
    rC = analyze(C, 2)
    assert rC["max_offdiag_cov"] > 0, rC
    for r in (rA, rB, rC):
        assert r["C_diff"] > -1e-9, ("corr-mono violated in selftest", r)
    print("selftest OK: pos-assoc & FKG refuted (A,B); positive cov exists (C); "
          "C(XuY)<=C(X) holds on A,B,C.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=4)
    ap.add_argument("--sample", action="store_true")
    ap.add_argument("--trials", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        selftest()
    else:
        run(args.n, args.sample, args.trials, args.seed)
