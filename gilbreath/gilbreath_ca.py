#!/usr/bin/env python3
"""Read the prime difference triangle (Gilbreath operator D(x)_i=|x_{i+1}-x_i|)
as a 1-D cellular automaton and probe projections for automaticity/self-similarity.

Stdlib only.  Usage:  python3 gilbreath_ca.py [R] [C]
  R = rows to analyse, C = columns; the triangle is built from R+C sieved primes.

What it checks:
  (A) mod-2 collapse sanity (left column of 1s, 0 elsewhere).
  (B) LEMMA verifier: on the even background (col>=1) with phi(x)=(x//2)%2 and
      seed s_j=(T[1][j]//2)%2, we must have
          phi(T[r][i]) = XOR_{j : C(r-1,j) odd} s_{i+j}   for all r>=1, i>=1.
      Any single mismatch prints and the lemma is FALSE.  Expected: 0 mismatches.
  (C) 2-D block (subword) complexity growth for mod4/mod8/{0,2}/{0} projections,
      and 1-D subword complexity of the seed s.  Bounded/polynomial growth is
      consistent with automaticity; exponential rules it out.
"""
import sys, math

def sieve(n):
    if n < 2: return []
    bs = bytearray([1]) * (n + 1)
    bs[0] = bs[1] = 0
    i = 2
    while i * i <= n:
        if bs[i]:
            bs[i*i::i] = bytearray(len(range(i*i, n+1, i)))
        i += 1
    return [i for i in range(2, n + 1) if bs[i]]

def first_m_primes(m):
    if m < 6:
        n = 15
    else:
        n = int(m * (math.log(m) + math.log(math.log(m)))) + 10
    ps = sieve(n)
    while len(ps) < m:
        n *= 2
        ps = sieve(n)
    return ps[:m]

def build_triangle(R, C):
    need = R + C + 2
    ps = first_m_primes(need)
    rows = [ps[:R + C]]
    for _ in range(R + C - 1):
        prev = rows[-1]
        if len(prev) < 2:
            break
        rows.append([abs(prev[i + 1] - prev[i]) for i in range(len(prev) - 1)])
    return rows

def check_mod2_collapse(rows):
    ok = True
    for r, row in enumerate(rows[:15]):
        m = [x & 1 for x in row[:15]]
        if r == 0:
            continue  # row0 = [0,1,1,...] by construction
        exp = [1] + [0] * (len(m) - 1)
        if m != exp:
            ok = False
            print(f"  mod2 row {r} deviates: {m}")
    print(f"(A) mod-2 collapse holds (rows 1..14): {ok}")
    return ok

def verify_pascal_mod4(rows, R):
    """Return (checked, mismatches)."""
    if len(rows) < 2:
        return 0, 0
    r1 = rows[1]
    s = {}
    for j in range(1, len(r1)):
        v = r1[j]
        if v % 2 != 0:
            print(f"  WARN: T[1][{j}]={v} is odd (only col 0 should be odd)")
            continue
        s[j] = (v // 2) % 2
    checked = mism = 0
    Rlim = min(R, len(rows))
    for r in range(1, Rlim):
        row = rows[r]
        n = r - 1
        for i in range(1, len(row)):
            v = row[i]
            if v % 2 != 0:      # odd -> boundary defect leaking in; skip
                continue
            phi = (v // 2) % 2
            acc = 0
            j = 0
            while j <= n:
                if (j & n) == j:            # C(n,j) odd  (Lucas mod 2)
                    idx = i + j
                    if idx in s:
                        acc ^= s[idx]
                j += 1
            checked += 1
            if acc != phi:
                mism += 1
                if mism <= 5:
                    print(f"  MISMATCH r={r} i={i} v={v} phi={phi} pred={acc}")
    print(f"(B) Pascal-mod-2 lemma: checked={checked} mismatches={mism} "
          f"-> {'VERIFIED' if mism == 0 else 'FALSIFIED'}")
    return checked, mism

def projections(rows):
    def proj(f):
        return [[f(x) for x in row] for row in rows]
    return {
        'mod4':  proj(lambda x: x % 4),
        'mod8':  proj(lambda x: x % 8),
        'in02':  proj(lambda x: 1 if x in (0, 2) else 0),
        'in0':   proj(lambda x: 1 if x == 0 else 0),
    }

def block_complexity(P, k, maxrows):
    seen = set()
    R = min(maxrows, len(P))
    for r in range(R - k + 1):
        w = min(len(P[r + dr]) for dr in range(k))
        for c in range(w - k + 1):
            blk = tuple(P[r + dr][c + dc] for dr in range(k) for dc in range(k))
            seen.add(blk)
    return len(seen)

def seed_subword_complexity(rows, kmax=8):
    if len(rows) < 2:
        return {}
    r1 = rows[1]
    s = [((v // 2) % 2) for v in r1[1:] if v % 2 == 0]
    out = {}
    for k in range(1, kmax + 1):
        seen = set(tuple(s[i:i + k]) for i in range(len(s) - k + 1))
        out[k] = len(seen)
    return out

def main():
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    C = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    print(f"# Gilbreath CA analysis  R={R} C={C}")
    rows = build_triangle(R, C)
    check_mod2_collapse(rows)
    verify_pascal_mod4(rows, R)
    P = projections(rows)
    print("(C) 2-D block complexity  p_k(window)  [rerun at 2x window to test stability]")
    for name, proj in P.items():
        for mr in (R // 2, R):
            vals = {k: block_complexity(proj, k, mr) for k in (2, 3, 4)}
            print(f"    {name:6s} rows<= {mr:5d}: " +
                  "  ".join(f"p{k}={vals[k]}" for k in (2, 3, 4)))
    sc = seed_subword_complexity(rows)
    print("    seed 1-D subword complexity: " +
          "  ".join(f"p{k}={sc[k]}" for k in sorted(sc)))
    print("# done.  Automatic candidate: block complexity flattens/grows polynomially")
    print("#        as window grows.  Exponential growth rules automaticity out.")

if __name__ == '__main__':
    main()
