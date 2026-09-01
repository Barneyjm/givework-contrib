"""Independent brute-force FC verifier: enumerate union-closed extensions of A and check
that every one has an abundant element. Cross-checks the exact certificate from fc_certify.

This does NOT use weights at all -- it directly tests the definition of FC on a bounded ground
set, so agreement with the certificate is a genuine independent check.

WARNING: the number of union-closed families grows very fast; use only for small ground sets
(m <= 5 comfortably, m = 6 only for very restricted A). The author did not execute this file.
"""
from itertools import combinations


def fs(it):
    return frozenset(it)


def union_closure(gens):
    fam = set(fs(g) for g in gens)
    frontier = list(fam)
    while frontier:
        new = []
        items = list(fam)
        for a in frontier:
            for b in items:
                u = a | b
                if u not in fam:
                    fam.add(u)
                    new.append(u)
        frontier = new
    return fam


def has_abundant_element(family, ground):
    N = len(family)
    for x in ground:
        cnt = sum(1 for B in family if x in B)
        if 2 * cnt >= N:
            return True
    return False


def all_subsets(m):
    ground = list(range(m))
    out = []
    for r in range(0, m + 1):
        for c in combinations(ground, r):
            out.append(fs(c))
    return out


def brute_force_is_fc(A, m, require_nonempty=True, max_families=None):
    """Enumerate every union-closed F with closure(A) ⊆ F ⊆ 2^[m] and check each has an
    abundant element. Returns (is_fc, counterexample_or_None, num_families_checked).

    m is the ground-set size used for the test (call with m = n and m = n+1, n+2 to probe
    robustness to extensions, as the task requests).
    """
    ground = list(range(m))
    base = frozenset(union_closure([fs(a) for a in A]))  # as frozenset-of-frozensets
    universe = [S for S in all_subsets(m) if S not in base]

    # BFS/DFS over union-closed families: state = frozenset of member-sets (already UC).
    seen = set()
    stack = [base]
    seen.add(base)
    checked = 0
    while stack:
        fam = stack.pop()
        members = set(fam)
        if require_nonempty and not any(len(B) > 0 for B in members):
            pass  # empty-only family; skip abundance requirement
        else:
            checked += 1
            if not has_abundant_element(members, ground):
                return False, sorted([sorted(B) for B in members]), checked
            if max_families is not None and checked >= max_families:
                # incomplete sweep -- report as inconclusive by returning None verdict
                return None, None, checked
        # expand: add one new set, re-close, recurse
        for S in universe:
            if S in members:
                continue
            newfam = frozenset(union_closure(list(members) + [S]))
            if newfam not in seen:
                seen.add(newfam)
                stack.append(newfam)
    return True, None, checked


if __name__ == "__main__":
    # A single 3-set is NOT an FC-family (Morris): brute force should find a bad extension.
    A = [[0, 1, 2]]
    verdict, cex, checked = brute_force_is_fc(A, m=4, max_families=200000)
    print("single 3-set FC?", verdict, " families checked:", checked)
    if cex is not None:
        print("counterexample UC family (no abundant element):", cex)
