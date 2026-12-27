"""Exact checks for sparse-recovery.md. Python 3.10 or later, standard library only.

The finite examples check identities. Success of the rule at a particular
small order is independent of its asymptotic justification.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations

from verify_cuts import connected, finishing, solve, transpose
from verify_recovery import identity


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def interactions():
    """Test the one-cycle Green functions and pair capacities in (5)-(8)."""
    trials = 0
    peak = 0
    least = F(1)
    for d in range(3, 13):
        rho = F(1, d-1)
        for length in range(3, 14):
            t = (1 + rho**length)/(1 - rho**length)
            # Check the lift sum against the equations on the cycle. The
            # outward branches return with probability rho.
            g = [(rho**h + rho**(length-h))/(1-rho**length)
                 for h in range(length)]
            assert g[0] == t
            for i in range(length):
                assert d*g[i]-g[i-1]-g[(i+1) % length]-(d-2)*rho*g[i] == (
                    d*(1-rho)*int(i == 0))
            for a in range(4):
                s = 1+(t-1)*rho**(2*a)
                least = min(least, 1/s)
                for b in range(4):
                    u = 1+(t-1)*rho**(2*b)
                    for h in range((length//2)+1):
                        if h == 0 and (not a and not b or a and b and d == 3):
                            continue
                        # When h=0 and both levels are positive the two
                        # paths to the cycle depart along separate edges.
                        z = g[h]*rho**(a+b)
                        det = s*u-z*z
                        assert det > 0 and z < min(s, u)
                        inv = solve([[s, z], [z, u]], [[1], [1]])
                        pair = sum(row[0] for row in inv)
                        assert pair == 1/s + (1-z/s)**2/(u-z*z/s)
                        excess = 1/s + 1/u - pair
                        assert 0 <= excess <= F(3, 4)
                        peak = max(peak, excess)
                        trials += 1
    assert least == F(7, 9)
    print("local Green pairs", trials, "min single", least, "max redundancy", peak)


def laplacian(g):
    return [[len(row) if i == j else -int(j in row) for j in range(len(g))]
            for i, row in enumerate(g)]


def test_minor(g):
    """Check (3) for the limiting algebraic expression, before O(1/n)."""
    n = len(g)
    v = range(n)
    lap = laplacian(g)
    mean = F(1, n)
    inv = solve([[x+mean for x in row] for row in lap], identity(n))
    B = [[x-mean for x in row] for row in inv]
    for i in v:
        assert not sum(B[i])
        for j in v:
            assert dot(lap[i], B[j]) == int(i == j)-mean

    def coefficients(group):
        return solve([[B[i][j] for j in group] for i in group],
                     identity(len(group)))

    count = 0
    for size in range(1, min(n-1, 3)):
        for group in combinations(v, size):
            q = coefficients(group)
            alpha = sum(map(sum, q))
            for z in v:
                if z in group:
                    continue
                a = [B[z][i] for i in group]
                b = [dot(row, a) for row in q]
                full = sum(map(sum, coefficients(group+(z,))))
                assert full - alpha == (1-sum(b))**2/(B[z][z]-dot(a, b))
                count += 1
    return count


def evaluate(g):
    """Return the exact matrix, finite decision, and number of potential tests."""
    n = len(g)
    v = range(n)
    P = finishing(g)
    inv = solve(P, identity(n))
    p = [sum(col)/n for col in transpose(P)]
    center = [dot(p, col) for col in transpose(inv)]
    scores = [[a-b for a, b in zip(row, center)] for row in inv]
    ok = True
    for x, row in enumerate(scores):
        level = max(row[i] for i in v if i != x)/2
        ok &= {i for i in v if i != x and row[i] > level} == g[x]

    L = laplacian(g)
    Z = [[dot(row, col) for col in transpose(P)] for row in L]
    assert Z == transpose(Z)
    c = [-Z[i][i] for i in v]
    assert min(c) > 0
    R = [[int(i == j)+Z[i][j]/c[i] for j in v] for i in v]
    assert all(sum(row) == 1 and min(row) >= 0 for row in R)
    # Use a zero-sum row inverse by adding a constant projection.
    resolvent = solve([[int(i == j)-R[j][i]+F(1, n) for j in v] for i in v], identity(n))
    count = 0
    for x in v:
        e = identity(n)[x]
        # As an algebraic test give the competitor several neighborhoods.
        # Its synthetic Q can be signed without equality of the two P's.
        # The potential identity still holds for such rows.
        for N in (g[x], set(v)-{x}, {(x+1) % n}, {(x-1) % n, (x+1) % n}):
            C = sum(P[i][x] for i in N)
            row = [len(N)*e[i]-int(i in N) for i in v]
            rhs = [-dot(row, col)/C for col in transpose(P)]
            sol = [dot(r, rhs) for r in resolvent]
            assert sum(sol) == 0
            k = [e[j]-c[x]*sol[j]/c[j] for j in v]
            assert dot(c, k) == c[x]
            for j in v:
                assert dot(L[j], k) == L[x][j]-c[x]*row[j]/C
            count += 1
    return P, ok, count


def graph(n, edges):
    g = [set() for _ in range(n)]
    for x, y in edges:
        g[x].add(y)
        g[y].add(x)
    return g


def main():
    interactions()
    minors = rows = 0
    for n in range(3, 6):
        v = set(range(n))
        edges = list(combinations(range(n), 2))
        counts = Counter()
        for mask in range(1 << len(edges)):
            g = graph(n, [e for i, e in enumerate(edges) if mask >> i & 1])
            if not all(connected(g, v-{x}) for x in v):
                continue
            minors += test_minor(g)
            _, ok, count = evaluate(g)
            rows += count
            counts[ok] += 1
        print("order", n, "biconnected", sum(counts.values()), "rule succeeds", counts[True])
    for name, n, edge in [
        ("K3,3", 6, lambda i, j: (i < 3) != (j < 3)),
        ("prism", 6, lambda i, j: i//3 == j//3 or j == i+3),
        ("cube", 8, lambda i, j: (i ^ j).bit_count() == 1),
        ("ladder", 8, lambda i, j: (j-i) % 8 in (1, 4, 7)),
        ("wheel", 8, lambda i, j: i == 0 or (j-i) % 7 in (1, 6)),
    ]:
        g = graph(n, [(x, y) for x, y in combinations(range(n), 2) if edge(x, y)])
        minors += test_minor(g)
        _, ok, count = evaluate(g)
        rows += count
        print(name, "rule succeeds", ok)
    print("Schur complements", minors, "potential rows", rows)


if __name__ == "__main__":
    main()
