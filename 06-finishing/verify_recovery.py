"""Exact small examples for the asymptotic reconstruction notes.

Run python3 -B verify_recovery.py next to verify_cuts.py (Python 3.10+).
These checks test the occupation identities and the numerical rule on
specified finite graphs. No finite computation proves the limit results.
"""

from fractions import Fraction as F
from itertools import combinations

from verify_cuts import finishing, solve


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def check_occupation(adj, p):
    """Integrate killed kernels and use inclusion-exclusion on unvisited sets.

    Use edge rates 1. This cancels the n/d factor in the note. For each
    taboo set S, the integrated transition matrix is the inverse of the
    Laplacian minor on its complement, extended by zeros on S.
    """
    n = len(adj)
    v = range(n)
    w = {a: [[F(0)] * n for _ in v] for k in (1, 2) for a in combinations(v, k)}
    for k in range(1, n):
        for s in combinations(v, k):
            u = [i for i in v if i not in s]
            minor = [[len(adj[i]) if i == j else -int(j in adj[i]) for j in u]
                     for i in u]
            coeff = [(w[a], (-1)**(k - m)) for m in (1, 2) for a in combinations(s, m)]
            for i, row in zip(u, solve(minor, identity(len(u)))):
                for j, entry in zip(u, row):
                    for mat, sign in coeff:
                        mat[i][j] += sign * entry
    for a, mat in w.items():
        assert all(mat[i][j] == mat[j][i] >= 0 for i in v for j in v)
        assert all(not any(mat[i]) for i in a)
    for i in v:
        for j in v:
            if i != j:
                assert p[i][j] == sum(w[(j,)][i][t] for t in adj[j])
                z = len(adj[i]) * p[i][j] - sum(p[t][j] for t in adj[i])
                mat = w[tuple(sorted((i, j)))]
                assert z == sum(mat[t][u] for t in adj[i] for u in adj[j])


def scores(p):
    """Return (I - R_0) P^-1 exactly."""
    n = len(p)
    v = range(n)
    inv = solve(p, identity(n))
    col_sums = [sum(row[j] for row in inv) for j in v]
    return [[(n * row[j] - col_sums[j]) / (n - 1) for j in v] for row in inv]


def check(name, n, edge, expected, occupation=False):
    v = range(n)
    adj = [{j for j in v if i != j and edge(i, j)} for i in v]
    assert all((i in adj[j]) == (j in adj[i]) for i in v for j in v)
    p = finishing(adj)
    if occupation:
        check_occupation(adj, p)
    s = scores(p)
    a = min(s[i][j] for i in v for j in adj[i])
    b = max(s[i][j] for i in v for j in v if i != j and j not in adj[i])
    passed = a > F(1, 2) >= b
    assert passed == expected
    print(f"{name:14} {n:2}     {float(a):.6f}      {float(b):.6f}      {passed}")
    return p


def main():
    print("graph           n     min edge      max nonedge   recovered")
    square = check("C4", 4, lambda i, j: (i - j) % 2, False, True)
    assert square == finishing([set(range(4)) - {i} for i in range(4)])
    for k, s in [(2, 3), (3, 2), (2, 4), (4, 2), (3, 3), (2, 5)]:
        check(f"K({s} x {k})", k*s, lambda i, j: i//s != j//s, (k, s) != (2, 3), k*s <= 8)
    for n in (7, 8, 9):
        check(f"C{n} squared", n, lambda i, j: (i-j) % n in (1, 2, n-2, n-1),
              True, n <= 8)
    print("PASS. Exact occupation identities and all stated finite outcomes.")


if __name__ == "__main__":
    main()
