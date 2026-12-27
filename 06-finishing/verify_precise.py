"""Rational checks for the unequal-degree and few-triangles notes.

Place next to verify_cuts.py and run python3 -B verify_precise.py.
The checks are finite illustrations of exact identities, not proofs of
the asymptotic results. Python 3.10+ and its standard library suffice.
"""

from fractions import Fraction as F
from itertools import combinations

from verify_cuts import finishing, solve


def subsets(items):
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def exponential_checks(rates):
    """Compare independent exponential integrals with sequential choice."""
    n = len(rates)
    v = tuple(range(n))
    w = []
    jac = []
    direct = []
    for i in v:
        wi = F(0)
        derivative = [F(0)] * n
        for s in subsets(tuple(k for k in v if k != i)):
            z = rates[i] + sum(rates[k] for k in s)
            p = (-1)**len(s) * F(rates[i], z)
            wi += p
            derivative[i] += p
            for k in (i,) + s:
                derivative[k] -= p * F(rates[k], z)
        w.append(wi)
        direct.append(derivative)
        row = [F(0)] * n
        for j in v:
            if i == j:
                continue
            bij = F(0)
            for s in subsets(tuple(k for k in v if k not in (i, j))):
                z = rates[i] + rates[j] + sum(rates[k] for k in s)
                val = (-1)**len(s) * F(rates[i] * rates[j], z)
                bij += val
                row[j] += val / z
            assert bij > 0 and row[j] > 0
        row[i] = -sum(row)
        jac.append(row)
    assert jac == direct
    assert sum(w) == 1 and min(w) > 0
    assert all(jac[i][j] == jac[j][i] for i in v for j in v)
    law = {v: F(1)}
    for _ in range(n - 1):
        nxt = {}
        for s, mass in law.items():
            total = sum(rates[k] for k in s)
            for i in s:
                t = tuple(k for k in s if k != i)
                nxt[t] = nxt.get(t, F(0)) + mass * F(rates[i], total)
        law = nxt
    assert w == [law[(i,)] for i in v]


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def regular_checks(adj):
    """Check the resolvent, first correction and row comparison exactly."""
    n = len(adj)
    v = range(n)
    d = len(adj[0])
    assert all(len(a) == d for a in adj)
    assert all((i in adj[j]) == (j in adj[i]) for i in v for j in v)
    a = [[int(j in adj[i]) for j in v] for i in v]
    w = [[F(x, d) for x in row] for row in a]
    identity = [[int(i == j) for j in v] for i in v]
    mat = [[identity[i][j] - w[i][j] + F(1, n) for j in v] for i in v]
    b = [[val - F(1, n) for val in row] for row in solve(mat, identity)]
    u = [[b[i][j] - identity[i][j] for j in v] for i in v]
    wbw = product(product(w, b), w)
    assert all(u[i][j] == w[i][j] - F(2, n) + wbw[i][j] for i in v for j in v)
    assert all(sum(row) == -1 for row in u)
    trace = sum(u[i][i] for i in v)
    # Test multilinear substitution on the double sum in (4).
    # Use an exact rational q = exp(-t) and full summation over extra labels.
    q = F(1, n)
    g = q / (1 - q)
    for x, y in combinations(v, 2):
        free = tuple(k for k in v if k not in (x, y))
        lhs = F(0)
        for s in subsets(free):
            t = (x, y) + s
            lhs += (-q)**len(s) * sum(u[i][j] for i in t for j in t)
        xi = [1 if k in (x, y) else -g for k in v]
        rhs = sum(u[i][j] * xi[i] * xi[j] for i in v for j in v)
        rhs -= (g + g*g) * (trace - u[x][x] - u[y][y])
        assert lhs == (1 - q)**len(free) * rhs
    p = finishing(adj)
    z = [[d*p[i][j] - sum(p[k][j] for k in adj[i]) for j in v] for i in v]
    c = [-z[i][i] for i in v]
    r = [[identity[i][j] + z[i][j]/c[i] for j in v] for i in v]
    assert min(c) > 0
    assert all(z[i][j] == z[j][i] for i in v for j in v)
    gamma = F(n - 1, n)
    e = [[r[i][j] - F(int(i != j), n - 1) for j in v] for i in v]
    for x in v:
        row = [identity[x][i] - c[i] / sum(c) for i in v]
        h = product([row], e)[0]
        m = [c[x]/z0 for z0 in c]
        for j in v:
            assert row[j] == gamma * (identity[x][j] - r[x][j] + h[j])
            if j != x:
                error = -d*m[j]*h[j] + sum(m[i]*h[i] for i in adj[j])
                rhs = a[x][j] + d*m[j]*r[x][j]
                rhs -= sum(m[i]*r[x][i] for i in adj[j])
                assert a[x][j]/gamma == rhs + error


def main():
    for rates in [(1, 1, 1), (3, 2, 2, 5), (8, 5, 8, 5, 3), (1, 2, 3, 4, 5, 6, 7, 8)]:
        exponential_checks(rates)
        print("PASS  exponential race and log-rate Jacobian", rates)
    graphs = {
        "cube": [{i ^ a for a in (1, 2, 4)} for i in range(8)],
        "Mobius ladder": [{(i-1) % 8, (i+1) % 8, (i+4) % 8} for i in range(8)],
        "square of C7": [{(i+a) % 7 for a in (-2, -1, 1, 2)} for i in range(7)],
    }
    # An irregular arrangement of triangles on a regular graph.
    g = [set(v) for v in graphs["cube"]]
    for i, j in [(0, 1), (6, 7)]:
        g[i].remove(j)
        g[j].remove(i)
    for i, j in [(0, 6), (1, 7)]:
        g[i].add(j)
        g[j].add(i)
    graphs["modified cube"] = g
    for name, adj in graphs.items():
        regular_checks(adj)
        print("PASS  resolvent, polynomial substitution and row identity", name)


if __name__ == "__main__":
    main()
