"""Exact checks for the rank-one inverse and the two wired terminals.

Run with python3 -ESB check_static.py from this directory.
"""
from fractions import Fraction as Q
from itertools import combinations, product

from check_regular import laplacian, marked, submatrix
from verify_cuts import connected, finishing, solve


def inverse(a):
    return solve(a, [[int(i == j) for j in range(len(a))] for i in range(len(a))])


def static(h):
    """Obtain the two boundary factors in two ways, then integrate the killed walk."""
    n = len(h)
    vertices = set(range(n))
    f = [vertices - {i} - h[i] for i in range(n)]
    p = finishing(h)
    # A = nI-L_F = J+L_H
    a = [[1 + len(h[i]) if i == j else int(j in f[i]) for j in range(n)]
         for i in range(n)]
    k = [[n*x for x in row] for row in inverse(a)]
    z = {pair: Q(0) for pair in combinations(range(n), 2)}
    terms = 0
    for s in marked(n):
        if len(s) < 2:
            continue
        t = sorted(vertices - set(s))
        b = inverse(submatrix(a, t))
        killed = inverse([[a[i][j] - 1 for j in t] for i in t])
        q = [sum(row) for row in b]
        c = {v: 1 - sum(q[i] for i, w in enumerate(t) if w in f[v]) for v in s}
        total = sum(c.values())
        assert total == n*(1 - sum(q)) and total > 0
        for v in s:
            assert sum(k[v][w]*c[w] for w in s) == 1
        for i, y in combinations(s, 2):
            direct = sum(killed[u][v] for u, j in enumerate(t) if j in h[i]
                         for v, l in enumerate(t) if l in h[y])
            extra = sum(b[u][v] for u, j in enumerate(t) if j in f[i]
                        for v, l in enumerate(t) if l in f[y])
            rhs = Q(n*c[i]*c[y], total) - 1 + extra
            assert direct == rhs
            z[i, y] += (-1)**len(s)*rhs
            terms += 1
    for (i, y), entry in z.items():
        for x, w in ((i, y), (y, i)):
            assert entry == sum(p[x][w] - p[u][w] for u in h[x])
    return terms, 2*len(z)


def all_small():
    graphs = terms = entries = 0
    for n in range(3, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            h = [set() for _ in range(n)]
            for l, (i, y) in enumerate(pairs):
                if mask >> l & 1:
                    h[i].add(y)
                    h[y].add(i)
            if connected(h, set(range(n))):
                a, b = static(h)
                graphs += 1
                terms += a
                entries += b
    print("Connected labelled graphs on three to five vertices", graphs)
    print("Marked sets with two distinguished endpoints", terms)
    print("Off-diagonal Laplacian entries", entries)


def wired():
    """The quotient is a path of three parts A,B,X.

    Compare the killed Green potential from the two-terminal event with
    the bound obtained by splitting a unit flow in proportion to degrees.
    """
    tests = 0
    for sizes in product((3, 4, 6), repeat=3):
        s, d, l = sizes
        parts = [range(sum(sizes[:j]), sum(sizes[:j+1])) for j in range(3)]
        a, b, x = parts
        links = [(i, j, 1) for i in b for j in (*a, *x)]
        for pattern in ("empty", "path", "cliques"):
            internal = []
            for part in parts:
                if pattern == "path":
                    internal.extend((i, i+1, 1) for i in part[:-1])
                if pattern == "cliques":
                    internal.extend((i, j, 1) for i, j in combinations(part, 2))
            mat = laplacian(sum(sizes), links + internal)
            for z, w in product(b, x):
                interior = sorted((set(b) | set(x)) - {z, w})
                h = solve(submatrix(mat, interior),
                          [[-mat[i][z] - mat[i][w]] for i in interior])
                voltage = {i: row[0] for i, row in zip(interior, h)}
                voltage[z] = voltage[w] = Q(1)
                p = sum(voltage[j] for j in b) / d
                conductance = sum(mat[i][j]*value for i in (z, w)
                                  for j, value in voltage.items())
                assert 0 < p < 1 and conductance == s*d*p
                # The two internal deviations and the two quotient links.
                dz, dw = mat[z][z], mat[w][w]
                bound = (Q(1, s*d) + Q(1, d*l)
                         + (1 + Q(1, min(s+l, d))) / (dz+dw))
                assert 1 / conductance <= bound
                tests += 1
    print("Two-terminal conductances and flow bounds", tests)


if __name__ == "__main__":
    all_small()
    wired()
