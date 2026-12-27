"""Rational examples for window-recovery.md. Python 3.10+, no third-party packages."""

from fractions import Fraction as Q
from itertools import combinations

from verify_cuts import connected, finishing, solve, transpose


def matrix(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def entrywise(a, b, op):
    return [[op(x, y) for x, y in zip(u, v)] for u, v in zip(a, b)]


def difference(a, b):
    return entrywise(a, b, lambda x, y: x-y)


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def graph(n, edges):
    a = [set() for _ in range(n)]
    for i, j in edges:
        a[i].add(j)
        a[j].add(i)
    return a


def test_green(a):
    n = len(a)
    v = range(n)
    d = list(map(len, a))
    volume = sum(d)
    pi = [Q(deg, volume) for deg in d]
    w = [[Q(int(j in a[i]), d[i]) for j in v] for i in v]
    lap = [[d[i] if i == j else -int(j in a[i]) for j in v] for i in v]
    projected = difference(ident(n), [pi]*n)
    operator = [[int(i == j)-w[i][j]+pi[j] for j in v] for i in v]
    series = difference(solve(operator, ident(n)), [pi]*n)
    t = [[row[j]/d[j] for j in v] for row in series]
    assert t == transpose(t)
    assert matrix(t, lap) == projected
    assert all(t[i][i] > 0 for i in v)
    p = finishing(a)
    z = matrix(lap, p)
    assert z == transpose(z)
    assert matrix(t, z) == matrix(projected, p)
    # Directly test the column comparison from Section 8.
    for y in v:
        if z[y][y] == 0:
            continue
        for x in v:
            a0 = (p[x][y]-sum(pi[i]*p[i][y] for i in v))
            assert a0 == sum(t[x][i]*z[y][i] for i in v)
    return lap, p, z


def trace(a, lap, p, z):
    n = len(a)
    cuts = [c for c in range(n) if z[c][c] == 0]
    b = [i for i in range(n) if i not in cuts]
    if any(a[i] & set(cuts) for i in cuts):
        return None
    k = [[lap[i][j]-sum((Q(1, len(a[c])) for c in cuts
                         if i in a[c] and j in a[c]), Q())
          for j in b] for i in b]
    q = [[p[i][j] for j in b] for i in b]
    r = [[z[i][j] for j in b] for i in b]
    assert matrix(k, q) == matrix(transpose(q), k) == r
    assert all(sum(row) == 0 for row in k)
    return b, k, q, r


def all_small():
    for n in range(3, 6):
        pairs = list(combinations(range(n), 2))
        graphs = traces = 0
        for code in range(1 << len(pairs)):
            a = graph(n, [pair for i, pair in enumerate(pairs) if code >> i & 1])
            if not connected(a, set(range(n))):
                continue
            graphs += 1
            traces += trace(a, *test_green(a)) is not None
        print("order", n, "Green matrices", graphs, "traces with independent cuts", traces)


def exceptional_leaf():
    """Rooted at a neighbor of a cut vertex in the Petersen graph with an extra edge and a leaf."""
    edges = [(i, (i+1) % 5) for i in range(5)]
    edges += [(i+5, (i+2) % 5+5) for i in range(5)]
    edges += [(i, i+5) for i in range(5)]
    a = graph(11, edges+[(0, 10), (7, 8)])
    b, k, q, r = trace(a, *test_green(a))
    assert b == list(range(1, 11))
    n = len(b)
    root, leaf = b.index(1), b.index(10)
    neighbors = {j for j in range(n) if k[root][j] < 0}
    outside = set(range(n))-neighbors-{root}
    trace_adj = [{j for j in range(n) if row[j] < 0} for row in k]
    assert connected(trace_adj, outside)
    # Without the extra edge the outside consists of two disjoint edges.
    reduced = [set(nbrs) for nbrs in trace_adj]
    reduced[b.index(7)].remove(b.index(8))
    reduced[b.index(8)].remove(b.index(7))
    assert not connected(reduced, outside)
    assert [i for i in sorted(neighbors) if not trace_adj[i] & outside] == [leaf]
    # Every choice of direct edges in this row is a possible formal input
    # to the potential computation, whether or not G shares the matrix.
    rest = sorted(set(range(n))-{root})
    inv = solve([[k[i][j] for j in rest] for i in rest], ident(n-1))
    candidates = transferred = ties = 0
    for mask in range(1 << len(rest)):
        row = [Q(0)]*n
        for bit, j in enumerate(rest):
            row[j] = -Q((mask >> bit) & 1)-Q(int(b[j] in a[0]), len(a[0]))
        row[root] = -sum(row)
        u = [Q(0)]*n
        for i, v in zip(rest, inv):
            u[i] = sum(x*row[j] for x, j in zip(v, rest))
        assert max(u[i] for i in rest) < 0 and u[root] == 0
        assert matrix(k, [[x] for x in u]) == [[x] for x in row]
        left = [sum(x*t for x, t in zip(line, u)) for line in r]
        right = [sum(row[i]*q[i][j] for i in range(n)) for j in range(n)]
        assert left == right
        candidates += 1
        if min(left[j] for j in rest) < 0:
            continue
        transferred += 1
        m = max(u[i] for i in rest)
        for y in rest:
            if u[y] < m:
                continue
            ties += 1
            assert sum(r[y][j]*(m-u[j]) for j in rest) <= r[y][root]*(-m)
        if row == k[root]:
            assert all(u[i] == -1 for i in rest)
    print("exceptional leaf, trial rows", candidates, "nonnegative off root",
          transferred, "maximizers checked", ties)


def conditioning():
    """K_4,9 has rational killed eigenvectors for the sets chosen here."""
    v = list(range(13))
    a = graph(13, [(i, j) for i in range(4) for j in range(4, 13)])
    d = list(map(len, a))
    volume = sum(d)
    w = [[Q(int(j in a[i]), d[i]) for j in v] for i in v]
    pi = [Q(x, volume) for x in d]
    trials = 0

    def eigen(left, right):
        # Keep left^2 vertices on the first side and right^2 on the second.
        # The discrete survival eigenvalue is left*right/6.
        alive = list(range(left*left))+list(range(4, 4+right*right))
        lam = Q(left*right, 6)
        raw = [Q(2*right, 3*left) if i < 4 else Q(1) for i in v]
        mass = sum(pi[i]*raw[i] for i in alive)
        g = [raw[i]/mass if i in alive else Q(0) for i in v]
        assert all(sum(w[i][j]*g[j] for j in v) == lam*g[i] for i in alive)
        return alive, lam, g

    cases = [eigen(i, j) for i in (1, 2) for j in (1, 2, 3)]
    for alive, lam, g in cases:
        transformed = [[w[i][j]*g[j]/(g[i]*lam) if g[i] else Q(0)
                        for j in v] for i in v]
        for i in alive:
            assert sum(transformed[i]) == 1
            for j in alive:
                assert (pi[i]*g[i]**2*transformed[i][j]
                        == pi[j]*g[j]**2*transformed[j][i])
        for subset, lam2, g2 in cases:
            if not set(subset) < set(alive):
                continue
            extra = set(alive)-set(subset)
            lhs = volume*(lam-lam2)*sum(pi[i]*g[i]*g2[i] for i in v)
            rhs = sum(g[i]*sum(g2[j] for j in a[i]) for i in extra)
            assert lhs == rhs  # (10) with all the extra marks summed
            for start in subset:
                base = [Q(int(j == start)) for j in v]
                actual = base[:]
                for step in range(6):
                    assert all(actual[j]*g[start]*lam**step == base[j]*g[j] for j in v)
                    # Compare (15) with conditioning on the jump number.
                    # The time-changed jump rate in (13) is V*lam.
                    for i in extra:
                        rate1 = (volume*lam*sum(actual[j]*transformed[j][i] for j in v)
                                 / sum(actual))
                        rate2 = (volume*g[i]*sum(base[j]*w[j][i] for j in v)
                                 / sum(base[j]*g[j] for j in v))
                        assert rate1 == rate2
                        trials += 1
                    base = [sum(base[i]*w[i][j] for i in subset) if j in subset else Q()
                            for j in v]
                    actual = [sum(actual[i]*transformed[i][j] for i in subset)
                              if j in subset else Q() for j in v]
    print("killed eigensystems", len(cases), "conditional rates", trials)


if __name__ == "__main__":
    conditioning()
    all_small()
    exceptional_leaf()
