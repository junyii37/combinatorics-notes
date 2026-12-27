"""Test the excursion and resistance identities and the clique with a path.

Run python3 -ESB verify_collision.py with verify_cuts.py in this directory.
The proof of the asymptotic theorem is independent of these tests.
"""
from fractions import Fraction as F
from itertools import combinations
from verify_cuts import connected, finishing, solve


def graph(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def grounded(adj, vertices):
    """Expected occupation up to exit, in the rate-one edge clock."""
    v = sorted(vertices)
    a = [[len(adj[i]) if i == j else -int(j in adj[i]) for j in v] for i in v]
    inv = solve(a, [[int(i == j) for i in v] for j in v])
    return {i: dict(zip(v, row)) for i, row in zip(v, inv)}


def excursion(adj, y, blocks):
    """Propagate arrivals on a marked set until it is full or y is reached."""
    n = len(adj)
    states = {frozenset([i]): {i: F(1)} for i in adj[y]}
    occupation = [F(0)]*n
    for _size in range(1, n-1):
        layer = {}
        for mask, weights in states.items():
            green = blocks[mask]
            for i in mask:
                visits = sum(w*green[j][i] for j, w in weights.items())
                occupation[i] += visits
                for k in adj[i] - mask - {y}:
                    row = layer.setdefault(mask | {k}, {})
                    row[k] = row.get(k, F(0))+visits
        states = layer
    # The surviving paths just completed coverage of all vertices except y.
    last = [F(0)]*n
    for mask, weights in states.items():
        assert len(mask) == n-1
        for k, w in weights.items():
            last[k] += w
    return occupation, last


def check(adj):
    n = len(adj)
    v = frozenset(range(n))
    prob = finishing(adj)
    blocks = {frozenset(s): grounded(adj, s)
              for k in range(1, n) for s in combinations(v, k)}
    r = [[F(0) if i == j else blocks[v-{j}][i][i] for j in v] for i in v]
    for y in v:
        p = [row[y] for row in prob]
        c = sum(p[i] for i in adj[y])
        d = [len(adj[i])*p[i]-sum(p[j] for j in adj[i]) for i in v]
        assert d[y] == -c and sum(d) == 0
        occ, last = excursion(adj, y, blocks)
        assert sum(last) == c
        assert sum((p[i]-p[j])**2 for i in v for j in adj[i] if i < j) <= c
        for i in v-{y}:
            assert c*r[i][y] <= 1
            assert occ[i] == 1-p[i]
            assert last[i] == d[i] >= 0
            assert r[i][y] == r[y][i]
            for j in v-{y}:
                value = blocks[v-{y}][i][j]
                assert 2*value == r[i][y]+r[j][y]-r[i][j]
                assert p[i]*r[j][y] <= value
                assert r[j][y]*p[i]**2 <= p[j]*r[i][y]
                assert c*r[i][j] <= 2-p[i]-p[j]
        for i in v:
            for j in adj[i]:
                assert abs(p[i]-p[j]) <= c


def small():
    for n in range(3, 6):
        count = 0
        pairs = list(combinations(range(n), 2))
        for e in range(n-1, len(pairs)+1):
            for edges in combinations(pairs, e):
                a = graph(n, edges)
                if connected(a, set(range(n))):
                    check(a)
                    count += 1
        print("order", n, "graphs", count, "reversed columns", n*count)


def clique_path(m, l):
    """The hub has label 0, ordinary labels 1 to m-1, the tip is n-1."""
    n = m+l
    pairs = set(combinations(range(m), 2))
    pairs.add((0, m))
    pairs.update((i, i+1) for i in range(m, n-1))
    return graph(n, pairs)


def formula(m, l):
    beta = F(1, 1+l*m)
    a = F(1)
    for k in range(1, m-1):
        a *= k/(k+beta)
    b = a*l*(m-1)/(1+l*(m-1))
    n = m+l
    matrix = []
    for x in range(n):
        ordinary = 0 < x < m
        tip = a if ordinary else b if x == 0 else b*(n-x-1)/l
        share = (1-tip)/(m-1-int(ordinary))
        row = [share if 0 < j < m and j != x else F(0) for j in range(n)]
        row[n-1] = tip
        assert sum(row) == 1 and row[x] == 0
        matrix.append(row)
    return matrix


def exact_examples():
    count = 0
    for n in range(4, 10):
        for m in range(3, n):
            l = n-m
            p = formula(m, l)
            assert p == finishing(clique_path(m, l))
            # The hub column and each interior vertex on the path are zero.
            assert all(not row[0] and not any(row[m:-1]) for row in p)
            count += 1
    print("clique with path, exact matrices", count, "through order 9")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    small()
    exact_examples()
    print("PASS")
