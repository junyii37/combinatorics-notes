"""Check reconstruction from finishing probabilities using exact arithmetic.

Run with Python 3.10+. All labelled connected simple graphs through order 5
are included by default. Order 6 can take substantially longer.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations


def connected(adj, vertices):
    if not vertices:
        return True
    seen = set()
    todo = [min(vertices)]
    while todo:
        v = todo.pop()
        if v not in seen:
            seen.add(v)
            todo.extend((adj[v] & vertices) - seen)
    return seen == vertices


def solve(a, b):
    """Gauss-Jordan elimination over the rationals."""
    n = len(a)
    rows = [list(map(F, x + y)) for x, y in zip(a, b)]
    for i in range(n):
        p = next(k for k in range(i, n) if rows[k][i])
        rows[p], rows[i] = rows[i], rows[p]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in range(n):
            if j != i and (c := rows[j][i]):
                rows[j] = [v - c * w for v, w in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def transpose(m):
    return [list(c) for c in zip(*m)]


def finishing(adj):
    """Inclusion-exclusion on first hits. No knowledge of cut vertices."""
    n = len(adj)
    v = set(range(n))
    p = [[F(0)] * n for _ in v]
    for k in range(1, n+1):
        sign = (-1) ** (k-1)
        for s in combinations(range(n), k):
            r = sorted(v.difference(s))
            a = [[len(adj[i]) if i == j else -int(j in adj[i]) for j in r]
                 for i in r]
            b = [[int(j in adj[i]) for j in s] for i in r]
            for j in s:
                p[j][j] += sign
            for i, row in zip(r, solve(a, b)):
                for j, q in zip(s, row):
                    p[i][j] += sign * q
    assert all(row[i] == 0 and sum(row) == 1 and min(row) >= 0
               for i, row in enumerate(p))
    return p


def recover(p):
    """Return B, edges meeting cuts, and all edges when len(B) <= 3."""
    n = len(p)
    v = set(range(n))
    b = [i for i in range(n) if any(r[i] for r in p)]
    c = sorted(v - set(b))
    q = [[p[i][j] for j in b] for i in b]
    h = transpose(solve(transpose(q), [[p[i][j] for i in c] for j in b]))
    assert all(min(r) >= 0 and sum(r) == 1 for r in h)
    t = [[min(x / y for x, y in zip(row, other) if y)
          for other in h] for row in h]
    rhs = [[int(i == j) for j in c] + row for i, row in zip(c, h)]
    z = solve(t, rhs)
    edges = set()
    for i, row in zip(c, z):
        for j, val in zip(c, row):
            if val < 0:
                edges.add(tuple(sorted((i, j))))
        for j, val in zip(b, row[len(c):]):
            if val > 0:
                edges.add(tuple(sorted((i, j))))
    if len(b) > 3:
        return set(b), edges, None
    if not c:
        return set(b), edges, set(combinations(b, 2))

    # k[i,j] is the part of the trace conductance carried through C.
    k = {(i, j): sum((row[b.index(j)] for x, row in zip(c, h)
                       if tuple(sorted((x, i))) in edges), F(0))
         for i, j in combinations(b, 2)}
    # Jump probabilities of the trace, with self loops suppressed.
    jump = {(i, j): (F(1) if len(b) == 2 else p[i][next(iter(set(b) - {i, j}))])
            for i in b for j in b if i != j}
    scale = {b[0]: F(1)}
    while len(scale) < len(b):
        i, j = next((i, j) for (i, j), r in jump.items()
                    if i in scale and j not in scale and r)
        scale[j] = scale[i] * jump[i, j] / jump[j, i]
    w = {(i, j): scale[i] * jump[i, j] for i, j in k}
    factor = max(k[e] / r for e, r in w.items() if r)
    assert all(factor * w[e] - k[e] in (0, 1) for e in k)
    return set(b), edges, edges | {e for e in k if factor * w[e] > k[e]}


def check(n, edges):
    v = set(range(n))
    adj = [set() for _ in v]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    if not connected(adj, v):
        return 0
    p = finishing(adj)
    b, incident, all_edges = recover(p)
    assert b == {i for i in v if connected(adj, v - {i})}
    assert incident == {e for e in edges if not set(e) <= b}
    if len(b) <= 3:
        assert all_edges == edges
    # Check the Laplacian identity and exact support, including n=2.
    z = [[len(adj[i]) * p[i][j] - sum(p[k][j] for k in adj[i])
          for j in range(n)] for i in range(n)]
    for i, j in combinations(range(n), 2):
        assert z[i][j] == z[j][i] and z[i][j] >= 0
        assert bool(z[i][j]) == ({i, j} <= b and connected(adj, v - {i, j}))
    return len(b)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, choices=range(2, 7), default=5)
    args = parser.parse_args()
    counts = Counter()
    for n in range(2, args.max_n+1):
        pairs = list(combinations(range(n), 2))
        row = Counter()
        for m in range(n-1, len(pairs)+1):
            for e in combinations(pairs, m):
                if k := check(n, set(e)):
                    row[k] += 1
        counts.update(row)
        print(f'n={n}  connected={sum(row.values())}  by |B|={dict(sorted(row.items()))}', flush=True)
    print(f'PASS  {sum(counts.values())} labelled graphs, {counts[2]+counts[3]} full recoveries for |B| <= 3')
    examples = [
        (7, {(0,1), (1,2), (2,3), (3,4), (0,4), (0,5), (2,6)}),
        (7, {(0,1), (1,2), (0,2), (3,4), (4,5), (3,5), (2,6), (3,6)}),
        (7, {(0,1), (1,2), (0,2), (0,3), (1,4), (2,5), (5,6)}),
        (7, {(0,1), (1,2), (2,3), (3,4), (4,5), (5,6), (1,5)}),
    ]
    print('Additional order-seven examples, |B| =', [check(n, e) for n, e in examples])


if __name__ == '__main__':
    main()
