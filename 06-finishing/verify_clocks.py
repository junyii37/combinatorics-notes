"""Check the clock identities against a full visited-set recursion.

Run with assertions enabled. The size bound in clocks.md is analytic.
No equality of the tree and augmented finishing matrices is assumed here.
"""

from fractions import Fraction as Q
from itertools import combinations

from verify import finishing
from verify_siblings import escape, grow


def rates(graph):
    """Signed exponents of each local last-discovery density."""
    vertices = range(len(graph))
    terms, single, pair = [], {}, {}
    for k in range(1, len(graph) + 1):
        for A in combinations(vertices, k):
            r = escape(graph, [v for v in vertices if v not in A])
            h = [1 + sum(r[w] for w in graph[v]) if v in A else Q(0)
                 for v in vertices]
            lam = sum(h, Q(0))
            assert lam == len(graph) - sum(r)
            terms.append((lam, [(-1)**(k-1) * x for x in h]))
            if k == 1:
                single[A[0]] = lam, r
            if k == 2:
                pair[A] = lam
    assert sum(sum(row) / lam for lam, row in terms) == 1
    M = max(lam for lam, _ in single.values())
    totals = [Q(0)] * len(graph)
    for (u, v), joint in pair.items():
        a, ra = single[u]
        b, rb = single[v]
        D = a + b - joint
        assert a * (1-rb[u]) == b * (1-ra[v])
        assert 0 <= D <= 2 * M / 3
        assert D <= a * (1-rb[u]) + b * (1-ra[v])
        totals[u] += D
        totals[v] += D
    assert max(totals) <= 2 * M**2
    return terms


def check(graph, terms, lengths):
    """Adjoin a cone and disjoint outside paths with given lengths."""
    c = len(graph)
    g = [set(row) | {c} for row in graph] + [set(range(c))]
    outside = []
    # Each path of length l has one target with arrival rate 1/l.
    G = [(Q(0), 1)]
    for length in lengths:
        last = c
        for _ in range(length):
            g[last].add(len(g))
            g.append({last})
            last = len(g) - 1
        outside.append(last)
        G += [(q + Q(1, length), -a) for q, a in G]
    p = finishing(g)
    delta = [sum(p[x][y] - p[c][y] for y in outside) for x in range(c)]
    b, J = [Q(0)] * c, [Q(0)] * c
    for lam, h in terms:
        integral = sum(a / (q + lam) for q, a in G)
        derivative = sum(-q * a / (q + lam) for q, a in G)
        for i in range(c):
            b[i] += h[i] * integral
            J[i] += h[i] * derivative
    for i in range(c):
        assert b[i] == p[c][i]
        assert J[i] == delta[i] + sum(delta[i] - delta[v] for v in graph[i])


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    graphs = [(frozenset(),)]
    total = 0
    for n in range(1, 7):
        if n > 1:
            graphs = grow(graphs)
        cases = ((1,), (2,), (1, 2)) if n <= 4 else ((1,), (2,))
        for graph in graphs:
            terms = rates(graph)
            for lengths in cases:
                check(graph, terms, lengths)
                total += 1
        print(f'n={n}  connected={len(graphs)}  outside patterns={len(cases)}',
              flush=True)
    assert 13 * 29 * 9 * 10**4 * 42**6 < 10**18
    print(f'PASS  {total} full finishing matrices, exact arithmetic')


if __name__ == '__main__':
    main()
