"""Finite checks of the construction for Xin Nie, arXiv:2612.40591, Conjecture 2.
Only the Python standard library is required. Boundary vertices are 0, 1, 2.
"""
from fractions import Fraction as Q
from itertools import combinations


def build(level):
    graph = [set() for _ in range(3)]
    arrows = []

    def insert(a, b, c, k):
        x, y, z, w = range(len(graph), len(graph) + 4)
        graph.extend(set() for _ in range(4))
        rim = [b, x, y, z, w, c]
        edges = list(zip(rim, rim[1:] + rim[:1]))
        edges += [(a, v) for v in rim] + [(b, y), (c, z)]
        for i, j in edges:
            graph[i].add(j)
            graph[j].add(i)
        if k == 1:
            arrows.extend([(y, x), (w, z)])
        else:
            for face in [(a, x, y), (b, x, y), (a, z, w), (c, z, w)]:
                insert(*face, k - 1)

    insert(0, 1, 2, level)
    return graph, arrows


def check_connectivity(graph):
    # Deleting any two vertices suffices for these graphs of order >= 4.
    vset = set(range(len(graph)))
    for left, right in combinations(vset, 2):
        rest = vset - {left, right}
        stack = [rest.pop()]
        while stack:
            new = graph[stack.pop()] & rest
            rest.difference_update(new)
            stack.extend(new)
        assert not rest


def harmonic_coordinates(graph):
    # Direct sparse elimination in reverse vertex order. Each interior row
    # is deg(i)*h_i - sum_{j adjacent to i} h_j = 0, with three free terminals.
    row = {}
    for i in range(3, len(graph)):
        row[i] = {j: Q(-1) for j in graph[i]}
        row[i][i] = Q(len(graph[i]))
    for i in reversed(row):
        pivot = row[i].pop(i)
        assert pivot > 0
        for j in row[i]:
            if j < 3:
                continue
            factor = row[j].pop(i) / pivot
            for k, t in row[i].items():
                row[j][k] = row[j].get(k, 0) - factor*t
        row[i] = {j: -t/pivot for j, t in row[i].items()}
    h = [tuple(Q(j == i) for j in range(3)) for i in range(3)]
    for i in row:
        h.append(tuple(sum(t*h[j][r] for j, t in row[i].items()) for r in range(3)))
    # Verify the original equations before testing equality of gradients.
    for i in row:
        for r in range(3):
            assert h[i][r]*len(graph[i]) == sum(h[j][r] for j in graph[i])
    return h


def main():
    multipliers = (Q(1, 14), Q(1, 258), Q(3, 17284), Q(3, 453806))
    for k, expected in enumerate(multipliers, start=1):
        graph, arrows = build(k)
        assert len(graph) == 3 + 4*(4**k-1)//3
        assert len({frozenset(edge) for edge in arrows}) == len(arrows) == 2*4**(k-1)
        assert all(u in graph[v] and min(u,v) >= 3 for u,v in arrows)
        if k <= 3:
            check_connectivity(graph)
        h = harmonic_coordinates(graph)
        gradients = {tuple(b-a for a,b in zip(h[u],h[v])) for u,v in arrows}
        assert len(gradients) == 1
        ((a,b,c),) = gradients
        assert a == 0 and b == -c and b > 0
        assert b == expected
        print(f"k={k}, vertices={len(graph)}, arrows={len(arrows)}, gradient={b}*(B-C)")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without Python optimization flags.')
    main()
