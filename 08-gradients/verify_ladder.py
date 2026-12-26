#!/usr/bin/env python3
"""Unweighted disk maps for Nie, Conjecture 2. No third-party dependencies."""
from collections import Counter
from fractions import Fraction
from verify import check_connectivity, harmonic_coordinates

A, B, C, Z = range(4)


def ladder(m):
    assert m >= 1
    x = [4+2*i for i in range(m+1)]
    y = [5+2*i for i in range(m+1)]
    graph = [set() for _ in range(2*m+6)]
    edges = [(A, B), (B, C), (C, A), (A, Z), (A, x[0]), (A, y[0]),
             (Z, x[0]), (Z, y[0])]
    edges += [(B, u) for u in x] + [(C, v) for v in y]
    edges += list(zip(x, x[1:])) + list(zip(y, y[1:]))
    arrows = list(zip(y[1:], x[1:]))
    for u, v in edges + arrows:
        assert u != v and v not in graph[u]
        graph[u].add(v)
        graph[v].add(u)

    faces = [(A, C, B), (A, B, x[0]), (A, x[0], Z), (A, Z, y[0]), (A, y[0], C),
             (Z, x[0], x[1], y[1], y[0]), (B, C, y[-1], x[-1])]
    for j in range(1, m+1):
        faces += [(B, x[j], x[j-1]), (C, y[j-1], y[j])]
        if j >= 2:
            faces.append((x[j-1], x[j], y[j], y[j-1]))
    return graph, arrows, faces


def check_embedding(graph, faces):
    """Check all darts, each vertex link and Euler characteristic on the sphere."""
    n = len(graph)
    darts = {(u, v) for u in range(n) for v in graph[u]}
    counts = Counter()
    links = [dict() for _ in graph]
    for face in faces:
        assert len(set(face)) == len(face) >= 3
        for j, v in enumerate(face):
            u, w = face[j-1], face[(j+1) % len(face)]
            counts[u, v] += 1
            links[v][u] = w
    assert counts == Counter(darts)
    for u, link in enumerate(links):
        first = v = min(graph[u])
        seen = set()
        while v not in seen:
            seen.add(v)
            v = link[v]
        assert v == first and seen == graph[u]
    assert n-len(darts)//2+len(faces) == 2


def check(m):
    g, arrows, faces = ladder(m)
    assert sum(map(len, g)) == 2*(5*m+10)
    assert len(faces)-1 == 3*m+5
    assert len(arrows) == m and len({v for e in arrows for v in e}) == 2*m
    assert all(u >= 3 and v >= 3 and u in g[v] for u, v in arrows)
    check_embedding(g, faces)
    if m <= 32:
        check_connectivity(g)
    # Three boundary basis functions, obtained from the original graph.
    # harmonic_coordinates also checks the uneliminated vertex equations.
    h = harmonic_coordinates(g)
    for u, v in arrows:
        assert tuple(3*(b-a) for a, b in zip(h[u], h[v])) == (0, 1, -1)
    # The same difference holds at the missing top rung.
    assert tuple(b-a for a, b in zip(h[5], h[4])) == (0, Fraction(1, 3), Fraction(-1, 3))
    return len(g), len(arrows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    runs = list(range(1, 33)) + [64, 128, 256, 512]
    totals = [check(m) for m in runs]
    print("Disk embedding and exact harmonic equations checked for m=1,...,32,64,128,256,512.")
    print("Every two-vertex deletion checked for m=1,...,32.")
    print(f"PASS. {len(runs)} graphs, {sum(v for v, _ in totals)} vertices, "
          f"{sum(e for _, e in totals)} marked edges. Common difference (B-C)/3.")
