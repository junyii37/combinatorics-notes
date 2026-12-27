"""Exact finite checks for small-complements.md. Run python3 -ESB check_power.py."""

from collections import Counter
from itertools import combinations
from math import factorial


def subsets(seq):
    for k in range(len(seq) + 1):
        for part in combinations(seq, k):
            yield set(part)


def neighbors(n, edges):
    g = [set() for _ in range(n)]
    for i, j in edges:
        g[i].add(j)
        g[j].add(i)
    return g


def plus(*polys):
    out = Counter()
    for p in polys:
        out.update(p)
    return {a: b for a, b in out.items() if b}


def scale(c, p):
    return {a: b * c for a, b in p.items() if b * c}


def mul(p, q):
    out = Counter()
    for (a, b), v in p.items():
        for (c, d), w in q.items():
            if a + c <= 3 and b + d <= 3:
                out[a + c, b + d] += v * w
    return {a: b for a, b in out.items() if b}


def expansion(g, S):
    """Compare the residue and direct formulas through order n^-3.

    Represent a polynomial in u=1/n,h by an integer coefficient table.
    Retain powers only through u^3,h^3, including all mixed terms.
    """
    k = len(S)
    T = set(range(len(g))) - S
    one = {(0, 0): 1}
    u = {(1, 0): 1}
    z = {(0, 0): k, (0, 1): 1}
    minuszu = scale(-1, mul(z, u))

    def L_times(vec):
        return {w: len(g[w]) * vec[w] - sum(vec[v] for v in g[w] & T) for w in T}

    def polynomial_times(vec):
        return {w: plus(mul(z, vec[w]), scale(len(g[w]), vec[w]),
                        *(scale(-1, vec[v]) for v in g[w] & T))
                for w in T}

    vec = {w: one for w in T}
    q = {w: {} for w in T}
    for _ in range(3):
        vec = {w: mul(u, vec[w]) for w in T}
        q = {w: plus(q[w], vec[w]) for w in T}
        vec = polynomial_times(vec)
    c = {i: plus(one, *(scale(-1, q[w]) for w in T & g[i])) for i in S}
    D = plus(scale(-k, one), *c.values())

    b = L_times({w: 1 for w in T})
    Lb = L_times(b)
    e = sum(b.values())
    b2 = sum(x * x for x in b.values())
    bLb = sum(b[w] * Lb[w] for w in T)
    t = {i: len(g[i] & T) for i in S}
    a = {i: sum(b[w] for w in g[i] & T) for i in S}
    v = {i: sum(Lb[w] for w in g[i] & T) for i in S}
    checked = 0
    for i, y in combinations(S, 2):
        current = mul(plus(one, minuszu), mul(c[i], c[y]))
        terms = [[0] * 4 for _ in range(4)]
        for j in range(4):
            for p in range(j + 1):
                weight = (-1) ** p * (6 // factorial(p))
                for r in range(4):
                    terms[r][p] += current.get((r, j - p), 0) * weight
            current = mul(current, D)
        tt = t[i] + t[y]
        E0 = t[i] * t[y] - a[i] - a[y]
        E1 = b2 - e * tt
        # At third order the three leading monomials in the paper
        # are s*e*t_i*t_y, -s^2*e^2*(t_i+t_y)/2, s^3*e^3/6.
        J0 = k * E0 + t[i] * a[y] + t[y] * a[i] - v[i] - v[y] - E1
        J1 = k * E1 - tt * b2 + bLb + e * E0 - e**2
        J2 = (k - tt) * e**2 + 2 * e * b2
        assert terms == [
            [6, 0, 0, 0],
            [-6 * (k + tt), 6 * e, 0, 0],
            [6 * E0, 6 * E1, 3 * e**2, 0],
            [6 * J0, 6 * J1, 3 * J2, e**3],
        ]
        checked += 1
    return checked


def row_closure(g):
    """Check (13)-(15) for every candidate neighborhood with (11)."""
    n = len(g)
    V = set(range(n))
    t = max(map(len, g))
    f0 = min(map(len, g))
    low = {i for i in V if len(g[i]) == f0}
    excess = [len(row) - f0 for row in g]
    L_e = [sum(excess[i] - excess[j] for j in row) for i, row in enumerate(g)]
    rows = separated = 0
    for x in low:
        for U in subsets(V - {x}):
            D = len(U)
            M = V - U - {x} - g[x]
            if not D or not M or any(g[y] & U for y in M):
                continue
            B = sum(excess[z] for z in U)
            h = sum(excess[z] for z in g[x])
            assert sum(L_e[z] - L_e[x] for z in U) >= max(0, D - t) * h - t * B
            admitted = True
            for y in M:
                common = g[x] & g[y]
                assert all(g[z] & g[y] <= common for z in U)
                total = sum(len(g[z] & g[y]) for z in U)
                assert total <= t * len(common)
                if 2 * (D * len(common) - total) >= D:
                    admitted = False
            rows += 1
            if D > 2 * t and admitted:
                assert all(g[y] <= M for y in M)
                separated += 1
    return rows, separated


def main():
    counts = Counter()
    for n in range(3, 6):
        for edges in subsets(list(combinations(range(n), 2))):
            g = neighbors(n, edges)
            counts["labelled graphs"] += 1
            for S in subsets(range(n)):
                if len(S) >= 2:
                    counts["residue coefficient tests"] += expansion(g, S)
            rows, sep = row_closure(g)
            counts["neighborhoods"] += rows
            counts["separated"] += sep
    print("All labelled graphs on three through five vertices")
    for label, value in counts.items():
        print(label, value)
    rows = sep = 0
    for n in range(7, 13):
        for k in range(3, n - 2):
            cycles = [(i, (i + 1) % k) for i in range(k)] + [
                (i, k + (i - k + 1) % (n - k)) for i in range(k, n)
            ]
            for edges in (cycles, cycles[:-1], cycles + [(0, k)]):
                a, b = row_closure(neighbors(n, edges))
                rows += a
                sep += b
    print("Two cycles, a cycle and a path, or two cycles joined by a bridge")
    print("neighborhoods", rows)
    print("separated", sep)
    assert sep > 0


if __name__ == "__main__":
    main()
