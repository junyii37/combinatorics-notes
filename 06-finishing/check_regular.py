"""Exact checks for regular sparse complements. Run python3 -ESB check_regular.py."""

from collections import defaultdict
from fractions import Fraction as Rat
from itertools import combinations
from math import factorial, lcm, log
from decimal import Decimal


def solve(matrix, rhs):
    """Fraction-free elimination for symmetric positive definite integer matrices."""
    n = len(rhs)
    mat = [list(row) + [b] for row, b in zip(matrix, rhs)]
    prev = 1
    for i in range(n):
        pivot = mat[i][i]
        assert pivot > 0
        for j in range(i + 1, n):
            a = mat[j][i]
            for k in range(i + 1, n + 1):
                mat[j][k], rem = divmod(pivot * mat[j][k] - a * mat[i][k], prev)
                assert rem == 0
        prev = pivot
    out = [0] * n
    for i in reversed(range(n)):
        out[i] = Rat(mat[i][n] - sum(mat[i][j] * out[j] for j in range(i + 1, n)), mat[i][i])
    return out


def marked(n):
    for mask in range(1 << n):
        yield tuple(i for i in range(n) if mask >> i & 1)


def laplacian(n, edges):
    L = [[0] * n for _ in range(n)]
    for i, j, w in edges:
        L[i][j] -= w
        L[j][i] -= w
        L[i][i] += w
        L[j][j] += w
    return L


def submatrix(mat, indices):
    return [[mat[i][j] for j in indices] for i in indices]


def cycle_edges(start, size):
    return [(start + i, start + (i + 1) % size, 1) for i in range(size)]


def direct_difference():
    """Use the first-hit equations on all marked sets, with no component grouping."""
    n = 14
    F = laplacian(n, sum((cycle_edges(i, s) for i, s in ((0, 3), (3, 3), (6, 4), (10, 4))), []))
    H = [[n * (i == j) - 1 - F[i][j] for j in range(n)] for i in range(n)]
    total = 0
    for S in marked(n):
        if (3 not in S and 10 not in S) or (0 in S and 6 in S):
            continue
        T = [v for v in range(n) if v not in S]
        rhs = [-H[v][3] * (3 in S) + H[v][10] * (10 in S) for v in T]
        sol = dict(zip(T, solve(submatrix(H, T), rhs)))
        total += (-1) ** (len(S) - 1) * (sol.get(0, 0) - sol.get(6, 0))
    return total


def cycle_terms(n, s):
    """Signed total rate C and the marked endpoint factor c_0 on one cycle."""
    L = laplacian(s, cycle_edges(0, s))
    mat = [[n * (i == j) - L[i][j] for j in range(s)] for i in range(s)]
    terms = []
    for S in marked(s):
        T = [i for i in range(s) if i not in S]
        q = dict(zip(T, solve(submatrix(mat, T), [1] * len(T))))
        c = {i: 1 + sum(L[i][j] * q[j] for j in T) for i in S}
        terms.append((sum(c.values()), (-1) ** len(S), c.get(0, 0)))
    return terms


def multiply(p, q):
    result = defaultdict(int)
    for i, a in p.items():
        for j, b in q.items():
            result[i + j] += a * b
    return {k: c for k, c in result.items() if c}


def cycle_polynomials(terms, denom):
    f, d = defaultdict(int), defaultdict(int)
    for rate, sign, endpoint in terms:
        e = int(rate * denom)
        f[e] += sign
        d[e] += sign * int(endpoint * denom)
    return f, d


def scale_difference(r):
    """r triangles and two squares. Enclose n^8 times the mixed row difference."""
    n = 3 * r + 8
    tri, sq = cycle_terms(n, 3), cycle_terms(n, 4)
    den = lcm(*(v.denominator for rate, _, endpoint in tri + sq for v in (rate, endpoint)))
    f3, d3 = cycle_polynomials(tri, den)
    f4, d4 = cycle_polynomials(sq, den)
    diff = defaultdict(int, multiply(d3, f4))
    for e, c in multiply(d4, f3).items():
        diff[e] -= c
    square = multiply(diff, diff)
    assert min(square) > 0
    if r == 2:
        raw = sum(Rat(c, den * e) for e, c in square.items())
        assert raw == direct_difference() and raw > 0
    # Expand f3^(r-2) using its four exponents. Each signed term is
    # rounded down separately, giving a rigorous one-sided interval.
    assert len(f3) == 4 and f3[0] == 1
    (a, ca), (b, cb), (c, cc) = [(e, v) for e, v in f3.items() if e]
    N = r - 2
    fac = [factorial(i) for i in range(N + 1)]
    multiplier = 10 ** 26
    common = n ** 8 * multiplier
    lower, count = 0, 0
    sq_terms = [(e * den, v) for e, v in square.items()]
    for i in range(N + 1):
        for j in range(N + 1 - i):
            for k in range(N + 1 - i - j):
                mult = fac[N] // (fac[i] * fac[j] * fac[k] * fac[N - i - j - k])
                shift = den * (i * a + j * b + k * c)
                coeff = mult * ca ** i * cb ** j * cc ** k * common
                lower += sum((coeff * v) // (shift + e) for e, v in sq_terms)
                count += len(sq_terms)
    assert lower > 0 and count < 10 ** 11
    left = Decimal(lower) / multiplier
    right = Decimal(lower + count) / multiplier
    assert f"{left:.10f}" == f"{right:.10f}"
    return f"{left:.10f}", float(left) / (log(n) ** 2)


def check_passages():
    """All labelled simple internal graphs of orders three through five."""
    checked = 0
    for s in range(3, 6):
        edge_list = list(combinations(range(s), 2))
        subsets = list(marked(s))
        for mask in range(1 << len(edge_list)):
            graph = [(i, j, 1) for bit, (i, j) in enumerate(edge_list) if mask >> bit & 1]
            L = laplacian(s, graph)
            for D in (3, 8):
                mat = [[D * (i == j) + L[i][j] for j in range(s)] for i in range(s)]
                probs = []
                for S in subsets:
                    T = [v for v in range(s) if v not in S]
                    q = solve(submatrix(mat, T), [D] * len(T))
                    probs.append(Rat(sum(q), s))
                h = [1 - probs[1 << i] for i in range(s)]
                for i, p in enumerate(h):
                    d = D + L[i][i]
                    assert Rat(s + D, 4 * s * D) <= Rat(d, s * (D + 1)) <= p <= Rat(d, s * D)
                for k in (1, 2, 5):
                    terms = [(-1) ** len(S) * p ** k for S, p in zip(subsets, probs)]
                    F = sum(terms)
                    R = [-sum(a for a, S in zip(terms, subsets) if y in S) for y in range(s)]
                    assert F >= 0 and min(R) >= 0
                    mid = sum(
                        (Rat(1, s) / (1 - p) + Rat(1, D))
                        * sum((1 - p) ** (-j) for j in range(k)) * R[i]
                        for i, p in enumerate(h)
                    )
                    assert F <= mid <= 4 * sum(R) / (1 - max(h)) ** k
                    checked += 1
    return checked


def grounded_resistance(L, ground, z):
    T = [v for v in range(len(L)) if v not in ground]
    q = solve(submatrix(L, T), [int(v == z) for v in T])
    return q[T.index(z)]


def check_quotients():
    """Compare the quotient computation with pinned potentials on the full graph."""
    instances = [
        ((3, 4, 5, 4), [(0, 1), (1, 2), (2, 3)]),
        ((3, 6, 3, 4), [(0, 1), (1, 2), (2, 3), (0, 3)]),
        ((4, 4, 3, 4, 5), [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (1, 3)]),
    ]
    checked = 0
    for sizes, edges in instances:
        m, n = len(sizes), sum(sizes)
        parts = [range(sum(sizes[:i]), sum(sizes[:i + 1])) for i in range(m)]
        quotient = laplacian(m, [(i, j, sizes[i] * sizes[j]) for i, j in edges])
        full_edges = [(u, v, 1) for i, j in edges for u in parts[i] for v in parts[j]]
        full_edges.extend((v, v + 1, 1) for part in parts for v in part[:-1])
        full = laplacian(n, full_edges)
        assert sum(sizes[i] * sizes[j] * grounded_resistance(quotient, {i}, j)
                   for i, j in edges) == m - 1
        for i, j in edges + [(b, a) for a, b in edges]:
            R = grounded_resistance(quotient, {i}, j)
            db = quotient[j][j] // sizes[j]
            for z in parts[j]:
                q = solve(submatrix(full, parts[j]), [int(v == z) for v in parts[j]])
                eta = q[z - parts[j].start] - Rat(1, sizes[j] * db)
                assert R + eta == grounded_resistance(full, parts[i], z)
                checked += 1
    assert 20 ** 20 * 141 ** 39 < 13 ** 20 * 176 ** 39
    return checked


def main():
    print("Passage inequalities checked:", check_passages())
    print("Grounded resistance identities checked:", check_quotients())
    print("Two squares and r triangles")
    print("n     r     n^8 mixed difference    divided by (log n)^2")
    for r in (2, 4, 8, 16, 32, 64):
        val, scaled = scale_difference(r)
        print(f"{3*r+8:3d}   {r:2d}    {val:>19s}    {scaled:10.6f}")
    print("At n = 14 the grouped and direct first-hit answers agree exactly.")


if __name__ == "__main__":
    main()
