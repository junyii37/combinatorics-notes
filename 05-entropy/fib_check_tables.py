"""Independent exact comparison of endpoint tables by weighted dynamic programming."""

from collections import Counter
from fractions import Fraction as F
from math import gcd

N = 16
# Counts by weight encode integer polynomials in t=p/(1-p).
# No coefficient of a product exceeds 4^N.
t = 1 << (2 * N + 1)


def seed(n, j, swap=False):
    a, b = t**j, t ** (n - j)
    return (a, 0, 0, b) if swap else (0, a, b, 0)


def children(c):
    a, b, d, e = c
    return [(t * (a + d), t * (b + e), d, e), (t * t * a, t * t * b, t * (a + d), t * (b + e))]


def expected(fams, n):
    rows = []
    for s, j, swap in fams:
        if s > n or (n - s) % 2:
            continue
        level = [seed(s, j, swap)]
        for i in range((n - s) // 2):
            level = [child for x in level for child in children(x)]
        rows.extend(level)
    return Counter(rows)


def check(weights, fams):
    p = {0: (1, 0), weights[0]: (0, t)}
    count = 0
    for n, w in enumerate(weights[1:], 2):
        q = {}
        rows = []
        for s in set(p).union(i + w for i in p):
            a, b = p.get(s, (0, 0))
            d, e = p.get(s - w, (0, 0))
            if a * e != b * d:
                rows.append((a, b, t * d, t * e))
            q[s] = a + t * d, b + t * e
        assert Counter(rows) == expected(fams, n), (weights, n, len(rows), fams)
        count += len(rows)
        p = q
    return count


def expand(w):
    while len(w) < N:
        w.append(w[-1] + w[-2])
    return w


def tails(x, k, v, n):
    # Coefficients of B_j(v) or C_j(v) for j=k+l use l=0,1,2.
    def f(j):
        m = 2 * j + n
        return 2 * (m - 1) * (m - 2) + F(m, 2) * (1 + m * v) + 2 * (j + 1) ** 2

    a, b, c = (f(k + j) for j in range(3))
    return x**k * (
        a / (1 - x) + (b - a) * x / (1 - x) ** 2 + (c - 2 * b + a) * x * x / (1 - x) ** 3
    )


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    count = cases = 0
    for a in range(1, 11):
        for b in range(1, 11):
            if gcd(a, b) != 1:
                continue
            fams = [(3, 2, False)]
            if a == b:
                fams.append((2, 1, False))
            if a == 2 * b:
                fams.append((4, 2, False))
            count += check(expand([a, b]), fams)
            cases += 1
    for c in range(1, 17):
        fams = {
            1: [(2, 1, False)],
            2: [(3, 2, False)],
            4: [(3, 1, True)],
            5: [(5, 3, False)],
            7: [(5, 2, True)],
        }
        count += check(expand([1, c, 3]), fams.get(c, []))
        cases += 1
    print(
        "table recursion passes",
        cases * (N - 1),
        "weight/length pairs,",
        count,
        "nonsingular tables",
    )
    v = [
        F(9, 100) * tails(F(1, 10), 1, F(7, 3), 3),
        F(1, 4) * tails(F(3, 8), 9, F(3, 2), 3),
        F(1, 2) * tails(F(1, 100), 1, F(6), 5),
        F(1, 2) * tails(F(3, 8), 9, F(6), 5),
    ]
    print("tail sums", v)
    assert v == [
        F(4396, 6075),
        F(2902081203, 33554432000),
        F(392237, 352836),
        F(2996677701, 8388608000),
    ]
    assert v[0] + F(12, 5) * F(9, 100) < F(199, 200)
    assert v[1] + F(908, 1000) < F(199, 200)
    assert v[2] + F(14, 1000) < F(5, 3)
    assert v[3] + F(1295, 1000) < F(5, 3)


if __name__ == "__main__":
    main()
