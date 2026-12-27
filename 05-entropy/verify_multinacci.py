"""Finite part for multinacci weights. Requires python-flint 0.9.0."""

from fractions import Fraction

from flint import arb

from verify_fibonacci import add, curvature
from verify_fibonacci_initial import seed

LIMITS = (560, 120, 40, 20, 10, 5)


def children(matrix, d):
    (a, b, c, f), e = matrix

    def shift(z, i):
        return (0,) * i + z + (0,) * (d - i)

    x, y = add(a, c), add(b, f)
    yield ((shift(x, d - 1), shift(y, d - 1), shift(c, 0), shift(f, 0)), e + d - 1)
    yield ((shift(a, d), shift(b, d), shift(x, 1), shift(y, 1)), e + d + 1)


def check(level, d, k):
    n = d * (k + 1) + 1
    pending = [(Fraction(1, 12), Fraction(1, 2))]
    leaves = 0
    while pending:
        a, b = pending.pop()
        ok = False
        if 64 * (b - a) <= a:
            p = (arb(a.numerator) / a.denominator).union(arb(b.numerator) / b.denominator)
            q = 1 - p
            powers = [[x**j for j in range(2 * n + 1)] for x in (p, q)]
            basis = [powers[0][j] * powers[1][n - j] for j in range(n + 1)]
            bound = sum(curvature(polys, e, basis, powers, p, q, n, k) for polys, e in level)
            ok = bound.is_finite() and 1000 * bound < LIMITS[k]
        if ok:
            leaves += 1
        elif b - a < Fraction(1, 10**7):
            raise ArithmeticError((d, k, a, b, bound))
        else:
            mid = (a + b) / 2
            pending.extend(((a, mid), (mid, b)))
    print(
        f"d={d}  k={k}  tables={len(level)}  intervals={leaves}  bound={LIMITS[k]}/1000",
        flush=True,
    )


if __name__ == "__main__":
    for d in range(3, 10):
        level = [seed(d + 1, d)]
        for k in range(6):
            check(level, d, k)
            level = [m for parent in level for m in children(parent, d)]
