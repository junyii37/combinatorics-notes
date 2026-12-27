"""Extra starting tables for Fibonacci weights. Requires python-flint 0.9.0."""

from fractions import Fraction

from flint import arb

from verify_fibonacci import children, curvature

LIMITS = (0, 250, 130, 80, 50, 35, 25, 15, 10)


def seed(n, j):
    """Opposite cells have counts j and n-j, hence determinant magnitude (pq)^n."""
    zero = (0,) * (n + 1)
    row = tuple(int(i == j) for i in range(n + 1))
    return ((zero, row, row[::-1], zero), n)


def check(level, n, k):
    pending = [(Fraction(1, 200), Fraction(1, 2))]
    leaves = 0
    while pending:
        a, b = pending.pop()
        ok = False
        if 32 * (b - a) <= a:
            p = (arb(a.numerator) / a.denominator).union(arb(b.numerator) / b.denominator)
            q = 1 - p
            powers = [[x**j for j in range(2 * n + 1)] for x in (p, q)]
            basis = [powers[0][j] * powers[1][n - j] for j in range(n + 1)]
            bound = sum(curvature(polys, e, basis, powers, p, q, n, k) for polys, e in level)
            ok = bound.is_finite() and 1000 * bound < LIMITS[k]
        if ok:
            leaves += 1
        elif b - a < Fraction(1, 10**7):
            raise ArithmeticError((k, a, b, bound))
        else:
            mid = (a + b) / 2
            pending.extend(((a, mid), (mid, b)))
    print(f"k={k}  tables={len(level)}  intervals={leaves}  bound={LIMITS[k]}/1000", flush=True)


if __name__ == "__main__":
    for n0, j in [(2, 1), (3, 1), (4, 2), (5, 2), (5, 3)]:
        print(f"n0={n0}  j={j}", flush=True)
        level = [seed(n0, j)]
        for k in range(1, 9):
            level = [m for parent in level for m in children(parent)]
            check(level, n0 + 2 * k, k)
