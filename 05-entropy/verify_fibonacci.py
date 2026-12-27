"""Certified bounds for Fibonacci weights. Requires python-flint 0.9.0."""

from fractions import Fraction

from flint import arb, ctx

ctx.prec = 96
LIMITS = (0, 192, 58, 35, 12, 5, 3, 2, 1)  # units of 1/1000


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def children(matrix):
    """A polynomial is a tuple of counts indexed by the number of ones."""
    (a, b, c, d), e = matrix  # determinant magnitude is p^e q^(2n-e)
    x, y = (0,) + add(a, c) + (0,), (0,) + add(b, d) + (0,)
    yield ((x, y, c + (0, 0), d + (0, 0)), e + 1)
    yield (((0, 0) + a, (0, 0) + b, x, y), e + 3)


def phi(z):
    return z.log1p() / z


def curvature(polys, e, basis, powers, p, q, n, k):
    def evaluate(poly):
        terms = [(i, b * v) for i, (v, b) in enumerate(zip(poly, basis)) if v]
        if not terms:
            return arb(0), arb(0), arb(0)
        x = sum(t for _, t in terms)
        mean = sum(i * t for i, t in terms) / x
        alpha = sum(t * ((i - n * p) ** 2 - i * q * q - (n - i) * p * p) for i, t in terms) / x
        return x, mean, alpha

    cells = list(map(evaluate, polys))
    total = sum(x for x, _, _ in cells)
    det = powers[0][e] * powers[1][2 * n - e]
    delta = det / total

    def margin(i, j):
        a, u, _ = cells[i]
        b, v, _ = cells[j]
        return a + b, (a * u + b * v) / (a + b)

    rows = (margin(0, 1), margin(2, 3))
    cols = (margin(0, 2), margin(1, 3))
    mean = sum(x * u for x, u, _ in cells) / total
    bound = -2 * (rows[0][1] - rows[1][1]) * (cols[0][1] - cols[1][1]) * delta
    for i, (x, u, alpha) in enumerate(cells):
        if x.is_zero():
            continue
        r, a = rows[i // 2]
        c, b = cols[i % 2]
        if i in (0, 3):
            z = delta / x
            weight = -phi(z.lower()).union(phi(z.upper()))
        else:
            z = det / (r * c)
            lo, hi = z.lower(), z.upper()
            weight = ((1 + lo) * phi(lo)).union((1 + hi) * phi(hi))
        bound -= delta * weight * alpha
        if k <= 2:
            bound -= x * (u - a - b + mean) ** 2
    return bound / (p * q)


def check(level, k):
    n = 2 * k + 3
    pending = [(Fraction(1, 10), Fraction(1, 2))]
    leaves = 0
    while pending:
        a, b = pending.pop()
        p = (arb(a.numerator) / a.denominator).union(arb(b.numerator) / b.denominator)
        q = 1 - p
        ok = False
        if 64 * (b - a) <= 1:
            powers = [[x**j for j in range(2 * n + 1)] for x in (p, q)]
            basis = [powers[0][j] * powers[1][n - j] for j in range(n + 1)]
            bound = sum(curvature(polys, e, basis, powers, p, q, n, k) for polys, e in level)
            ok = bound.is_finite() and 1000 * bound < LIMITS[k]
        if ok:
            leaves += 1
        elif b - a < Fraction(1, 1000000):
            raise ArithmeticError((k, a, b, bound))
        else:
            mid = (a + b) / 2
            pending.extend(((a, mid), (mid, b)))
    print(f"k={k}  tables={len(level)}  intervals={leaves}  bound={LIMITS[k]}/1000", flush=True)


if __name__ == "__main__":
    zero = (0, 0, 0, 0)
    level = [((zero, (0, 0, 1, 0), (0, 1, 0, 0), zero), 3)]
    for k in range(1, 9):
        level = [m for parent in level for m in children(parent)]
        check(level, k)
