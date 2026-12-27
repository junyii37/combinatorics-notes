"""Independent all-integer check for the finite part of fibonacci.md."""

from fractions import Fraction

BITS = 384
S = 1 << BITS
BOUNDS = (0, 192, 58, 35, 12, 5, 3, 2, 1)


def log_unit(a, b):
    """Bounds at scale S on log(a/b), b <= a <= 2*b."""
    assert b <= a <= 2 * b
    t = (a - b) * S // (a + b)
    x = t
    lo = 0
    for j in range(1, 52, 2):
        lo += 2 * x // j
        x = x * t * t >> (2 * BITS)
    # Each power is rounded down at most once per step at a factor <= 1/9.
    # Replacing t/S by the exact argument costs at most 3 units overall.
    return lo, lo + 200 + 3 * (t + 1) // 3**52


LOG2 = log_unit(2, 1)


def log_ratio(a, b):
    """Bounds at scale S on log(1+a/b), for nonnegative a and positive b."""
    assert a >= 0 and b > 0
    a += b
    k = a.bit_length() - b.bit_length()
    if a < (b << k):
        k -= 1
    x, y = log_unit(a, b << k)
    return x + k * LOG2[0], y + k * LOG2[1]


class I:
    __slots__ = "l", "u"

    def __init__(self, l, u):
        self.l, self.u = l, u

    def __add__(self, b):
        return I(self.l + b.l, self.u + b.u)

    def __sub__(self, b):
        return I(self.l - b.u, self.u - b.l)

    def __mul__(self, b):
        if self.l >= 0 and b.l >= 0:
            return I(self.l * b.l >> BITS, -(-self.u * b.u >> BITS))
        a1, a2 = self.l * b.l, self.l * b.u
        a3, a4 = self.u * b.l, self.u * b.u
        return I(min(a1, a2, a3, a4) >> BITS, -(-max(a1, a2, a3, a4) >> BITS))

    def __rmul__(self, n):
        assert n >= 0
        return I(self.l * n, self.u * n)

    def __truediv__(self, b):
        assert b.l > 0
        return I(
            self.l * S // (b.u if self.l >= 0 else b.l),
            -(-self.u * S // (b.l if self.u >= 0 else b.u)),
        )

    def square(self):
        a, b = self.l * self.l, self.u * self.u
        return I(0 if self.l <= 0 <= self.u else min(a, b) >> BITS, -(-max(a, b) >> BITS))


ONE, ZERO = I(S, S), I(0, 0)


def log1p_ratio(a, b):
    return I(log_ratio(a.l, b.u)[0], log_ratio(a.u, b.l)[1])


def child(C, left):
    """Use sparse polynomials. Keys count ones, coefficients count words."""
    a, b, c, d, e = C

    def transform(x, y):
        z = {j + 1: v for j, v in x.items()}
        for j, v in y.items():
            z[j + 1] = z.get(j + 1, 0) + v
        if left:
            return z, y
        return {j + 2: v for j, v in x.items()}, z

    i, k = transform(a, c)
    j, l = transform(b, d)
    return i, j, k, l, e + (1 if left else 3)


def bound(tables, k, p, n):
    q = ONE - p
    pq = p * q
    P, Q = [ONE], [ONE]
    for _ in range(2 * n):
        P.append(P[-1] * p)
        Q.append(Q[-1] * q)
    basis = [P[j] * Q[n - j] for j in range(n + 1)]
    alpha = [(j * ONE - n * p).square() - j * Q[2] - (n - j) * P[2] for j in range(n + 1)]

    def cell(poly):
        a = b = c = ZERO
        for j, v in poly.items():
            term = v * basis[j]
            a = a + term
            b = b + j * term
            c = c + term * alpha[j]
        return a, b, c

    total = ZERO
    for a, b, c, d, e in tables:
        x, y, z = zip(*(cell(t) for t in (a, b, c, d)))
        mass = sum(x, ZERO)
        det = P[e] * Q[2 * n - e]
        delta = det / mass
        r = (x[0] + x[1], x[2] + x[3])
        c = (x[0] + x[2], x[1] + x[3])
        m = ((y[0] + y[1]) / r[0], (y[2] + y[3]) / r[1])
        g = ((y[0] + y[2]) / c[0], (y[1] + y[3]) / c[1])
        avg = sum(y, ZERO) / mass
        total = total - 2 * delta * (m[0] - m[1]) * (g[0] - g[1])
        for j in range(4):
            if x[j].u == 0:
                continue
            u, v = divmod(j, 2)
            if u == v:
                total = total + z[j] * log1p_ratio(delta, x[j])
            else:
                total = total - z[j] * log1p_ratio(det, r[u] * c[v])
            if k <= 2:
                total = total - x[j] * (y[j] / x[j] - m[u] - g[v] + avg).square()
    return (total / pq).u


def prove(tables, k, n, start, targets):
    pending = [(start, Fraction(1, 2))]
    covered = Fraction(0)
    cells = 0
    while pending:
        a, b = pending.pop()
        p = I(a.numerator * S // a.denominator, -(-b.numerator * S // b.denominator))
        if 6 * (b - a) <= a and 1000 * bound(tables, k, p, n) < targets[k] * S:
            cells += 1
            covered += b - a
        else:
            assert b - a > Fraction(1, 10**6)
            m = (a + b) / 2
            pending.extend(((a, m), (m, b)))
    assert covered == Fraction(1, 2) - start
    print(
        f"k={k}  tables={len(tables)}  intervals={cells}  bound={targets[k]}/1000", flush=True
    )


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    extra = (0, 250, 130, 80, 50, 35, 25, 15, 10)
    for s, j in ((3, 2), (2, 1), (3, 1), (4, 2), (5, 2), (5, 3)):
        print(f"s={s}  j={j}", flush=True)
        first = (s, j) == (3, 2)
        targets = BOUNDS if first else extra
        start = Fraction(1, 10 if first else 200)
        tables = [({}, {j: 1}, {s - j: 1}, {}, s)]
        for k in range(1, 9):
            tables = [child(t, left) for t in tables for left in (True, False)]
            prove(tables, k, s + 2 * k, start, targets)
    assert sum(BOUNDS) + 600 + 87 <= 995
    assert 3 * (sum(extra) + 700 + 358) < 5000


if __name__ == "__main__":
    main()
