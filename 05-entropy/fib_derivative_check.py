"""Spot-check the actual curvature against the integer certificate, via entropy Hessians."""

from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from functools import cache

import verify_fib_integer as c

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
getcontext().prec = 95


def verify_at(level, s, j, k, x):
    n = s + 2 * k
    p = D(x.numerator) / x.denominator
    q = 1 - p
    # Values and first two derivatives scaled by lambda and lambda^2.
    # Work on the entropy function of whole masses, without the table covariance formula.
    P = [p**a * q ** (n - a) for a in range(n + 1)]
    dP = [P[a] * (a * q - (n - a) * p) for a in range(n + 1)]
    ddP = [
        P[a] * (a * (a - 1) * q * q - 2 * a * (n - a) * p * q + (n - a) * (n - a - 1) * p * p)
        for a in range(n + 1)
    ]

    @cache
    def entropy(poly):
        if all(y == 0 for y in poly):
            return D(0)
        a, b, d = (sum(u * v for u, v in zip(poly, A)) for A in (P, dP, ddP))
        return -(d * a.ln() + b * b / a)

    result = D(0)
    for cells in level:
        total = tuple(map(sum, zip(*cells)))
        result += sum(map(entropy, cells)) + entropy(total)
        for a, b in [(0, 1), (2, 3), (0, 2), (1, 3)]:
            result -= entropy(tuple(u + v for u, v in zip(cells[a], cells[b])))
    result /= p * q
    I = c.I(c.S * x.numerator // x.denominator, -(-c.S * x.numerator // x.denominator))
    sparse = []
    for cells in level:
        # Independently recover the determinant exponent from the determinant polynomial.
        a, b, d, e = (sum(y << (12 * i) for i, y in enumerate(cell)) for cell in cells)
        det = b * d - a * e
        assert det > 0 and det & (det - 1) == 0 and (det.bit_length() - 1) % 12 == 0
        exponent = (det.bit_length() - 1) // 12
        sparse.append(
            tuple([{i: v for i, v in enumerate(cell) if v} for cell in cells] + [exponent])
        )
    cert = D(c.bound(sparse, k, I, n)) / D(c.S)
    assert cert + D("1e-80") >= result, (s, j, k, x, result - cert)
    if k <= 2:
        assert abs(result - cert) < D("1e-17"), (s, j, k, x, result - cert)
    return result


def test(s, j):
    row = tuple(int(u == j) for u in range(s + 1))
    level = [((0,) * (s + 1), row, row[::-1], (0,) * (s + 1))]
    for k in range(9):
        vals = [
            verify_at(level, s, j, k, x)
            for x in [F(1, 2), F(1, 5), F(2, 11), F(1, 20), F(1, 200)]
        ]
        if k == 0:
            print((s, j), "initial observed maximum", float(max(vals)), flush=True)
        out = []
        for a, b, u, v in level:
            h = (0,) + tuple(x + y for x, y in zip(a, u)) + (0,)
            i = (0,) + tuple(x + y for x, y in zip(b, v)) + (0,)
            out.append((h, i, u + (0, 0), v + (0, 0)))
            out.append(((0, 0) + a, (0, 0) + b, h, i))
        level = out


for s, j in [(3, 2), (2, 1), (3, 1), (4, 2), (5, 2), (5, 3)]:
    test(s, j)
print("PASS all 270 parameter/level/seed triples.")
