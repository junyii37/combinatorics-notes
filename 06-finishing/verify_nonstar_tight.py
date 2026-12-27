"""Rational certificate for the alternative bound in no_enumeration.md. Run with Python 3.10+."""

from fractions import Fraction as F
from math import factorial

# Every scaled integer in the mesh recurrence represents its value divided by ONE.
ONE = 1 << 80
TAIL = 28
ALPHA = F(37, 40)
BOXES = [
    ("2", F(11, 5), F(2, 5)),
    ("3", F(13, 5), F(9, 20)),
    ("4", F(31, 10), F(6, 13)),
    ("5+", F(7, 2), F(1, 2)),
]


def floor(x):
    return x.numerator // x.denominator


def exp_bounds(x):
    """Return scaled lower and upper bounds for exp(x), |x| <= 1."""
    assert abs(x) <= 1
    if x < 0:
        lo, hi = exp_bounds(-x)
        return ONE**2 // hi, -(-ONE**2 // lo)
    total = F(1)
    for k in range(24, 0, -1):
        total = 1 + total * x / k
    lo = floor(ONE * total)
    hi = -floor(-ONE * (total + F(3, factorial(25))))
    return lo, hi


def endpoint_bounds(zeta, c, p, n, k):
    """Yield scaled lower bounds F, R and C for a single endpoint."""
    r = min((1 - k) / (2 - k), (2 - p / (1 - p) - k) / (3 - k))
    assert 0 < r <= F(1, 2)
    rnum, rden = r.numerator, r.denominator
    cnum, cden = c.numerator, c.denominator
    elo, _ = exp_bounds(zeta / n)
    _, eup = exp_bounds((1 - r)**2 * zeta / n)
    large = small = ONE
    for _ in range(TAIL * n):
        # large <= exp(zeta u), small >= exp((1-r)^2 zeta u).
        diff = ((rden - rnum) * large - rden * small) // rnum
        yield large - ONE, max(0, ONE + diff), large * cnum // cden
        large = large * elo // ONE
        small = -(-small * eup // ONE)


def verify_box(a, A, q, Q, m, n):
    """Check a <= share <= A, q <= hitting probability <= Q, M >= m."""
    b, B = 1 - A, 1 - a
    p = q * b / (A + q * (1 - 2 * A))
    delta = a**2 * (1 - Q) / (a + Q * (1 - 2 * a))
    epsilon = b * (1 - Q)
    cx = a * q / (a + q * (1 - 2 * a))
    cy = b * q / A
    d = (A + Q * b) / m
    assert delta >= F(1, 4) and epsilon >= 0 and d > 0

    # The two rates for convolving positive coefficients of H_x and H_y
    # lie in [b,B] and [a,A], respectively.
    ex = exp_bounds(-(1 + B) / n)[0]
    ey = exp_bounds(-(1 + A) / n)[0]
    ex2, ey2 = ex * ex // ONE, ey * ey // ONE
    bx, by = floor(ONE * b / n), floor(ONE * a / n)
    step = exp_bounds(F(-1, n))[0]
    decay = exp_bounds(-d / n)[0]
    weight = floor(ONE * ALPHA)
    residual = floor(ONE * (1 - ALPHA))
    dnum, dden = d.numerator, d.denominator

    cells = []
    ez = ONE
    xs = endpoint_bounds(delta, cx, p, n, F(1, 3))
    ys = endpoint_bounds(epsilon, cy, q, n, b / 2)
    for k, ((fx, rx, x), (fy, ry, y)) in enumerate(zip(xs, ys), 1):
        ez = ez * decay // ONE
        # z = d*k/n at the right endpoint of this cell.
        c = min(residual, residual * 3 * n * dden // (k * dnum))
        g = c + (weight - c) * ez // ONE
        D = -(-(ONE - ez) * dden // dnum)
        base = (fx + fy + min(x, ry) + min(y, rx)) * g // ONE - D
        px = max(0, x - ry) * g // ONE
        py = max(0, y - rx) * g // ONE
        cells.append((base, px, py))

    assert len(cells) == TAIL * n
    sumx = sumy = tail = 0
    for base, px, py in reversed(cells):
        lower = base + (bx * sumx + by * sumy) // ONE
        tail = lower + step * tail // ONE
        if tail < 0:
            return False
        sumx = (ex * sumx + ex2 * px) // ONE
        sumy = (ey * sumy + ey2 * py) // ONE
    return True


def certify(a, A, q, Q, m, depth=0):
    """Return the number of verified boxes, total cells, and finest mesh."""
    n = 16 << min(5, max(0, depth - 3))
    if verify_box(a, A, q, Q, m, n):
        return 1, n * TAIL, n
    assert depth < 12, (a, A, q, Q, m)
    mid_a, mid_q = (a + A) / 2, (q + Q) / 2
    results = [
        certify(l, r, lo, hi, m, depth + 1)
        for l, r in ((a, mid_a), (mid_a, A))
        for lo, hi in ((q, mid_q), (mid_q, Q))
    ]
    return (sum(n for n, _, _ in results), sum(k for _, k, _ in results),
            max(d for _, _, d in results))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for degree, m, qmax in BOXES:
        count, cells, mesh = certify(F(1, 2), F(1), F(0), qmax, m)
        print(f"d={degree}  {count} boxes  {cells} cells  finest 1/{mesh}",
              flush=True)
