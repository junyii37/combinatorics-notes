"""Exact bound 29/50 on the Poisson covariance coefficient of a leaf group."""

from functools import cache
from fractions import Fraction as F


BOUND = F(29, 50)
SCALE = 1 << 96


@cache
def decay(t):
    """Rational bounds for exp(-t), with t a nonnegative fraction."""
    assert t >= 0
    if t >= 96:
        return F(0), F(1, SCALE)
    x = t / 128
    # Odd and even partial sums bracket the exponential on [-1,0].
    def partial(n):
        total = F(1)
        for k in range(n, 0, -1):
            total = 1 - total * x / k
        return total

    lo = (SCALE * partial(21)) // 1
    hi = -((-SCALE * partial(20)) // 1)
    for _ in range(7):
        lo = lo * lo // SCALE
        hi = -(-hi * hi // SCALE)
    return F(lo, SCALE), F(hi, SCALE)


@cache
def integral(rate, z):
    """Bounds for the integral of exp(-rate*u) on [0,z]."""
    if rate == 0:
        return z, z
    lo, hi = decay(rate * z)
    return (1 - hi) / rate, (1 - lo) / rate


def upper(box):
    (b, B), (s, S), (z, Z) = box
    # Q increases when the ratio uses S, the final factor uses s and b,
    # the integration endpoint is Z and the denominator uses z.
    numerator = integral(S, Z)[1] - integral(F(1), Z)[0]
    if b:
        rate = 1 / b + S - s
        numerator -= integral(rate, Z)[0]
        numerator += integral(rate + 1 - S, Z)[1]
        T = 1 - decay(Z / b)[0]
    else:
        T = F(1)
    denominator = 1 / decay((1 - S) * z)[1] - 1
    assert numerator >= 0 and denominator > 0
    Q = numerator / denominator
    return (B / 2) * T + (2 - B) * Q


def certify(box, depth=0):
    limit = upper(box)
    if limit < BOUND:
        return 1, depth, limit
    assert depth < 40, (box, limit)
    weights = (5, 3, 7)
    i = max(range(3), key=lambda j: weights[j] * (box[j][1] - box[j][0]))
    a, b = box[i]
    mid = (a + b) / 2
    left = box[:i] + ((a, mid),) + box[i + 1:]
    right = box[:i] + ((mid, b),) + box[i + 1:]
    n, d, l = certify(left, depth + 1)
    m, e, r = certify(right, depth + 1)
    return n + m, max(d, e), max(l, r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    region = ((F(0), F(1)), (F(0), F(3, 4)), (F(1, 4), F(8)))
    count, depth, largest = certify(region)
    print(f"{count} verified boxes, maximum depth {depth}")
    print(f"largest upper bound times 10^9 rounded up = {-((-10**9 * largest) // 1)}")
