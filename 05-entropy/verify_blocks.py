"""Independent rational checks for two-blocks.md and large-block.md.

Differentiate the probability polynomials directly. No numerical libraries.
Each row stores a common denominator and the numerators of the probability,
its first derivative times lambda and its second derivative times lambda^2.
"""

from fractions import Fraction as Q
from math import factorial


ONE = 1 << 60


def log_unit(a, b):
    """Bounds on ONE * log(a/b) when 1 <= a/b <= 2."""
    assert b <= a <= 2*b
    # Twice the odd series at z=(a-b)/(a+b) <= 1/3.
    z, u = divmod(ONE * (a-b), a+b)
    lo, hi = z, z + bool(u)
    x, y = lo, hi
    total_lo = total_hi = 0
    for k in range(1, 40, 2):
        total_lo += 2*x // k
        total_hi += -(-2*y // k)
        x = x * lo * lo // ONE**2
        y = -(-y * hi * hi // ONE**2)
    # The omitted tail is at most 2*z^41/(41*(1-z^2)) < 1/ONE.
    assert 18 * ONE < 8 * 41 * 3**41
    return total_lo, total_hi + 1


LOG2 = log_unit(2, 1)


def log_bounds(a):
    """Multiplication by a common denominator cancels in the entropy sum."""
    k = a.bit_length() - 1
    lo, hi = log_unit(a, 1 << k)
    return lo + k*LOG2[0], hi + k*LOG2[1]


def block(n, weight, p):
    x, d = p.numerator, p.denominator
    y = d-x
    terms = {}
    value = y**n
    for k in range(n+1):
        delta = d*k-n*x
        terms[weight*k] = (value*d*d, value*d*delta,
                           value*(delta*delta - k*y*y - (n-k)*x*x))
        if k < n:
            value, rem = divmod(value*(n-k)*x, (k+1)*y)
            assert rem == 0
    return d**(n+2), terms


def convolve(left, right):
    d, a = left
    e, b = right
    out = {}
    for i, (x, y, z) in a.items():
        for j, (u, v, w) in b.items():
            r, s, t = out.get(i+j, (0, 0, 0))
            out[i+j] = (r+x*u, s+x*v+y*u, t+x*w+2*y*v+z*u)
    return d*e, out


def curvature(law, p):
    """Enclose -p*(1-p)*H'' from direct sums over the support."""
    denominator, entries = law
    assert tuple(map(sum, zip(*entries.values()))) == (denominator, 0, 0)
    lo = hi = 0
    for a, b, c in entries.values():
        lower, upper = log_bounds(a)
        lo += min(c*lower, c*upper) + ONE*b*b // a
        hi += max(c*lower, c*upper) - (-ONE*b*b // a)
    scale = ONE * denominator * p * (1-p)
    assert hi-lo < scale / 10**8
    return lo/scale, hi/scale


def check_endpoints(n, m, p):
    X = block(n, 1, p)
    Y = block(m, n, p)
    observed, _ = curvature(convolve(X, Y), p)
    assert observed > 0
    # The estimates in Section 4 of two-blocks.md bound the loss.
    limit = {2: Q(83, 36), 3: Q(2)}.get(n, Q(n*n+2*n+3, 2**n))
    assert curvature(X, p)[1] + curvature(Y, p)[1] - observed < limit


def check_large(base, m, weight, p):
    """Test the shifted-affinity conclusion in examples with many overlaps."""
    n = sum(count for count, _ in base)
    X = block(*base[0], p)
    for part in base[1:]:
        X = convolve(X, block(*part, p))
    peak = max(w for _, w in base)
    a = Q(weight, peak) - 2
    threshold = (4*log_bounds(2*n)[1] if len(base) == 1
                 else 6*log_bounds(n)[1])
    assert ONE*a*a > n*threshold
    Y = block(m, weight, p)
    observed, _ = curvature(convolve(X, Y), p)
    assert 0 < observed
    assert curvature(X, p)[1] + curvature(Y, p)[1] - observed < 1


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for arg, degree, value in ((Q(12, 5), 8, 11), (Q(25, 36), 5, 2)):
        assert sum(arg**k / factorial(k) for k in range(degree+1)) > value
    total = 0
    for n in (2, 3, 4, 5, 9, 12, 20):
        for m in (1, 2, 3, 5, 13, 37, 100):
            for p in (Q(1, 2), Q(2, 5), Q(1, 3), Q(1, 10), Q(1, 101)):
                check_endpoints(n, m, p)
                total += 1
    print(f'PASS  {total} two-block laws, including the loss bounds.')
    total = 0
    for p in (Q(1, 2), Q(1, 3), Q(1, 10)):
        check_large([(1000, 1)], 7, 177, p)
        check_large([(96, 1), (72, 2)], 11, 148, p)
        total += 2
    print(f'PASS  {total} larger convolutions, each with scaled loss below one.')


if __name__ == '__main__':
    main()
