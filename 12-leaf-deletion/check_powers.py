"""Exact rational identities and a lower certificate for J_{3,infinity}.

Run with Python 3.  The computation uses integers only apart from the
human-readable decimal approximations printed at the end.
"""

from fractions import Fraction as F
from math import comb
import sys


def regular_subcubic(x):
    return (F(32, 3) * x**3 - F(144, 7) * x**4
            + F(72, 5) * x**5 - F(108, 31) * x**6)


def check_coefficients():
    # Polynomials after clearing denominators have individual degrees at
    # most six. Checking the full 7-by-7 grid establishes the identities.
    p = regular_subcubic
    c = F(25868, 29295)
    for i in range(7):
        x = F(i, 12)
        for j in range(7):
            z = F(j, 24)
            lhs = (2 * x - 3 * x**2 / 2 - 2 * z**2)**3
            lhs += p(x / 2 + z) + p(x / 2 - z) - p(x)
            q = (9576 * x**2 - 20832 * x + 8928
                 + 3248 * (x**2 / 4 + z**2))
            rhs = z**2 * (32 * x * (1 - x)**3 + (x**2 / 4 - z**2) * q / 217)
            assert lhs == rhs
            # Newton's recurrence in u=sum(x_i x_j) and v=product(x_i).
            u, v = x, z

            def root(w):
                a = [F(3), F(1), 1 - 2 * u]
                for r in range(3, 7):
                    a.append(a[-1] - u * a[-2] + w * a[-3])
                return ((2 * u)**3 + F(32, 3) * a[3]
                        - F(144, 7) * a[4] + F(72, 5) * a[5]
                        - F(108, 31) * a[6])

            assert root(v) - root(F(0)) == -F(8, 217) * v * (
                819 * u + 567 * v / 2 - 22)
        t = x
        y = 1 - 2 * t
        g = (1 - 2 * t**2 - y**2)**3 + 2 * p(t) + p(y)
        assert g - c == (F(16, 5859) * (3 * t - 1)**2
                         * (6 * t - 1)**2 * (47 + 252 * t - 504 * t**2))

    # Independent regular-tree evaluation via the geometric sums.
    regular = F(2, 3)**3
    regular += sum((-1)**j * comb(3, j) * 2**(3 - j) * F(3, 2)**j
                   * F(1, 3**(2 + j)) / (1 - F(1, 2**(2 + j)))
                   for j in range(4))
    assert regular == c
    print("Cubic identities, 49-point grids and geometric series passed")
    print("J_3,3 =", c)


def check_equal_tails():
    """Check the geometric tail and the small-split estimate in Section 10."""
    identities = splits = 0
    for s in range(2, 9):
        for q in range(2, 10):
            alpha = 1 + F(1, q)
            eps = F(s - 1, 16 * s * 2**(s-1) * q**(s-2))
            coefficients = [
                comb(s, i) * 2**(s-i) * (-alpha)**i / (1 - F(1, q**(s+i-1)))
                for i in range(s + 1)]

            def tail(x):
                return sum(c*x**(s+i) for i, c in enumerate(coefficients))

            # The two polynomials have degree at most 2s.
            for j in range(2*s + 1):
                x = F(j, 4*s)
                assert tail(x) == (2*x - alpha*x*x)**s + q*tail(x/q)
                if q == 2 and s == 3:
                    assert tail(x) == regular_subcubic(x)
                identities += 1

            for top in (eps, eps/2):
                for n in range(1, q + 1):
                    # n active equal branches and q-n empty directions.
                    delta = top**2 * (F(1, n) - F(1, q))
                    gain = n*tail(top/n) - q*tail(top/q)
                    loss = ((2*top - alpha*top**2)**s
                            - (2*top - alpha*top**2 - delta)**s)
                    bound = F(s-1, 8*q**(s-2)) * top**(s-2) * delta
                    assert gain >= bound >= 2*loss >= 0
                    assert (gain == loss) == (n == q)
                    splits += 1
    print("Equal tails:", identities, "polynomial evaluations and", splits, "splits")


def advance(previous, n, root=False):
    """Compute one layer of the lower bound, in units of n^(-3).

    At bin i use a tangent of the cube at j/n, a freely chosen value.
    The convex hull query minimizes previous[q]-3*j*j*q over 0<=q<=i.
    """
    half = n // 2
    output = [0] * (half + 1)
    hull = [0]
    for i in range(1, half + 1):
        while len(hull) >= 2:
            a, b = hull[-2], hull[-1]
            if ((previous[b] - previous[a]) * (i - b)
                    < (previous[i] - previous[b]) * (b - a)):
                break
            hull.pop()
        hull.append(i)

        # Choose a good tangent by bisection. The certificate is valid
        # for every j, so the choice need not be optimized.
        left, right = 0, n
        while True:
            j = (left + right) // 2
            slope = 3 * j * j
            low, high = 0, len(hull) - 1
            while low < high:
                mid = (low + high) // 2
                a, b = hull[mid], hull[mid + 1]
                if previous[b] - previous[a] <= slope * (b - a):
                    low = mid + 1
                else:
                    high = mid
            q = hull[low]
            if left == right:
                break
            target = (n * n - i * i - (n - i) * q if root
                      else i * (2 * n - i - q))
            if j * n >= target:
                right = j
            else:
                left = j + 1

        intercept = previous[q] - slope * q
        if n <= 200:
            assert intercept == min(previous[k] - slope * k
                                    for k in range(i + 1))
        intercept -= 18 * n
        if root:
            output[i] = min(
                (slope * (n * n - z * z) + z * previous[z]
                 + (n - z) * intercept) // n - 2 * j**3 - 27 * n
                for z in (i - 1, i))
        else:
            output[i] = max(0, intercept + slope * (2 * n - i)
                            + (-2 * j**3 * n) // i)
    return output


def minorants(table, n, a, h):
    third = 3 * a**2
    short = min(F(table[i], n**3) - third * F(i, n) - h
                for i in range(n // 8 + 1)) - F(18, n * n)
    options = [(F(i, n) * (F(table[i], n**3) - third * F(i, n) - h), i)
               for i in range(n // 8, n // 4 + 1)]
    margin, arg = min(options)
    margin -= F(27, n * n)
    assert short >= 0
    print("support", a, h, margin, arg, "of", n)
    return third - 2 * a**3 + h, margin


def lower_bound(n, levels=4):
    assert n % 8 == 0 and n > 0
    table = [0] * (n // 2 + 1)
    for _ in range(levels):
        table = advance(table, n)
    large = F(min(advance(table, n, root=True)[n // 4 + 1:]), n**3)
    if n <= 200:
        return large
    u, c = minorants(table, n, F(79, 100), -F(135, 1000))
    v, d = minorants(table, n, F(4, 5), -F(16774, 100000))
    assert c < 0 < d
    print("Three root bounds", large, u + 4 * c, v + 5 * d)
    return min(large, u + 4 * c, v + 5 * d)


def upper_bound():
    # Root has five groups, then eight per vertex, then 55 per vertex.
    # Send the remaining mass down an arbitrarily large degree tree.
    x = F(1, 5)
    result = (1 - x)**3
    for q in (8, 55):
        result += x**2 * (2 - x - x / q)**3
        x /= q
    return result + 8 * x**2


if __name__ == "__main__":
    check_coefficients()
    check_equal_tails()
    # At these resolutions each selected supporting value is compared with a direct scan.
    for n in (80, 120, 160, 200):
        assert 0 < lower_bound(n) < 1
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    if n <= 200 or n % 8:
        raise ValueError("The certificate needs a multiple of 8 above 200.")
    lo, hi = lower_bound(n), upper_bound()
    if n == 100000:
        assert lo == F(740507510181257, 1000000000000000)
        assert F(740507510, 10**9) < lo < hi < F(740507539, 10**9)
        assert F(687911027, 10**9)**5 < F(1024, 3645) * lo**2
        assert F(1024, 3645) * hi**2 < F(687911039, 10**9)**5
        assert F(5, 2)**5 * F(8, 9)**15 * F(81, 160)**6 == F(1024, 3645)
        print("Three-run multiplier strictly between 0.687911027 and 0.687911039")
    print("N =", n)
    print(lo, "<= J_3,infinity <=", hi)
    print("Approximate endpoints %.10f and %.10f" % (float(lo), float(hi)))
