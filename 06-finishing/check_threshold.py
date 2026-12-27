"""Rational certificate for the two-variable inequality at the transition.

Run python3 -ESB check_threshold.py. All operations are rational.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial


def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")


@lru_cache(None)
def exponential(x):
    """Outward rounding of exp(-x), for rational 0 <= x <= 4."""
    require(0 <= x <= 4)
    term = total = Q(1)
    for j in range(1, 44):
        term *= -x/j
        total += term
    # Degree 43 gives a lower bound, degree 42 gives an upper bound.
    scale = 10**19
    return Q(total*scale//1, scale), Q((total-term)*scale//1+1, scale)


def critical():
    """Bracket the supremum crossing and its maximizing argument."""
    tests = [
        (Q("0.28837950"), Q("3.3034370709"), Q("3.3034370711"), 1),
        (Q("0.28837951"), Q("3.3034369320"), Q("3.3034369330"), -1),
    ]
    for alpha, x, y, sign in tests:
        s = 1+alpha
        a, b = exponential(x), exponential(y)
        require(1-alpha*x-s*a[1] > 0)
        require(1-alpha*y-s*b[0] < 0)
        lower = (x+a[0])*exponential(alpha*y)[0]
        upper = (y+b[1])*exponential(alpha*x)[1]
        require(lower > s if sign > 0 else upper < s)
    print("Critical exponent bracket 1.28837950 < s* < 1.28837951.")


def box(l, L, w, W):
    """Test a closed box l <= log(1/p) <= L, w <= weight <= W."""
    alpha = Q(288, 1000)
    s = 1+alpha
    p_low, p_high = exponential(L)[0], exponential(l)[1]
    p_high = min(p_high, Q(1))
    z_high = exponential(alpha*l)[1]/s
    A_low = w*(1-p_high)
    D_high = 2-p_low*(1+w**4)
    y_low = 1-z_high*(p_high+(1-p_high)*W)
    require(y_low > 0 and D_high > 0)
    h_low = A_low/(max(Q(2),1/(alpha*l))+A_low/2) if l else Q(0)
    t_high = L*L/(L+h_low)
    return y_low*y_low > (z_high*max(0,1-s*A_low/D_high)
                          *max(0,t_high-p_low*y_low))


def verify():
    stack = [(Q(0), Q(3), Q(0), Q(1), 0)]
    leaves = depth = 0
    while stack:
        l, L, w, W, j = stack.pop()
        if box(l, L, w, W):
            leaves += 1
            depth = max(depth, j)
            continue
        if j >= 20:
            raise ArithmeticError((l, L, w, W))
        x, y = (l+L)/2, (w+W)/2
        for left, right in ((l, x), (x, L)):
            for bottom, top in ((w, y), (y, W)):
                stack.append((left, right, bottom, top, j+1))
    print("Scalar test", leaves, "terminal boxes, maximum depth", depth)


if __name__ == "__main__":
    critical()
    verify()
    print("PASS")
