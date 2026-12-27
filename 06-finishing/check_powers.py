"""Rational verification for the scalar tests in real-powers.md.

Run with python3 -ESB check_powers.py. Only the standard library is used.
"""

from fractions import Fraction as Q
from math import factorial


def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def series(x, degree):
    return sum(x**j/factorial(j) for j in range(degree+1))


def exp_minus_lo(x):
    return series(-x, 15)


def exp_minus_hi(x, degree=15):
    return 1/series(x, degree)


def threshold_checks():
    gamma = Q(392, 1000)
    require(exp_minus_hi(1-gamma, 5)/gamma < 1+gamma)
    print("One-state test (48) at s = 1.392 passed.")
    gamma = Q(216, 1000)
    x, y = Q(791, 1000), Q(793, 1000)
    require((1+x)*(1+2*x) < 1/gamma < (1+y)*(1+2*y))
    require((1+2*y)/(1+y)*exp_minus_hi(gamma*x, 5) < 1+gamma)
    print("Two-state test (48) at s = 1.216 passed.")
    x, t = Q(9504, 10000), Q(33, 10)
    require(x == Q(288, 1000)*t)
    require(series(-x, 7) > Q(3865, 10000))
    require(exp_minus_lo(t) > Q(368, 10000))
    require(Q(3865, 10000)*(t+Q(368, 10000)) > Q(1288, 1000))
    print("Strict improvement at s = 1.288 passed.")


def two_labels():
    s = Q(11, 10)
    a, b = Q(36, 100), Q(37, 100)
    require(a < exp_minus_lo(Q(1)) < exp_minus_hi(Q(1)) < b)
    require(1+2*b-b*b/2 < Q(168, 100))
    require(a-a*a/2 > Q(295, 1000))
    require(Q(295, 1000)**11 > Q(26, 100)**10)
    require(Q(168, 100)*(s-2*Q(26, 100)) < 1)
    print("Two-label product at s = 1.1 is strictly below one.")
    require(exp_minus_hi(3*s) < Q(1, 10))
    count = 0
    for j in range(2, 60):
        x, y = Q(j, 20), Q(j+1, 20)
        mean = 1+exp_minus_lo(y)/y
        score = s-exp_minus_hi(s*x)
        require(mean > 0 and score > 0 and mean*score > 1)
        count += 1
    print("One-label exclusion at s = 1.1 passed on", count, "rational intervals.")


if __name__ == "__main__":
    threshold_checks()
    two_labels()
    print("PASS")
