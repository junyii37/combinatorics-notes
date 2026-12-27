"""Rational checks of random quotas, integer interpolation and threshold shift.

Run with python3 -ESB check_rounding.py. Only the standard library is used.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import isqrt, prod


def require(test):
    if not test:
        raise ArithmeticError("verification failed")


def competing(coupons, rates):
    """First-step recursion for unit-rate coupons plus remaining labels."""
    k = len(rates)

    @lru_cache(None)
    def block(n, indices):
        total = n+sum(rates[j] for j in indices)
        mean = 1/Q(total)
        probs = [Q(0)]*k
        steps = [(n, n-1, indices, None)] if n else []
        for j in indices:
            steps.append((rates[j], n, tuple(i for i in indices if i != j), j))
        for rate, count, left, label in steps:
            weight = Q(rate)/total
            if count or left:
                m, p = block(count, left)
                mean += weight*m
                probs = [x+weight*y for x, y in zip(probs, p)]
            elif label is not None:
                probs[label] += weight
        return mean, probs

    result = block(coupons, tuple(range(k)))
    block.cache_clear()
    return result


def evaluation(n, rates):
    """Product formula in physical time units, with rates specified directly."""
    k = len(rates)
    mean = sum(Q(1,j) for j in range(1,n+1))
    probs = [Q(0)]*k
    for size in range(1,k+1):
        for subset in combinations(range(k), size):
            a = sum(rates[i] for i in subset)
            transform = prod(j/(j+a) for j in range(1,n+1))
            term = (-1)**(size+1)*transform/a
            mean += term
            for i in subset:
                probs[i] += rates[i]*term
    return mean, probs


def model_tests():
    tests = 0
    examples = []
    for k in range(5):
        for rates in product((Q(1,2),Q(4,3)), repeat=k):
            for n in range(1,9):
                result = competing(n, rates)
                require(result == evaluation(n, rates))
                tests += 1
                if n == 3:
                    examples.append(result)
    print("Product formula versus first-step recursion", tests, "examples")
    chords = 0
    for length in range(1,16):
        a = sum(j*j for j in range(1,length+1))
        b = a+(length+1)**2
        for degree in (2,3,5,17,100):
            r = Q(1, degree)
            v = 1/(length+r)
            theta = length*(1-r)/(length+r)
            lo, hi = Q(1,length+1), Q(1,length)
            require(v == (1-theta)*lo+theta*hi)
            for mean, probs in examples:
                u = sum(x*x for x in probs)
                left = length+1-a*v*v+2*mean*v-u*sum(
                    (1-j*v)**2 for j in range(length+1))
                right = theta*(length+1-(1+u)*a*hi*hi+2*mean*hi)
                right += (1-theta)*(length+2-(1+u)*b*lo*lo+2*mean*lo)
                right += (1+u)*a*(v-lo)*(hi-v)
                require(left == right)
                chords += 1
    print("Quadratic integer interpolation", chords, "examples")


class Range:
    """Elementary interval operations. Multiplication uses all four products."""
    def __init__(self, low, high=None):
        if isinstance(low, Range):
            self.low, self.high = low.low, low.high
        else:
            self.low = Q(low)
            self.high = self.low if high is None else Q(high)
        require(self.low <= self.high)

    def __add__(self, y):
        y = Range(y)
        return Range(self.low+y.low,self.high+y.high)
    __radd__ = __add__

    def __neg__(self):
        return Range(-self.high, -self.low)

    def __sub__(self, y):
        return self+(-Range(y))

    def __rsub__(self, y):
        return Range(y)+(-self)

    def __mul__(self, y):
        y = Range(y)
        values = [a*b for a in (self.low,self.high) for b in (y.low,y.high)]
        return Range(min(values),max(values))
    __rmul__ = __mul__

    def __truediv__(self, y):
        y = Range(y)
        require(y.low > 0)
        return self*Range(1/y.high, 1/y.low)

    def sqrt(self):
        scale = 10**18
        require(self.low >= 0)
        return Range(Q(isqrt(self.low*scale**2//1),scale),
                     Q(isqrt(self.high*scale**2//1)+1,scale))

    def bracket(self, low, high):
        require(Q(low) < self.low <= self.high < Q(high))


def exp_minus(x):
    """Enclose exp(-x) with Taylor degrees 45 and 46."""
    def series(value, degree):
        total = term = Q(1)
        for i in range(1,degree+1):
            term *= -value/i
            total += term
        return total
    require(0 <= x.low <= x.high <= 5)
    scale = 10**19
    return Range(Q(series(x.high,45)*scale//1,scale),
                 Q(series(x.low,46)*scale//1+1,scale))


def threshold_shift():
    # Start from the bracket proved by check_threshold.py.
    s = Range("1.28837950","1.28837951")
    t = Range("3.3034369320","3.3034370711")
    x, y = Range(t.low), Range(t.high)
    require((1-(s-1)*x-s*exp_minus(x)).low > 0)
    require((1-(s-1)*y-s*exp_minus(y)).high < 0)
    r = exp_minus(t)
    u = exp_minus(s*t)
    root = (s+1).sqrt()
    b = root*(1+r/t)
    bp = -root*r*(1+Range(1)/t)/t
    curvature = (r/t)*exp_minus((s-1)*t)*(s-1-s*r)
    a = (s-u)/((s+1)*b)
    beta = curvature/(2*root)
    f = s*u/2
    u0 = -f/(2*beta)
    omega = a*beta/(beta+a*bp*bp)
    b.bracket("1.529570","1.529572")
    r.bracket("0.036756","0.036757")
    (bp*u0).bracket("0.29286","0.29287")
    omega.bracket("0.24077","0.24078")
    print("At transition 1.529570 < b* < 1.529572 and 0.036756 < r* < 0.036757.")
    print("Center shift between 0.29286 and 0.29287.")
    print("Rounding coefficient between 0.24077 and 0.24078.")


if __name__ == "__main__":
    model_tests()
    threshold_shift()
    print("PASS")
