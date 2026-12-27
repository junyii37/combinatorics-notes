"""Rational certificate excluding all models with several states.

Run with python3 -ESB check_one_state.py. Uses integer and fractional arithmetic.
"""

from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache


def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def exp_bounds(x):
    """Bracket e^(-x) by Taylor and repeated squaring with outward rounding."""
    require(x >= 0)
    scale = 10**160
    j = 0
    x = Q(x)
    while x > 1:
        x /= 2
        j += 1
    total = term = Q(1)
    for k in range(1, 51):
        term *= -x/k
        total += term
    # Polynomial degrees 49 and 50.
    low, high = (total-term)*scale//1, total*scale//1+1
    for _ in range(j):
        low, high = low*low//scale, high*high//scale+1
    return Q(low, scale), Q(high, scale)


def series_factor(value, degree, binomial=False):
    """Integer coefficient list and common denominator."""
    k, scale = value.numerator, value.denominator
    if binomial:
        coefficients = [comb(degree, i) for i in range(degree+1)]
        den = scale**degree
    else:
        coefficients = [factorial(degree)//factorial(i)
                        for i in range(degree+1)]
        den = factorial(degree)*scale**degree
    return [c*(-k)**i*scale**(degree-i)
            for i, c in enumerate(coefficients)], den


def multiply_factors(values, degree):
    """Four sparse factors with arguments x^9, x^65, x^300 and x^1150."""
    den, poly = 1, {0: 1}
    for i, stride in enumerate((9, 65, 300, 1150)):
        coeffs, divisor = series_factor(values[i], degree if i else 25, i == 0)
        new = {}
        for j, h in enumerate(coeffs):
            shift = j*stride
            for e, c in poly.items():
                new[e+shift] = new.get(e+shift, 0)+c*h
        den, poly = den*divisor, new
    require(poly[0] == den)
    return den, poly


def integral_upper(product, shift):
    """Upper integral of P(x)x^(shift-1), or of (1-P(x))/x at shift zero."""
    den, poly = product
    scale = 10**20
    sign = -1 if shift else 1
    # Round each integrated coefficient upwards, including negative ones.
    total = sum(-((-sign*c*scale)//((e+shift)*den))
                for e, c in poly.items() if e+shift)
    return Q(total, scale)


def entropy_example():
    counts = (25, 13*10**5, 3*10**26, 4*10**100)
    strides = (9, 65, 300, 1150)
    rates = [Q(u, 5) for u in strides]
    costs = [Q(k, 1000) for k in (3255, 17502, 67232, 239757)]
    masses = [Q(k, 10000) for k in (9650, 326, 19, 3)]
    lower = [Q(k, 10**6) for k in (165298, 2938425, 2626953, 5179992)]
    upper = [Q(k, 10**6) for k in (165299, 2938435, 2626954, 5179993)]
    rate_bound = 0
    for i, n in enumerate(counts):
        a, b = exp_bounds(rates[i])
        if i == 0:
            require(lower[i] < a and b < upper[i])
        else:
            require(lower[i] < (n-1)*a and n*b/(1-b) < upper[i])
        rate_bound += n*rates[i]*b/(1-b)
        require(exp_bounds(costs[i])[1]*n < masses[i])
    require(rate_bound < 1500)
    require((1-lower[0])**25*exp_bounds(sum(lower[1:]))[1] < Q(1, 4*10**6))
    require(exp_bounds(Q(7, 2))[1] < Q(1, 32))
    require(exp_bounds(Q(6))[0] > Q(6**34, factorial(34)))
    # Verify the elementary tail bounds using e^10 > 20000 and log 2 < 1.
    require(exp_bounds(Q(10))[1] < Q(1, 20000))

    lower_product = multiply_factors(upper, 33)
    upper_product = multiply_factors(lower, 34)
    mean = 1+5*integral_upper(lower_product, 0)
    require(mean < Q("2.1248"))
    bounds = [Q("0.03259"), Q("0.00186"), Q("0.000241")]
    for j, bound in enumerate(bounds, 1):
        value = upper[j]*strides[j]*integral_upper(upper_product, strides[j])
        require(value < bound)
    print("First four groups, mean below 2.1248.")
    print("Winning mass upper bounds for groups 1 to 3", *bounds)

    tail_const = Q(10, 4*10**6)
    require(Q("2.1248")+tail_const/2500/(1-Q(1, 32*8)) < Q(17, 8))
    require(sum(masses) == 1-Q(1, 5000))
    tail_entropy = Q("1.01")*tail_const*2500/(1-Q(8, 32))
    entropy = costs[0]+sum(b*(h-costs[0]) for h, b in zip(costs[1:], bounds))
    require(entropy+tail_entropy < Q(391, 100))
    print("Infinite example, mean below 17/8 and entropy below 391/100.")


def floor_root(value, degree):
    """Exact integer root by bisection."""
    left = 0
    right = 1 << ((value.bit_length()+degree-1)//degree)
    while right-left > 1:
        m = (right+left)//2
        if m**degree <= value:
            left = m
        else:
            right = m
    return left


@lru_cache(None)
def endpoint(gamma, t):
    """Upper X and lower q, rounding both powers of b outwards."""
    s = 1+gamma
    low, high = exp_bounds(t)
    d = 10**18
    p, r = s.numerator, s.denominator
    lower_base, upper_base = (1-high)*d//1, (1-low)*d//1+1
    lower_power = floor_root(lower_base**p//d**(p-r), r)
    upper_power = 1+floor_root(upper_base**p//d**(p-r), r)
    require(0 < lower_power <= upper_power < d)
    x_hi = exp_bounds(s*t)[1]/(1-Q(upper_power,d))
    q_lo = low/(t*(1-Q(lower_power,d)))
    return x_hi, q_lo


def lower_envelope(q):
    return min(3+q, 2+Q(19, 10)*q)


def scalar_checks():
    # Affine lower bounds for the two-state estimate.
    threshold = Q(10, 9)
    require(4*3*threshold > (Q(3, 2)+Q(19, 10)*threshold)**2)
    last = Q(0)
    for step in (5, 10, 20, 40, 75, 125, 180, 216):
        gamma = Q(step, 1000)
        s = 1+gamma
        entropy = Q(391,100)
        ratio = (1-exp_bounds(entropy*last)[0])/last if last else entropy
        upper = Q(17,8)*(1+ratio)
        require(lower_envelope(20/s) > upper)
        require(2*(1+(1-exp_bounds(6*gamma)[1])/gamma) > upper)
        stack = [(Q(1,20), Q(6), 0)]
        boxes = depth = 0
        while stack:
            a, b, k = stack.pop()
            x_hi = endpoint(gamma, a)[0]
            q_lo = endpoint(gamma, b)[1]
            if lower_envelope(q_lo)*(s-x_hi) > gamma*upper:
                boxes += 1
                depth = max(depth, k)
                continue
            if k >= 25:
                raise ArithmeticError((gamma, a, b))
            m = (a+b)/2
            stack.append((a, m, k+1))
            stack.append((m, b, k+1))
        print("gamma through", gamma, "intervals", boxes, "depth", depth)
        last = gamma


if __name__ == "__main__":
    entropy_example()
    scalar_checks()
    print("PASS")
