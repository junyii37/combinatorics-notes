"""Exact examples for the scale in Corollary 3 of mixed-ordinary.tex."""

from collections import Counter
from fractions import Fraction as Q
from math import prod

from verify_laurent import array, check_family, multiply


def power(poly, n):
    result = [1]
    for _ in range(n):
        result = multiply(result, poly)
    return result


def coefficient_test(weights, bound):
    """A sufficient certificate for A_* >= bound after clearing denominators."""
    b = len(weights)
    B, _ = array(weights, 0)
    numerator = [0] * (2*b-1)
    for j, a in enumerate(weights):
        term = [a]
        for i, x in enumerate(weights):
            if i != j:
                term = multiply(term, [1, 2*x, x*x])
        numerator = [x+y for x, y in zip(numerator, term)]
    lhs = power(numerator, b)
    rhs = power(B, 2*b-2)
    assert len(lhs) == len(rhs)
    assert all(x > (b*bound)**b * y for x, y in zip(lhs, rhs))
    return len(lhs)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    weights = (Q(1, 25), Q(1), Q(16))
    assert prod(weights) == Q(16, 25)
    terms = coefficient_test(weights, Q(109, 100))
    print(f'{terms} positive differences certify scale >= 109/100 for (1/25,1,16).')
    counts = Counter()
    cases = 0
    for b in range(3, 9):
        for r in (3, 5, 12, 100):
            q = 4*r**b
            a = Q(1, r**2)
            varied = (a/q**2, a, a*q**2) + (a,) * (b-3)
            equal = (a,) * b
            assert prod(varied) == prod(equal) == Q(1, r**(2*b))
            for weights, strict in ((varied, True), (equal, False)):
                B, _ = array(weights, 0)
                B[1] += 1   # n = 1 with input 1 + x
                assert (B[2]**2 > B[1]*B[3]) == strict
            assert a <= Q(2*(b-2), b*(b+1))
            cases += 1
            # Scale x by a common denominator for integer-only power arrays.
            # Undo the factor on the n-j block before testing input weights.
            D = q*q*r*r
            scaled = [w*D for w in varied]
            assert all(x.denominator == 1 for x in scaled)
            _, powers = array(tuple(map(int, scaled)), 8)
            for n in (2, 4, 8):
                rows = [[c*D**(n-l) for c in powers[l]] for l in range(n+1)]
                check_family(varied, n, rows, counts)
    print(f'{cases} equal-product pairs have opposite signs at index two.')
    print(f"PASS  {counts['comparison outputs']} sampled log-concave inputs.")


if __name__ == '__main__':
    main()
