"""Rational checks for the count overlap argument. No third-party packages."""

from fractions import Fraction as F
from math import comb, factorial


def exp_lower(x):
    assert x > 0
    return sum(x**j / factorial(j) for j in range(24))


def two_groups():
    # The direction is (2,-1). Check E M from the individual fibre masses.
    # For second multiplicity one or two the rational functions agree after
    # clearing denominators by polynomial interpolation. The degree is <= 16.
    for i in range(1, 18):
        p = F(i, 18)
        q = 1-p
        lam = p*q
        for n in (1, 2):
            pi = [comb(n, x)*p**x*q**(n-x) for x in range(n+1)]
            total = F(0)
            for x in range(1, n+1):
                left, right = q*q*pi[x], p*p*pi[x-1]
                total += left*right/(left+right)
            target = lam**2 if n == 1 else 2*lam**2*(1+2*lam)/(2+lam)
            assert total == target
    v = F(1, 12)
    assert 2*F(1, 4)**2*F(3, 2)/F(9, 4) == v
    assert 4*v == F(1, 3) and 1+1/(2*v) == 7 < exp_lower(F(2))


def main():
    rt = F(14142, 10000)
    assert rt*rt < 2
    assert exp_lower(F(2)) > 7 and exp_lower(F(3, 4)) > 2

    # Unit steps, k >= 9.
    assert F(10, 9)**3 < rt
    assert F(1, 2)+F(4, 3)/rt**27 < F(51, 100)
    assert 81*F(51, 100)/rt**9 * (2+F(27, 16)) < 8

    # At least one step of size two.
    assert 9+F(32, 4*5) < 11
    assert F(5, 4)**2 * F(38, 27) < 2*rt
    assert F(4, 3) < rt and 3*4**2+11*4-70 >= 0
    assert 4**2*F(1, 16)/16*(17+3*6-8) == F(27, 16) < 2
    two_groups()
    print("Large-size ratios and the two-group calculation verified.")

    # Independent check of (5) for small k, with an upper value of V.
    tests = 0
    for k in range(3, 9):
        for c in range(1, k):
            length = k+c
            v = F(1, 2)/rt**(k+3*c)
            for a in range(1, length//2+1):
                b = length-a
                linear = 2*(length**2-length-2*a*b)
                assert linear >= 0
                threshold = (k-1-linear*v)/(2*a*b*v)
                assert exp_lower(threshold) > 1+1/(2*v)
                tests += 1
    assert tests == 117
    print(f"All {tests} finite count-overlap comparisons passed.")


if __name__ == "__main__":
    main()
