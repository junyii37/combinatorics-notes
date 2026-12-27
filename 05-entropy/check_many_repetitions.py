"""Exact checks of constants in many-repetitions.md. No external packages."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


@lru_cache(None)
def partitions(n, blocks):
    # Choose the block containing the first label.
    if n == 0 or blocks == 0:
        return int(n == blocks == 0)
    return sum(comb(n-1, b-1) * partitions(n-b, blocks-1)
               for b in range(2, n+1))


def log_bounds(x):
    assert x >= 1
    z = (x-1)/(x+1)
    lo = sum(2*z**i/i for i in (1, 3, 5))
    return lo, lo+2*z**7/(7*(1-z*z))


def moment(order, t):
    return sum(partitions(order, b)*t**(b-order//2)
               for b in range(1, order//2+1))


def main():
    assert [partitions(6, b) for b in range(1, 4)] == [1, 25, 15]
    assert [partitions(8, b) for b in range(1, 5)] == [1, 119, 490, 105]
    n = 2304
    t = n * F(1, 8) * F(7, 8)
    assert t == 252
    assert moment(6, t) < 16
    assert moment(8, t) < 108
    assert moment(8, F(1, 2)) == 1569
    lo, hi = log_bounds(F(2))
    assert F(2, 3) < lo < hi < F(3, 4)
    assert 7*(2*lo-1) > 2
    lo, hi = log_bounds(F(16, 5))
    assert lo > F(55, 48)
    assert 3*(lo/F(11, 16)-1) > 2
    assert F(256, 441) + F(8, 3) + 1/(24*F(7, 8)**4) < F(10, 3)

    # Lower bound on the base of the natural logarithm.
    e = sum(F(1, factorial(i)) for i in range(10))
    assert 16*108 + 2*n**4/e**36 < 42**2
    assert 16*1569 + 2*(32/e)**4 < 260**2
    assert F(n, n-1)*42 < 43 and F(n, n-1)*260 < 270
    assert 43**2*2 < 61**2
    assert 61*n/e**9 < 18
    assert F(64, 9) + F(80, 3) < 34
    assert F(160, 3)*F(n, n-1)**2 < 68
    assert 270*64 == 17280 and F(17280, 61) < 2**(n//4-18)
    # e^(n/256) <= 2^(n/4) / 2^(n/4-18) at n=2304.
    assert F(n, 256) < F(2, 3)*18
    assert 122/e**9 < F(1, 50)
    # Refinement using the dimension of the space of count differences.
    assert F(n, n-1)*4*11*2 < 90
    assert F(n, n-1)*256*11*2 < 5700
    assert 90*n/e**9 + 5700*n/e**18 < 27
    assert 257*40*2 == 20560
    assert 20560*8**2*n < 2**(n//4)
    assert 2*32**2 < 46**2
    assert 46*n**3 < e**108
    assert F(16, 3)/e < 2 and 192*8**2*n**2 < 2**(n//8)
    assert 256*1569 < 640**2
    assert (2560*2)**2 * 8**3 < 120000**2
    assert 120000*n**5 < e**108
    assert F(32, 3)/e < 4 and 163840*8**4*n**3 < 2**(n//8)
    assert 2*(34+18) == 104
    assert (16*3)**2 == n and 1-F(104, 16**2) == F(19, 32)
    print("Partition counts, moment bounds and scalar constants verified.")


if __name__ == "__main__":
    main()
