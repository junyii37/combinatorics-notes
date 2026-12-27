"""Check for the strengthened version of (6) in covariance.md, using v = exp(-z/20).

No transcendental evaluation. All coefficients use fractions and integers.
See no_enumeration.md for the polynomial and covering argument.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, factorial, lcm

N = 20
BOUND = F(281, 500)


def polynomial(i, d, tail=False):
    """Sparse coefficients of the bound after clearing 1 - v**d."""
    b = F(10*N, 21*i)
    coeff = defaultdict(F)
    coeff[0] = BOUND - b
    coeff[d] = b - BOUND

    def add_j(k, sign):
        factor = sign * 2 * (1-b) * N / k
        coeff[d] -= factor
        coeff[d+k] += factor

    add_j(N-d, 1)
    add_j(N, -1)
    if not tail:
        step = 2 if i < 4*N else 16
        coeff[i+1] += b
        coeff[i+1+d] -= b
        add_j(i+step, -1)
        add_j(i+step+d, 1)
    assert sum(coeff.values()) == 0
    assert coeff[0] > 0
    scale = lcm(*(x.denominator for x in coeff.values()))
    return {k: x.numerator * (scale // x.denominator)
            for k, x in coeff.items() if x}


def bernstein(coeff):
    """Return the Bernstein coefficients multiplied by degree factorial."""
    n = max(coeff)
    return [sum(a * comb(j, k) * factorial(k) * factorial(n-k)
                for k, a in coeff.items() if k <= j)
            for j in range(n+1)]


def check(row, depth, counts):
    if min(row) >= 0:
        counts[depth] += 1
        return
    assert depth < 6
    left, right = [], []
    while row:
        shift = len(row)-1
        left.append(row[0] << shift)
        right.append(row[-1] << shift)
        row = [a+b for a, b in zip(row, row[1:])]
    check(left, depth+1, counts)
    check(right[::-1], depth+1, counts)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    counts = Counter()
    polys = [polynomial(i, d) for i in range(N, 4*N) for d in range(N//4, N)]
    polys += [polynomial(i, N//4) for i in range(4*N, 13*N)]
    polys.append(polynomial(13*N, N//4, tail=True))
    for coeff in polys:
        check(bernstein(coeff), 0, counts)
    assert sum(F(n, 2**depth) for depth, n in counts.items()) == len(polys)
    print(f'{len(polys)} polynomials, maximum degree {max(map(max, polys))}')
    for depth in sorted(counts):
        print(f'depth {depth}  intervals {counts[depth]}')
    print(f'PASS. Bound {BOUND} for every positive z.')


if __name__ == '__main__':
    main()
