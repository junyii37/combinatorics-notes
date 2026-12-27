"""Exact curvature check for the five distinct weights in distinct.md."""

from fractions import Fraction as F
from itertools import product
from math import prod


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    weights = (1, 2, 3, 4, 7)
    p = (F(1, 2), F(1, 2), F(1, 10), F(1, 10), F(1, 4))
    direction = (0, 0, 1, -1, 0)
    mass = [[F(0)] * 3 for _ in range(sum(weights) + 1)]
    for bits in product((0, 1), repeat=len(weights)):
        k = sum(x*w for x, w in zip(bits, weights))
        a, b, c = F(1), F(0), F(0)
        for x, r, d in zip(bits, p, direction):
            if not x:
                r, d = 1-r, -d
            assert c*d == 0
            a, b, c = a*r, b*r + a*d, c*r + b*d
        for j, value in enumerate((a, b, 2*c)):
            mass[k][j] += value
    assert tuple(map(sum, zip(*mass))) == (1, 0, 0)
    rows = [(1600*a, 16*b, 8*c) for a, b, c in mass]
    assert rows == ([(243, 0, -3)]*3 + [(270, 3, 0)] + [(54, 0, 6)]*3
                    + [(111, -3, -1)] + [(84, 0, -4)]*2 + [(93, 1, -3)]
                    + [(18, 0, 2)]*3 + [(10, -1, 0)] + [(1, 0, -1)]*3)
    argument = prod(u**(-int(z)) for u, v, z in rows)
    cost = 50 * sum(v*v/u for u, v, z in rows)
    assert argument == F(6354349903867, 5038848) and argument > 3**12
    assert cost == F(38740, 3441) and cost < 12
    print(f"PASS  8 H''(0) = log({argument}) - {cost} > 0")


if __name__ == '__main__':
    main()
