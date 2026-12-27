"""Finite identity checks for set-window.md with the standard Python library.

These do not check random graph asymptotics.
"""

from fractions import Fraction as F
from itertools import product
from math import exp, expm1, prod, sqrt
from random import Random


def type_costs(odds):
    s = [1 / (x * y) for x, y in odds] + [F(0)]
    assert all(s[i] >= s[i + 1] for i in range(len(odds)))
    parts = [prod((1 + x) * (1 + y) for x, y in odds[:i])
             for i in range(len(odds) + 1)]
    z = sum((s[i] - s[i + 1]) * parts[i + 1] for i in range(len(odds)))
    d = z - s[0] - sum(1 / x for x, _ in odds)
    assert z == s[0] + sum(parts[i] * (1 + 1 / x + 1 / y)
                           for i, (x, y) in enumerate(odds))
    assert d == sum(parts[i] * (1 + 1 / y) + (parts[i] - 1) / x
                    for i, (x, y) in enumerate(odds))
    return z, d, s


def enumerate_reports(odds):
    """Enumerate every pass pattern in every positive-probability state."""
    z, d, s = type_costs(odds)
    m = len(odds)
    zero = invalid = F(0)
    pair = [F(0)] * m
    child = [F(0)] * m
    for i in range(1, m + 1):
        if s[i - 1] == s[i]:
            continue
        for pattern in product((0, 1), repeat=2 * i):
            mass = s[i - 1] - s[i]
            for j in range(i):
                mass *= (odds[j][0] ** pattern[2 * j]
                         * odds[j][1] ** pattern[2 * j + 1])
            parents = [j for j in range(i) if pattern[2 * j]]
            children = [j for j in range(i) if pattern[2 * j + 1]]
            if not parents and not children:
                zero += mass
            elif not parents and len(children) == 1:
                child[children[0]] += mass
            elif len(parents) == 1 and parents == children:
                pair[parents[0]] += mass
            else:
                invalid += mass
    assert zero == s[0]
    assert child == [1 / x for x, _ in odds]
    assert pair == [1] * m
    assert sum(pair) + invalid == d
    assert sum(child) + zero + d == z


def cost_poly(a, b):
    z = prod((1 + x) * (1 + y) for x, y in zip(a, b))
    return z, z - 1 - sum(b)


def check_rounding(a, b, roots):
    """Check random thinning at a single step of the measure."""
    z, d = cost_poly(a, b)
    total_z = total_d = F(0)
    for bits in product((0, 1), repeat=len(roots)):
        mass = prod(r * r if bit else 1 - r * r
                    for r, bit in zip(roots, bits))
        a2 = [x * bit / r for x, r, bit in zip(a, roots, bits)]
        b2 = [y * bit / r for y, r, bit in zip(b, roots, bits)]
        value_z, value_d = cost_poly(a2, b2)
        total_z += mass * value_z
        total_d += mass * value_d
    assert total_z <= z and total_d <= d


def closed(lam, alpha):
    w = expm1(lam) / lam
    x = min(1.0, (sqrt(9 + 16 * (expm1(lam) - lam * alpha)) - 3) / 4)
    y = (w - alpha + x * x / lam) / (3 + 4 * x)
    t = min(1 - alpha, y)
    assert 0 <= t <= alpha + 1e-12
    assert alpha + t * (3 + 2 * x) <= w + 1e-10
    assert alpha + t * (3 + 2 * x + 2 / x) <= w + 1 / lam + 1e-10
    for j in range(101):
        trial = j / 100
        assert y <= (w - alpha + trial * trial / lam) / (3 + 4 * trial) + 1e-10
    return alpha + t


def main():
    rng = Random(106981)
    grid = [F(1, 5), F(1, 3), F(1, 2), F(1), F(2), F(7)]
    n_bounds = n_patterns = n_rounding = 0
    for m in range(1, 13):
        for _ in range(36):
            odds = sorted([(rng.choice(grid), rng.choice(grid)) for _ in range(m)],
                          key=lambda pair: prod(pair))
            z, d, _ = type_costs(odds)
            assert z >= d >= m * m
            if m >= 2:
                assert z >= m * m + 4 * (m - 1)
            for j in range(21):
                x = F(j, 20)
                assert d + x * x * (z - d) >= 1 + (3 + 4 * x) * (m - 1)
                n_bounds += 1
            if m <= 4:
                enumerate_reports(odds)
                n_patterns += 1
                roots = [rng.choice(grid[:4]) for _ in odds]
                check_rounding(*zip(*odds), roots)
                n_rounding += 1

    print("Exact cost and supporting inequality checks", n_bounds)
    print("Exact report enumerations", n_patterns)
    print("Exact random rounding checks", n_rounding)
    for lam in (0.02, 0.1, 0.5, 1, 1.5, 2, 5):
        for j in range(50, 101):
            closed(lam, j / 100)
    print("Double and singleton budget checks", 7 * 51)
    threshold = (5 - sqrt(4 * exp(1) - 7)) / 4
    assert abs(closed(1, threshold) - 1) < 1e-10
    assert closed(1, threshold - 1e-4) < 1
    print(f"lambda = 1, critical component ratio = {threshold:.12f}")
    print("alpha          coverage       TV")
    for alpha in (0.5, 0.625, 0.75, threshold, 0.8, 1):
        value = closed(1, alpha)
        print(f"{alpha:12.9f}   {value:.9f}    {1 - (1 + value) / exp(1):.9f}")


if __name__ == "__main__":
    main()
