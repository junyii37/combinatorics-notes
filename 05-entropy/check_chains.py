"""Independent exact checks of the chain rules and the analytic cutoffs."""

from fractions import Fraction as F
from itertools import product
from math import comb

# Evaluating at B uniquely encodes counts by the number of ones.
# A table determinant has coefficients of magnitude at most 4**N.
N = 8
B = 1 << (2 * N + 1)


def direct(w):
    distribution = {0: 1}
    for a in w[1:-1]:
        nxt = distribution.copy()
        for s, v in distribution.items():
            nxt[s + a] = nxt.get(s + a, 0) + v * B
        distribution = nxt
    x, y = w[0], w[-1]
    result = []
    # A nonsingular table has a positive entry in the first row.
    for s in distribution.keys() | {s + x for s in distribution}:
        a, b = distribution.get(s, 0), B * distribution.get(s - x, 0)
        c, d = B * distribution.get(s - y, 0), B * B * distribution.get(s - y - x, 0)
        if a * d != b * c:
            result.append((a, b, c, d))
    return sorted(result)


def predicted(i, j, steps):
    path = []
    while j > i:
        d = steps[j]
        if not d or j - d < i:
            return []
        path.append(d)
        j -= d
    level = [(0, B ** path.pop(), B, 0)]
    for gap in reversed(path):
        nxt = []
        for a, b, c, d in level:
            u, v = a + c, b + d
            nxt.append((B ** (gap - 1) * u, B ** (gap - 1) * v, c, d))
            nxt.append((B**gap * a, B**gap * b, B * u, B * v))
        level = nxt
    return sorted(level)


def all_rules():
    choices = [(0, *range(2, j + 1)) for j in range(N)]
    cases = terms = 0
    for steps in product(*choices):
        weights = []
        for d in steps:
            weights.append(sum(weights[-d:]) if d else 1 + sum(weights))
        for i in range(N - 1):
            tables = direct(weights[i:])
            assert tables == predicted(i, N - 1, steps)
            cases += 1
            terms += len(tables)
    print("endpoint cases", cases, "nonsingular tables", terms)


def analytic():
    budgets = (6, 7, 8, 9, 8, 7, 6, 5, 4)
    limits = (598, 180, 45, 12, 7, 5, 4, 3, 2)

    def square(k, e):
        m = 2 * (k + 1) + e
        w = k + 1 + e
        return F((7 * (m + 1) + 35 * w * w) ** 2, 100 * 2 ** (2 * m - k))

    for k, (budget, limit) in enumerate(zip(budgets, limits)):
        assert square(k, budget + 1) < F(limit, 1000) ** 2
    assert square(9, 0) < F(8, 1000) ** 2
    assert F(11, 10) ** 4 / 8 < F(43, 100) ** 2
    assert F(sum(limits), 1000) + F(8, 1000) / (1 - F(43, 100)) < F(7, 8)

    partial = sum(F(2, j * 3**j) for j in range(1, 30, 2))
    assert F.from_float(0.693147180559) < partial
    assert partial + F(2, 31 * 3**31) * F(9, 8) < F.from_float(0.693147180560)
    assert F(13, 1) * (1 - F(101, 301) ** 2) * F.from_float(0.1) > 1
    assert F.from_float(0.01) - F(1, 100) < F(1, 2**59)
    counts = [comb(k + 1 + b, k + 1) for k, b in enumerate(budgets)]
    print("finite path counts", counts, "total", sum(counts))
    print("cutoffs, tail and logarithm constants pass")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    all_rules()
    analytic()
