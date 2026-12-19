#!/usr/bin/env python3
"""Independent audit. Uses positional partial orders, prefix insertion and a
direct permutation count. No import from the primary verification script.
"""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from functools import lru_cache


def order(p):
    return tuple(sorted(range(len(p)), key=p.__getitem__))


def direct():
    # Compare triples directly, ignoring every ordering with a hit before 9.
    count = Counter()
    for w in permutations(range(9)):
        for j in range(7):
            x, y, z = w[j:j + 3]
            if x < z < y or y < x < z:
                if j == 6:
                    count["A" if x < z < y else "B"] += 1
                break
    assert count == {"A": 5270, "B": 5857}
    print("Direct count of all 9! orderings:", dict(count))


def poset(u, v, d):
    # Value order imposes two chains on window positions.
    # Topologically order the union graph, counting all linear extensions.
    k = len(u)
    before = [0] * (k + d)
    for pattern, start in ((u, 0), (v, d)):
        chain = [i + start for i in order(pattern)]
        for i, j in zip(chain, chain[1:]):
            before[j] |= 1 << i

    @lru_cache(maxsize=None)
    def visit(left):
        if not left:
            return 1
        acc = 0
        candidates = left
        while candidates:
            bit = candidates & -candidates
            candidates -= bit
            if not before[bit.bit_length() - 1] & left:
                acc += visit(left - bit)
        return acc

    value = visit((1 << (k + d)) - 1)
    visit.cache_clear()
    return value


def audit_J(k):
    low = Q(100)
    for a in permutations(range(k)):
        b = (a[-1], *a[:-1])
        D = sum(poset(u, a, 1) - poset(u, b, 1) for u in (a, b))
        scale = factorial(2 * k - 1)
        costs = 2 * (k + 1) * (scale // factorial(k))
        for d in range(2, k):
            weight = factorial(k + 1) * (scale // factorial(k + d))
            costs += weight * (poset(a, b, d) + poset(b, b, d))
        low = min(low, D - Q(40 * costs, 37 * scale))
    print("Two-chain audit k =", k, "min J =", low)
    return low


def audit_layers(k, L):
    # Push previous nonzero counts upwards by inserting each possible first
    # rank. Store total count and signed excess, both in integers.
    aggregate, end = Q(10), Q(10)
    equal = []
    for a in permutations(range(k)):
        b = (a[-1], *a[:-1])
        forbidden = {order(a), order(b)}
        current = {a[:-1]: (1, -1), b[:-1]: (1, 1)}
        for n in range(k + 1, L + 1):
            new = defaultdict(lambda: [0, 0])
            for prefix, (mass, delta) in current.items():
                for i in range(n):
                    window = (i, *(x + (x >= i) for x in prefix))
                    if order(window) in forbidden:
                        continue
                    row = new[window[:-1]]
                    row[0] += mass
                    row[1] += delta
            current = new
            total, diff = map(sum, zip(*current.values()))
            r = Q((k + 1) * diff, 2 * total)
            aggregate = min(aggregate, r)
            if r == Q(1174, 11127):
                equal.append((tuple(x + 1 for x in a), n))
        end = min(end, min(Q((k + 1) * v, 2 * u) for u, v in current.values()))
    print("Insertion audit k =", k, "min aggregate =", aggregate, "min final =", end)
    return aggregate, end, equal


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    direct()
    assert audit_layers(3, 14) == (Q(1174, 11127), Q(33338, 314809),
                                    [((1, 3, 2), 9), ((3, 1, 2), 9)])
    assert audit_layers(4, 11) == (Q(10, 33), Q(55, 254), [])
    assert audit_J(5) == Q(338, 777)
    assert audit_J(6) == Q(88, 111)
    assert audit_J(7) == Q(721817, 999999)
    print("PASS: independent audit.")
