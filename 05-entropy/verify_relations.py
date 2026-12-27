"""Check the examples and the pointwise allocation in separated.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial


def reduced(weights):
    """Recover the reduced relations by comparing all subset sums."""
    sums = [0]
    for w in weights:
        sums += [x+w for x in sums]
    first = {}
    relations = set()
    for mask, total in enumerate(sums):
        if total not in first:
            first[total] = mask
            continue
        other = first[total]
        left, right = mask & ~other, other & ~mask
        assert left and right
        relations.add(tuple(sorted((left, right))))
    assert max(Counter(sums).values()) <= 2
    return relations, len(sums) - len(first)


def example(d):
    m = 1 << d
    base = [(m+2)**i for i in range(m)]
    added = [abs(sum(-a if (u & v).bit_count() % 2 else a
                     for v, a in enumerate(base))) for u in range(m)]
    return base + added


def check_budget(n, relations):
    """Accumulate twice the charge from matching a pattern on all bits but i."""
    charges = [bytearray(1 << n) for _ in range(n)]
    for left, right in relations:
        support = left | right
        for i in range(n):
            if not support >> i & 1:
                continue
            required = support ^ (1 << i)
            free = ((1 << n)-1) ^ required
            extra = free
            while True:
                for pattern in (left, right):
                    mask = (pattern & required) | extra
                    charges[i][mask] += 2
                    toggles = required
                    while toggles:
                        bit = toggles & -toggles
                        charges[i][mask ^ bit] += 1
                        toggles ^= bit
                if not extra:
                    break
                extra = (extra-1) & free
    assert max(map(max, charges)) == 2
    return sum(map(len, charges))


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for n in range(3, 17):
        base = [2**i for i in range(n-1)]
        relations, pairs = reduced(base + [sum(base)])
        assert len(relations) == pairs == 1
    print('Single relation with full support at all sizes 3 through 16.')
    weights = example(3)
    R, count = reduced(weights)
    assert len(R) == 8 and count == 8 * 2**7
    for (a, b), (c, d) in combinations(R, 2):
        assert ((a & c) | (b & d)).bit_count() == 4
        assert ((a & d) | (b & c)).bit_count() == 4
    print(f'Walsh example with 16 weights, {len(R)} relations, {count} pairs.')
    checked = check_budget(len(weights), R)
    # Constants in the scalar logarithmic estimate, checked without logs.
    assert sum(Q(7, 2)**i / factorial(i) for i in range(7)) > 28
    assert 3 * Q(27, 28)**2 > Q(7, 2) - Q(27, 28)
    assert 4 * (Q(729, 784) / 3)**3 < Q(1, 8)
    print(f'PASS  {checked} coordinate and configuration pairs, scalar bounds.')


if __name__ == '__main__':
    main()
