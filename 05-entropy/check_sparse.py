"""Exact illustrations for sparse.md. Requires only Python 3.9+."""

from collections import Counter
from fractions import Fraction
from math import comb


def fibre_counts(weights):
    freq = Counter({0: 1})
    for weight in weights:
        freq.update({s + weight: count for s, count in freq.items()})
    assert sum(freq.values()) == 2 ** len(weights)
    return freq


def excess(freq, n):
    return Fraction(sum(count**2 for count in freq.values()), 2**n) - 1


def blocks(t, k):
    total = 3 ** (t * (k - 1))
    weights = []
    for i in range(t):
        powers = [3 ** (i * (k - 1) + j) for j in range(k - 1)]
        weights.extend(powers)
        weights.append(total - sum(powers))
    assert len(weights) == t * k and min(weights) > 0
    return total, weights


def main():
    for n in range(2, 16):
        weights = [1] + [2**j for j in range(n - 1)]
        freq = fibre_counts(weights)
        assert max(freq.values()) == 2
        assert excess(freq, n) == 1 - Fraction(2, 2**n)
    print("Repeated first binary weight: exact fibre counts for n = 2,...,15")
    for t, k in [(2, 2), (3, 3), (4, 3), (5, 4)]:
        total, weights = blocks(t, k)
        freq = fibre_counts(weights)
        b = sum(
            Fraction(comb(t, j) * comb(t - j, j), 2 ** (2 * k * j))
            for j in range(1, t // 2 + 1)
        )
        assert b == excess(freq, t * k) <= Fraction(1, 3)
        expected = comb(t, t // 2)
        assert freq[(t // 2) * total] == expected
        print(f"Blocks t={t}, k={k}: B={b}, central representations={expected}")
    # Equality in the hypothesis is attainable, for example with this list.
    boundary = [1, 1, 3, 4]
    assert excess(fibre_counts(boundary), len(boundary)) == 1
    print("All checks passed.")


if __name__ == "__main__":
    main()
