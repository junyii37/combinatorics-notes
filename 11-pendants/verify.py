"""Exact checks for the uniform pendant extension. Python 3.10+, standard library."""
from fractions import Fraction
from itertools import combinations
from math import comb


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def multiply(f, g):
    result = [0] * (len(f) + len(g) - 1)
    for j, x in enumerate(f):
        for k, y in enumerate(g):
            result[j+k] += x * y
    return result


def determinant(v, j):
    return v[j]**2 - v[j-1] * v[j+1]


def strict(v):
    return min(v) > 0 and all(determinant(v, j) > 0 for j in range(1, len(v)-1))


def check_lemma():
    pairs = indices = 0
    for n in range(3, 61):
        for b in range(3, n+1):
            pairs += 1
            c = [comb(n, j) for j in range(n+1)]
            d = [choose(n-b, j-1) for j in range(n+1)]
            w = [Fraction(v, u) for u, v in zip(c, d)]
            # Multiply by the denominator of the threshold to keep integers.
            at_limit = [2*(b-2)*v + b*(n+1)*u for v, u in zip(c, d)]
            for j in range(1, n):
                indices += 1
                p1 = Fraction(b * choose(n-b, j-1), c[j])
                p2 = Fraction(comb(b, 2) * choose(n-b, j-2), c[j])
                lhs = j*(n-j)*(w[j-1] + w[j+1] - 2*w[j])
                assert b*lhs == 2*((b-2)*p2 - (b-1)*p1)
                assert determinant(d, j) >= 0
                slack = determinant(at_limit, j)
                assert slack >= 0
                assert (slack == 0) == (b == n and j == 2)
    print(f"Hypergeometric identity and threshold: {pairs} pairs, {indices} indices")


def transform(f, n, a, b):
    result = [0] * (b*n+1)
    for j, s in enumerate(f):
        for k in range(b*(n-j)+1):
            result[j+k] += s * comb(b*(n-j), k) * a**k
    return result


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for part in range(lo, n+1):
        for tail in partitions(n-part, part):
            yield (part,) + tail


def check_cliques():
    # A union of cliques of sizes m_i has polynomial prod_i (1+m_i x).
    count = 0
    for n in range(1, 13):
        for parts in partitions(n):
            f = [1]
            for size in parts:
                f = multiply(f, [1, size])
            extra = n - len(parts) - sum(size // 4 for size in parts)
            assert extra >= 0
            for a in (1, 2, 5):
                for b in (3, 4, 5, 8):
                    g = transform(f, n, a, b)
                    h = [comb(b*extra, k)*a**k for k in range(b*extra+1)]
                    for size in parts:
                        block = transform([1, size], 1+size//4, a, b)
                        assert strict(block)
                        h = multiply(h, block)
                    assert h == g and strict(g)
                    count += 1
    # The unsupplemented block really can fail, even for an actual base.
    assert not strict(transform([1, 12], 1, 1, 4))
    assert strict(transform([1, 12], 12, 1, 4))
    print(f"Disjoint-clique cases: {count} transforms, including large reciprocal root magnitudes")


def brute(n, edges):
    result = [0] * (n+1)
    for mask in range(1 << n):
        if all((mask & edge).bit_count() <= 1 for edge in edges):
            result[mask.bit_count()] += 1
    while not result[-1]:
        result.pop()
    return result


def check_actual_sets():
    # Compare the transformation with literal strong-set enumeration.
    count = 0
    for n, a, b in ((2, 2, 3), (3, 1, 3), (3, 1, 4)):
        possible = [sum(1 << i for i in e) for k in range(2, n+1)
                    for e in combinations(range(n), k)]
        for code in range(1 << len(possible)):
            base = [edge for i, edge in enumerate(possible) if code >> i & 1]
            augmented = base.copy()
            total = n
            for v in range(n):
                for _ in range(b):
                    augmented.append((1 << v) | (((1 << a)-1) << total))
                    total += a
            actual = brute(total, augmented)
            assert actual == transform(brute(n, base), n, a, b)
            assert strict(actual)
            count += 1
    print(f"Direct strong-set enumeration: {count} hypergraph extensions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O so assertions are enabled.")
    check_lemma()
    check_cliques()
    check_actual_sets()
    print("All exact checks passed.")
