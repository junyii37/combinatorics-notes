"""Small exact regression tests for the endpoint and covariance estimates."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations

from verify import solve
from verify_siblings import grow


def subsets(S):
    for size in range(len(S) + 1):
        for sub in combinations(S, size):
            yield frozenset(sub)


def orders(g):
    """Enumerate first-discovery lists of one complete excursion, by rate."""
    n = len(g)

    @cache
    def exits(S):
        # The final column is the probability of returning to the apex
        # before leaving S through another vertex of the base graph.
        A = [[1 + len(g[x]) if x == y else -int(y in g[x])
              for y in S] for x in S]
        B = [[int(y in g[x] and y not in S) for y in range(n)] + [1]
             for x in S]
        return dict(zip(S, solve(A, B)))

    def visit(word, rate):
        row = exits(frozenset(word))[word[-1]]
        yield word, rate * row[n]
        for y in range(n):
            if row[y]:
                yield from visit(word + (y,), rate * row[y])

    for x in range(n):
        yield from visit((x,), Q(1))
    exits.cache_clear()


def union(left, right):
    ans = defaultdict(Q)
    for x, a in left.items():
        for y, b in right.items():
            ans[x | y] += a * b
    return ans


def cover(law, U):
    return sum((p for M, p in law.items() if M >= U), Q(0))


def check_pair(V, prefixes, rates, final, x, y, p):
    """Check (4), (5), (6) of nonstar.md before Poisson averaging."""
    def piece(i, j):
        pieces = {M: w for M, w in prefixes[i].items() if j not in M}
        h = sum(pieces.values())
        return h, {M: v / h for M, v in pieces.items()}

    a, X = piece(x, y)
    b, Y = piece(y, x)
    both = union(X, Y)
    r = min(Q(1, 2), (2 - p / (1 - p)) / 3)
    rest = V - {x, y}
    assert all(cover(X, {v}) <= r for v in rest)
    ordinary = {M: w for M, w in rates.items() if M <= rest}
    single = {M: w for M, w in rates.items() if x in M and y not in M}
    eta = sum(single.values())
    assert eta == a * (1 - p)
    single = {M: w / eta for M, w in single.items()}
    powers = [{frozenset(): Q(1)}]
    for _ in range(3):
        powers.append(union(powers[-1], single))

    Hx = {U: cover(X, U) for U in subsets(rest)}
    for U, hx in Hx.items():
        hy, h = cover(Y, U), cover(both, U)
        gain = sum(w * (Hx[U - M] - hx) for M, w in ordinary.items())
        assert gain >= b * (h - hx)
        for k, law in enumerate(powers):
            actual = sum(w * final[(U | {x, y}) - M][y] for M, w in law.items())
            lower = a * p * hx
            if k:
                lower += b * (hy + (1 - (1 - r)**(2*k)) * (h - hy) / r)
            assert actual >= lower
    return len(Hx) * len(powers)


def check_coupling(V, rates, final, hit):
    """Use fixed counts of shared and private excursions in covariance.md."""
    n = len(V)
    law = {M: w / n for M, w in rates.items()}
    powers = [{frozenset(): Q(1)}]
    for _ in range(4):
        powers.append(union(powers[-1], law))
    masks = list(subsets(V))
    covers = [{U: cover(dist, U) for U in masks} for dist in powers[:3]]
    cases = [(0, 2), (1, 1), (2, 1), (1, 2), (2, 2)]
    for a, b in cases:
        # Given the common mask and the extra excursion, the two gains
        # are independent and have the same conditional probability.
        c = covers[b]
        joint = sum(v * w * (c[V - C - M] - c[V - C])**2
                    for C, v in powers[a].items() for M, w in rates.items())
        bound = Q(0)
        for i in V:
            fi = sum(v * final[V - C][i] for C, v in powers[a+b].items())
            no_i = sum(v for M, v in law.items() if i not in M)
            factor = no_i**b
            for j in V - {i}:
                no_j = sum(v for M, v in law.items() if j not in M)
                neither = sum(v for M, v in law.items() if i not in M and j not in M)
                # No common hit of j, given that at least one of the
                # a+b excursions avoiding i hit j, gives the quotient.
                r = neither / no_i
                factor += 2 * hit[i, j] * (no_j**b - neither**b) * (
                    r**a * (1 - r**b) / (1 - r**(a+b)))
            bound += fi * factor
        assert joint <= bound
    return len(cases)


def check(g):
    V = frozenset(range(len(g)))
    words = list(orders(g))
    assert sum(w for _, w in words) == len(g)
    rates, hit = defaultdict(Q), defaultdict(Q)
    prefixes = [defaultdict(Q) for _ in V]
    final = {U: [Q(0)] * len(g) for U in subsets(V)}
    for word, w in words:
        M = frozenset(word)
        rates[M] += w
        for i in word[1:]:
            hit[word[0], i] += w
        for k, i in enumerate(word):
            prefixes[i][frozenset(word[:k])] += w
    # i is the last new member of U if its prefix covers U minus i.
    for i in V:
        for prefix, w in prefixes[i].items():
            for U in subsets(prefix):
                final[U | {i}][i] += w
    assert all(sum(row) == cover(rates, U) for U, row in final.items() if U)
    pairs = sum(check_pair(V, prefixes, rates, final, x, y, hit[x, y])
                for x in V for y in g[x])
    return len(words), pairs, check_coupling(V, rates, final, hit)


def cycles(*sizes):
    g = []
    for size in sizes:
        s = len(g)
        g.extend(frozenset((s + (i-1) % size, s + (i+1) % size))
                 for i in range(size))
    return tuple(g)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    graphs = [(frozenset(),)]
    cases = []
    for _ in range(2, 6):
        graphs = grow(graphs)
        cases.extend(graphs)
    cases.extend([cycles(3, 3), cycles(8), cycles(4, 4)])
    for d in (3, 4, 6):
        g = list(cycles(8))
        for j in range(2, d):
            g[0] |= {j}
            g[j] |= {0}
        cases.append(g)
    words, pairs, coupled = map(sum, zip(*(check(g) for g in cases)))
    print(f"{len(cases)} graphs, {words} ordered discovery lists")
    print(f"{pairs} endpoint tests, {coupled} two-copy tests")
