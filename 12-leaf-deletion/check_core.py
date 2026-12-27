"""Exact finite tests of the branch clocks, contraction and four-point count.

Python 3.10+. Only the standard library is needed. These are regression tests,
not substitutes for the asymptotic estimates in Sections 11--16.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import factorial as fact


def grow(trees):
    """One representative per free tree, by adding a leaf as in topic 06."""
    out = {}
    for g in trees:
        n = len(g)
        for v in range(n):
            h = list(g) + [(v,)]
            h[v] += (n,)

            def code(x, p):
                return tuple(sorted(code(y, x) for y in h[x] if y != p))

            out.setdefault(min(code(x, -1) for x in range(n + 1)), tuple(h))
    return list(out.values())


@cache
def discrete(g):
    """Uniform deletion with no reference to clocks."""
    n = len(g)

    @cache
    def law(mask):
        if mask & (mask - 1) == 0:
            return tuple(F(mask == 1 << i) for i in range(n))
        leaves = [i for i in range(n) if mask & (1 << i)
                  and sum(1 for j in g[i] if mask & (1 << j)) == 1]
        laws = [law(mask ^ (1 << i)) for i in leaves]
        return tuple(sum(col) / len(leaves) for col in zip(*laws))

    result = law((1 << n) - 1)
    law.cache_clear()
    return result


# Dictionaries have terms c * t^j exp(-a*t) indexed by (a,j).
def clean(f):
    return {key: value for key, value in f.items() if value}


def multiply(f, h):
    ans = defaultdict(F)
    for (a, j), c in f.items():
        for (b, k), d in h.items():
            ans[a+b, j+k] += c * d
    return clean(ans)


def delay(f):
    """Convolve the distribution function f with a fresh Exp(1) density."""
    out = defaultdict(F)
    for (a, j), c in f.items():
        if a == 1:
            out[1, j+1] += c / (j+1)
        else:
            d = c * fact(j) / (a-1)**(j+1)
            out[1, 0] += d
            for i in range(j+1):
                out[a, i] -= d * (a-1)**i / fact(i)
    return clean(out)


def derivative(f):
    out = defaultdict(F)
    for (a, j), c in f.items():
        if j:
            out[a, j-1] += j * c
        out[a, j] -= a * c
    return clean(out)


def folded(f):
    """The integral of exp(-d) f(t+d) over d >= 0 in formula (38)."""
    out = defaultdict(F)
    for (a, j), c in f.items():
        for i in range(j+1):
            out[a, i] += c * fact(j) / (fact(i) * (a+1)**(j-i+1))
    return clean(out)


def integral(f):
    assert all(a > 0 for a, j in f)
    return sum(c * fact(j) / a**(j+1) for (a, j), c in f.items())


def clock(g):
    """For every vertex integrate over the last two distinct directions."""
    @cache
    def branch(x, parent):
        prod = {(0, 0): F(1)}
        for y in g[x]:
            if y != parent:
                prod = multiply(prod, branch(y, x))
        return delay(prod)

    result = []
    for v, nbrs in enumerate(g):
        cdf = {i: branch(i, v) for i in nbrs}
        density = {i: derivative(cdf[i]) for i in nbrs}
        assert all(integral(f) == 1 for f in density.values())
        ans = F(0)
        for i in nbrs:
            top = folded(density[i])
            if len(nbrs) == 1:
                ans += sum(c for (a, j), c in top.items() if j == 0)
            for j in nbrs:
                if i == j:
                    continue
                prod = multiply(top, density[j])
                for k in nbrs:
                    if k != i and k != j:
                        prod = multiply(prod, cdf[k])
                ans += integral(prod)
        result.append(ans)
    return tuple(result)


def contractions(g, weights):
    """All connected cores of nonleaves containing every branching vertex."""
    must = {i for i, row in enumerate(g) if len(row) >= 3}
    if not must:
        return 0
    opt = [i for i, row in enumerate(g) if len(row) == 2]
    checked = 0
    for size in range(len(opt) + 1):
        for sub in combinations(opt, size):
            core = must.union(sub)
            if sum(j in core for i in core for j in g[i]) != 2 * (len(core)-1):
                continue
            index = {i: 0 for i in core}
            for i in range(len(g)):
                if i not in core:
                    index[i] = len(index) - len(core) + 1
            h = [[] for _ in range(len(g)-len(core)+1)]
            mass = [F(0)] * len(h)
            for i in range(len(g)):
                a = index[i]
                mass[a] += weights[i]
                for j in g[i]:
                    if index[j] != a:
                        h[a].append(index[j])
            flat = tuple(tuple(sorted(row)) for row in h)
            assert len(flat[0]) >= 3 and max(map(len, flat[1:])) <= 2
            assert all(u * 2**len(core) >= v for u, v in zip(mass, discrete(flat)))
            checked += 1
    return checked


def quartet_tests(g):
    """Compare the three pairings against direct counts on truncated rays."""
    @cache
    def path(a, b):
        def visit(v, parent):
            if v == b:
                return (v,)
            for y in g[v]:
                if y != parent:
                    p = visit(y, v)
                    if p:
                        return (v,) + p
            return ()
        return visit(a, -1)

    def dist(i, j):
        return len(path(i, j)) - 1

    @cache
    def line(i, j):
        return ([(p, 0) for p in path(i, j)] +
                [(p, h) for p in (i, j) for h in range(1, 6)])

    @cache
    def counts(i, j, p, q):
        # All rays are distinct even if some attachments agree.
        nums = [0] * 6
        for a, x in line(i, j):
            for b, y in line(p, q):
                d = x + y + dist(a, b)
                if d < 6:
                    nums[d] += 1
        return tuple(sum(nums[:k]) for k in range(1, 7))

    def B(k):
        return k*k + (k-1)**2 if k > 0 else 0

    checked = 0
    for a, b, c, d in combinations_with_replacement(range(len(g)), 4):
        pairs = [(a, b, c, d), (a, c, b, d), (a, d, b, c)]
        sums = sorted(dist(i, j) + dist(p, q) for i, j, p, q in pairs)
        h, rem = divmod(sums[-1] - sums[0], 2)
        assert sums[1] == sums[2] and not rem
        for k, values in enumerate(zip(*(counts(*row) for row in pairs)), 1):
            assert sorted(values) == [B(k-h)] + [B(k) + h*(2*k-1)] * 2
            checked += 1
    return checked


def main():
    trees = [((),)]
    totals = [0] * 4
    for n, expected in enumerate((1, 1, 2, 3, 6, 11, 23, 47, 106, 235), 2):
        trees = grow(trees)
        assert len(trees) == expected
        checks = quartets = 0
        for g in trees:
            law = discrete(g)
            assert law == clock(g)
            checks += contractions(g, law)
            if n <= 8:
                quartets += quartet_tests(g)
        row = [len(trees), n * len(trees), checks, quartets]
        totals = [a+b for a, b in zip(totals, row)]
        print(n, *row)
    print("trees, vertex masses, contractions, quartet thresholds:", *totals)


if __name__ == "__main__":
    main()
