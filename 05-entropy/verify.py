#!/usr/bin/env python3
"""Exact certificate for common-parameter Bernoulli entropy, n = 2,...,6.

Run with Python 3.10 or later. Optional positional dimensions select a subset.
All bounds use fractions.Fraction or integers. See note.md for the proof.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import gcd
import sys


def equations(n):
    """Subset-sum equalities in the nonnegative gap coordinates."""
    for b in product((-1, 0, 1), repeat=n):
        if next((x for x in b if x), 0) != 1:
            continue  # skip zero and keep one of b, -b
        h = tuple(sum(b[i:]) for i in range(n))
        if min(h) < 0 < max(h):
            yield h
    # Equations with only one sign are intersections of coordinate faces.
    # The first coordinate is strictly positive in an admissible solution.
    for j in range(1, n):
        yield tuple(int(i == j) for i in range(n))


def combine(x, y, a, b):
    z = tuple(a * u + b * v for u, v in zip(x, y))
    d = gcd(*z)
    return tuple(v // d for v in z)


def minimal_support(rays):
    # Extreme rays of a linear subspace intersected with the orthant
    # are exactly the nonzero vectors with inclusion-minimal support.
    masks = {g: sum(1 << i for i, v in enumerate(g) if v) for g in rays}
    return tuple(sorted(g for g, s in masks.items()
                        if not any(t != s and (t & s) == t for t in masks.values())))


def all_cones(n):
    rows = list(equations(n))

    @lru_cache(maxsize=None)
    def products(g):
        return tuple(sum(v * w for v, w in zip(g, row)) for row in rows)

    axes = tuple(tuple(int(i == j) for i in range(n)) for j in reversed(range(n)))
    cones = {axes}
    for j in range(len(rows)):
        # Retain every old cone as well as its section by this equation.
        new = set()
        for cone in cones:
            pos, zero, neg = [], [], []
            for g in cone:
                d = products(g)[j]
                if d > 0:
                    pos.append((g, d))
                elif d < 0:
                    neg.append((g, -d))
                else:
                    zero.append(g)
            if pos and neg:
                rays = set(zero)
                rays.update(combine(x, y, b, a)
                            for x, a in pos for y, b in neg)
                new.add(minimal_support(rays))
            elif any(g[0] > 0 for g in zero):
                new.add(tuple(zero))
        cones.update(new)
    return cones


def profile(n, cone):
    # A subset is identified by its vector of sums on all these rays.
    sums = [(0,) * len(cone)]
    for i in range(n):
        shift = [sum(g[:i+1]) for g in cone]
        sums += [tuple(u + v for u, v in zip(s, shift)) for s in sums]
    fibers = {}
    for mask, s in enumerate(sums[1:-1], 1):  # omit empty and full sets
        fibers.setdefault(s, [0] * (n - 1))[mask.bit_count() - 1] += 1
    return tuple(sorted(map(tuple, fibers.values())))


def log_unit(x):
    y = (x - 1) / (x + 1)
    lower = 2 * (y + y**3 / 3 + y**5 / 5 + y**7 / 7)
    return lower, lower + y**9 / 4


LOG2 = log_unit(Q(2))


@lru_cache(maxsize=4096)
def log_bounds(x):
    if not isinstance(x, Q) or x < 1:
        raise ValueError("expected a rational argument >= 1")
    e = 0
    while x >= 2:
        x /= 2
        e += 1
    low, high = log_unit(x)
    return low + e * LOG2[0], high + e * LOG2[1]


def upper_bounds(n, fibers, left, right):
    """One upper bound for each D times the normalized fiber term."""
    lo = [left**i for i in range(2*n)]
    hi = [right**i for i in range(2*n)]
    log_min = log_bounds(1/right)[0]
    log_max = log_bounds(1/left)[1] if left else None
    # Lower bound b[k] for B_k over the entire interval.
    b = {k: k*(k-1)*lo[k-1] - 2*k*(n-k)*hi[k]
         + (n-k)*(n-k-1)*lo[k+1] for k in range(1, n)}
    for fiber in fibers:
        m = fiber[0][0]
        a_min = sum(c * lo[k-m] for k, c in fiber)
        a_max = sum(c * hi[k-m] for k, c in fiber)
        lower, upper = log_bounds(a_min)[0], log_bounds(a_max)[1]
        v = (1 + right)**2 / a_min * sum(
            c*d*(k-j)**2*hi[j+k-m-1]
            for (j, c), (k, d) in combinations(fiber, 2))
        for k, c in fiber:
            if not left and k >= 2:
                continue  # B_k >= 0 on [0,1/16], so this term cannot help
            if b[k] >= 0:
                bound = lower + (k-m) * log_min
            else:
                bound = upper + ((k-m) * log_max if k > m else 0)
            v -= c * b[k] * bound
        yield v


def certify(n, profiles):
    # A fiber with one subset contributes zero. Equal fibers are cached,
    # with repetitions in the profile retained.
    atoms = sorted({a for p in profiles for a in p if sum(a) > 1})
    indices = {a: i for i, a in enumerate(atoms)}
    rows = sorted({tuple(indices[a] for a in p if sum(a) > 1)
                   for p in profiles}, key=len)
    fibers = [tuple((k, c) for k, c in enumerate(a, 1) if c) for a in atoms]
    scale = 10_000

    def visit(l, u):
        if l > 0 or u <= Q(1, 16):
            caps = [-((-scale * v) // 1) for v in upper_bounds(n, fibers, l, u)]
            limit = (scale * (n-1) * (1+l)**n) // 1
            if all(sum(caps[i] for i in row) < limit for row in rows):
                return 1, u-l
        if u-l <= Q(1, 4096):
            raise ArithmeticError(f"inconclusive on [{l}, {u}]")
        mid = (l+u) / 2
        count1, width1 = visit(l, mid)
        count2, width2 = visit(mid, u)
        return count1+count2, min(width1, width2)

    return visit(Q(0), Q(1))


def main(dims):
    print("n  cones  profiles  intervals  min_width  result")
    for n in dims:
        if n not in range(2, 7):
            raise ValueError("supported dimensions are 2 through 6")
        cones = all_cones(n)
        profiles = {profile(n, c) for c in cones}
        count, width = certify(n, profiles)
        print(f"{n} {len(cones):6d} {len(profiles):9d} {count:10d} {str(width):>10}  PASS",
              flush=True)


if __name__ == "__main__":
    main(map(int, sys.argv[1:]) if sys.argv[1:] else range(2, 7))
