#!/usr/bin/env python3
"""Independent finite checks for MathOverflow 487716. Python 3.10+, no packages.

Run with python3 check487716.py without the -O option. The script reads and
writes no data files. Its finite checks supplement the proof in the note.
"""

from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, gcd


def add_if_independent(pivots, column):
    """Exact elimination over Q using only integer row combinations."""
    c = list(column)
    for i in range(len(c)):
        if not c[i]:
            continue
        if i not in pivots:
            common = gcd(*c[i:])
            pivots[i] = tuple(x // common for x in c)
            return True
        p = pivots[i]
        a, b = p[i], c[i]
        for j in range(i, len(c)):
            c[j] = a * c[j] - b * p[j]
    return False


def inequality(n, m):
    # n <= m + sqrt(2) / 3 * m^(3/2), squared only when both sides positive.
    return n <= m or 9 * (n - m) ** 2 <= 2 * m**3


def check_small_families():
    # Elements of a four-point universe are bits; the family is a bit mask
    # on its 16 subsets. Test ALL labelled families with the covering property.
    universe = range(16)
    covers = [sum(1 << a for a in universe if s & a == s) for s in universe]
    pair_covers = [covers[s] for s in universe if s.bit_count() == 2]
    checked = 0
    for family in range(1 << 16):
        if any((family & c).bit_count() < 2 for c in pair_covers):
            continue
        checked += 1
        rows = [a for a in universe if family >> a & 1]
        intersections = sorted({a & b for a, b in combinations(rows, 2)})
        basis, nonprivate = {}, {}
        selected = set()
        private_counts, shared_counts = [0] * 5, [0] * 5
        for s in universe:
            v = tuple(int(s & a == s) for a in rows)
            if not add_if_independent(basis, v):
                continue
            k = s.bit_count()
            selected.add(s)
            children = [s ^ (1 << i) for i in range(4) if s >> i & 1]
            assert all(t in selected for t in children)
            if sum(v) == 1:
                assert k >= 3
                assert all((family & covers[t]).bit_count() >= 2 for t in children)
                private_counts[k] += 1
            else:
                assert sum(v) >= 2
                shared_counts[k] += 1
                # Restrict v v^T off the diagonal to one row per intersection.
                restricted = (int(s & a == s) for a in intersections)
                assert add_if_independent(nonprivate, restricted)
        assert len(selected) == len(rows)
        assert sum(shared_counts) <= len(intersections)
        for k in (3, 4):
            p, b = private_counts[k], shared_counts[k - 1]
            assert (factorial(k) * p) ** (k - 1) <= (factorial(k - 1) * b) ** k
            assert 9 * p**2 <= 2 * b**3
        assert inequality(len(rows), len(intersections))
    print(f"Checked all 65,536 families on four points, {checked:,} satisfy pair coverage.")


def check_examples():
    # For finite h, each label owns three points. The complement of a member
    # contains both full labelled groups and one point from a different group.
    for h in range(3, 13):
        all_points = (1 << (3 * h)) - 1
        groups = [7 << (3 * i) for i in range(h)]
        families = [set() for _ in range(h)]
        complements = set()
        for i, j in combinations(range(h), 2):
            base = groups[i] | groups[j]
            choices = [1 << x for x in range(3 * h) if not (base >> x & 1)]
            assert len(choices) >= h
            for x in choices[:h]:
                a = base | x
                assert a not in complements
                complements.add(a)
                for t in (i, j):
                    families[t].add(all_points ^ a)
        for f, g in combinations(families, 2):
            assert len(f & g) == h
        for f, g, k in combinations(families, 3):
            assert not f & g & k
        for i, f in enumerate(families):
            assert all(not x & groups[i] for x in f)
        original = set.union(*families)
        assert len(original) == len(complements) == h * comb(h, 2)
        unions = {a | b for a, b in combinations(original, 2)}
        via_complement = {all_points ^ (a & b) for a, b in combinations(complements, 2)}
        assert unions == via_complement
        assert inequality(len(original), len(unions))
    print("Direct original-family verification for h = 3 through 12 passed.")


def ceil_cuberoot_ratio(n, d):
    lo, hi = 0, 1
    while hi**3 * d < n:
        hi *= 2
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if mid**3 * d < n:
            lo = mid
        else:
            hi = mid
    return hi


def check_affine_blocks():
    points = (0, 1, 4, 9, 11)
    ratios = {Fraction(x-z, y-z) for x, y, z in permutations(points, 3)}
    assert len(ratios) == 60
    gaps = [Fraction(min(b-a, c-b), max(b-a, c-b)) for a, b, c in combinations(points, 3)]
    assert gaps == [Fraction(x) for x in ("1/3", "1/8", "1/10", "4/5", "4/7",
                                         "2/9", "3/5", "3/7", "1/4", "2/5")]
    t = 251
    assert len({(x-z) * pow(y-z, -1, t) % t for x, y, z in permutations(points, 3)}) == 60
    # A triple must never belong to two distinct ordered blocks. A byte array
    # suffices, without storing O(t^4) pairs of blocks.
    seen = bytearray(t**3)
    triples = active_types = 0
    for a, b in permutations(range(t), 2):
        block = sorted((a + (b-a) * x) % t for x in points)
        assert len(set(block)) == 5 and a in block and b in block
        for x, y, z in combinations(block, 3):
            idx = (x * t + y) * t + z
            assert not seen[idx]
            seen[idx] = 1
            triples += 1
        if (b-a) % t <= (t-1)//2 or (b-a) % t == t-1:
            active_types += 1
    assert active_types == t + comb(t, 2)
    assert triples == 10 * t * (t-1)
    print(f"60 distinct ratios, {t*(t-1):,} affine blocks mod {t}, {triples:,} distinct triples.")
    # Test the capacities without materializing the enormous example.
    h = t**10
    nsets = h * comb(h, 2)
    allowed = comb(t, 3) - triples
    d = ceil_cuberoot_ratio(nsets, allowed)
    r = ceil_cuberoot_ratio(h*h, 1)
    assert d >= r >= 2
    assert allowed * d**3 >= nsets
    assert r**3 >= h*h >= max(h, h*(h-t))
    print("Integer capacity checks for the asymptotic construction passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this verifier without -O.")
    check_small_families()
    check_examples()
    check_affine_blocks()
    print("PASS")

