"""Exact finite checks of scores, pair records and entropy trimming in mixtures.md."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def pair_law():
    """Compare the two set constructions and condition on parent times."""
    output = defaultdict(F)
    mixture = defaultdict(F)
    for p, y in ((F(1, 5), F(1, 2)), (F(2, 7), F(3, 5)), (F(1, 4), F(1, 4))):
        times = {2: F(1, 7), 3: F(2, 7), 5: F(4, 7)}
        delays = {1: F(1, 2), 3: F(1, 3), 4: F(1, 6)}
        output[0, 0] += 1-y
        for t, a in times.items():
            output[0, t] += y*(1-p/y)*a
            for u, b in delays.items():
                output[t, t+u] += y*(p/y)*a*b
        absent = {0: 1-(y-p)/(1-p)}
        for t, a in times.items():
            absent[t] = (y-p)/(1-p)*a
        components = [(1-p, {0: F(1)}, absent)]
        for t, a in times.items():
            components.append((p*a, {t: F(1)}, {t+u: b for u, b in delays.items()}))
        for w, parent, child in components:
            assert sum(parent.values()) == sum(child.values()) == 1
            for t, a in parent.items():
                for u, b in child.items():
                    mixture[t, u] += w*a*b
        assert output == mixture and sum(output.values()) == 1
        output.clear()
        mixture.clear()
    print("pair laws", 3, "conditioned components", 12)


def ranking(values):
    return sorted(range(len(values)), key=lambda i: (-values[i], i))


def cut_test():
    """Tied, pairwise independent scores from two uniform residues.

    The coordinates are not mutually independent. Enumerate the underlying
    atoms and compare the light-pair sums before and after taking a top list.
    """
    q, n, limit = 17, 16, 3
    total = q*q
    scores = [[(a+i*b) % q for i in range(n)] for a, b in product(range(q), repeat=2)]
    for i, j in combinations(range(n), 2):
        assert len({(s[i], s[j]) for s in scores}) == total
    pairs = [(j, j+1) for j in range(0, n, 2)]
    checks = nonzero = 0
    for transform in (lambda i, v: v, lambda i, v: v//3,
                      lambda i, v: min(v, i+3), lambda i, v: (i+v)//5):
        atoms = [[transform(i, v) for i, v in enumerate(row)] for row in scores]
        counts = Counter((t, -i) for row in atoms for i, t in enumerate(row))
        for r in range(1, n//2):
            mu = 0
            for threshold in sorted(counts, reverse=True):
                mu += counts[threshold]
                if mu >= 2*r*total:
                    break
            assert 2*r*total <= mu <= (2*r+1)*total
            active = [{i for i, t in enumerate(row) if (t, -i) >= threshold}
                      for row in atoms]
            missed = sum(len(large) < r for large in active)
            assert missed*r*r*total <= mu*total
            p1 = Counter(i for large in active for i in large)
            p2 = Counter((i, values[i]) for values, large in zip(atoms, active)
                         for i in large)
            for level in (F(1, 20), F(1, 10), F(1, 4), F(1, 2)):
                for timed in (False, True):
                    seen = 0
                    possibilities = p2 if timed else p1
                    assert sum(v > level*total for v in possibilities.values())*level*total <= mu
                    for row, large in zip(atoms, active):
                        selected = set(ranking(row)[:r])
                        if len(large) >= r:
                            assert selected <= large
                        for i, j in pairs:
                            if not {i, j} <= selected:
                                continue
                            if timed and not 1 <= row[j]-row[i] <= limit:
                                continue
                            key = (i, row[i]) if timed else i
                            if possibilities[key] <= level*total:
                                seen += 1
                                break
                    bound = level*(limit if timed else 1)*sum(p1[j] for _, j in pairs)
                    assert seen <= missed + bound
                    checks += 1
                    nonzero += int(seen > 0)
    print("pairwise independent coordinates", n, "joint outcomes", total)
    print("envelope comparisons", checks, "nonzero light records", nonzero)


def quantization():
    checks = 0
    length, span = 5, 3
    for times in product(range(1, 40, 2), repeat=3):
        if min(abs(x-y) for x, y in combinations(times, 2)) <= 2*(length+span):
            continue
        for delays in product(range(1, span+1), repeat=2):
            before = times + tuple(t+s for t, s in zip(times, delays))
            left = tuple((t-1)//length*length+1 for t in times[:2])
            after = left + (times[-1],) + tuple(t+1 for t in left)
            assert ranking(before) == ranking(after)
            checks += 1
    assert checks
    print("order-preserving binnings", checks)


def trim():
    """For a finite count, remove upper mass and check every remaining tail."""
    checks = 0
    for n in range(1, 9):
        params = [F(1+j % 3, j+4) for j in range(n)]
        law = [F(0)]*(n+1)
        for s in product((False, True), repeat=n):
            law[sum(s)] += prod(p if bit else 1-p for bit, p in zip(s, params))
        assert sum(law) == 1
        for d in range(33):
            b = left = F(d, 32)
            kept = law[:]
            for j in range(n, 0, -1):
                take = min(left, kept[j])
                kept[j] -= take
                kept[0] += take
                left -= take
            assert sum(kept) == 1
            for j in range(1, n+1):
                assert sum(kept[j:]) == max(0, sum(law[j:])-b)
                checks += 1
    print("trimmed tails", checks)


if __name__ == "__main__":
    pair_law()
    cut_test()
    quantization()
    trim()
