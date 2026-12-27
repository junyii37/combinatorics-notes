"""Exact independent free-weight checks for constant-complements.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from check_power import neighbors, subsets


def coefficients(f, a, u):
    """Return constant-in-weights linear and quadratic coefficients, then
    the quadratic coefficients multiplying each free Bernoulli slope.

    The formal variables are z=1/n and p_i = slope_i*z + O(z^2).
    We check the unscaled T_A series for forced nonadjacent endpoints.
    """
    n = len(f)
    outside = set(range(n)) - a
    marked_degree = {i: len(f[i] & a) for i in outside}
    assert all(not (f[i] & a) for i in a)
    linear = -sum(len(f[i]) for i in a)
    quad = sum(len(f[i])*len(f[j]) for i, j in combinations(a, 2))
    quad -= sum(sum(marked_degree[w] for w in f[i]) for i in a)
    quad += u*sum(c*c for c in marked_degree.values())
    slopes = []
    for w in range(n):
        if w in a:
            slopes.append(0)
            continue
        marks = a | {w}
        edges = sum(len(f[i] & marks) for i in marks) // 2
        changed = -sum(len(f[i]-marks) for i in a) - 2*u*edges
        slopes.append(changed-linear)
    return linear, quad, slopes


def check(f):
    n = len(f)
    count = 0
    for u in (0, 1, 3):
        table = {frozenset(a): coefficients(f, a, u)
                 for a in subsets(range(n)) if len(a) <= 2
                 and all(not (f[i] & a) for i in a)}
        for i in range(n):
            for y in [None, *(set(range(n))-f[i]-{i})]:
                a = frozenset() if y is None else frozenset({y})
                b = len(f[i] & f[y]) if y is not None else 0
                ll, qq, pp = table[a]
                actual = table[a | {i}]
                assert actual[0] == ll-len(f[i])
                assert actual[1] == qq-ll*len(f[i]) + (u-1)*(len(f[i])+2*b)
                assert actual[2] == [pp[j]+(1-2*u)*(j in f[i]) for j in range(n)]
                count += 1
    return count


def components(f):
    """One integer per vertex, equal precisely on each component."""
    labels = [-1] * len(f)
    for i in range(len(f)):
        if labels[i] != -1:
            continue
        todo = [i]
        while todo:
            j = todo.pop()
            if labels[j] == -1:
                labels[j] = i
                todo.extend(f[j])
    return labels


def boundary(f, marks):
    """Compute (10) and compare with a separate right-hand side of ones."""
    n = len(f)
    t = sorted(set(range(n)) - marks)
    rows = []
    for i in t:
        entries = [n - len(f[i]) if i == j else int(j in f[i]) for j in t]
        rows.append(list(map(Q, entries + [1, len(f[i] & marks)])))
    # All principal submatrices are positive definite for disconnected F.
    for j, row in enumerate(rows):
        assert row[j] > 0
        row[:] = [x / row[j] for x in row]
        for i, other in enumerate(rows):
            if i != j and other[j]:
                other[:] = [x - other[j]*y for x, y in zip(other, row)]
    theta = {i: 1 - Q(len(f[i]), n) for i in marks}
    v = {j: row[-2] for j, row in zip(t, rows)}
    w = {j: row[-1] for j, row in zip(t, rows)}
    c = {i: 1 - sum((v[j] for j in t if j in f[i]), Q(0)) for i in marks}
    e = sum((Q(len(f[i] & marks), n) for i in marks), Q(0))
    for i in marks:
        delta = sum((w[j] for j in t if j in f[i]), Q(0)) / n
        assert c[i] == theta[i] + Q(len(f[i] & marks), n) - delta
        e -= delta
    total = sum(c.values(), Q(0))
    assert total == n * (1 - sum(v.values(), Q(0)))
    assert total == sum(theta.values(), Q(0)) + e
    return c, total


def product(p, q):
    """Multiply finite sums indexed by rational powers of exp(-u)."""
    out = Counter()
    for x, a in p.items():
        for y, b in q.items():
            out[x+y] += a*b
    return {x: a for x, a in out.items() if a}


def factorization(f):
    """Check (12) as an identity of exponential sums, without sampling u."""
    labels = components(f)
    n = len(f)
    pairs = [(x, y) for x, y in combinations(range(n), 2) if labels[x] != labels[y]]
    if not pairs:
        return 0
    zero = Counter()
    one = [Counter() for _ in f]
    two = {p: Counter() for p in pairs}
    for marks in subsets(range(n)):
        c, total = boundary(f, marks)
        sign = (-1)**len(marks)
        zero[total] += sign
        for i in marks:
            one[i][total] -= sign * c[i]
        for i, y in pairs:
            if i in marks and y in marks:
                two[i, y][total] += sign * c[i] * c[y]
    # Clear the exponent and coefficient denominators once per graph.
    polys = [zero, *one, *two.values()]
    scale = lcm(*(e.denominator for e in zero))
    factor = lcm(*(a.denominator for poly in polys for a in poly.values()))
    for poly in polys:
        entries = {e.numerator*(scale//e.denominator):
                   a.numerator*(factor//a.denominator) for e, a in poly.items()}
        poly.clear()
        poly.update(entries)
    for i, y in pairs:
        assert product(two[i, y], zero) == product(one[i], one[y])
    return len(pairs)


if __name__ == '__main__':
    total = 0
    for n in range(3, 6):
        count = sum(check(neighbors(n, edges))
                    for edges in subsets(list(combinations(range(n), 2))))
        print("order", n, "coefficient comparisons", count)
        total += count
    print("total", total)

    disconnected = checked = 0
    for n in range(3, 6):
        for edges in subsets(list(combinations(range(n), 2))):
            comparisons = factorization(neighbors(n, edges))
            disconnected += int(comparisons > 0)
            checked += comparisons
    print("disconnected graphs", disconnected)
    print("exponential sum factorizations", checked)
