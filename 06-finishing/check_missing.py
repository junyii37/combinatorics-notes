"""Finite arithmetic checks for missing-degrees.md, using the standard library."""
from fractions import Fraction as Q
from itertools import combinations

from check_power import neighbors, subsets
from verify_cuts import connected, solve


def marked_data(f, s):
    """Terms obtained directly from the killed matrix, with no mark differencing."""
    outside = set(range(len(f))) - s
    b = {w: len(f[w] & s) for w in outside}
    l = {i: len(f[i] & outside) for i in s}
    u = {i: sum(b[w] for w in f[i] & outside) for i in s}
    assert sum(b.values()) == sum(l.values())
    return l, u, sum(l.values()), sum(bi*bi for bi in b.values())


def marks(f, counts):
    n = len(f)
    every = set(range(n))
    data = {frozenset(s): marked_data(f, s) for s in subsets(every)}
    for s, (l, w, cut, squares) in data.items():
        outside = every - s
        for i in outside:
            others = outside - {i}
            ll, ww, cc, ss = data[s | {i}]
            m = len(f[i] & s)
            a = len(f[i])
            common = {y: len(f[i] & f[y] & others) for y in s}
            assert cc == cut + a - 2*m
            assert ww[i] == a - m + sum(common.values())
            assert ss - squares == a - m - m*m + 2*sum(common.values())
            counts[0] += 1
            for y in s - f[i]:
                assert ll[y] == l[y]
                assert ww[y] - w[y] == common[y]
                counts[1] += 1

    def evaluate(forced, u, c):
        """Coefficients of T_A at orders one and two, the latter doubled.

        The formal variables satisfy 1/n = h and p = c*h. Only the
        empty and singleton free sets are needed for the signed sum:
        the integrand has constant term one for every set.
        """
        def linear(s):
            l, _, cut, _ = data[s]
            return u*cut - sum(l[i] for i in forced)

        l, w, cut, squares = data[forced]
        first = linear(forced)
        second = u*u*cut*cut + 2*u*squares
        second -= 2*sum(u*cut*l[i] + w[i] for i in forced)
        second += 2*sum(l[i]*l[j] for i, j in combinations(forced, 2))
        second += 2*c*sum(linear(forced | {v}) - first for v in every-forced)
        return first, second

    for u in (0, 1, 3):
        for c in (0, -2):
            table = {s: evaluate(s, u, c) for s in data if len(s) <= 2}
            for i in every:
                a = len(f[i])
                w1 = (u - 1)*a
                w2 = (u*u - 2*u)*a*a - 2*c*u*a + 2*((1 - 2*u)*c + u - 1)*a
                for y in [None, *(every-f[i]-{i})]:
                    base = frozenset() if y is None else frozenset({y})
                    common = 0 if y is None else len(f[i] & f[y])
                    first, second = table[base]
                    assert table[base | {i}] == (
                        first + w1, second + w2 + 2*first*w1 + (4*u - 4)*common)
                    counts[2] += 1


def harmonic(f, counts):
    """Check the signed codegree identity, (14) and (16) on exact vectors."""
    n = len(f)
    all_labels = set(range(n))
    h = [all_labels - f[i] - {i} for i in range(n)]
    if not connected(h, all_labels):
        return
    a = [[n-len(f[i]) if i == j else int(j in f[i]) for j in range(n)]
         for i in range(n)]
    k = solve(a, [[n*int(i == j) for j in range(n)] for i in range(n)])
    for x in all_labels:
        if len(f[x]) != min(map(len, f)):
            continue
        for u in subsets(all_labels - {x}):
            m = h[x] - u
            if not u or not m or any(f[y] & u for y in m):
                continue
            # Multiply a in the manuscript by D to avoid normalizing.
            r = [len(u)*row[x] - sum(row[j] for j in u) for row in k]
            assert sum(r) == 0
            for w in all_labels-u-{x}:
                assert (n-len(f[w]))*r[w] == -sum(r[i] for i in f[w])
            for y in m:
                lhs = sum(r[i]*len(f[i] & f[y]) for i in all_labels)
                assert lhs == -sum((n-len(f[w]))*r[w] for w in f[y])
                counts[3] += 1
            if len(u) > 2*max(map(len, f)) and all(f[y] <= m for y in m):
                assert all(r[y] == 0 for y in m)
                counts[4] += 1


def components(adj, subset):
    todo = set(subset)
    while todo:
        block = {todo.pop()}
        frontier = set(block)
        while frontier:
            others = todo & adj[frontier.pop()]
            block.update(others)
            todo.difference_update(others)
            frontier.update(others)
        yield block


def structural_checks(n):
    """One-sided closure at minimum-degree labels only, Sections 4 and 5."""
    labels = set(range(n))
    graphs = [neighbors(n, es) for es in subsets(list(combinations(range(n), 2)))]
    connected_graphs = [g for g in graphs if connected(g, labels)]
    pairs = blocks = forced = 0
    for f in graphs:
        low_degree = min(map(len, f))
        t = max(map(len, f))
        if low_degree == t:
            continue
        low = {i for i in labels if len(f[i]) == low_degree}
        high = labels-low
        h = [labels-{i}-f[i] for i in labels]
        if not connected(h, labels):
            continue
        # Cache admissible rows separately for each low starting label.
        allowed = {x: {frozenset(u) for u in subsets(labels-{x}) if u and
                       all(not (f[y] & u) for y in h[x]-u)} for x in low}
        parts = list(components(f, low))
        for g in connected_graphs:
            if any(g[x] not in allowed[x] for x in low):
                continue
            pairs += 1
            for a in components(g, low):
                blocks += 1
                boundary = set.union(*(g[x] for x in a))-a
                assert boundary and boundary <= high
                for y in labels-a-boundary:
                    assert (f[y] & a) in (a, set())
                    if f[y].isdisjoint(a):
                        assert f[y].isdisjoint(boundary)
                for x in a:
                    for z in g[x] & a:
                        assert (f[x] ^ f[z])-a <= (g[x] | g[z]) & high
                extra = max(len(g[x]-a) for x in a)
                for o in a:
                    c = f[o]-a
                    diff = max(len((f[x]-a) ^ c) for x in a)
                    assert all(len(f[i]-a-c) <= extra+diff for i in boundary)
                    assert len(boundary)*(low_degree-extra-diff) <= (
                        low_degree*len(a) + t*len(c))
                if a != low or len(parts) < 2:
                    continue
                for b, c in combinations(parts, 2):
                    links = sum(len(g[x] & c) for x in b)
                    assert links in (0, len(b)*len(c))
                for i in high:
                    if f[i] & low:
                        assert len(g[i] & low) >= min(min(map(len, parts)),
                                                     len(low-f[i]))
                        forced += 1
    return pairs, blocks, forced



if __name__ == "__main__":
    counts = [0]*5
    for n in range(3, 6):
        for edges in subsets(list(combinations(range(n), 2))):
            graph = neighbors(n, edges)
            marks(graph, counts)
            harmonic(graph, counts)
    print("All 1096 labelled deleted graphs of orders 3 to 5")
    for what, count in zip(("Single added marks", "Endpoint changes",
                            "Signed expansion comparisons", "Codegree comparisons",
                            "Separate-block checks"), counts):
        print(what, count)

    for n in range(3, 6):
        pairs, blocks, forced = structural_checks(n)
        print(f"n={n}  one-sided closure pairs={pairs}  low components={blocks}"
              f"  boundary degree checks={forced}")
