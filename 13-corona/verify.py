#!/usr/bin/env python3
"""Independent finite checks. Use Python 3.10+ with assertions enabled."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import comb, gcd
from pathlib import Path
import sys


def discriminant(p):
    """Discriminant via the Sylvester resultant. Coefficients in ascending order."""
    n = len(p) - 1
    f = list(reversed(p))
    g = [(n - i) * c for i, c in enumerate(f[:-1])]
    rows = [[0] * i + h + [0] * (2*n-1-i-len(h))
            for h, count in ((f, n-1), (g, n)) for i in range(count)]
    # Fraction-free elimination with row interchanges.
    sign, last = (-1)**(n*(n-1)//2), 1
    for k in range(len(rows)-1):
        i = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        if i is None:
            return 0
        if i != k:
            rows[k], rows[i] = rows[i], rows[k]
            sign = -sign
        pivot = rows[k][k]
        for i in range(k+1, len(rows)):
            for j in range(k+1, len(rows)):
                v = pivot*rows[i][j] - rows[i][k]*rows[k][j]
                assert v % last == 0
                rows[i][j] = v // last
        last = pivot
    assert rows[-1][-1] % f[0] == 0
    return sign * rows[-1][-1] // f[0]


def small_orders():
    """The sieve of Section 2. Does not use a graph list or the Sturm test."""
    print("Coefficient sieve. n d a b c disc(F+x) disc(F)")
    remaining = 0
    for n in range(4, 8):
        for d in range(4, n+1):
            for a in range(comb(d, 2), comb(n, 2)-2):
                h = comb(n, 2) - a
                w = max(3, 2*h-n+1, 4*h-3*n)
                for b in range(comb(d, 3), comb(n, 3)+1):
                    if 3*(b-comb(n, 3)+(n-2)*h) < 2*w+3:
                        continue
                    if 2*d*a > (d-1)*(n+1)**2 or 3*(d-1)*(n+1)*b > 2*(d-2)*a*a:
                        continue
                    cubic = [b, (d-2)*a, comb(d-1, 2)*(n+1), comb(d, 3)]
                    if discriminant(cubic) < 0:
                        continue
                    bound = 3*(d-3)*b*b // (4*(d-2)*a)
                    for c in range(comb(d, 4), min(comb(n, 4), bound)+1):
                        assert (n, d) == (7, 4)
                        disc = discriminant((1, n, a, b, c))
                        lifted = discriminant((1, n+1, a, b, c))
                        print(n, d, a, b, c, lifted, disc)
                        assert lifted < 0 or disc > 0
                        remaining += 1
    assert remaining == 9


@cache
def real_rooted(p):
    """Sturm test over the integers, including multiplicities via the gcd.

    Positive degree, positive leading coefficient. Each signed remainder
    is normalized by a positive integer. A degree drop of more than one,
    or a change of leading sign, rules out the maximum possible variation
    difference between -infinity and +infinity. See README.md.
    """
    f = list(p)
    g = [i*f[i] for i in range(1, len(f))]
    while len(g) > 1:
        r = f[:]
        while len(r) >= len(g):
            # Replace r by lc(g)*r - lc(r)*x^shift*g.
            k = len(r)-len(g)
            r = [g[-1]*v - (r[-1]*g[i-k] if i >= k else 0)
                 for i, v in enumerate(r)]
            while r and not r[-1]:
                r.pop()
        if not r:
            return True
        if len(r) != len(g)-1 or r[-1] >= 0:
            return False
        content = gcd(*r)
        f, g = g, [-v//content for v in r]
    return True


def vertices(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask ^= low


def graph(n, edges):
    adj = [0]*n
    for u, v in edges:
        assert u != v and not (adj[u] >> v) & 1
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def poly(adj):
    """Append the least vertex to every candidate subset without it."""
    n = len(adj)
    good = bytearray(1 << n)
    good[0] = 1
    count = [1] + [0]*n
    for s in range(1, 1 << n):
        rest = s & (s-1)
        if good[rest] and not (adj[(s ^ rest).bit_length()-1] & rest):
            good[s] = 1
            count[s.bit_count()] += 1
    while not count[-1]:
        count.pop()
    return tuple(count)


def key(adj, labels):
    """Least adjacency tuple over permutations inside equal label classes."""
    classes = defaultdict(list)
    for i, label in enumerate(labels):
        classes[label].append(i)
    blocks = [permutations(classes[v]) for v in sorted(classes)]
    best = None
    for blocks_ordered in product(*blocks):
        order = sum(blocks_ordered, ())
        bit = [0]*len(adj)
        for i, v in enumerate(order):
            bit[v] = 1 << i
        candidate = tuple(sum(bit[w] for w in vertices(adj[v])) for v in order)
        if best is None or candidate < best:
            best = candidate
    return best


def extend(adj):
    """The vertex with maximal (degree, sorted neighbor degrees) can be added last."""
    n = len(adj)
    for mask in range(1 << n):
        g = tuple(row | (((mask >> v) & 1) << n) for v, row in enumerate(adj)) + (mask,)
        deg = [row.bit_count() for row in g]
        if deg[n] != max(deg):
            continue
        labels = [(deg[i], tuple(sorted(deg[j] for j in vertices(row))))
                  for i, row in enumerate(g)]
        if labels[n] == max(labels):
            yield key(g, labels)


def connected_and_bipartite(adj):
    colors = {0: 0}
    pending = [0]
    bipartite = True
    while pending:
        v = pending.pop()
        for u in vertices(adj[v]):
            if u in colors:
                bipartite &= colors[u] != colors[v]
            else:
                colors[u] = 1 - colors[v]
                pending.append(u)
    return len(colors) == len(adj), bipartite


def cone(p):
    return (1, p[1]+1) + p[2:]


def census():
    catalog = ["coefficients\tbipartite\tedges"]
    graphs = {()}
    print("Census. n graphs polynomials real(F) real(F+x) exceptions")
    for n, total in enumerate((1, 2, 4, 11, 34, 156, 1044, 12346), 1):
        graphs = {g for prev in graphs for g in extend(prev)}
        assert len(graphs) == total
        counts, hits, bip = Counter(), Counter(), Counter()
        for g in graphs:
            p = poly(g)
            counts[p] += 1
            if real_rooted(cone(p)) and not real_rooted(p):
                assert n == 8
                conn, is_bip = connected_and_bipartite(g)
                assert conn
                hits[p] += 1
                bip[p] += int(is_bip)
                edges = " ".join(f"{i}{j}" for i, j in combinations(range(n), 2)
                                 if (g[i] >> j) & 1)
                catalog.append(f"{','.join(map(str, p))}\t{int(is_bip)}\t{edges}")
        print(n, len(graphs), len(counts), sum(map(real_rooted, counts)),
              sum(real_rooted(cone(p)) for p in counts), hits.total(), flush=True)
    assert hits == {(1, 8, 16, 10, 2): 146, (1, 8, 18, 13, 3): 42,
                    (1, 8, 19, 15, 4): 14, (1, 8, 20, 17, 5): 1}
    print("All connected. Coefficients, count, bipartite count, disc(F), disc(F+x)")
    for p in sorted(hits):
        print(p, hits[p], bip[p], discriminant(p), discriminant(cone(p)))
    assert bip.total() == 8
    body = "\n".join(catalog[:1] + sorted(catalog[1:])) + "\n"
    listing = Path(__file__).with_name("examples.tsv")
    if sys.argv[1:] == ["--write-examples"]:
        listing.write_text(body, encoding="utf-8")
    else:
        assert not sys.argv[1:], "Only --write-examples is supported."
    assert listing.read_text(encoding="utf-8") == body
    print("PASS. All 203 canonical representatives match examples.tsv.")


def family(d, t):
    """Expand Section 4 with integer operations, including very large t."""
    sizes = ([1] if d % 2 else []) + list(range(4, 4 + d - 3 - d % 2))
    p = [1]
    for k in [2, 2, *sizes, t]:
        p = [a + k*b for a, b in zip(p + [0], [0] + p)]
    p[1] += 1
    p[2] += 3
    return tuple(p)


def examples():
    p = poly(graph(8, [(i, j) for i in range(4) for j in range(4, 8)
                       if (i, j) not in {(0, 4), (0, 5), (1, 6), (1, 7)}]))
    assert p == (1, 8, 16, 10, 2)
    assert not real_rooted(p) and real_rooted(cone(p))
    assert [2*x**3 + 8*x**2 + 8*x + 1 for x in range(-3, 1)] == [-5, 1, -1, 1]
    # A triangle, a three-edge path from vertex 2, and two terminal leaves.
    base = [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (5, 7)]
    for t in range(7):
        clique = range(8, 8+t)
        g = graph(8+t, base + list(combinations(clique, 2))
                  + list(product(clique, (3, 4, 5))))
        p = poly(g)
        assert p == (1, 8+t, 20+5*t, 17+7*t, 5+3*t)
        assert connected_and_bipartite(g)[0]
        assert not real_rooted(p) and real_rooted(cone(p))
    print("PASS. Bipartite witness and connected order family through 14 vertices.")
    for t in [31, 32, 1000, 10**6]:
        p = family(4, t)
        assert not real_rooted(p) and real_rooted(cone(p))
        assert sum(v*(-3)**k*8**(4-k) for k, v in enumerate(cone(p))) == 16*(3*t-92)
    for d in range(4, 17):
        p = family(d, 10**10)
        assert len(p) == d+1 and not real_rooted(p) and real_rooted(cone(p))
        assert discriminant(cone(p)) != 0
    print("PASS. Simple-root family for d = 4,...,16 at t = 10^10.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    small_orders()
    examples()
    census()
