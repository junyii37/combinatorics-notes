"""Exact tests for (45), (48), (50) and the construction.
The inequalities for all real splits are proved in degree.md.
"""

from fractions import Fraction as Q

from degree_tree import constant, construct, edges, range_arms


def potential(d, p):
    q = d-1
    a = Q(4*q, q-1)
    c = Q(q*(q+1)**2, (q-1)*(q*q+q+1))
    return a*p*p*(1-p) + c*p**4


def splits(n, k, upper):
    """Nonincreasing k-part splits allowing zeros."""
    if not n:
        yield (0,)*k
    elif k:
        for first in range((n+k-1)//k, min(n, upper)+1):
            for tail in splits(n-first, k-1, first):
                yield (first,) + tail


def branching():
    roots = branches = identities = 0
    assert constant(3) == Q(146, 63)
    for d in range(3, 13):
        q = d-1
        for denom in (12, 24):
            terms = [potential(d, Q(i, denom)) for i in range(denom+1)]
            for parts in splits(denom, d, denom//2):
                cost = (1-Q(sum(i*i for i in parts), denom**2))**2
                cost += sum(terms[i] for i in parts)
                assert cost >= constant(d)
                assert (cost == constant(d)) == (len(set(parts)) == 1)
                roots += 1
            for n in range(denom//2+1):
                p = Q(n, denom)
                for parts in splits(n, q, n):
                    cost = (2*p-p*p-Q(sum(i*i for i in parts), denom**2))**2
                    cost += sum(terms[i] for i in parts)
                    assert cost >= terms[n]
                    assert (cost == terms[n]) == (len(set(parts)) == 1)
                    branches += 1
                assert potential(d, p) == ((2*p - p*p - p*p/q)**2 +
                                           q*potential(d, p/q))
            for i in range(denom+1):
                x = Q(i, denom)
                y = (1-x)/q
                cost = (1-x*x-q*y*y)**2 + potential(d, x) + q*potential(d, y)
                delta = 2*q*(d*x-q)**2*(d*x-1)**2/((q-1)*d*d*(q*q+q+1))
                assert cost - constant(d) == delta
                identities += 1
    print("root splits", roots, "other splits", branches, "factorizations", identities)


def shape(n, d, r=None):
    parents, arms = construct(n, d, r)
    b = len(parents)
    assert b-1 + sum(k for _, k in arms) == n
    assert max(k for _, k in arms) - min(k for _, k in arms) <= 1
    assert min(k for _, k in arms) >= 1
    assert r is None or len(arms) == r
    r = len(arms)
    child = [[] for _ in parents]
    for v, _ in arms:
        child[v].append(1)
    # Square the probabilities of two distinct incoming directions.
    squares = 0
    for v in range(b-1, -1, -1):
        parts = child[v]
        assert 2 <= len(parts) <= d - (v != 0)
        assert max(parts) - min(parts) <= 1
        count = sum(parts)
        if v:
            assert 2*count <= r
            assert 0 <= parents[v] < v
            child[parents[v]].append(count)
        else:
            assert count == r and len(parts) == d
        squares += (r*r - (r-count)**2 - sum(x*x for x in parts))**2
    cost = Q(squares, r**4) + r*potential(d, Q(1, r))
    assert cost >= constant(d)
    if n <= 10000:
        deg = [0]*(n+1)
        for j, (u, v) in enumerate(edges(parents, arms), 1):
            assert 0 <= u < v == j
            deg[u] += 1
            deg[v] += 1
        assert j == n and max(deg) == d and deg.count(1) == r
    return cost


def construction():
    count = regular = 0
    for d in range(3, 13):
        for n in list(range(d, 101)) + [10**3, 10**4, 10**7, 10**10]:
            shape(n, d)
            count += 1
        for r in range(d, 101):
            shape(3*r+1, d, r)
            count += 1
        for h in range(4):
            r = d*(d-1)**h
            assert shape(3*r+1, d, r) == constant(d)
            regular += 1
    print("constructions", count, "regular cores", regular)
    for i in range(4, 14):
        for m in (1, i, 10**(i//3)):
            shape(10**i, 3, range_arms(10**i, m))
    print("range constructions", 30)
    print("subcubic collision coefficient cubed", 3*constant(3))


if __name__ == "__main__":
    branching()
    construction()
