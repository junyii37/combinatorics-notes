"""Certify a separating start pair for each connected, non-universal
sibling component of order at most 7. Pure Python and exact rationals.
See extension.md for the argument converting this to an all-orders test
on trees whose number of leaves, or one sibling group, is small.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from collections import Counter


def canonical(graph):
    """A canonical edge bit string after sorting vertices by degree."""
    parts = {}
    for x, adj in enumerate(graph):
        parts.setdefault(len(adj), []).append(x)
    degrees = tuple(sorted(map(len, graph)))
    orders = [permutations(parts[d]) for d in sorted(parts)]
    best = None
    for blocks in product(*orders):
        order = sum(blocks, ())
        key = 0
        for i, x in enumerate(order):
            for y in order[:i]:
                key = 2 * key + int(y in graph[x])
        if best is None or key < best:
            best = key
    return degrees, best


def grow(graphs):
    """Add one new vertex with an arbitrary nonempty neighbourhood."""
    reps = {}
    for graph in graphs:
        n = len(graph)
        for bits in range(1, 1 << n):
            new = frozenset(x for x in range(n) if bits >> x & 1)
            g = tuple(row | {n} if i in new else row
                      for i, row in enumerate(graph)) + (new,)
            reps.setdefault(canonical(g), g)
    return list(reps.values())


def escape(g, R):
    """r_x = P_x(hit c before hitting the complement of R).

    Solve (I + L_F)[R,R] r_R = 1 by integer elimination followed by
    rational back substitution. Principal blocks are positive definite.
    """
    m = len(R)
    A = [[1 + len(g[x]) if x == z else -int(z in g[x]) for z in R] + [1]
         for x in R]
    for i in range(m):
        for j in range(i + 1, m):
            if A[j][i]:
                p, q = A[i][i], A[j][i]
                for k in range(i + 1, m + 1):
                    A[j][k] = p * A[j][k] - q * A[i][k]
    r = [Q(0)] * len(g)
    for i in reversed(range(m)):
        v = A[i][m] - sum(A[i][j] * r[R[j]] for j in range(i + 1, m))
        r[R[i]] = Q(v, A[i][i])
    return r


def terms(g):
    """For each y list (mu, sign * h_A(y)/lambda, r_A) over A containing y."""
    n = len(g)
    ans = [[] for _ in g]
    for k in range(1, n):
        for A in combinations(range(n), k):
            R = [v for v in range(n) if v not in A]
            r = escape(g, R)
            mu = sum(r)
            h = [1 + sum(r[v] for v in g[y]) for y in A]
            lam = n - mu
            if sum(h) != lam or mu <= 0 or lam <= 0:
                raise ArithmeticError('excursion rate check failed')
            for y, rate in zip(A, h):
                ans[y].append((mu, (-1)**(k-1) * rate / lam, r))
    # The missing A=V term is zero because r=0.
    return ans


def certify(coeffs):
    """Show sum_mu coeffs[mu] mu^k >= 0 for all k, eventually > 0."""
    vals = sorted(((m, c) for m, c in coeffs.items() if c), reverse=True)
    if not vals or vals[0][1] < 0:
        return None
    for k in range(81):
        if sum(c for m, c in vals) < 0:
            return None
        if vals[0][1] > sum(-c for m, c in vals if c < 0):
            return k
        vals = [(m, m*c) for m, c in vals]
    return None


def separate(g):
    """Return a certified (x,z,y,k) with q_xy(t) > q_zy(t) at all t>0."""
    n = len(g)
    table = terms(g)
    triples = sorted(permutations(range(n), 3),
                     key=lambda t: (t[0] in g[t[2]], t[1] not in g[t[2]]))
    for x, z, y in triples:
        coeffs = Counter()
        for mu, factor, r in table[y]:
            coeffs[mu] += factor * (r[x] - r[z])
        K = certify(coeffs)
        if K is not None:
            return x, z, y, K
    raise AssertionError(('no separating triple', g))


def main():
    graphs = [(frozenset(),)]
    total = 0
    for n in range(2, 8):
        graphs = grow(graphs)
        checks = [separate(g) for g in graphs if max(map(len, g)) < n-1]
        maximum = max((v[3] for v in checks), default='-')
        print(f'n={n}  connected={len(graphs)}  certified={len(checks)}  '
              f'max K={maximum}', flush=True)
        total += len(checks)
    print(f'PASS  {total} connected graphs without a universal vertex')


if __name__ == '__main__':
    main()
