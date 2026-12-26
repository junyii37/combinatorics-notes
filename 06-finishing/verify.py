"""Exact tree reconstruction checks, Python 3.10+, no third-party packages.

From every unlabelled tree, compute the full finishing matrix by a
visited-set recursion on ALL vertices. Then discard the graph, apply
the ratio-based reconstruction to the matrix and compare labelled edges.
"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

# Number of free trees, used only as an enumeration sanity check (OEIS A000055).
FREE_TREES = [1, 1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159]


def canonical(adj):
    """Minimum over the usual parenthesis codes of all rooted versions."""
    def rooted(x, parent):
        children = sorted(rooted(y, x) for y in adj[x] if y != parent)
        return '(' + ''.join(children) + ')'
    return min(rooted(x, -1) for x in range(len(adj)))


def grow(trees):
    """Every larger tree has a leaf whose removal gives a smaller one."""
    reps = {}
    for adj in trees:
        for x in range(len(adj)):
            g = list(adj)
            g[x] += (len(adj),)
            g.append((x,))
            reps.setdefault(canonical(g), tuple(g))
    return list(reps.values())


def solve(A, B):
    """Return A^{-1} B over the rationals via Gauss-Jordan elimination."""
    n = len(A)
    aug = [list(map(F, ar)) + list(map(F, br)) for ar, br in zip(A, B)]
    for i in range(n):
        piv = next(j for j in range(i, n) if aug[j][i])
        aug[i], aug[piv] = aug[piv], aug[i]
        scale = aug[i][i]
        aug[i] = [v / scale for v in aug[i]]
        for j in range(n):
            if j == i or not aug[j][i]:
                continue
            a = aug[j][i]
            aug[j] = [s - a * v for s, v in zip(aug[j], aug[i])]
    return [row[n:] for row in aug]


def finishing(adj):
    """Use first-step equations on each connected proper visited set S.

    The reduced Laplacian on S has the full degrees on the diagonal.
    Its right-hand side sums, for each outside neighbour z, either the
    answer at state (S + z, z) or the point mass at the final arrival z.
    All vertices can be terminal in this computation a priori.
    """
    n = len(adj)
    vertices = range(n)

    @lru_cache(None)
    def state(S):
        xs = sorted(S)
        A = [[len(adj[x]) if x == y else -int(y in adj[x]) for y in xs]
             for x in xs]
        rhs = []
        for x in xs:
            d = [0] * n
            for z in adj[x]:
                if z in S:
                    continue
                if len(S) == n - 1:
                    d[z] += 1
                else:
                    row = state(S | {z})[z]
                    d = [v + w for v, w in zip(d, row)]
            rhs.append(d)
        return dict(zip(xs, solve(A, rhs)))

    P = [state(frozenset((x,)))[x] for x in vertices]
    state.cache_clear()
    for i, row in enumerate(P):
        assert row[i] == 0 and min(row) >= 0 and sum(row) == 1
    return P


def recover(P):
    """Recover the labelled edges from P alone under the tree promise."""
    vertices = set(range(len(P)))
    B = sorted(b for b in vertices if any(row[b] for row in P))
    C = vertices - set(B)
    Q = [[P[x][y] for y in B] for x in B]
    # Solve Q^T H^T = (P[:, B])^T, indexing columns of H by the leaf name.
    Ht = solve(list(zip(*Q)), [[row[y] for row in P] for y in B])
    H = [dict(zip(B, row)) for row in zip(*Ht)]
    for c in C:
        assert sum(H[c].values()) == 1 and min(H[c].values()) > 0

    edges = set(combinations(sorted(vertices), 2))
    for c in C:
        links = defaultdict(set)
        for x in C - {c}:
            ratios = {b: H[x][b] / H[c][b] for b in B}
            threshold = min(ratios.values())
            for b in B:
                if ratios[b] > threshold:
                    links[x].add(b)
                    links[b].add(x)
        pending = vertices - {c}
        group = {}
        while pending:
            root = pending.pop()
            stack = [root]
            while stack:
                x = stack.pop()
                group[x] = root
                for y in links[x] & pending:
                    pending.remove(y)
                    stack.append(y)
        edges = {(x, y) for x, y in edges if c in (x, y) or group[x] == group[y]}
    return edges


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=10)
    args = parser.parse_args()
    if args.max_n < 2:
        parser.error('choose --max-n at least 2')
    trees = [((),)]
    total = 0
    for n in range(2, args.max_n + 1):
        trees = grow(trees)
        if n < len(FREE_TREES):
            assert len(trees) == FREE_TREES[n]
        for adj in trees:
            expected = {(x, y) for x in range(n) for y in adj[x] if x < y}
            actual = recover(finishing(adj))
            if actual != expected:
                raise AssertionError((adj, expected, actual))
        total += len(trees)
        print(f'n={n:2d}  trees={len(trees):4d}  all labelled edges recovered', flush=True)
    print(f'PASS  {total} unlabelled trees, exact arithmetic')


if __name__ == '__main__':
    main()
