"""Exact core occupations and subset reversal in Sections 3 and 4.

For each graph use the last label as the grounded vertex in the
resistance calculation, independently of which vertex is the attachment.
All numbers used in comparisons are integers or rational numbers.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from check_shannon_upper import solve
from verify_forest_recovery import all_graphs, connected


def occupations(adj, kill):
    """Expected time vectors until coverage or killing at vertex 0."""
    n = len(adj)
    full = (1 << n)-1

    @lru_cache(None)
    def extend(mask):
        vertices = [i for i in range(n) if mask >> i & 1]
        mat = [[len(adj[i])+kill*(i == 0) if i == j else -int(j in adj[i])
                for j in vertices] for i in vertices]
        rhs = [[Q(i == j) for j in range(n)] for i in vertices]
        for row, i in enumerate(vertices):
            for j in adj[i]:
                if mask >> j & 1:
                    continue
                new = mask | (1 << j)
                if new != full:
                    future = extend(new)[j]
                    rhs[row] = [a+b for a, b in zip(rhs[row], future)]
        return dict(zip(vertices, solve(mat, rhs)))

    result = [extend(1 << x)[x] for x in range(n)]
    extend.cache_clear()
    return result


def resistances(adj):
    n = len(adj)
    v = range(n-1)
    lap = [[len(adj[i]) if i == j else -int(j in adj[i]) for j in v] for i in v]
    green = solve(lap, [[int(i == j) for j in v] for i in v])
    green = [row + [Q(0)] for row in green] + [[Q(0)]*n]
    return [[green[i][i]+green[j][j]-2*green[i][j] for j in range(n)] for i in range(n)]


def verify():
    graphs = reversals = pairs = cells = sums = 0
    for n in range(2, 6):
        for _, adj in all_graphs(n):
            v = range(n)
            if not connected(adj, v):
                continue
            graphs += 1
            r = resistances(adj)
            t = occupations(adj, Q(0))
            for i in v:
                assert sum(t[x][i] for x in v) == sum(t[i])
                reversals += 1
                for x, y in combinations(v, 2):
                    assert abs(t[i][x]-t[i][y]) <= r[x][y]
                    pairs += 1

            for length in (1, 3):
                killed = occupations(adj, Q(1, length))
                lost = [killed[x][0]/length for x in v]
                for x in v:
                    # Reversal of paths with killing at the attachment.
                    # Both matrices are evaluated by visited-set recursion.
                    assert length*lost[x] == killed[0][x]
                    assert lost[x] <= lost[0] < 1
                    cells += 1
                for mask in range(1, 1 << n):
                    idx = [i for i in v if mask >> i & 1]
                    mass = length*sum(lost[i] for i in idx)
                    cover = sum(t[0][i] for i in idx)
                    assert mass <= cover <= mass+lost[0]*sum(t[0])
                    sums += 1
    print("connected labelled cores", graphs)
    print("occupation reversals", reversals, "oscillation bounds", pairs)
    print("killed singletons", cells, "nonempty subset inequalities", sums)


if __name__ == "__main__":
    verify()
