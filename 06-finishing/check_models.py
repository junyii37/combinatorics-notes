"""Rational examples for Real powers of finishing probabilities.

Run with python3 -ESB check_models.py. No third-party packages are used.
All graph and local-quota examples use exact arithmetic.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import prod


def require(test):
    if not test:
        raise ArithmeticError("verification failed")


def solve(matrix, rhs):
    """Square nonsingular matrix, with one or more right-hand sides."""
    n = len(matrix)
    rows = [list(map(Q, a+b)) for a, b in zip(matrix, rhs)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        h = rows[j][j]
        rows[j][j:] = [x/h for x in rows[j][j:]]
        for i in range(n):
            if i == j or not rows[i][j]:
                continue
            h = rows[i][j]
            rows[i][j:] = [x-h*y for x, y in zip(rows[i][j:], rows[j][j:])]
    return [row[n:] for row in rows]


def graph_cover(neighbors, kill_at_root=0):
    """Mean time and terminal probabilities from singleton visited sets.

    A kill at the root contributes time but no terminal vertex. The
    visited-set recursion uses the original walk, with no trace reduction.
    """
    n = len(neighbors)
    all_seen = (1 << n)-1

    @lru_cache(None)
    def block(seen):
        verts = [i for i in range(n) if seen >> i & 1]
        matrix = [[len(neighbors[i]) if i == j else -int(j in neighbors[i])
                   for j in verts] for i in verts]
        rhs = [[Q(1)]+[Q(0)]*n for i in verts]
        for row, i in enumerate(verts):
            if i == 0:
                matrix[row][row] += kill_at_root
            for j in neighbors[i]:
                fresh = seen | (1 << j)
                if fresh == seen:
                    continue
                if fresh == all_seen:
                    rhs[row][1+j] += 1
                else:
                    v = block(fresh)[j]
                    rhs[row] = [x+y for x, y in zip(rhs[row], v)]
        return dict(zip(verts, solve(matrix, rhs)))

    result = [block(1 << i)[i] for i in range(n)]
    block.cache_clear()
    return result


def add_edge(neighbors, i, j):
    require(i != j and j not in neighbors[i])
    neighbors[i].add(j)
    neighbors[j].add(i)


def graph_tests():
    count = 0
    for m in (3, 4, 5):
        for labels in ((), ((1,),), ((1, 2),), ((0, 2),), ((1,), (1, 2))):
            core = [set() for _ in range(m+len(labels))]
            for i, j in combinations(range(m), 2):
                add_edge(core, i, j)
            for j, endpoints in enumerate(labels):
                for i in endpoints:
                    add_edge(core, i, m+j)
            mean, *pi = graph_cover(core)[0]
            d = len(core[0])
            for length in (1, 2, 3):
                full = [set(w) for w in core]+[set() for _ in range(length)]
                path = [0]+list(range(len(core), len(full)))
                for i, j in zip(path, path[1:]):
                    add_edge(full, i, j)
                p = [x[1:] for x in graph_cover(full)]
                require(all(sum(row) == 1 and row[i] == 0
                            for i, row in enumerate(p)))
                require(p[-1] == pi+[Q(0)]*length)
                for step, i in enumerate(path):
                    target = [((length-step)*x+step*y)/length
                              for x, y in zip(p[0], p[-1])]
                    require(p[i] == target)
                for j in range(len(full)):
                    require((1+length*d)*p[0][j] == p[-1][j]+length*sum(
                        p[i][j] for i in core[0]))
                killed = graph_cover(core, Q(1, length))[0][0]
                q = [1-row[-1] for row in p[:len(core)]]
                require(killed == length*sum(q))
                require(killed <= mean <= killed+q[0]*mean)
                require(max(q) == q[0])
                count += 1
    print("Graph interpolation, killed mean and reversal", count, "examples")


def quota_model(alpha, r, labels, d):
    """Mean and terminal label probabilities with d local Poisson arrivals.

    Each linear block corresponds to a fixed vector of progress counts
    and a fixed set of labels already marked. Reuse events that leave the
    recorded state unchanged. They cancel between diagonal and transition.
    """
    m, k = len(alpha), len(labels)
    all_seen = (1 << k)-1
    done = (d,)*m

    @lru_cache(None)
    def block(counts, seen):
        matrix = [[Q(0)]*m for _ in range(m)]
        rhs = [[Q(1)]+[Q(0)]*k for _ in range(m)]

        def event(i, j, rate, newcounts, fresh, mark=None):
            if not rate:
                return
            matrix[i][i] += rate
            if (newcounts, fresh) == (counts, seen):
                matrix[i][j] -= rate
                return
            if newcounts == done and fresh == all_seen:
                if mark is not None:
                    rhs[i][1+mark] += rate
                return
            values = block(newcounts, fresh)[j]
            rhs[i] = [x+rate*y for x, y in zip(rhs[i], values)]

        for i in range(m):
            if counts[i] < d:
                updated = list(counts)
                updated[i] += 1
                event(i, i, Q(d), tuple(updated), seen)
            for j in range(m):
                if j != i:
                    event(i, j, r[i][j]/alpha[i], counts, seen)
            for z, g in enumerate(labels):
                for j in range(m):
                    event(i, j, g[i]*g[j]/(alpha[i]*sum(g)), counts,
                          seen | (1 << z), z)
        return solve(matrix, rhs)

    result = block((0,)*m, 0)
    block.cache_clear()
    require(all(row[0] >= m and min(row[1:]+[Q(0)]) >= 0
                and sum(row[1:]) <= 1 for row in result))
    return result


def one_state(rates, d):
    """Independent check by expansion and the gamma Laplace transform."""
    k = len(rates)
    mean = Q(1)
    probabilities = [Q(0)]*k
    for size in range(1, k+1):
        for subset in combinations(range(k), size):
            total = sum(rates[i] for i in subset)
            term = (-1)**(size+1)*(d/(d+total))**d/total
            mean += term
            for i in subset:
                probabilities[i] += rates[i]*term
    return [mean]+probabilities


def quota_tests():
    tests = 0
    for k in range(5):
        for rates in product((Q(1, 2), Q(3, 2)), repeat=k):
            for d in (1, 2, 4, 8):
                result = quota_model((Q(1),), [[Q(0)]], [(v,) for v in rates], d)
                require(result == [one_state(rates, d)])
                tests += 1
    print("One-state gamma quotas versus independent expansion", tests, "examples")
    tests = 0
    deletion = 0
    for a, c in product((Q(1, 5), Q(1, 2), Q(2, 3)), (Q(1, 3), Q(1), Q(4))):
        alpha = (a, 1-a)
        r = [[Q(0), c], [c, Q(0)]]
        result = quota_model(alpha, r, [], 1)
        # The state at the first quota proposal has the resolvent law.
        for i in range(2):
            extra = 0
            for j in range(2):
                probability = alpha[j]+(int(i == j)-alpha[j])/(1+c/prod(alpha))
                extra += probability*(alpha[j]/c+1/alpha[1-j])
            require(result[i][0] == 1+extra)
            tests += 1
        labels = [(Q(1), Q(2)), (Q(1), Q(0)), (Q(0), Q(1))]
        for d in (1, 2, 3):
            original = quota_model(alpha, r, labels, d)
            for z, g in enumerate(labels):
                new_c = c+prod(g)/sum(g)
                new_r = [[Q(0), new_c], [new_c, Q(0)]]
                other = quota_model(alpha, new_r, labels[:z]+labels[z+1:], d)
                for old, new in zip(original, other):
                    require(old[0] >= new[0])
                    require(all(x <= y for x, y in zip(
                        old[1:z+1]+old[z+2:], new[1:])))
                    deletion += 1
    print("Two-state one-proposal mean versus resolvent", tests, "starts")
    print("Mark removal with transition retained", deletion, "comparisons")


if __name__ == "__main__":
    graph_tests()
    quota_tests()
    print("PASS")
