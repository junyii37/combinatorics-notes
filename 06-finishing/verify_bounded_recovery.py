"""Exact, finite checks for bounded-recovery.md. Standard library, Python >=3.10.

The finishing probabilities come from visited-set Markov equations.
Algebraic checks on synthetic rows and on grounded graphs are separate
from the reconstruction counts. They do not assume equality of finishing
matrices. No finite check establishes a limiting estimate.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache

from reconstruct_bounded import reconstruct, score_rows


def solve(a, b):
    """Gauss-Jordan over the rationals."""
    n = len(a)
    rows = [list(map(F, x+y)) for x, y in zip(a, b)]
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        rows[k], rows[j] = rows[j], rows[k]
        v = rows[j][j]
        rows[j] = [a/v for a in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                rows[i] = [a-rows[i][j]*b for a, b in zip(rows[i], rows[j])]
    return [r[n:] for r in rows]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def product(a, b):
    return [[dot(r, c) for c in zip(*b)] for r in a]


def graph(n, edges):
    g = [set() for i in range(n)]
    for i, j in edges:
        assert i != j
        g[i].add(j)
        g[j].add(i)
    return g


def lap(g, s):
    return [[len(g[i]) if i == j else -int(j in g[i]) for j in s] for i in s]


def reachable(g, starts, allowed):
    reached = set(starts)
    pending = list(starts)
    while pending:
        for j in g[pending.pop()] & allowed - reached:
            reached.add(j)
            pending.append(j)
    return reached


def finishing(g):
    """Solve the visited-set Markov equations without inclusion-exclusion."""
    n = len(g)
    vertices = range(n)
    available = frozenset(vertices)

    @lru_cache(None)
    def from_set(s):
        order = sorted(s)
        if len(s) == n-1:
            y, = available - s
            return {i: [F(j == y) for j in vertices] for i in order}
        rhs = []
        for i in order:
            row = [0]*n
            for z in g[i] - s:
                child = from_set(s | {z})[z]
                for j in vertices:
                    row[j] += child[j]
            rhs.append(row)
        return dict(zip(order, solve(lap(g, order), rhs)))

    p = [from_set(frozenset({i}))[i] for i in vertices]
    from_set.cache_clear()
    return p


def submatrix(a, I, J):
    return [[a[i][j] for j in J] for i in I]


def plus(a, b, sign=1):
    return [[x+sign*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def transpose(a):
    return [list(s) for s in zip(*a)]


def connected(g, labels):
    return reachable(g, {min(labels)}, set(labels)) == set(labels)


def pieces(g, labels):
    left = set(labels)
    while left:
        comp = reachable(g, {min(left)}, left)
        yield comp
        left -= comp


def classify(g):
    V = set(range(len(g)))
    B = [i for i in sorted(V) if connected(g, V-{i})]
    return B, sorted(V-set(B))


def markers(known, bset, x):
    """For each required starting vertex, collect all nearest non-cut marks."""
    out = set()
    for c in known[x]:
        assert c not in bset
        for d in known[c]:
            seen, frontier = {c}, {d}
            while not (frontier & bset):
                seen.update(frontier)
                frontier = set().union(*(known[i] for i in frontier))-seen
                assert frontier
            out.update(frontier & bset)
    return out-{x}


def check_walk(g, all_candidates=False):
    V = list(range(len(g)))
    p = finishing(g)
    rule = score_rows(p)
    B, C = classify(g)
    assert C == [j for j in V if all(p[i][j] == 0 for i in V)]
    assert all(sum(p[i]) == 1 and all((p[i][j] > 0) == (i != j and j in B)
               for j in V) for i in V)
    L = lap(g, V)
    z = product(L, p)
    assert z == transpose(z)
    assert all(z[i][j] == 0 for i in V for j in C)
    m = len(B)
    I = list(range(m))
    P = submatrix(p, B, B)
    inv = solve(P, eye(m))
    U = product(submatrix(p, V, B), inv)
    assert product(U, P) == submatrix(p, V, B)
    assert submatrix(U, B, I) == eye(m)
    A = [[int(j in g[i]) for j in V] for i in V]
    K = [[F(0)]*m for i in I]
    known = graph(len(V), [])
    if C:
        UC = submatrix(U, C, I)
        assert solve(submatrix(L, C, C), submatrix(A, C, B)) == UC
        Fhit = [[min(a/b for a, b in zip(r, s) if b) for s in UC] for r in UC]
        Dinv = solve(submatrix(L, C, C), eye(len(C)))
        assert Fhit == [[Dinv[i][j]/Dinv[j][j] for j in range(len(C))]
                        for i in range(len(C))]
        Finv = solve(Fhit, eye(len(C)))
        FA = product(Finv, UC)
        cc = [(i, j) for a, i in enumerate(C) for b, j in enumerate(C)
              if Finv[a][b] < 0]
        cb = [(i, j) for a, i in enumerate(C) for b, j in enumerate(B)
              if FA[a][b] > 0]
        known = graph(len(V), cc+cb)
        assert all(known[i] == g[i] for i in C)
        K = product(submatrix(A, B, C), UC)
    assert K == transpose(K)
    Lhat = plus(submatrix(L, B, B), K, -1)
    LU = product(L, U)
    assert submatrix(LU, B, I) == Lhat
    assert not any(any(LU[i]) for i in C)
    assert product(Lhat, P) == submatrix(z, B, B)
    c = [-z[x][x] for x in B]
    assert min(c) > 0
    R = [[int(i == j) + z[x][y]/c[i] for j, y in enumerate(B)]
         for i, x in enumerate(B)]
    sep = 0
    for i, x in enumerate(B):
        assert sum(R[i]) == 1 and min(R[i]) == R[i][i] == 0
        for j, y in enumerate(B):
            if i < j:
                conn = connected(g, set(V)-{x, y})
                assert (R[i][j] > 0) == conn
                sep += int(not conn)
    power = eye(m)
    q = max(map(max, R))
    for _ in range(4):
        power = product(power, R)
        assert max(map(max, power)) <= q
        assert all(c[i]*power[i][j] == c[j]*power[j][i] for i in I for j in I)
    scores = [[a-F(1, m) for a in row] for row in inv]
    pbar = [sum(col)/m for col in zip(*P)]
    assert all(dot(pbar, col) == F(1, m) for col in zip(*inv))
    # Invert the transposed zero-sum operator by adding J/m.
    Zinv = solve([[int(i == j)-R[j][i]+F(1, m) for j in I] for i in I], eye(m))
    ok = True
    count = changed = negative = 0
    for i, x in enumerate(B):
        b = [int(i == j)-pbar[j] for j in I]
        v = [dot(row, b) for row in Zinv]
        assert sum(v) == 0
        w = [v[j]/c[j] for j in I]
        assert [dot(w, col) for col in zip(*Lhat)] == [-a for a in scores[i]]
        if known[x]:
            J = [B.index(y) for y in markers(known, set(B), x)]
            assert J and all(K[i][j] > 0 for j in J)
            assert any(B[j] not in g[x] for j in J)
            scale = min(scores[i][j]/K[i][j] for j in J)
        else:
            assert not any(K[i])
            scale = max(scores[i][j] for j in I if i != j)
        guessed = {B[j] for j in I if i != j and
                   scores[i][j] > (K[i][j]+F(1, 2))*scale}
        assert rule[x] == guessed | known[x]
        ok &= guessed == g[x] & set(B)
        if all_candidates:
            pool = sorted(set(B)-{x})
            candidates = [set(s) | known[x] for k in range(len(pool)+1)
                          for s in combinations(pool, k)]
        else:
            candidates = [g[x], known[x] | (set(B)-{x}), known[x]]
        for N in set(map(frozenset, candidates)) - {frozenset()}:
            # A synthetic competitor row fixes cut incidences, but its Q
            # need not be a nonnegative probability row.
            row = [len(N)*int(y == x)-int(y in N) for y in V]
            zrow = [dot(row, col) for col in zip(*p)]
            cg = -zrow[x]
            assert cg > 0
            Q = [int(j == i)+zrow[y]/cg for j, y in enumerate(B)]
            assert sum(Q) == 1 and Q[i] == 0
            count += 1
            changed += int(N != g[x])
            negative += int(min(Q) < 0)
            b = [int(i == j)-Q[j] for j in I]
            v = [dot(s, b) for s in Zinv]
            assert sum(v) == 0
            reduced = [cg*v[j]/c[j]-int(i == j) for j in I]
            a = [int(y == x)+dot(U[y], reduced) for y in V]
            assert [dot(s, a) for s in L] == row
            assert dot([a[y] for y in B], c) == 0
            assert all(zrow[y]/c[j] == -a[y]+dot(R[j], [a[z] for z in B])
                       for j, y in enumerate(B))
    assert all(rule[x] == g[x] for x in C)
    if ok:
        assert reconstruct(p) == [(i, j) for i, j in combinations(V, 2) if j in g[i]]
    return bool(C), ok, sep, count, changed, negative


def connected_graphs(n):
    possible = tuple(combinations(range(n), 2))
    for k in range(n-1, len(possible)+1):
        for edges in combinations(possible, k):
            g = graph(n, edges)
            if connected(g, set(range(n))):
                yield g


def walk_checks():
    nrows = changed = negative = 0
    for n in (3, 4, 5):
        totals, good, sep = Counter(), Counter(), Counter()
        for g in connected_graphs(n):
            cut, ok, zeros, num, diff, neg = check_walk(g)
            totals[cut] += 1
            good[cut] += int(ok)
            sep[cut] += int(zeros > 0)
            nrows += num
            changed += diff
            negative += neg
        for cut in (False, True):
            print('order', n, 'has cuts', cut, 'graphs', totals[cut],
                  'with a separating B-pair', sep[cut], 'rule succeeds', good[cut])
    cases = {
        'K3,3': graph(6, [(i, j) for i in range(3) for j in range(3, 6)]),
        'cube': graph(8, [(i, j) for i, j in combinations(range(8), 2)
                          if (i ^ j).bit_count() == 1]),
        'two K4 sharing an edge': graph(6, list(combinations(range(4), 2)) +
                                         list(combinations((0, 1, 4, 5), 2))),
        'subdivided K4': graph(5, [e for e in combinations(range(4), 2)
                                  if e != (0, 1)] + [(0, 4), (1, 4)]),
        'path with eight vertices': graph(8, [(i, i+1) for i in range(7)]),
        'two triangles joined by a path': graph(8, [(0, 1), (1, 2), (0, 2),
                                     (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (5, 7)]),
        'square with two opposite leaves': graph(6, [(0, 1), (1, 2), (2, 3),
                                                     (3, 0), (0, 4), (2, 5)]),
        'triangle with three attached leaves': graph(6, [(0, 1), (1, 2), (2, 0),
                                                        (0, 3), (1, 4), (2, 5)]),
    }
    for name, g in cases.items():
        cut, ok, zeros, num, diff, neg = check_walk(g, True)
        print(name, 'has cuts', cut, 'separating B-pairs', zeros, 'rule succeeds', ok)
        nrows += num
        changed += diff
        negative += neg
    print('synthetic rows', nrows, 'changed', changed, 'with negative Q', negative)


def grounded_checks():
    """Check the operator identities on cores with a grounded exterior.

    Each D-component must touch ground, so the grounded D Laplacian is
    injective. Both cores have identical edges to ground. The compared
    operator is the product of the D Laplacian and the inverse H Laplacian.
    """
    tested = disconnected = columns = passed = changed = cut = 0
    for n in (3, 4):
        V = set(range(n))
        for core in connected_graphs(n):
            core_edges = {(i, j) for i, j in combinations(range(n), 2) if j in core[i]}
            for mask in range(1, 2**n):
                anchors = {i for i in V if mask >> i & 1}
                boundary = {(i, n) for i in anchors}
                full = graph(n+1, core_edges | boundary)
                noncuts, _ = classify(full)
                B = sorted(V & set(noncuts))
                C = V-set(B)
                fixed = {e for e in core_edges if set(e) & C}
                free = list(combinations(B, 2))
                L = lap(full, range(n))
                inverse = solve(L, eye(n))
                entrance = {}
                for k in range(len(free)+1):
                    for extra in combinations(free, k):
                        new_edges = fixed | set(extra)
                        comps = list(pieces(graph(n, new_edges), V))
                        if any(not (O & anchors) for O in comps):
                            continue
                        test = graph(n+1, new_edges | boundary)
                        Ld = lap(test, range(n))
                        op = product(Ld, inverse)
                        assert product(op, L) == Ld
                        assert all(op[c] == eye(n)[c] for c in C)
                        tested += 1
                        cut += bool(C)
                        sign = all(op[i][j] <= 0 for i in B for j in B if i != j)
                        dom = all(sum(abs(op[i][j]) for i in B if i != j) <= op[j][j]
                                  for j in B)
                        columns += dom
                        if len(comps) > 1:
                            disconnected += 1
                            for O in comps:
                                inner = tuple(sorted(O))
                                outside = tuple(sorted(V-O))
                                if inner not in entrance:
                                    entry = [[-L[i][j] for j in inner] for i in outside]
                                    hit = solve(submatrix(L, outside, outside), entry)
                                    assert all(min(row) >= 0 and sum(row) <= 1 for row in hit)
                                    assert all(row[j] == 0 for row in hit
                                               for j, z in enumerate(inner) if z in C)
                                    entrance[inner] = hit
                                hit = entrance[inner]
                                harmonic = product(hit, transpose(submatrix(op, inner, inner)))
                                assert harmonic == transpose(submatrix(op, inner, outside))
                                if dom:
                                    assert all(sum(op[x][y] for x in O & set(B)) >= 0
                                               for y in outside if y in B)
                        if sign and dom:
                            assert len(comps) == 1
                            passed += 1
                            changed += (new_edges != core_edges)
    print('grounded comparisons', tested, 'with cuts', cut, 'disconnected', disconnected)
    print('column bound', columns, 'also sign bound', passed, 'changed', changed)


if __name__ == '__main__':
    walk_checks()
    grounded_checks()
