"""Finite regression tests for trees.pdf. Only the Python standard library is used.

The asymptotic estimates require the proofs. Here we test the deterministic
clock implications and the algebraic identities used by those proofs.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
from random import Random

from check_core import discrete, grow
from check_degree import splits
from degree_tree import constant, construct, distance_constant, range_arms


def paths(g):
    table = {}
    for start in range(len(g)):
        def visit(v, prefix):
            here = prefix + (v,)
            table[start, v] = here
            for u in g[v]:
                if u not in prefix:
                    visit(u, here)
        visit(start, ())
    return table


def survivor(g, clocks):
    """Event-driven deletion with no use of the incoming maxima."""
    alive = set(range(len(g)))
    end = {v: clocks[v] for v in alive if len(g[v]) == 1}
    while len(alive) > 1:
        leaf = min(end, key=end.get)
        t = end.pop(leaf)
        alive.remove(leaf)
        parent, = (v for v in g[leaf] if v in alive)
        if len(alive) > 1 and len(alive.intersection(g[parent])) == 1:
            assert parent not in end
            end[parent] = t + clocks[parent]
    return alive.pop()


def clocks_test(g, path, rng):
    leaves = [i for i, row in enumerate(g) if len(row) == 1]
    n = len(g)
    tested = 0
    for trial in range(64):
        # Distinct subsets of clocks have distinct sums. Include both
        # tightly concentrated and widely spread integer leading parts.
        ranks = list(range(n))
        rng.shuffle(ranks)
        clocks = [(rng.randrange(1, 2 + trial)*(1 << n)) + (1 << a) for a in ranks]
        x = survivor(g, clocks)
        for o in range(n):
            times = {i: sum(clocks[v] for v in path[o, i][1:]) for i in leaves if i != o}
            directions = {v: max(t for i, t in times.items() if path[o, i][1] == v)
                          for v in g[o]}
            a, b = sorted([0] + list(directions.values()))[-2:]
            assert (x == o) == (b-a < clocks[o])
            winner = max(times, key=times.get)
            assert x in path[o, winner]
            for j in times:
                if x in path[o, j]:
                    continue
                prefix = path[o, x]
                h = sum(i == v for i, v in zip(prefix, path[o, j])) - 1
                assert prefix[h] == path[o, j][h]
                gap = clocks[prefix[h]] + 2*sum(clocks[v] for v in prefix[h+1:-1])
                assert times[winner] - times[j] >= gap  # (4)
                tested += 1
    return 64*n, tested


def weights(k):
    return [1, 1] if k == 1 else [2] + [4]*(k-2) + [3, 1]


def B(k):
    return k*k + (k-1)**2 if k > 0 else 0


def psi3(k, h):
    """Three times the quartet excess, computed from the pairing counts."""
    return 2*(2*k-1)*h - B(k) + B(k-h)


def edge_moments(g, path, masses, radius, k):
    """Compute S_j in (35) with integer masses and no normalizing denominator."""
    vertices = list(range(len(g)))
    edges = [(v, path[0, v][-2]) for v in vertices if 1 < len(path[0, v]) <= radius+1]
    side = {(i, j): sum(masses[v] for v in vertices if path[j, v][1:2] == (i,))
            for u, w in edges for i, j in ((u, w), (w, u))}
    out = [sum((side[i, j]*side[j, i])**2 for i, j in edges)] + [0]*k
    for (a, b), (c, d) in combinations(edges, 2):
        j = min(len(path[u, v]) for u in (a, b) for v in (c, d))
        if j <= k:
            x = side[b, a] if a in path[0, c] else side[a, b]
            y = side[d, c] if c in path[0, a] else side[c, d]
            out[j] += (x*y)**2
    return out


def quartet_test(g, path):
    """Compare weighted sampling, including repeated atoms, to an edge calculation."""
    n = len(g)
    tested = 0
    for mass, radius in (([1]*n, n), ([(v*v+2*v+1) % 5 for v in range(n)], 2)):
        # Project the sampled points to the chosen ball. Its intersection with
        # their 2-2 segment is the 2-2 segment for the projected samples.
        H = Counter()
        for four in combinations_with_replacement(range(n), 4):
            ways = 24 // prod(factorial(c) for c in Counter(four).values())
            a, b, c, d = (path[0, v][:radius+1][-1] for v in four)
            sums = [len(path[a, i])+len(path[j, l]) for i, j, l in
                    ((b, c, d), (c, b, d), (d, b, c))]
            h, rem = divmod(max(sums)-min(sums), 2)
            assert not rem
            H[h] += ways * prod(mass[v] for v in four)
            tested += 1
        assert sum(H.values()) == sum(mass)**4
        S = edge_moments(g, path, mass, radius, 7)
        for k in range(1, 8):
            assert sum(count*psi3(k, h) for h, count in H.items()) == (
                6*sum(w*s for w, s in zip(weights(k), S)))
    return tested


def common_test(g, path):
    """Mean shared path by distance differences and by edge probabilities."""
    p = discrete(g)
    mean_distance = sum(px*py*(len(path[x, y])-1)
                        for x, px in enumerate(p) for y, py in enumerate(p))
    for root in range(len(g)):
        depth = [len(path[root, v])-1 for v in range(len(g))]
        expected = sum(pi*j for pi, j in zip(p, depth))-mean_distance/2
        descendants = [sum(pi for i, pi in enumerate(p) if v in path[root, i])
                       for v in range(len(g))]
        energy = sum(x*x for v, x in enumerate(descendants) if v != root)
        assert expected == energy
    return len(g)


def tree_tests():
    rng = Random(71047)
    trees = [((),)]
    roots = gaps = quartets = shared = shapes = 0
    for n, expected in enumerate([1, 1, 2, 3, 6, 11, 23, 47, 106], 2):
        trees = grow(trees)
        assert len(trees) == expected
        for g in trees:
            table = paths(g)
            nr, ng = clocks_test(g, table, rng)
            roots += nr
            gaps += ng
            quartets += quartet_test(g, table)
            shared += common_test(g, table)
            shapes += 1
    print("trees", shapes, "rooted clock trials", roots, "outside-leaf gap checks", gaps)
    print("rooted mean common lengths", shared)
    print("weighted quartets with repetitions", quartets, "thresholds", 7)


def reference(q):
    """Sum the geometric series of masses, rather than using (30)."""
    def power(j):
        return Q(1, (q+1)**j) / (1-Q(1, q**j))

    return (power(1)-2*power(2)+power(3),
            Q(q, 2*(q+1)**3) + Q(q-1, 2*q**3)*power(3))


def coefficients(q, k):
    a = sum(Q(w, q**j) for j, w in enumerate(weights(k)))
    b = sum(Q(j*w*q, q**j) for j, w in enumerate(weights(k)))
    return a, b


def constants_test():
    assert [distance_constant(3, i) for i in (1, 2, 3)] == [Q(146, 63), Q(530, 63), Q(635, 36)]
    cases = identities = choices = 0
    for k in range(1, 41):
        for h in range(2*k+5):
            assert psi3(k, h) == sum(w*max(h-j, 0) for j, w in enumerate(weights(k)))
            assert (2*k+1)*(3*B(k)+psi3(k, h)) <= (2*k-1)*(3*B(k+1)+psi3(k+1, h))
            identities += 1
    for d in range(3, 20):
        q = d-1
        S, T = reference(q)
        prev = 0
        for k in list(range(1, 31)) + [80, 81, 100, 200]:
            a, b = coefficients(q, k)
            assert b/a <= Q(2*q*q, q*q-1)
            value = distance_constant(d, k)
            assert value == B(k)+2*(a*S + b*T)
            assert value/(2*k-1) > prev
            prev = value/(2*k-1)
            if k == 1:
                assert value == constant(d)
            cases += 1
        for k in (1, 2, 3, 4, 9, 48, 100, 10**6):
            n = 10**10*k*k
            r = range_arms(n, k, d)
            parents, arms = construct(n, d, r)
            assert sum(x for _, x in arms) + len(parents)-1 == n
            assert max(x for _, x in arms)-min(x for _, x in arms) <= 1
            if k == 1:
                assert construct(n, d) == (parents, arms)
            choices += 1
    # (47) at degree three and collision threshold one
    assert Q(2, 3) + distance_constant(3, 1)/2 == Q(115, 63)
    print("hinge and monotonicity tests", identities, "constants", cases, "range choices", choices)


def potential_coeffs(q, theta):
    a, b = Q(q, q-1), Q(2*q*q, q*q-1)
    c = (q**3 + theta*Q(q-1, 2))/(q**3-1)
    return a, b, c


def splitting_test():
    tested = factors = 0
    for q in range(2, 11):
        S, T = reference(q)
        upper = Q(2*q*q, q*q-1)
        # The inequalities are affine in theta. Test both endpoints and
        # genuinely intermediate weights from the finite sums.
        ab = [coefficients(q, k) for k in (1, 2, 4)]
        for theta in [Q(0), upper] + [b/a for a, b in ab]:
            a, b, c = potential_coeffs(q, theta)
            cp = c-theta/2
            assert 0 <= cp < b/2

            def P(x):
                return x**2*(a - b*x + c*x*x)

            # Verify all three coefficients of the completed square in (41).
            m = q+1
            u = Q(1, m)
            kap2 = Q((m-2)**2, m*(m-1))
            factor = cp+(cp/m+theta/2)/kap2
            assert (a-3*b*u+(6*cp+m*theta)*u*u, 4*cp*u-b) == (
                factor*kap2**2, -2*factor*kap2)
            assert m*P(u)+theta*(m*(m-1)//2)*u**4 == S + theta*T
            factors += 1
            denom = 16
            table = [P(Q(i, denom)) for i in range(denom+1)]
            for n in list(range(denom//2+1))+[denom]:
                p = Q(n, denom)
                assert P(p) == (p*p*(1-p)**2 + q*P(p/q)
                                + theta*(q*(q-1)//2)*(p/q)**4)
                at_root = n == denom
                m = q + int(at_root)
                lower = S+theta*T if at_root else P(p) - p*p*(1-p)**2
                for x in splits(n, m, min(n, denom//2)):
                    W = sum(i*i*j*j for i, j in combinations(x, 2))
                    cost = sum(table[i] for i in x) + theta*W/denom**4
                    assert cost >= lower
                    assert (cost == lower) == (len(set(x)) == 1)
                    tested += 1
    print("branch and root splits", tested, "square factorizations", factors)


def finite_flow_test():
    """Check (36) and (42) on atom-free levels of nonuniform rational flows."""
    rng = Random(237)
    tested = 0
    for q, height in [(2, 6), (3, 4), (4, 3)]:
        for trial in range(5):
            m = q+1
            parent, depth, children = [-1], [0], [[]]
            for v, j in enumerate(depth):
                if j == height:
                    continue
                count = m if not v else (q if trial == 0 else rng.randint(1, q))
                for _ in range(count):
                    children[v].append(len(parent))
                    parent.append(v)
                    depth.append(j+1)
                    children.append([])
            g = tuple(tuple(row+([parent[i]] if i else [])) for i, row in enumerate(children))
            path = paths(g)
            mass = [int(j == height)*(1 if trial == 0 else rng.randrange(1, 8)) for j in depth]
            if trial:
                # Equal root masses make the root a median even if the shapes differ.
                groups = [[v for v, j in enumerate(depth) if j == height and path[0, v][1] == i]
                          for i in children[0]]
                totals = [sum(mass[v] for v in group) for group in groups]
                for group, total in zip(groups, totals):
                    for v in group:
                        mass[v] *= prod(totals)//total
            pops = mass.copy()
            for v in range(len(g)-1, 0, -1):
                pops[parent[v]] += pops[v]
            p = [Q(x, pops[0]) for x in pops]
            S, T = reference(q)
            vals = [Q(x, pops[0]**4) for x in edge_moments(g, path, mass, height, height-1)]
            for s in range(1, height):
                U = sum(p[i]**2*(1-p[i])**2 for i, j in enumerate(depth) if 0 < j < s)
                W = sum(p[i]**2*p[l]**2 for v, j in enumerate(depth) if j < s
                        for i, l in combinations(children[v], 2))
                assert vals[0] >= U
                for k in range(1, height-s+1):
                    assert vals[k] >= Q(1, q**k)*U + Q(k, q**(k-1))*W
                    a, b = coefficients(q, k)
                    theta = b/a
                    a0, b0, c0 = potential_coeffs(q, theta)
                    boundary = sum(x*x*(a0-b0*x+c0*x*x) for i, x in enumerate(p) if depth[i] == s)
                    assert U+theta*W+boundary >= S+theta*T
                    if not trial:
                        assert U+theta*W+boundary == S+theta*T
                    tested += 1
    print("finite flow comparisons", tested)


def variance_test(order=14):
    """On the full Gamma(2) law, check (C1) on the polynomial span to this order.

    Removing the constant basis element, the matrix of E[y^2 a'^2]-Var(a)
    has positive pivots by exact elimination. This tests only the full law,
    while the analytic proof also handles all truncated windows.
    """
    mat = [[Q((i*j-1)*factorial(i+j+1)+factorial(i+1)*factorial(j+1))
            for i in range(1, order+1)] for j in range(1, order+1)]
    for i in range(order):
        assert mat[i][i] > 0
        for j in range(i+1, order):
            factor = mat[j][i]/mat[i][i]
            for k in range(i, order):
                mat[j][k] -= factor*mat[i][k]
    print("positive variance pivots", order)


if __name__ == "__main__":
    tree_tests()
    constants_test()
    splitting_test()
    finite_flow_test()
    variance_test()
