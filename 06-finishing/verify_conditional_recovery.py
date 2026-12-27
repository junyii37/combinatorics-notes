"""Independent finite checks for conditional-recovery.md. Python 3.10+.

The tests use exact arithmetic. Finite decisions can fail. No numerical
test validates a limiting assertion or gives a threshold on the order.
"""
from reconstruct_conditioned import reconstruct
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache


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


def transfer(n, p):
    """Check (6) for every disjoint forced and forbidden edge set.

    Check also the Cauchy-Schwarz bound behind (8) for two exponential
    moments of each degree count, before conditioning on no isolates.
    """
    pairs = list(combinations(range(n), 2))
    m = len(pairs)
    full = (1 << m)-1
    a, b = p.numerator, p.denominator
    weights = [0]*(full+1)
    connected_weight = 0
    moments = {(j, r): F(0) for j in range(n) for r in (F(1, 2), F(2))}
    observed = Counter()
    for mask in range(full+1):
        g = graph(n, [e for j, e in enumerate(pairs) if mask >> j & 1])
        deg = Counter(map(len, g))
        w = a**mask.bit_count()*(b-a)**(m-mask.bit_count())
        if not deg[0]:
            weights[mask] = w
        if connected(g, range(n)):
            connected_weight += w
        for j in range(n):
            observed[j] += w*deg[j]
        for (j,r) in moments:
            moments[j,r] += w*r**deg[j]
    for (j,r), num in moments.items():
        prob = F(observed[j], n*b**m)
        assert (num/b**m)**2 <= (1+(r*r-1)*prob)**n
    no_isolates = sum(weights)
    q = (1-p)**(n-1)
    assert F(no_isolates, b**m) >= (1-q)**n

    @lru_cache(None)
    def mass(present, absent):
        free = full ^ (present | absent)
        if not free:
            return weights[present]
        x = free & -free
        return mass(present | x, absent)+mass(present, absent | x)

    tested = 0
    for present in range(full+1):
        vertices = {i for j, pair in enumerate(pairs) if present >> j & 1 for i in pair}
        baseline = mass(present, 0)
        assert F(baseline, no_isolates) <= p**present.bit_count()/(1-q)**len(vertices)
        complement = full ^ present
        absent = complement
        while True:
            k = absent.bit_count()
            assert mass(present, absent)*b**k <= baseline*(b-a)**k
            tested += 1
            if absent == 0:
                break
            absent = (absent-1)&complement
    assert tested == 3**m
    mass.cache_clear()
    print("transfer", n, "p", p, "configurations", tested, "moments", len(moments),
          "P(connected | no isolates)", F(connected_weight, no_isolates))


def radial():
    """Three disjoint tree balls of variable center degree.

    Interior degrees are four. The six rooted branches have their outer
    vertices joined in a cycle with consecutive vertices from different
    centers. The degree at a boundary vertex is three.
    """
    h, steps = 5, 15
    g = [set() for _ in range(3)]
    centers = set(range(3))
    level = [0]*3
    def add(z):
        i = len(g)
        g.append({z})
        g[z].add(i)
        level.append(level[z]+1)
        return i
    branches = []
    for z in (0, 2, 1, 2, 1, 2):
        front = [add(z)]
        for _ in range(1,h):
            front = [add(i) for i in front for _ in range(3)]
        branches.append(front)
    boundary = [i for block in zip(*branches) for i in block]
    for i,j in zip(boundary, boundary[1:]+boundary[:1]):
        g[i].add(j)
        g[j].add(i)
    d = list(map(len,g))
    assert all(d[i] == 4 for i in range(len(g)) if 0 < level[i] < h)
    assert all(24 % (2*k) == 0 for k in d)
    # Numerators for lazy-walk probabilities, increasing the common
    # denominator by a factor 24 in each step.
    def transition(values):
        return [12*values[i]+(12//d[i])*sum(values[j] for j in row)
                for i,row in enumerate(g)]
    def cumulative(target, occupation=False):
        cur = [int(i in target) for i in range(len(g))]
        den = 1
        for _ in range(steps):
            nxt = transition(cur)
            den *= 24
            for i in target:
                nxt[i] = den+nxt[i] if occupation else den
            cur = nxt
        return [F(v,den) for v in cur]

    for radius in (0,1):
        target = {i for i,k in enumerate(level) if k <= radius}
        chances = cumulative(target)
        bound = F(steps,3**(h-1-radius))
        assert max(chances[z] for z in boundary) <= bound < 1
    for i in centers:
        other = centers-{i}
        individual = cumulative({i})
        expected = cumulative(other, True)[i]
        union = cumulative(other)[i]
        assert 0 < sum(individual[z] for z in other) <= d[i]*expected
        assert expected <= (steps+1)*union
        assert union <= F(steps, 3**(h-1))
    print("tree balls", len(centers), "vertices", len(g),
          "boundary starts",len(boundary), "lazy steps", steps)


def tilted_checks():
    """Check (26) and the reverse-segment step of (28) exactly.

    Condition on the two jump counts. The transformed chain has constant
    jump rate, so fixed-count identities extend to continuous time after
    averaging with the respective Poisson weights.
    """
    X = range(15)
    H = range(17)
    A = {15, 16}
    g = [2]*3+[1]*12+[0]*2
    adj = [set() for _ in H]
    for i in X:
        for j in X:
            if (i < 3 and j < 3 and i != j) or (i < 3 <= j and (j-3)//4 == i):
                adj[i].add(j)
                adj[j].add(i)
    for x in A:
        for i in range(3, 15):
            adj[x].add(i)
            adj[i].add(x)
    d = list(map(len, adj))
    V = sum(d)
    lam = F(2, 3)
    for i in X:
        assert sum(g[j] for j in adj[i]) == lam*d[i]*g[i]
    mass = [d[i]*g[i]**2 for i in X]
    jump = [{j:F(g[j], d[i]*g[i])/lam for j in adj[i]-A} for i in X]
    assert all(sum(row.values()) == 1 for row in jump)
    assert all(mass[i]*jump[i][j] == mass[j]*jump[j][i] for i in X for j in jump[i])
    S = [3, 4, 7, 12]
    labels = {x:(1 << S.index(x)) if x in S else 0 for x in X}
    full = (1 << len(S)) - 1

    @lru_cache(None)
    def law(x, m):
        if m == 0:
            return {(x, labels[x]):F(1)}
        out = defaultdict(F)
        for (y, mask), p in law(x, m-1).items():
            for z, q in jump[y].items():
                out[z,mask|labels[z]] += p*q
        return dict(out)

    @lru_cache(None)
    def covered(x, y, m, mask):
        return sum(p for (z,seen), p in law(x,m).items() if z == y and seen & mask == mask)

    n = positive = repeated = hits = 0
    for u in (0, 3, 5, 7):
        for v in (1, 3, 4, 8, 13):
            for k in (0, 2, 6, 9):
                for l in (0, 1, 5, 8):
                    for target in (0, 1, 3, 5, 7, full):
                        whole = covered(u, v, k+l, target)
                        reversed_sum = first_part = second_bound = F(0)
                        for (w,rev), q in law(v, l).items():
                            J = target & rev
                            weight = F(mass[v],mass[w])*q
                            term = weight*covered(u,w,k,target & ~J)
                            reversed_sum += term
                            first_part += weight*covered(u,w,k,target)
                            if J:
                                second_bound += term
                        assert whole == reversed_sum
                        assert first_part <= whole <= first_part + second_bound
                        positive += whole > 0
                        repeated += whole < first_part+second_bound
                        n += 1
    # For a fixed number of jumps without seeing E, compare the conditional
    # instantaneous rate to the expression using the original killed kernel.
    for z in (0, 1, 6, 14):
        for E in ({3,7},set(S),{4,12}):
            active = set(X)-E
            base = {z:F(1)}
            tilted = {z:F(1)}
            for k in range(8):
                assert all(tilted.get(j,0)*g[z]*lam**k == base.get(j,0)*g[j]
                           for j in active)
                for i in E:
                    q = V*lam*sum(p*jump[y].get(i,0) for y,p in tilted.items())/sum(tilted.values())
                    p = V*g[i]*sum(t/d[y] for y,t in base.items() if i in adj[y])/sum(
                        t*g[y] for y,t in base.items())
                    assert p == q
                    hits += 1
                nxt = defaultdict(F)
                for y,t in tilted.items():
                    for j in adj[y] & active:
                        nxt[j] += t*jump[y][j]
                tilted = dict(nxt)
                nxt = defaultdict(F)
                for y,t in base.items():
                    for j in adj[y] & active:
                        nxt[j] += t/d[y]
                base = dict(nxt)
    print('conditional rates',hits)
    print('endpoint reversals', n, 'positive', positive, 'strict split upper bounds', repeated)



def finite_walk(g):
    """Condition on visited sets and compare with the inverse identities."""
    n = len(g)
    V = list(range(n))
    p = finishing(g)
    result, branch = reconstruct(p)
    true = {(i,j) for i,j in combinations(V,2) if j in g[i]}
    B,C = classify(g)
    assert C == [j for j in V if not any(r[j] for r in p)]
    m = len(B)
    I = list(range(m))
    Q = submatrix(p, B, B)
    inv = solve(Q, eye(m))
    U = product(submatrix(p, V, B), inv)
    assert submatrix(U, B, I) == eye(m)
    L = lap(g,V)
    Uaction = product(L,U)
    assert all(not any(Uaction[c]) for c in C)
    if all(g[c].isdisjoint(C) for c in C):
        assert all({j for j,q in zip(B,U[c]) if q} == g[c] for c in C)
        assert {e for e in result if set(e) & set(C)} == {e for e in true if set(e) & set(C)}
    K = submatrix(Uaction,B,I)
    assert K == transpose(K)
    Z = product(K,Q)
    assert Z == transpose(Z) == submatrix(product(L,p),B,B)
    c = [-Z[i][i] for i in I]
    assert min(c) > 0
    R = [[int(i == j)+Z[i][j]/c[i] for j in I] for i in I]
    for i in I:
        assert sum(R[i]) == 1 and min(R[i]) == R[i][i] == 0
    power = eye(m)
    for _ in range(4):
        power = product(power,R)
        assert all(c[i]*power[i][j] == c[j]*power[j][i] for i in I for j in I)
    pbar = [sum(col)/m for col in zip(*Q)]
    op = [[int(i == j)-R[j][i]+F(1,m) for j in I] for i in I]
    # Solve the transpose of the zero-sum row equation for all roots.
    weights = solve(op, [[int(i == j)-pbar[i] for j in I] for i in I])
    for i,v in enumerate(transpose(weights)):
        assert sum(v) == 0
        scaled = [v[j]/c[j] for j in I]
        assert [dot(scaled,col) for col in zip(*K)] == [F(1,m)-t for t in inv[i]]
    return result == true, branch


def end_to_end():
    for n in (3,4,5):
        pairs = list(combinations(range(n),2))
        counts = Counter()
        for k in range(n-1,len(pairs)+1):
            for edges in combinations(pairs,k):
                g = graph(n,edges)
                if connected(g,range(n)):
                    counts[finite_walk(g)] += 1
        good = sum(k for (ok,branch),k in counts.items() if ok)
        print("order",n,"connected",sum(counts.values()),"recovered",good,
              "first",counts[True,"first"],"second",counts[True,"second"])
    for name,g in {
        "K3,3": graph(6,[(i,j) for i in range(3) for j in range(3,6)]),
        "cube": graph(8,[(i,j) for i,j in combinations(range(8),2) if (i^j).bit_count()==1]),
        "cycle of length seven": graph(7,[(i,(i+1)%7) for i in range(7)]),
        "K4 with a leaf": graph(5,list(combinations(range(4),2))+[(0,4)]),
        "K5 plus a degree-two vertex": graph(6,list(combinations(range(5),2))+[(0,5),(1,5)]),
        "K4 with a leaf and a degree-two vertex": graph(
            6,list(combinations(range(4),2))+[(0,4),(1,5),(2,5)]),
        "K4 with two disjoint cut neighborhoods": graph(
            8,list(combinations(range(4),2))+[(0,4),(1,4),(2,5),(3,5),(4,6),(5,7)]),
        "star on eight vertices": graph(8,[(0,j) for j in range(1,8)]),
    }.items():
        ok,branch = finite_walk(g)
        print(name,"recovered",ok,"branch",branch)


if __name__ == "__main__":
    for order in (3,4,5):
        for prob in (F(1, 5),F(1,2)):
            transfer(order,prob)
    radial()
    tilted_checks()
    end_to_end()
