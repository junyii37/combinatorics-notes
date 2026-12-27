"""Exact finite checks for forest-recovery.md, using Python 3.10+.

The checks concern identities and finite examples. They give no asymptotic
cutoff and do not certify any limit theorem.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, perm

from reconstruct_forest import cut_data, reconstruct
from verify_conditional_recovery import (
    classify, connected, eye, finishing, graph, lap, pieces, reachable, solve,
    radial, tilted_checks,
)


def bits(xs, mask):
    return {x for j,x in enumerate(xs) if mask >> j & 1}


def all_graphs(n):
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield mask, graph(n,bits(pairs,mask))


@lru_cache(None)
def conn(n,p):
    """Connectivity probability by conditioning on the component of 0."""
    return 1-sum(comb(n-1,j-1)*conn(j,p)*(1-p)**(j*(n-j)) for j in range(1,n))


def paths(g,k):
    """Count oriented length-k paths with leaf and degree-two interior."""
    for x,r in enumerate(g):
        if len(r) != 1:
            continue
        pre,cur = x,next(iter(r))
        for _ in range(k-1):
            if len(g[cur]) != 2:
                break
            pre,cur = cur,next(iter(g[cur]-{pre}))
        else:
            yield x,cur


def wired(n,p,events=True):
    """Test (3) with the exact giant probability and both moments in (6)."""
    pairs = list(combinations(range(n),2))
    a,b = p.numerator,p.denominator
    m = len(pairs)
    full = (1 << m)-1
    weights = [0]*(full+1)
    giant = 0
    lengths = list(range(1,(n-1)//2+1))
    first,second = Counter(),Counter()
    for mask,g in all_graphs(n):
        k = mask.bit_count()
        w = a**k*(b-a)**(m-k)
        size = len(reachable(g,{0},set(range(n))))
        giant += w*int(2*size > n)
        if size == n:
            weights[mask] = w
            for j in lengths:
                z = sum(1 for _ in paths(g,j))
                first[j] += w*z
                second[j] += w*z*(z-1)
    total = sum(weights)
    assert F(total,b**m) == conn(n,p)
    for j in lengths:
        # The root(s) are in the remaining graph. Two ordered paths may
        # have the same root, hence (n-2*j)**2 rather than a falling factorial.
        incident = m-comb(n-j,2)
        pred = perm(n,j+1)*p**j*(1-p)**(incident-j)*conn(n-j,p)/conn(n,p)
        assert F(first[j],total) == pred
        incident = m-comb(n-2*j,2)
        pred = (perm(n,2*j)*(n-2*j)**2*p**(2*j)*(1-p)**(incident-2*j)
                *conn(n-2*j,p)/conn(n,p))
        assert F(second[j],total) == pred

    @lru_cache(None)
    def mass(present,absent):
        free = full ^ (present | absent)
        if not free:
            return weights[present]
        x = free & -free
        return mass(present | x,absent)+mass(present,absent | x)

    tested = 0
    if events:
        ratio = F(giant,b**m)
        powers = [ratio**j for j in range(n+1)]
        for present in range(full+1):
            support = {v for e in bits(pairs,present) for v in e}
            baseline = mass(present,0)
            assert baseline*powers[len(support)] <= total*p**present.bit_count()
            complement = full ^ present
            absent = complement
            while True:
                k = absent.bit_count()
                assert mass(present,absent)*b**k <= baseline*(b-a)**k
                tested += 1
                if absent == 0:
                    break
                absent = (absent-1)&complement
        assert tested == 3**m
    mass.cache_clear()
    print("wiring",n,"p",p,"configurations",tested,
          "ordered path moments",2*len(lengths))


def trees(n):
    """Every labelled tree by its Pruefer word."""
    for seq in product(range(n),repeat=n-2):
        degree = [1+seq.count(i) for i in range(n)]
        pairs = []
        for j in seq:
            i = next(i for i,x in enumerate(degree) if x == 1)
            degree[i] -= 1
            degree[j] -= 1
            pairs.append((i,j))
        left = [i for i,x in enumerate(degree) if x]
        pairs.append(tuple(left))
        yield graph(n,pairs)


def distances(g,x):
    values,front = {x:0},[x]
    for y in front:
        for z in g[y]:
            if z not in values:
                front.append(z)
                values[z] = 1+values[y]
    return [values[i] for i in range(len(g))]


def forest_identities(n):
    """Exhaust all terminals, low vertices and eligible edge changes.

    The terminals are joined through an external connected graph. A low
    vertex is a cut exactly if deleting it leaves a branch without terminals.
    """
    count = Counter()
    V = set(range(n))
    for g in trees(n):
        dist = [distances(g,x) for x in range(n)]
        count["trees"] += 1
        for mask in range(1,(1<<n)-1):
            high = bits(range(n),mask)
            if any(g[i] & high for i in high):
                continue
            count["forests"] += 1
            low = sorted(V-high)
            k = len(low)
            # Conductance to the wired high boundary is reciprocal Green diagonal.
            inv = solve(lap(g,low),eye(k))
            for ix,i in enumerate(low):
                conduct = 1/inv[ix][ix]
                extremal = (len(high) == 1 and len(g[i]) == 1 and
                            all(len(g[v]) == 2 for v in low if v != i))
                if extremal:
                    assert conduct == F(1,k)
                    count["path optima"] += 1
                else:
                    assert conduct >= F(1,k)+F(1,2*k*k)
                count["conductances"] += 1

            # Projection coordinates along all high-high paths, including
            # the degenerate case of a single terminal and no coordinates.
            def coordinate(i,a,b):
                r = dist[a][i]-dist[b][i]+dist[a][b]
                assert r % 2 == 0
                return r//2
            vectors = [tuple(coordinate(i,x,y) for x,y in combinations(high,2))
                       for i in range(n)]
            eligible = [i for i in low if all(z & high for z in pieces(g,V-{i}))]
            for i in low:
                for j,t in enumerate(vectors[i]):
                    assert len(g[i])*t == sum(vectors[z][j] for z in g[i])
            all_pairs = list(combinations(eligible,2))
            interchangeable = {(i,j) for i,j in all_pairs
                               if len(g[i]) == len(g[j]) == 1 and vectors[i] == vectors[j]}
            assert all(j not in g[i] for i,j in interchangeable)
            coefficients = []
            for i,j in all_pairs:
                sign = -1 if j in g[i] else 1
                delta = tuple(sign*(a-b) for a,b in zip(vectors[i],vectors[j]))
                coefficients.append((i,j,delta))
            for changes in range(1<<len(all_pairs)):
                residual = Counter()
                candidate = bits(all_pairs,changes)
                for j,(a,b,row) in enumerate(coefficients):
                    if changes >> j & 1:
                        for r,v in enumerate(row):
                            residual[a,r] += v
                            residual[b,r] -= v
                killed = not any(residual.values())
                assert killed == (candidate <= interchangeable)
                count["changes"] += 1
                if killed and changes:
                    count["pure pendant"] += 1
    print("tree tests",n,dict(count))


def radial_rates():
    """Root excursion on a pendant path joined to a regular tree.

    Compute the conductance exactly by eliminating layers of parallel paths.
    Check the first two terms corresponding to (18).
    """
    checked = 0
    for k in range(1,10):
        for d in (4,5,10,32,100,101,997):
            for depth in (2,3,4,9,11):
                escape = F(0)
                for _ in range(depth):
                    escape = (1+escape)/(d-1)
                exact = 1/(k+escape)
                assert exact == F(1,k)*(1-F(1,k)/(1+escape/k)*escape)
                approx = F(1,k)-F(1,k*k*d)
                assert abs(exact-approx) <= F(4,k*k*d*d)
                checked += 1
    print("finite radial rates",checked)


def true_edges(g):
    return {(i,j) for i,j in combinations(range(len(g)),2) if j in g[i]}


def full_check(g):
    V = list(range(len(g)))
    truth = true_edges(g)
    B,C = classify(g)
    p = finishing(g)
    inv,hits,edges = cut_data(p,B,C)
    assert edges == {e for e in truth if set(e) & set(C)}
    assert all(sum(row) == 1 and min(row) >= 0 for row in hits)
    for i,c in enumerate(C):
        for j,b in enumerate(B):
            assert len(g[c])*hits[i][j] == int(b in g[c])+sum(
                hits[t][j] for t,d in enumerate(C) if d in g[c])
    for j,b in enumerate(B):
        for k,z in enumerate(B):
            assert sum(p[b][y]*inv[l][k] for l,y in enumerate(B)) == int(j == k)
    out,branch = reconstruct(p)
    if branch == "forest":
        assert {e for e in out if set(e) & set(C)} == edges
    return out == truth,branch


def full_examples():
    for n in (3,4,5):
        c = Counter()
        for mask,g in all_graphs(n):
            if connected(g,range(n)):
                c[full_check(g)] += 1
        print("exact walk",n,"total",sum(c.values()),"correct",
              sum(z for (ok,_),z in c.items() if ok),"forest branch",
              sum(z for (ok,b),z in c.items() if b == "forest"),
              "forest correct",c[True,"forest"])
    examples = {
        "path on seven vertices": graph(7,[(i,i+1) for i in range(6)]),
        "K4 with three leaves": graph(7,list(combinations(range(4),2))+[(i,4+i) for i in range(3)]),
        "K5 with three leaves": graph(8,list(combinations(range(5),2))+[(i,5+i) for i in range(3)]),
        "K4 with two disjoint cut neighborhoods": graph(
            8,list(combinations(range(4),2))+[(0,4),(1,4),(2,5),(3,5),(4,6),(5,7)]),
        "K6 with two disjoint cut neighborhoods": graph(
            10,list(combinations(range(6),2))+[(0,6),(1,6),(2,6),(3,7),(4,7),(5,7),(6,8),(7,9)]),
    }
    for name,g in examples.items():
        ok,branch = full_check(g)
        print(name,"correct",ok,"branch",branch)


def excursions():
    # A triangle with a pendant tree and an unchanged leaf. Check the
    # strict inequalities in the two closing arguments of Section 10.
    edges = [(0,1),(1,2),(2,0),(0,3),(3,4),(3,5),(0,6),(2,7)]
    g = graph(8,edges)
    p = finishing(g)
    # Different parents of 4 and 6, with E={5} at parent 3 of 4.
    assert p[6][5] > p[4][5]
    q = finishing(graph(8,edges+[(4,5)]))
    assert q[3][7] > p[3][7]
    print("leaf inequalities",p[6][5]-p[4][5],q[3][7]-p[3][7])


if __name__ == "__main__":
    for n in (3,4,5,6):
        for p in (F(1,5),F(1,2)):
            wired(n,p,events=(n <= 5))
    for n in (2,3,4,5,6):
        forest_identities(n)
    radial_rates()
    radial()
    tilted_checks()
    excursions()
    full_examples()
