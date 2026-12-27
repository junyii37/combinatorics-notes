"""Rational checks for terminal-recovery.md, with Python 3.10+.

Run with --max-order 6 to include all 1,296 labelled trees of order six.
Tests use exact walk probabilities for small connected graphs. The forest
test supplies controlled boundary data independently of random walks.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

from reconstruct_terminal import adjacency, bordered, reconstruct, terminal_forest
from verify_conditional_recovery import (
    classify, connected, eye, finishing, graph, lap, plus, product, solve,
    submatrix, transpose,
)
from verify_forest_recovery import all_graphs, bits, trees, true_edges


def first_hits(g,Y):
    V = range(len(g))
    W = sorted(set(V)-set(Y))
    rows = eye(len(Y))
    u = {y:rows[j] for j,y in enumerate(Y)}
    rhs = [[int(y in g[i]) for y in Y] for i in W]
    u.update(zip(W,solve(lap(g,W),rhs)))
    return [u[x] for x in V]


def verify_border(g,p,Y):
    """Check the bordered inverse and grounded residual against exact data."""
    V = list(range(len(g)))
    W = sorted(set(V)-set(Y))
    m = len(Y)
    J = list(range(m))
    U = first_hits(g,Y)
    L = lap(g,V)
    LY = product(L,U)
    K = submatrix(LY,Y,J)
    assert K == transpose(K)
    assert all(not any(LY[i]) for i in W)
    Z = product(L,p)
    c = [-Z[y][y] for y in Y]
    assert min(c)>0
    B1 = [[p[i][y]/t for y,t in zip(Y,c)] for i in V]
    R = [[int(i == y)+Z[i][y]/t for y,t in zip(Y,c)] for i in V]
    assert all(min(row) >= 0 for row in R)
    D = product(transpose(U),R)
    assert all(sum(col) == 1 for col in zip(*D))
    centered = plus(D,eye(m),-1)
    assert product(K,submatrix(B1,Y,J)) == centered

    aug,hits = bordered(p,g,Y)
    w = submatrix(aug,J,J)
    assert all(sum(col) == 0 for col in zip(*w))
    assert product(centered,w) == K
    assert submatrix(hits,Y,J) == eye(m)
    err = plus(hits,U,-1)
    left = product(lap(g,W),submatrix(err,W,J))
    right = product(submatrix(R,W,J),w)
    assert left == right
    return hits,U


def all_small_walks():
    for n in (3,4,5):
        count = Counter()
        for mask,g in all_graphs(n):
            if not connected(g,range(n)):
                continue
            B,C = classify(g)
            p = finishing(g)
            Y = B[::2]
            verify_border(g,p,Y)
            count["borders"] += 1
            out,branch = reconstruct(p)
            count[branch] += 1
            count["correct"] += (out == true_edges(g))
        print("exact walks",n,dict(count))


def synthetic_fields(g,Y,noise):
    """Construct normalized columns by prescribing grounded fluxes."""
    n = len(g)
    V = list(range(n))
    W = sorted(set(V)-set(Y))
    assert len(Y) >= 2
    rhs = []
    for i in V:
        row = []
        for y in Y:
            if i == y:
                row.append(-1)
            elif i in Y:
                row.append((1-noise)/(len(Y)-1))
            else:
                row.append(noise/max(1,len(W)))
        rhs.append(row)
    a = [[F(1,n)+z for z in r] for r in lap(g,V)]
    sol = solve(a,rhs)
    p = [[F(0)]*n for i in V]
    for j,y in enumerate(Y):
        for i in V:
            p[i][y] = sol[i][j]-sol[y][j]
    return p


def test_shape(tree,Y,actual_border=False):
    n = len(tree)
    W = set(range(n))-set(Y)
    all_edges = true_edges(tree) | set(combinations(Y,2))
    g = adjacency(n,all_edges)
    B,C = classify(g)
    known = adjacency(n,[e for e in all_edges if set(e) & set(Y)])
    expected = {e for e in all_edges if set(e) <= (W & set(B))}
    scale = max(n,4)
    eta = F(1,scale**12)
    if actual_border:
        data = synthetic_fields(g,Y,F(1,scale**40))
        hits,H = verify_border(g,data,Y)
        assert max(abs(a-b) for r,s in zip(hits,H) for a,b in zip(r,s)) < eta/scale**2
    else:
        hits = first_hits(g,Y)
        for i in W:
            for j in range(len(Y)):
                hits[i][j] += F((-1)**(i+j),scale**40)
    output = terminal_forest(known,Y,B,hits,eta,n)
    assert output == expected
    return len(expected)


def all_terminal_trees(n):
    cases = borders = edges = 0
    for g in trees(n):
        for mask in range(1,(1<<n)-1):
            Y = sorted(bits(range(n),mask))
            if any(g[x].intersection(Y) for x in Y):
                continue
            actual = n<=4 and len(Y)>=2
            edges += test_shape(g,Y,actual)
            cases += 1
            borders += actual
    print("terminal trees",n,"assignments",cases,"boundary systems",borders,
          "inferred low edges",edges)


def multicomp():
    # Two nontrivial trees, a one-terminal tree and an isolated terminal.
    g = graph(17,[(0,6),(6,7),(7,8),(8,1),(8,9),(9,10),
                  (2,11),(11,12),(12,3),(12,13),(13,14),
                  (4,15),(15,16)])
    Y = list(range(6))
    found = test_shape(g,Y,True)
    print("mixed terminal components",4,"inferred low edges",found)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-order",type=int,choices=(5,6),default=5)
    args = parser.parse_args()
    all_small_walks()
    for n in range(2,args.max_order+1):
        all_terminal_trees(n)
    multicomp()
