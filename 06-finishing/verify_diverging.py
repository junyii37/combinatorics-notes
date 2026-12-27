"""Finite rational checks for all-diverging.md and its companion algorithm."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product as cartesian
from math import prod

from reconstruct_diverging import mandatory, reconstruct, Simplex, stages
from verify_conditional_recovery import classify,connected,finishing,graph,lap,product,solve
from verify_forest_recovery import all_graphs,true_edges


def certificates():
    """Every event on three Bernoulli coordinates, all hit conventions."""
    n=3
    states=list(range(2**n))
    hits=(F(1,3),F(2,5),F(3,4))
    cases=0
    for mask in range(1,1<<len(states)):
        Q=[x for x in states if (mask>>x)&1]
        m=max(min(c.bit_count() for c in states
                  if all(z in Q or (x^z)&c for z in states)) for x in Q)
        for fail in states:
            prob=[prod(p if ((x^fail)>>i)&1 else 1-p for i,p in enumerate(hits))
                  for x in states]
            numerator=prob[fail] if fail in Q else 0
            denominator=sum(prob[x] for x in Q)
            assert numerator<=(1-min(hits))**(n-m)*denominator
            cases+=1
    print("independent object comparisons",cases)


def penultimate(g):
    """Solve exact joint discovery equations until two labels are left."""
    V=frozenset(range(len(g)))
    n=len(g)

    @lru_cache(None)
    def rec(s):
        order=sorted(s)
        rhs=[]
        for i in order:
            row=[F(0)]*(n*n)
            for z in g[i]-s:
                if len(s)==n-2:
                    y,=V-s-{z}
                    row[y*n+z]+=1
                else:
                    child=rec(s|{z})[z]
                    for j,x in enumerate(child):
                        row[j]+=x
            rhs.append(row)
        return dict(zip(order,solve(lap(g,order),rhs)))

    joint=[rec(frozenset({i}))[i] for i in range(n)]
    rec.cache_clear()
    return joint


def check_graph(g):
    n=len(g)
    H=true_edges(g)
    P=finishing(g)
    pair=penultimate(g)
    Z=product(lap(g,range(n)),P)
    for x in range(n):
        for y in range(n):
            assert P[x][y]==sum(pair[x][y*n:y*n+n])
            if x!=y:
                assert Z[y][x]==sum(pair[u][y*n+x] for u in g[y])
    out,branch=reconstruct(P)
    return branch,int(out==H)


def check_all():
    checks=0
    for n in (3,4,5):
        totals=Counter()
        correct=Counter()
        for _,g in all_graphs(n):
            if not connected(g,range(n)):
                continue
            branch,ok=check_graph(g)
            checks+=n*(n-1)
            totals[branch]+=1
            correct[branch]+=ok
        print("order",n,"branches",dict(totals),"correct",dict(correct))
    print("oriented penultimate identities",checks)
    for n in range(6,10):
        g=graph(n,[(i,(i+1)%(n-2)) for i in range(n-2)]
                   +[(0,n-2),((n-2)//2,n-1)])
        p=finishing(g)
        B,C=classify(g)
        out,a,b=stages(p,mandatory(p,B,C))
        print("cycle with two leaves",n,"variables",a,b,"correct",out==true_edges(g))


def check_lp():
    """Known fractional optima on a family with negative RHS rows."""
    tests=0
    for a,b in cartesian(range(1,8),repeat=2):
        rows=[({0:a,1:b},a+b),({0:1},1),({1:1},1),({0:-1,1:-1},F(-3,2))]
        lp=Simplex(2,rows)
        for j in range(2):
            assert lp.extremum(j,-1)==F(1,2)
            assert lp.extremum(j,1)==1
            tests+=2
    try:
        Simplex(1,[({0:1},1),({0:-1},-2)])
    except ValueError:
        pass
    else:
        raise AssertionError("accepted an infeasible program")
    print("simplex objective checks",tests,"infeasible systems",1)


if __name__=="__main__":
    certificates()
    check_lp()
    check_all()
