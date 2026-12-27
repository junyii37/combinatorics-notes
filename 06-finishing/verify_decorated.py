"""Finite checks for decorated.md. Python 3.10+, standard library only.

All enumerative and electrical identities are tested over the rationals.
Finite checks do not give an asymptotic cutoff.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, exp, log

from verify_conditional_recovery import connected, graph, lap, solve
from verify_forest_recovery import all_graphs, conn


def queue_probability(n,p):
    """Queue survival conditional on nonempty lists of Bernoulli trials."""
    state={0:F(1)}
    for t in range(1,n):
        nxt=Counter()
        q=p/(1-(1-p)**(n-t+1))
        for k,prob in state.items():
            trials=n-1-k
            for j in range(max(0,t-k),trials+1):
                nxt[k+j] += prob*comb(trials,j)*q**j*(1-q)**(trials-j)
        state=nxt
    return state[n-1]


def check_queue():
    checks=0
    for p,n in product((F(1,5),F(1,3),F(1,2),F(7,8)),range(2,17)):
        prob=(1-(1-p)**n)**(n-1)*queue_probability(n,p)
        assert prob == conn(n,p)
        checks += 1
    print("exact conditional queue identities",checks)


@lru_cache(None)
def tree_power(s,c):
    """Coefficient of u^s in the c-th power of the rooted tree series."""
    if c==0:
        return int(s==0)
    return sum(F(t**(t-1),factorial(t))*tree_power(s-t,c-1)
               for t in range(1,s+1))


@lru_cache(None)
def marked_shapes(s,j,c):
    """Tree shapes with one exterior attachment and a distinguished vertex."""
    count=F(factorial(s)*j**c,factorial(c))*tree_power(s-j,c)
    assert count.denominator==1
    return count.numerator


def pendant_trees(g):
    """Enumerate oriented bridge components that are trees."""
    n=len(g)
    for b in range(n):
        for root in g[b]:
            S={root}
            queue=[root]
            for x in queue:
                for y in g[x]:
                    if (x==root and y==b) or y in S:
                        continue
                    S.add(y)
                    queue.append(y)
            if b in S or sum(len(g[x]) for x in S)!=2*len(S)-1:
                continue
            todo=[(root,b,1,0)]
            for x,parent,j,previous in todo:
                children=g[x]-{parent}
                count=previous+len(children)
                yield b,S,(len(S),j,count)
                for z in children:
                    todo.append((z,x,j+1,count-1))


def check_counts():
    connected_edges={1:{0:1}}
    total=tilts=0
    for n in range(2,7):
        simple=Counter()
        double=Counter()
        current=Counter()
        for mask,g in all_graphs(n):
            if not connected(g,range(n)):
                continue
            e=mask.bit_count()
            current[e]+=1
            total+=1
            shapes=list(pendant_trees(g))
            for b,S,sc in shapes:
                simple[e,sc]+=1
                for b2,S2,sc2 in shapes:
                    if b==b2 or b in S2 or b2 in S or S&S2:
                        continue
                    double[e,sc,sc2]+=1
        connected_edges[n]=current
        for p,x in product((F(1,3),F(2,3)),(F(2,3),F(4,3))):
            N=comb(n,2)
            observed=sum(count*(p*x)**e*(1-p)**(N-e)
                         for e,count in current.items())
            base=1-p+p*x
            assert observed==base**N*conn(n,p*x/base)
            tilts+=1

        expected=Counter()
        expected2=Counter()
        all_sc={(s,j,c):marked_shapes(s,j,c) for s in range(1,n)
                for j in range(1,s+1) for c in range(s-j+1)
                if marked_shapes(s,j,c)}
        for sc,T in all_sc.items():
            s=sc[0]
            for e,count in connected_edges[n-s].items():
                expected[e+s,sc] += n*comb(n-1,s)*T*count
            for sc2,T2 in all_sc.items():
                k=sc2[0]
                if s+k>n-2:
                    continue
                factor=n*(n-1)*comb(n-2,s)*comb(n-2-s,k)*T*T2
                for e,count in connected_edges[n-s-k].items():
                    expected2[e+s+k,sc,sc2]+=factor*count
        assert simple==expected
        assert double==expected2
        print("order",n,"graphs",sum(current.values()),
              "marked trees",sum(simple.values()),"ordered pairs",sum(double.values()))
    print("connected graphs",total,"edge-count tilt identities",tilts)


def check_energy():
    """Solve one- and two-arm energy minimizations with grounded endpoints."""
    checks=0
    for h,r,s,penalty in product(range(4),range(1,5),range(1,5),(F(1),F(2,7),F(5,3))):
        left=h+r
        right=left+s
        edges=[(x,x+1) for x in range(left)]+[(h,left+1)]+[(x,x+1) for x in range(left+1,right)]
        g=graph(right+1,edges)
        active=list(range(1,right+1))
        L=lap(g,active)
        for x in (left,right):
            L[x-1][x-1]+=1/penalty
        rhs=[[int(0 in g[x])] for x in active]
        volts=[F(1)]+[z[0] for z in solve(L,rhs)]
        current=sum(1-volts[x] for x in g[0])
        resistance=h+(r+penalty)*(s+penalty)/(r+s+2*penalty)
        assert current*resistance==1
        assert resistance<=h+F(r*s,r+s)+penalty
        checks+=1
    print("two-arm energy minima",checks)


def transition():
    print("deterministic asymptotic parameters at d=log Lambda+c")
    print("c   log Lambda    m*rho      shifted volume term")
    for c,w in product((-1,0,1),(10,40,100)):
        d=w+c
        q=exp(-d)
        rho=d*q/(1-q)
        a=-log(rho)
        mean=exp(w)*rho/(2*a)
        shift=exp(w)*q/(1-q)
        print(f"{c:2d} {w:10d} {mean:11.7f} {shift:15.7f}")


if __name__=="__main__":
    check_queue()
    check_counts()
    check_energy()
    transition()
