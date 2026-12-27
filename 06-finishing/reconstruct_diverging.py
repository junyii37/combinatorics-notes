"""Exact example implementation of Section 8 in all-diverging.md.

Run with Python 3.10+ and pass a square JSON array of rational numbers
or quoted fractions on standard input. Vertices are numbered from zero.
This small-instance implementation uses rational simplex with Bland pivots.
The theorem's polynomial bit bound uses a polynomial-time LP solver instead.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import sys

from reconstruct_conditioned import reconstruct as one_inverse
from reconstruct_forest import cut_data


def add(row,j,v):
    if v:
        v += row.get(j,0)
        if v:
            row[j] = v
        else:
            row.pop(j,None)


def update(row,other,factor):
    if factor:
        for j,v in other.items():
            add(row,j,factor*v)


class Simplex:
    """Maximize over x >= 0, row.x <= bound, using exact row dictionaries."""

    def __init__(self,n,constraints):
        self.n=n
        self.rows={}
        self.limit=n+len(constraints)
        self.constant=F(0)
        self.objective={}
        for k,(coeff,bound) in enumerate(constraints):
            row={j:F(v) for j,v in coeff.items() if v}
            rhs=F(bound)
            basic=n+k
            if rhs<0:
                rhs=-rhs
                row={j:-v for j,v in row.items()}
                row[basic]=F(-1)
                basic+=len(constraints)
                self.constant-=rhs
                update(self.objective,row,1)
            self.rows[basic]=(rhs,row)
        self.optimize()
        if self.constant!=0:
            raise ValueError("Infeasible inequalities")
        self.objective={}
        for basic in sorted(list(self.rows)):
            if basic<self.limit:
                continue
            rhs,row=self.rows[basic]
            assert rhs==0
            eligible=[j for j in row if j<self.limit]
            if eligible:
                self.pivot(basic,min(eligible))
            else:
                del self.rows[basic]
        for rhs,row in self.rows.values():
            for j in list(row):
                if j>=self.limit:
                    del row[j]

    def pivot(self,leaving,entering):
        rhs,row=self.rows.pop(leaving)
        pivot=row.pop(entering)
        row[leaving]=F(1)
        row={j:v/pivot for j,v in row.items()}
        rhs/=pivot
        for i,(b,other) in self.rows.items():
            scale=other.pop(entering,0)
            if scale:
                update(other,row,-scale)
                self.rows[i]=(b-rhs*scale,other)
        scale=self.objective.pop(entering,0)
        update(self.objective,row,-scale)
        self.constant+=scale*rhs
        self.rows[entering]=(rhs,row)

    def optimize(self):
        while True:
            entering=min((j for j,v in self.objective.items() if v>0),default=None)
            if entering is None:
                return self.constant
            choices=[(b/row[entering],i) for i,(b,row) in self.rows.items()
                     if row.get(entering,0)>0]
            if not choices:
                raise ValueError("Unbounded linear program")
            self.pivot(min(choices)[1],entering)

    def extremum(self,j,sign=1):
        if j in self.rows:
            b,row=self.rows[j]
            self.constant=sign*b
            self.objective={k:-sign*v for k,v in row.items()}
        else:
            self.constant=F(0)
            self.objective={j:F(sign)}
        return sign*self.optimize()


def pair(x,y):
    return (x,y) if x<y else (y,x)


def system(p,fixed,b):
    n=len(p)
    edges=[e for e in combinations(range(n),2) if e not in fixed]
    ids={e:j for j,e in enumerate(edges)}
    known=[[] for _ in p]
    incident=[[] for _ in p]
    for i,j in combinations(range(n),2):
        if (i,j) in fixed:
            if fixed[i,j]:
                known[i].append(j)
                known[j].append(i)
        else:
            k=ids[i,j]
            incident[i].append((j,k))
            incident[j].append((i,k))
    constraints=[]

    def upper(row,rhs):
        row={k:v for k,v in row.items() if v}
        if row:
            constraints.append((row,rhs))
        elif rhs<0:
            raise ValueError("Inconsistent fixed edges")

    for j in range(len(edges)):
        upper({j:1},1)
    for i in range(n):
        upper({k:1 for _,k in incident[i]},20*b-len(known[i]))
        upper({k:-1 for _,k in incident[i]},len(known[i])-1)

    def flux(i,y):
        constant=sum(p[i][y]-p[j][y] for j in known[i])
        row={k:p[i][y]-p[j][y] for j,k in incident[i]}
        return constant,row

    for x,y in combinations(range(n),2):
        f,r=flux(x,y)
        g,s=flux(y,x)
        upper({j:-v for j,v in r.items()},f)
        update(r,s,-1)
        upper(r,g-f)
        upper({j:-v for j,v in r.items()},f-g)
    return edges,Simplex(len(edges),constraints)


def stages(p,fixed):
    b=(len(p)-1).bit_length()
    fixed=dict(fixed)
    edges,lp=system(p,fixed,b)
    for j,e in enumerate(edges):
        lo=lp.extremum(j,-1)
        hi=lp.extremum(j)
        assert 0<=lo<=hi<=1
        present=lo>F(1,100*b)
        absent=hi<F(1,2)
        if present and absent:
            raise ValueError("Conflicting first stage decisions")
        if present or absent:
            fixed[e]=int(present)
    remaining,lp=system(p,fixed,b)
    for j,e in enumerate(remaining):
        fixed[e]=int(lp.extremum(j)>F(3,4))
    return {e for e,v in fixed.items() if v},len(edges),len(remaining)


def mandatory(p,B,C):
    _,hits,cuts=cut_data(p,B,C)
    fixed={pair(c,i):int(pair(c,i) in cuts) for c in C
           for i in range(len(p)) if i!=c}
    for i,j in combinations(range(len(B)),2):
        x,y=B[i],B[j]
        indirect=sum(hits[k][j] for k,c in enumerate(C) if pair(c,x) in cuts)
        if indirect>0:
            fixed[x,y]=0
    return fixed


def reconstruct(p,lp_only=False):
    n=len(p)
    p=[[F(value) for value in row] for row in p]
    if n<3 or any(len(row)!=n or min(row)<0 or sum(row)!=1 or row[i]
                  for i,row in enumerate(p)):
        raise ValueError("Expected a square stochastic matrix with zero diagonal")
    B=[j for j,col in enumerate(zip(*p)) if any(col)]
    C=sorted(set(range(n))-set(B))
    if not lp_only and len(C)**8<n:
        return one_inverse(p)
    if not C:
        return None,"undefined"
    try:
        output,initial,remaining=stages(p,mandatory(p,B,C))
        return output,"LP"
    except (ValueError,ZeroDivisionError):
        return None,"undefined"


if __name__=="__main__":
    p=json.load(sys.stdin,parse_float=F)
    edges,branch=reconstruct(p)
    print(json.dumps({"order":len(p),"branch":branch,
                      "edges":None if edges is None else sorted(edges)}))
