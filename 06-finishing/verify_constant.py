"""Finite checks for constant-loglog.md using Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb,perm

from verify_conditional_recovery import connected
from verify_forest_recovery import all_graphs, paths


def edge_degrees(n):
    """Joint connected degree enumerators and observed path counts."""
    deg = Counter()
    same = Counter()
    counts = Counter()
    large = Counter()
    for mask,g in all_graphs(n):
        if not connected(g,range(n)):
            continue
        e = mask.bit_count()
        deg[e,len(g[0])] += 1
        if n > 1 and len(g[0]) == len(g[1]):
            same[e,len(g[0])] += 1
        for j in range(1,n//2):
            freqs = Counter(len(g[b]) for i,b in paths(g,j))
            for r,k in freqs.items():
                counts[j,r,e] += k
                large[j,r,e] += k*(k-1)
    return deg,same,counts,large


def moments():
    tables = [None]+[edge_degrees(n) for n in range(1,7)]
    cases = 0
    for n in range(4,7):
        _,_,obs1,obs2 = tables[n]
        for j in range(1,n//2):
            deg,_,_,_ = tables[n-j]
            pairs,both,_,_ = tables[n-2*j]
            for r,e in product(range(1,n),range(comb(n,2)+1)):
                predicted1 = perm(n,j+1)*deg[e-j,r-1]
                predicted2 = perm(n,2*j+2)*both[e-2*j,r-1]
                predicted2 += perm(n,2*j+1)*pairs[e-2*j,r-2]
                assert obs1[j,r,e] == predicted1
                assert obs2[j,r,e] == predicted2
                cases += 1
    print("root degree moment coefficient pairs",cases)


def cube(d,branching):
    """Distinct high chain on Q_d, plus stars centered at low vertices.

    Contacts in the cube have pairwise Hamming distance at least four,
    so short cycles through a low node are absent. Compute exact trace
    weights by solving each symmetric star directly.
    """
    n = 2**d
    rows = [Counter({x^(1<<j):F(1) for j in range(d)}) for x in range(n)]
    contacts = []
    for x in range(n):
        if all((x^y).bit_count()>=4 for y in contacts):
            contacts.append(x)
    for j in range(0,len(contacts),branching):
        block = contacts[j:j+branching]
        for x,y in combinations(block,2):
            rows[x][y] += F(1,len(block))
            rows[y][x] += F(1,len(block))
    transition = []
    for row in rows:
        total = sum(row.values())
        transition.append({j:w/total for j,w in row.items()})

    def apply(v):
        out = Counter()
        for j,w in v.items():
            for k,z in transition[j].items():
                out[k] += z*w
        assert sum(out.values())==1
        return out

    max_two = max_three = F(0)
    for x,row in enumerate(transition):
        two = apply(row)
        max_two = max(max_two,max(w for y,w in two.items() if y!=x))
        max_three = max(max_three,max(apply(two).values()))
    assert max_two <= F(5,d*d)
    assert max_three <= F(9,d*d)
    print("cube degree",d,"contacts",len(contacts),"max block",branching,
          "scaled maxima",max_two*d*d,max_three*d*d)


if __name__ == "__main__":
    moments()
    for d,t in ((6,2),(7,4),(8,16)):
        cube(d,t)
