"""Four-inverse rule in terminal-recovery.md. Python 3.10+.

Read a square JSON array of exact finishing probabilities from standard
input. Fractions can be strings. Vertex labels begin at zero. All claims
of high-probability success are asymptotic in the conditional graph law.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import sys
from reconstruct_conditioned import inverse, reconstruct as one_inverse
from reconstruct_forest import floor_log, cut_data, multiply

ALPHA = F(1,10**10)


def edge(x,y):
    return (x,y) if x < y else (y,x)


def adjacency(n,edges):
    g = [set() for x in range(n)]
    for x,y in edges:
        g[x].add(y)
        g[y].add(x)
    return g


def core(g,active,t):
    """Maximum induced subgraph of minimum degree at least t."""
    live = set(active)
    count = {x:len(g[x] & live) for x in live}
    stack = [x for x in live if count[x] < t]
    while stack:
        x = stack.pop()
        live.remove(x)
        for z in g[x] & live:
            count[z] -= 1
            if count[z] == t-1:
                stack.append(z)
    return live


def terminals(g,t):
    V = set(range(len(g)))
    high = core(g,V,t)
    eligible = {x for x in high if g[x] <= high}
    return sorted(core(g,eligible,(t+1)//2))


def selected_rows(p,B,C,chosen):
    """First two inverses, all cut incidences and the selected rows."""
    inv,hits,cuts = cut_data(p,B,C)
    known = set(cuts)
    for i,x in enumerate(B):
        if x not in chosen:
            continue
        scores = [u-F(1,len(B)) for u in inv[i]]
        level = max(v for j,v in enumerate(scores) if j != i)/2
        for j,y in enumerate(B):
            if x == y or (y in chosen and y < x):
                continue
            via = sum(hits[k][j] for k,c in enumerate(C) if edge(c,x) in cuts)
            if not via and scores[j] > level:
                known.add(edge(x,y))
    return known


def bordered(p,g,Y):
    """The third inverse, terminal responses and estimated first hits."""
    if not Y:
        raise ValueError("No usable terminals")
    m = len(Y)
    c = [sum(p[z][y] for z in g[y]) for y in Y]
    if min(c) <= 0:
        raise ValueError("Nonpositive terminal scale")
    columns = [[p[x][y]/v for y,v in zip(Y,c)] for x in range(len(p))]
    aug = [columns[y]+[F(1)] for y in Y]+[[F(1)]*m+[F(0)]]
    inv = inverse(aug)
    hits = multiply([row+[F(1)] for row in columns],[row[:m] for row in inv])
    return inv,hits


def nearest(x,s):
    """Round to the nearest integer within [0,s] by comparisons."""
    if 2*x < -1 or 2*x > 2*s+1:
        raise ValueError("Out-of-range path coordinate")
    l,r = 0,s
    while l < r:
        m = (l+r)//2
        if 2*x < 2*m+1:
            r = m
        else:
            l = m+1
    return l


def terminal_forest(g,Y,B,hits,eta,size_cap):
    """Return edges internal to the nonterminal noncut set.

    Inputs g and hits only use the known terminal incidences and the
    approximate first-hit law. No edge internal to the forest is queried.
    """
    n,m = len(g),len(Y)
    J = range(m)
    W = set(range(n))-set(Y)
    active = set(B) & W
    raw = [[sum(hits[i][j] for i in g[y] & W) for j in J] for y in Y]
    lap = [[F(0) for _ in J] for _ in J]
    pos = [set() for _ in J]
    for i,j in combinations(J,2):
        w = (raw[i][j]+raw[j][i])/2
        if w > eta:
            lap[i][i] += w
            lap[j][j] += w
            lap[i][j] = lap[j][i] = -w
            pos[i].add(j)
            pos[j].add(i)

    assigned = {}
    blocks = []
    for i in J:
        if i in assigned:
            continue
        stack = [i]
        assigned[i] = len(blocks)
        for x in stack:
            for y in pos[x]:
                if y not in assigned:
                    assigned[y] = len(blocks)
                    stack.append(y)
        blocks.append(stack)
        extra = F(1,len(stack))
        for x in stack:
            for y in stack:
                lap[x][y] += extra

    groups = [[Y[i] for i in block] for block in blocks]
    for x in sorted(W):
        t = max(J,key=lambda i:hits[x][i])
        groups[assigned[t]].append(x)
    if max(map(len,groups)) > size_cap:
        raise ValueError("Large estimated component")
    values = multiply(hits,inverse(lap))
    result = set()
    for block,labels in zip(blocks,groups):
        s = len(labels)
        coords = {x:[] for x in labels}
        for i,j in combinations(block,2):
            base = values[Y[i]][j]-values[Y[i]][i]
            for x in labels:
                coords[x].append(nearest(values[x][j]-values[x][i]-base,s))
        unique = [x for x in labels if x in active and all(
            x == z or coords[x] != coords[z] for z in labels)]
        for x,z in combinations(unique,2):
            d = max((abs(a-b) for a,b in zip(coords[x],coords[z])),default=0)
            if d == 1:
                result.add(edge(x,z))
    return result


def reconstruct(p,terminal_only=False):
    n = len(p)
    if n < 3 or any(len(row) != n for row in p):
        raise ValueError("Expected a square matrix of order at least three")
    p = [[F(x) for x in row] for row in p]
    if any(row[i] or min(row) < 0 or sum(row) != 1 for i,row in enumerate(p)):
        raise ValueError("Expected probabilities with zero diagonal and row sums one")
    maximum = [max(col) for col in zip(*p)]
    B = [x for x,mx in enumerate(maximum) if mx]
    C = [x for x,mx in enumerate(maximum) if not mx]
    if not terminal_only and len(C)**8 < n:
        return one_inverse(p)
    if not C or len(B) < 2:
        return None,"undefined"
    size = floor_log(n,n)
    cutoff = F(1,2**int(ALPHA*size**2/100))
    chosen = {x for x in B if maximum[x] <= cutoff}
    try:
        known = selected_rows(p,B,C,chosen)
        if len(B)-len(chosen) <= 1:
            return known,"selected"
        g = adjacency(n,known)
        b = floor_log(F(n,len(C)),n)
        t = -((-2*ALPHA*b)//1)
        Y = terminals(g,t)
        if not Y or not set(Y) <= set(B):
            return None,"undefined"
        _,hits = bordered(p,g,Y)
        inside = terminal_forest(g,Y,B,hits,F(1,size**100),size**5)
        fixed = set(C) | set(Y)
        return inside | {(x,y) for x,y in known if x in fixed or y in fixed},"terminal"
    except (ValueError,ZeroDivisionError):
        return None,"undefined"


if __name__ == "__main__":
    p = json.load(sys.stdin, parse_float=F)
    edges,branch = reconstruct(p)
    print(json.dumps({"order":len(p),"branch":branch,
                      "edges":None if edges is None else sorted(edges)}))
