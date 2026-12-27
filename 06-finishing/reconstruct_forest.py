"""Reconstruction for forest-recovery.md. Python 3.10 or later.

Pass a JSON square array of exact rational probabilities on standard input,
using strings for fractions. Vertices are numbered from zero. The theorem
concerns asymptotic success under a conditional random graph law.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import sys
from reconstruct_conditioned import inverse, reconstruct as one_inverse


def multiply(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def floor_log(x, cap):
    """Floor of the base-two logarithm of a number at least one, capped."""
    assert x >= 1
    k, power = 0, 1
    while k < cap and 2*power <= x:
        k += 1
        power *= 2
    return k


def cut_data(p, B, C):
    """Return the inverse noncut block, first-hit rows, and cut incidences."""
    inv = inverse([[p[i][j] for j in B] for i in B])
    hits = multiply([[p[c][j] for j in B] for c in C],inv)
    ratios = [[min(x/y for x,y in zip(v,c) if y > 0) for c in hits] for v in hits]
    op = inverse(ratios)
    boundary = multiply(op,hits)
    edges = {tuple(sorted((C[i],C[j]))) for i,j in combinations(range(len(C)),2)
             if op[i][j] < 0}
    edges.update(tuple(sorted((c,b))) for i,c in enumerate(C) for j,b in enumerate(B)
                 if boundary[i][j] > 0)
    return inv, hits, edges


def reconstruct(p, forest_only=False):
    n = len(p)
    if n < 3 or any(len(row) != n for row in p):
        raise ValueError("Expected a square matrix of order at least three")
    p = [[F(x) for x in row] for row in p]
    if any(row[i] or min(row) < 0 or sum(row) != 1 for i,row in enumerate(p)):
        raise ValueError("Expected a stochastic matrix with zero diagonal")
    maximum = [max(col) for col in zip(*p)]
    B = [i for i in range(n) if maximum[i]]
    C = [i for i in range(n) if not maximum[i]]
    if not forest_only and len(C)**8 < n:
        return one_inverse(p)
    fallback = lambda: (set(combinations(range(n),2)), "fallback")
    if not C or len(B) < 2:
        return fallback()
    l = floor_log(n, n)
    b = floor_log(F(n,len(C)), n)
    t2 = max(k*(l-k*b) for k in range(1,l+1))
    if t2 <= 0:
        return fallback()
    try:
        inv, hits, edges = cut_data(p,B,C)
    except (ValueError, ZeroDivisionError):
        return fallback()
    scales = [maximum[x]*floor_log(1/maximum[x],n)/t2 for x in B]
    for i,j in combinations(range(len(B)),2):
        x, y = B[i], B[j]
        indirect = sum(hits[k][j] for k,c in enumerate(C) if tuple(sorted((c,x))) in edges)
        score = scales[i]*(inv[i][j]-F(1,len(B)))-indirect
        if 2*score > 1:
            edges.add((x,y))
    return edges, "forest"


if __name__ == "__main__":
    p = json.load(sys.stdin, parse_float=F)
    edges, branch = reconstruct(p)
    print(json.dumps({"order":len(p), "branch":branch, "edges":sorted(edges)}))
