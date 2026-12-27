"""One-inverse rule from conditional-recovery.md. Python 3.10 or later.

Use python3 -ESB reconstruct_conditioned.py < input.json with exact rational entries
in a square array. Fractions may be strings. Vertex numbers are zero-based.
The probability guarantee is asymptotic on random connected inputs.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import sys


def inverse(matrix):
    m = len(matrix)
    rows = [list(row)+[F(i == j) for j in range(m)] for i, row in enumerate(matrix)]
    for j in range(m):
        k = next((i for i in range(j, m) if rows[i][j]), None)
        if k is None:
            raise ValueError("Singular non-cut block")
        rows[j], rows[k] = rows[k], rows[j]
        a = rows[j][j]
        rows[j] = [x/a for x in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [x-row[j]*y for x,y in zip(row, rows[j])]
    return [row[m:] for row in rows]


def certified(p, a):
    n = len(p)
    if any((i in a[j]) != (j in a[i]) for i,j in combinations(range(n), 2)):
        return False
    todo, seen = [0], {0}
    while todo:
        for i in a[todo.pop()]-seen:
            seen.add(i)
            todo.append(i)
    if len(seen) != n:
        return False
    z = [[len(a[i])*p[i][j]-sum(p[k][j] for k in a[i]) for j in range(n)]
         for i in range(n)]
    return all(z[i][j] == z[j][i] and z[i][j] >= 0 for i,j in combinations(range(n),2))


def reconstruct(p):
    n = len(p)
    if n < 3 or any(len(row) != n for row in p):
        raise ValueError("Expected a square matrix of order at least three")
    p = [[F(x) for x in row] for row in p]
    if any(row[i] or min(row) < 0 or sum(row) != 1 for i,row in enumerate(p)):
        raise ValueError("Expected a stochastic matrix with zero diagonal")
    maximum = [max(col) for col in zip(*p)]
    B = [j for j,mx in enumerate(maximum) if mx]
    C = [j for j,mx in enumerate(maximum) if not mx]
    m = len(B)
    if m < 2:
        raise ValueError("Expected at least two non-cut vertices")
    try:
        inv = inverse([[p[i][j] for j in B] for i in B])
    except ValueError:
        return set(combinations(range(n), 2)), "singular"
    a = {}
    for i,x in enumerate(B):
        score = [t-F(1,m) for t in inv[i]]
        level = max(score[j] for j in range(m) if j != i)/2
        a[x] = {y for j,y in enumerate(B) if i != j and score[j] > level}
    if not C and certified(p,a):
        return {(x,y) for x,y in combinations(B,2) if y in a[x]}, "first"
    edges = set()
    for c in C:
        for j,y in enumerate(B):
            if sum(p[c][x]*inv[i][j] for i,x in enumerate(B)) > 0:
                edges.add(tuple(sorted((c,y))))
    for x,y in combinations(B,2):
        if maximum[x]*n <= 1:
            take = y in a[x]
        elif maximum[y]*n <= 1:
            take = x in a[y]
        else:
            take = False
        if take:
            edges.add((x,y))
    return edges, "second"


if __name__ == "__main__":
    p = json.load(sys.stdin, parse_float=F)
    edges, branch = reconstruct(p)
    print(json.dumps({"order":len(p), "branch":branch, "edges":sorted(edges)}))
