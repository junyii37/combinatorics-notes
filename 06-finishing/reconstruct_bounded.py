"""Section 5 of bounded-recovery.md, using exact arithmetic (Python 3.10+).

Read a JSON array of rows with integer or rational entries such as "1/3".
Output zero-based candidate edges, or null if a necessary check failed.
The rule has an asymptotic guarantee for bounded-degree expanders. A finite
candidate need not be correct. Try --demo for a graph with cuts.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
import sys

from verify_cuts import connected, finishing, solve


def checked_solve(a, b):
    try:
        return solve(a, b)
    except StopIteration as err:
        raise ValueError("Singular block in the reconstruction rule") from err


def nearby(c, adj, noncuts):
    """From each neighbor of c, find all the nearest noncuts avoiding c."""
    result = set()
    for d in adj[c]:
        seen, level = {c}, {d}
        while not level & noncuts:
            if not level:
                raise ValueError("No noncut reachable in the cut-edge graph")
            seen |= level
            level = set.union(*(adj[j] for j in level)) - seen
        result |= level & noncuts
    return result


def score_rows(matrix):
    """Apply (18) and (19), returning directed guesses before checking."""
    n = len(matrix)
    if n < 3 or any(len(row) != n for row in matrix):
        raise ValueError("Expected a square matrix of order at least three")
    p = [[F(x) for x in row] for row in matrix]
    if any(row[i] or min(row) < 0 or sum(row) != 1 for i, row in enumerate(p)):
        raise ValueError("Expected nonnegative entries, zero diagonal and unit row sums")
    b = [j for j, col in enumerate(zip(*p)) if any(col)]
    m = len(b)
    if m < 2 or any(not row[j] for i, row in enumerate(p) for j in b if i != j):
        raise ValueError("Invalid support for a finishing matrix")
    cuts = sorted(set(range(n)) - set(b))
    inv = checked_solve([[p[i][j] for j in b] for i in b],
                        [[int(i == j) for j in b] for i in b])
    adj = [set() for _ in range(n)]
    # Harmonic extension from the noncuts to the cuts.
    u = {c: {y: sum(p[c][z]*inv[k][j] for k, z in enumerate(b))
             for j, y in enumerate(b)} for c in cuts}
    if any(min(r.values()) < 0 or sum(r.values()) != 1 for r in u.values()):
        raise ValueError("Invalid hitting probabilities")
    if cuts:
        hit = [[min(u[c][x]/u[d][x] for x in b if u[d][x]) for d in cuts]
               for c in cuts]
        rhs = [[int(c == d) for d in cuts] + [u[c][x] for x in b] for c in cuts]
        for c, row in zip(cuts, checked_solve(hit, rhs)):
            adj[c] = {d for d, a in zip(cuts, row) if a < 0}
            for j, x in enumerate(b):
                if row[len(cuts)+j] > 0:
                    adj[c].add(x)
                    adj[x].add(c)

    # Keep the known edges separate from guesses, including during BFS.
    noncuts = set(b)
    near = {c: nearby(c, adj, noncuts) for c in cuts}
    answer = [r.copy() for r in adj]
    for x, row in zip(b, inv):
        scores = {y: a-F(1, m) for y, a in zip(b, row) if y != x}
        indirect = {y: sum((u[c][y] for c in adj[x]), F(0)) for y in scores}
        if adj[x]:
            markers = set.union(*(near[c] for c in adj[x])) - {x}
            if not markers or any(indirect[y] <= 0 for y in markers):
                raise ValueError("No admissible calibration for a cut neighbor")
            scale = min(scores[y]/indirect[y] for y in markers)
        else:
            scale = max(scores.values())
        answer[x].update(y for y in scores if 2*scores[y] > (2*indirect[y]+1)*scale)
    return answer


def reconstruct(matrix):
    """Apply necessary symmetry, connectivity and Laplacian tests."""
    p = [[F(x) for x in row] for row in matrix]
    a = score_rows(p)
    v = set(range(len(p)))
    pairs = list(combinations(sorted(v), 2))
    if any((i in a[j]) != (j in a[i]) for i, j in pairs) or not connected(a, v):
        return None
    z = [[len(a[i])*p[i][j]-sum(p[k][j] for k in a[i])
          for j in range(len(p))] for i in range(len(p))]
    if any(z[i][j] != z[j][i] or z[i][j] < 0 for i, j in pairs):
        return None
    return [(i, j) for i, j in pairs if j in a[i]]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--demo", action="store_true")
    args = parser.parse_args()
    if args.demo:
        p = finishing([{1, 2}, {0, 2}, {0, 1, 3}, {2, 4},
                       {3, 5}, {4, 6, 7}, {5, 7}, {5, 6}])
    else:
        p = json.load(sys.stdin, parse_float=F)
    print(json.dumps({"order": len(p), "edges": reconstruct(p)}))


if __name__ == "__main__":
    try:
        main()
    except (TypeError, ValueError, ZeroDivisionError) as err:
        raise SystemExit(str(err)) from None
