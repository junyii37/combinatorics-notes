"""Search small labelled graphs for exact matches to a finishing matrix.

Read an exact stochastic matrix from JSON (quote fractions such as "3/7").
By default return one verified match or null. With --all return a list
of all matches. The running time and memory can be exponential.
"""
import argparse
from fractions import Fraction
from itertools import combinations
import json
from math import lcm
import sys

from verify_cuts import connected, finishing


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def candidate_graphs(p):
    """Intersect neighborhood choices using symmetry of A and LP."""
    n = len(p)
    vertices = set(range(n))
    cuts = {i for i, col in enumerate(zip(*p)) if not any(col)}
    scale = lcm(*(x.denominator for row in p for x in row))
    rows = [[int(x*scale) for x in row] for row in p]
    choices = []
    lookup = []
    for i in range(n):
        opts = []
        table = {}
        # For the uniform matrix try the clique first.
        masks = range(1, 1 << n)
        if all(x == 1 or x == 0 for x in rows[i]) and scale == n-1:
            masks = reversed(masks)
        for mask in masks:
            if mask >> i & 1:
                continue
            neighbors = list(indices(mask))
            z = tuple(len(neighbors)*a - sum(rows[k][j] for k in neighbors)
                      for j, a in enumerate(rows[i]))
            if any(z[j] < 0 for j in vertices-{i}):
                continue
            if any(z[j] for j in cuts) or (i in cuts and any(z)):
                continue
            bit = 1 << len(opts)
            opts.append((mask, z))
            for j in vertices-{i}:
                key = (j, mask >> j & 1, z[j])
                table[key] = table.get(key, 0) | bit
        if not opts:
            return
        choices.append(opts)
        lookup.append(table)

    selected = [0]*n

    def visit(domains):
        if not domains:
            g = [set(indices(mask)) for mask in selected]
            if (connected(g, vertices) and
                    all(connected(g, vertices-{i}) == (i not in cuts) for i in vertices)):
                yield g
            return
        i = min(domains, key=lambda j: domains[j].bit_count())
        for t in indices(domains[i]):
            selected[i], z = choices[i][t]
            rest = {}
            for j, options in domains.items():
                if j == i:
                    continue
                key = (i, selected[i] >> j & 1, z[j])
                remaining = options & lookup[j].get(key, 0)
                if not remaining:
                    break
                rest[j] = remaining
            else:
                yield from visit(rest)

    yield from visit({i: (1 << len(opts))-1 for i, opts in enumerate(choices)})


def passes_pair_tests(p, g):
    """Extra necessary tests after connectivity, symmetry and sign. See exact.md."""
    n = len(g)
    if n == 2:
        return True  # A direct step can cover the graph.
    vertices = set(range(n))
    noncuts = []
    for i, column in enumerate(zip(*p)):
        is_noncut = any(column)
        if connected(g, vertices - {i}) != is_noncut:
            return False
        if is_noncut:
            noncuts.append(i)
    for i, j in combinations(noncuts, 2):
        z = len(g[i]) * p[i][j] - sum(p[k][j] for k in g[i])
        if (z > 0) != connected(g, vertices - {i, j}):
            return False
        # Bound the first-hit flux through the interior. Two-step paths
        # miss at least one interior vertex when the order exceeds three.
        a = len(g[i]) - (j in g[i])
        b = len(g[j]) - (i in g[j])
        if n > 3:
            z += sum(Fraction(1, len(g[k])) for k in g[i] & g[j])
        if (a + b) * z > a * b:
            return False
    return True


def matches(matrix):
    """Yield each matching edge list exactly once, without a uniqueness assumption."""
    p = [[Fraction(x) for x in row] for row in matrix]
    n = len(p)
    if n < 2 or any(len(row) != n or row[i] or min(row) < 0 or sum(row) != 1
                    for i, row in enumerate(p)):
        raise ValueError("Expected a square stochastic matrix with zero diagonal")
    for g in candidate_graphs(p):
        if passes_pair_tests(p, g) and finishing(g) == p:
            yield [(i, j) for i, j in combinations(range(n), 2) if j in g[i]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="Exhaust the search.")
    args = parser.parse_args()
    matrix = json.load(sys.stdin, parse_float=Fraction)
    solutions = matches(matrix)
    if args.all:
        print(json.dumps({"order": len(matrix), "solutions": list(solutions)}))
    else:
        print(json.dumps({"order": len(matrix), "edges": next(solutions, None)}))
