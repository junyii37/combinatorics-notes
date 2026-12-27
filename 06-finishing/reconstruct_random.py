"""Reconstruct an independent-edge random graph from its exact finishing matrix.

Usage: python3 -ESB reconstruct_random.py < matrix.json
Input is a JSON array of rows with integers or strings like "1/3".
Vertices in the output are zero-based. Use --demo for a small example.
The probabilistic guarantee is asymptotic. Some finite inputs are ambiguous.
The optional --one-inverse flag uses the rule without a linear program.
See Sections 10 and 11 of window-recovery.md for proofs and limitations.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
import sys

from verify_cuts import connected, finishing, recover, solve


class Infeasible(ValueError):
    """The feasibility phase ended with a positive minimum auxiliary variable."""


def _add_multiple(dest, source, factor):
    """Sparse exact row addition, also used for objective rows."""
    for j, val in source.items():
        x = dest.get(j, 0)+factor*val
        if x:
            dest[j] = x
        else:
            dest.pop(j, None)


def maximize_sum(n, inequalities):
    """Maximize sum(x) for x >= 0, A x <= b, with rational primal/dual checks.

    Each inequality is a pair (sparse dictionary, right hand side).
    The dictionary simplex uses Bland's rule in both phases. It is intended
    for small reproducible examples. Its pivot count can be exponential.
    """
    rows = {}
    const = -1
    aux = n+len(inequalities)
    for k, (coeffs, rhs) in enumerate(inequalities):
        row = {j: -F(x) for j, x in coeffs.items() if x}
        if rhs:
            row[const] = F(rhs)
        rows[n+k] = row
    objective = dict.fromkeys(range(n), F(1))

    def pivot(enter, leave, goals):
        # Every dictionary row gives x_basic as an affine function of
        # nonbasic variables. Solve the leaving row for x_enter.
        old = rows.pop(leave)
        a = old.pop(enter)
        row = {j: -x/a for j, x in old.items()}
        row[leave] = F(1)/a
        for current in list(rows.values())+goals:
            factor = current.pop(enter, 0)
            if factor:
                _add_multiple(current, row, factor)
        rows[enter] = row

    def optimize(goals):
        while True:
            keys = [j for j, x in goals[0].items() if j != const and x > 0]
            if not keys:
                return
            enter = min(keys)
            ratios = [(-r.get(const, 0)/r[enter], i) for i, r in rows.items()
                      if r.get(enter, 0) < 0]
            if not ratios:
                raise ValueError("Unbounded auxiliary or main program")
            ratio, leave = min(ratios)
            assert ratio >= 0
            pivot(enter, leave, goals)

    if rows:
        value, leave = min((row.get(const, 0), i) for i, row in rows.items())
        if value < 0:
            # Adding t to all slacks and setting t=-min(b) makes the
            # dictionary feasible. Drive t to zero before maximizing.
            for row in rows.values():
                row[aux] = F(1)
            phase = {aux: F(-1)}
            pivot(aux, leave, [phase, objective])
            optimize([phase, objective])
            if phase.get(const, 0):
                raise Infeasible("Infeasible linear program")
            if aux in rows:
                choices = [i for i in rows[aux] if i != const]
                if choices:
                    pivot(min(choices), aux, [objective])
                else:
                    del rows[aux]
            for row in rows.values():
                row.pop(aux, None)
            objective.pop(aux, None)
    optimize([objective])

    x = [rows.get(j, {}).get(const, F(0)) for j in range(n)]
    y = [-objective.get(n+k, F(0)) for k in range(len(inequalities))]
    # Independently verify x >= 0, Ax <= b, y >= 0, A^T y >= 1 and
    # equality of objective values. This certifies the optimum returned.
    assert all(v >= 0 for v in x+y)
    dual = [F(0)]*n
    total = F(0)
    for scale, (coeffs, rhs) in zip(y, inequalities):
        assert sum(a*x[j] for j, a in coeffs.items()) <= rhs
        for j, a in coeffs.items():
            dual[j] += scale*a
        total += rhs*scale
    assert all(v >= 1 for v in dual)
    assert sum(x) == total == objective.get(const, 0)
    return x


def score_rows(p, b):
    """Inverse on b and the off-diagonal half-maximum sets (original labels)."""
    m = len(b)
    identity = [[int(i == j) for j in b] for i in b]
    inv = solve([[p[i][j] for j in b] for i in b], identity)
    a = [set() for _ in p]
    for x, row in zip(b, inv):
        scores = {y: z-F(1, m) for y, z in zip(b, row) if x != y}
        threshold = max(scores.values())/2
        a[x] = {y for y, z in scores.items() if z > threshold}
    return inv, a


def inverse_candidate(p, a):
    n = len(p)
    v = range(n)
    if not connected(a, set(v)):
        return None
    z = [[len(a[i])*p[i][j]-sum(p[k][j] for k in a[i]) for j in v] for i in v]
    for i, j in combinations(v, 2):
        if (i in a[j]) != (j in a[i]) or z[i][j] < 0 or z[i][j] != z[j][i]:
            return None
    return {(i, j) for i, j in combinations(v, 2) if j in a[i]}


def linear_candidate(p, cut_data=None):
    """Return the edge set and the exact maximizing direct conductances."""
    n = len(p)
    b, known, _ = cut_data if cut_data is not None else recover(p)
    cuts = set(range(n))-b
    if any(i in cuts and j in cuts for i, j in known):
        raise ValueError("Adjacent cuts are outside the fallback hypotheses")
    b = sorted(b)
    pairs = list(combinations(b, 2))
    nbr = [set() for _ in range(n)]
    for i, j in known:
        nbr[i].add(j)
        nbr[j].add(i)
    scores = {i: sum(row[i] for row in p) for i in b}
    leaves = set()
    for c in cuts:
        top = max(scores[j] for j in nbr[c])
        candidates = [j for j in nbr[c] if scores[j] == top]
        if len(candidates) == 1:
            leaves.add(candidates[0])
    ind = {pair: j for j, pair in enumerate(pairs)}
    indirect = {(i, j): sum((F(1, len(nbr[c])) for c in nbr[i] & nbr[j]), F(0))
                for i, j in pairs}
    signs = {}
    inequalities = [({i: F(1)}, F(0 if leaves.intersection(pair) else 1))
                    for i, pair in enumerate(pairs)]
    for i in b:
        for target in b:
            if target == i:
                continue
            row = {}
            rhs = F(0)
            for j in b:
                if i == j:
                    continue
                pair = (min(i, j), max(i, j))
                diff = p[i][target]-p[j][target]
                if diff:
                    row[ind[pair]] = -diff
                    rhs += indirect[pair]*diff
            signs[i, target] = row, rhs
            if i < target:
                inequalities.append((row, rhs))
    # Symmetry gives one equality per pair. Add each in both directions.
    for i, j in pairs:
        row, rhs = signs[i, j]
        other, z = signs[j, i]
        diff = row.copy()
        _add_multiple(diff, other, -1)
        inequalities.append((diff, rhs-z))
        inequalities.append(({k: -a for k, a in diff.items()}, z-rhs))
    x = maximize_sum(len(pairs), inequalities)
    direct = dict(zip(pairs, x))
    edges = known | {pair for pair in pairs if 2*direct[pair] > 1}
    return edges, direct


def reconstruct(p, *, one_inverse=False):
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled.")
    n = len(p)
    if n < 3 or any(len(row) != n for row in p):
        raise ValueError("Supply a square finishing matrix of order at least three")
    p = [[F(x) for x in row] for row in p]
    if any(row[i] or min(row) < 0 or sum(row) != 1 for i, row in enumerate(p)):
        raise ValueError("Expected a zero diagonal, nonnegative entries and unit row sums")
    maximum = [max(col) for col in zip(*p)]
    b = [i for i in range(n) if maximum[i]]
    cuts = [i for i in range(n) if not maximum[i]]
    if len(b) < 2:
        raise ValueError("Expected at least two noncut vertices")
    if one_inverse or not cuts:
        inv, a = score_rows(p, b)
    if not cuts:
        candidate = inverse_candidate(p, a)
        if candidate is not None:
            return candidate, "inverse"
    if one_inverse:
        # This branch assumes independent cuts and well separated low-degree
        # vertices as specified in Section 11. Its hypotheses need not hold at
        # small orders, even if the edge list happens to be connected.
        edges = set()
        for c in cuts:
            for k, y in enumerate(b):
                if sum(p[c][x]*inv[i][k] for i, x in enumerate(b)) > 0:
                    edges.add(tuple(sorted((c, y))))
        for x, y in combinations(b, 2):
            if maximum[x]*n <= 1:
                take = y in a[x]
            elif maximum[y]*n <= 1:
                take = x in a[y]
            else:
                take = False
            if take:
                edges.add((x, y))
        return edges, "selected"
    data = recover(p)
    b, known, complete = data
    if complete is not None:
        return complete, "cuts"
    # Only independent cuts are needed by the second branch. Unsupported
    # cases have an explicit branch label and a null edge list.
    if any(i not in b and j not in b for i, j in known):
        return None, "outside"
    try:
        return linear_candidate(p, data)[0], "linear"
    except Infeasible:
        return None, "outside"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--demo", action="store_true")
    parser.add_argument("--one-inverse", action="store_true",
                        help="Use the rule in Section 11 in place of the LP fallback.")
    args = parser.parse_args()
    if args.demo:
        a = [{1, 2, 3, 4}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}, {0}]
        p = finishing(a)
    else:
        p = json.load(sys.stdin, parse_float=F)
    edges, branch = reconstruct(p, one_inverse=args.one_inverse)
    print(json.dumps({"order": len(p), "branch": branch,
                      "edges": None if edges is None else sorted(edges)}))


if __name__ == "__main__":
    main()
