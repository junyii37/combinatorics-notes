"""Reference rule for fixed-recovery.md, Section 9. Python 3.10 or later.

Read a JSON square array of exact rational probabilities, with fractions
in strings, from standard input. Vertex numbers start at zero.
With a cut and a small cut set, retry by linear programming if the
one-inverse answer fails connectivity, flux or pair tests (exact.md).
Pass --no-retry for the unfiltered rule, or --lp-only for the LP branch.
This demonstration reuses exact simplex for small examples. The polynomial
bit-cost theorem uses a polynomial-time rational linear programming solver.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
import sys

from reconstruct_conditioned import certified
from reconstruct_exact import passes_pair_tests
from reconstruct_diverging import add, cut_data, one_inverse, pair, system, update


def optim_row(lp, chosen):
    """Minimize the sum of the selected edge weights, returning an optimizer."""
    lp.constant = F(0)
    lp.objective = {}
    for j in chosen:
        if j in lp.rows:
            rhs, row = lp.rows[j]
            lp.constant -= rhs
            update(lp.objective, row, 1)
        else:
            add(lp.objective, j, F(-1))
    minimum = -lp.optimize()
    values = {j: lp.rows[j][0] if j in lp.rows else F(0) for j in chosen}
    assert sum(values.values()) == minimum
    return values


def possible(n, forbidden):
    """All literals belonging to some satisfying assignment of a 2-CNF.

    Literal 2*i+a asserts choice a at i. Forbid (x,x) to disallow x
    and forbid (x,y) to disallow their joint occurrence.
    """
    reach = [1 << j for j in range(2*n)]
    for x,y in forbidden:
        reach[x] |= 1 << (y^1)
        reach[y] |= 1 << (x^1)
    for j, row in enumerate(reach):
        bit = 1 << j
        for i, r in enumerate(reach):
            if r & bit:
                reach[i] = r | row
    feasible = [not bool(row & (1 << (i^1))) for i, row in enumerate(reach)]
    if any(not feasible[i] and not feasible[i+1] for i in range(0,2*n,2)):
        return [False]*(2*n)
    return feasible


def incidence_data(p, B, C):
    """All cut incidences and the set of pairs with strictly positive k_ij."""
    _, hits, cuts = cut_data(p,B,C)
    fixed = {pair(c,i): int(pair(c,i) in cuts)
             for c in C for i in range(len(p)) if i != c}
    indirect = set()
    for i,j in combinations(range(len(B)),2):
        x,y = B[i],B[j]
        if any(hits[k][j] > 0 for k,c in enumerate(C) if pair(c,x) in cuts):
            indirect.add((x,y))
    return fixed, indirect


def candidates(p,B,C):
    """Run both LP stages. No pair is forced to zero by k_ij alone."""
    n = len(p)
    b = (n-1).bit_length()
    fixed, indirect = incidence_data(p,B,C)
    edges, lp = system(p, fixed, b)
    for j, e in enumerate(edges):
        lo = lp.extremum(j, -1)
        hi = lp.extremum(j)
        assert 0 <= lo <= hi <= 1
        yes = lo > F(1,100*b)
        no = hi < F(1,2)
        if yes and no:
            raise ValueError("Inconsistent thresholds")
        if yes or no:
            fixed[e] = int(yes)
    todo, lp = system(p, fixed, b)
    known = [[0]*n for _ in p]
    for (i,j), v in fixed.items():
        known[i][j] = known[j][i] = v
    rows = [[row.copy(), row.copy()] for row in known]
    incident = [{} for _ in p]
    for j, e in enumerate(todo):
        x,y = e
        t = int(e not in indirect and lp.extremum(j) > F(3,4))
        rows[x][0][y] = rows[y][0][x] = t
        incident[x][j] = y
        incident[y][j] = x
    for i, lookup in enumerate(incident):
        for j, value in optim_row(lp, lookup).items():
            rows[i][1][lookup[j]] = int(value > F(1,2))
    return rows, fixed


def clauses(p, rows, fixed):
    """List all incompatible choices, including unary restrictions."""
    n = len(p)
    b = (n-1).bit_length()
    flux = []
    for i, options in enumerate(rows):
        for a, row in enumerate(options):
            m = 2*i+a
            if (row[i] or not 1 <= sum(row) <= 20*b
               or any(fixed.get(pair(i,j),x) != x for j,x in enumerate(row))):
                yield m,m
            z = [sum((p[i][j]-p[k][j])*v for k,v in enumerate(row) if v)
                 for j in range(n)]
            if any(t < 0 for j,t in enumerate(z) if i != j):
                yield m,m
            flux.append(z)
    for i,j in combinations(range(n),2):
        for a,r in enumerate(rows[i]):
            for c,s in enumerate(rows[j]):
                x,y = 2*i+a,2*j+c
                if r[j] != s[i] or flux[x][j] != flux[y][i]:
                    yield x,y


def choose(p, rows, fixed):
    """Take each least feasible degree, then check consistency."""
    n = len(p)
    bad = list(clauses(p, rows, fixed))
    valid = possible(n, bad)
    chosen = set()
    for i, options in enumerate(rows):
        choices = [(sum(row), 2*i+a) for a, row in enumerate(options)
                   if valid[2*i+a]]
        if not choices:
            raise ValueError("No feasible selection")
        chosen.add(min(choices)[1])
    if any(x in chosen and y in chosen for x,y in bad):
        raise ValueError("Inconsistent row minima")
    out = {(x//2,j) for x in chosen
           for j,y in enumerate(rows[x//2][x%2]) if y and x//2 < j}
    return out, valid


def passes_flux_test(p, edges):
    """Necessary for equality of finishing matrices. Passing is not sufficient."""
    if edges is None:
        return False
    adjacency = [set() for _ in p]
    for i, j in edges:
        adjacency[i].add(j)
        adjacency[j].add(i)
    return certified(p, adjacency) and passes_pair_tests(p, adjacency)


def reconstruct(p, lp_only=False, *, retry=True):
    p = [[F(x) for x in row] for row in p]
    n = len(p)
    if n < 3 or any(len(row)!=n or row[i] or min(row)<0 or sum(row)!=1
                    for i,row in enumerate(p)):
        raise ValueError("Expected a square stochastic matrix with zero diagonal")
    B = [j for j,col in enumerate(zip(*p)) if any(col)]
    C = sorted(set(range(n))-set(B))
    use_inverse = not lp_only and len(C)**8 < n
    if use_inverse:
        out, branch = one_inverse(p)
        if not C or not retry or passes_flux_test(p, out):
            return out, branch
    if not C:
        return None, "undefined"
    try:
        rows, fixed = candidates(p, B, C)
        out, _ = choose(p, rows, fixed)
        return out, "retry LP+2SAT" if use_inverse else "LP+2SAT"
    except (ValueError, ZeroDivisionError):
        return None, "undefined"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--lp-only", action="store_true",
                      help="Skip the small-cut rule. Requires a cut vertex.")
    mode.add_argument("--no-retry", action="store_true",
                      help="Keep the original one-inverse guess even if it fails the test.")
    args = parser.parse_args()
    p = json.load(sys.stdin, parse_float=F)
    edges, branch = reconstruct(p, lp_only=args.lp_only, retry=not args.no_retry)
    print(json.dumps({"order":len(p), "branch":branch,
                      "edges":None if edges is None else sorted(edges)}))
