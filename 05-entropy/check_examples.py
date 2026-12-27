"""Independent small tests of the formulas and a numerical search.

Use python3 -ESB check_examples.py. Cumulative probabilities and
derivative numerators are integers, logarithms and powers of two are
floating point. The script is separate from the rational certificate.
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import comb, fsum, gcd, log, prod

DEN = 1000
GRID = (10, 100, 150, 250, 350, 375, 400, 425, 440, 455,
        470, 475, 485, 490, 500)


def fibres(ns, signature):
    cells = defaultdict(list)
    for x in product(*(range(n+1) for n in ns)):
        coeff = prod(comb(n, i) for n, i in zip(ns, x))
        cells[signature(x)].append((x, sum(x), coeff))
    return list(cells.values())


def rank(cells, stop=10**6):
    """Eliminate integral differences of counts inside each fibre."""
    pivots = {}
    for group in cells:
        base = group[0][0]
        for x, _, _ in group[1:]:
            d = [u-v for u, v in zip(x, base)]
            for j, _ in enumerate(d):
                if d[j] == 0:
                    continue
                if j not in pivots:
                    pivots[j] = d
                    if len(pivots) >= stop:
                        return stop
                    break
                v = pivots[j]
                d = [u*v[j]-w*d[j] for u, w in zip(d, v)]
    return len(pivots)


def aggregate(cells):
    result = []
    for group in cells:
        coeff = Counter()
        for _, degree, c in group:
            coeff[degree] += c
        result.append(list(coeff.items()))
    return result


def score_table(n, a):
    """Return unnormalized masses and two derivative numerators."""
    table = []
    for m in range(n+1):
        h = DEN*m-n*a
        c = a**m*(DEN-a)**(n-m)
        d = h*h-(DEN-2*a)*h-n*a*(DEN-a)
        table.append((c, c*h, c*d))
    return table


def curvature(groups, n, a, table):
    """Direct differentiation of the entropy of the grouped masses."""
    norm = DEN**n
    total0 = total1 = total2 = 0
    terms = []
    for group in groups:
        s = h = d = 0
        for m, c in group:
            x, y, z = table[m]
            s += x*c
            h += y*c
            d += z*c
        total0 += s
        total1 += h
        total2 += d
        terms.append(h*h/s+d*log(s/norm))
    if (total0, total1, total2) != (norm, 0, 0):
        raise ArithmeticError("invalid distribution or score")
    return fsum(terms)/(norm*a*(DEN-a))


def divergence(x, y):
    if not x:
        return y
    return x*log(x/y)-x+y


def conditional_test(cells, ns, a, table):
    """Compare (2) directly and test the exponential moment (18)."""
    p, q = a/DEN, (DEN-a)/DEN
    norm = DEN**sum(ns)
    curv, moment = [], []
    for group in cells:
        atoms = [(x, c*table[m][0]) for x, m, c in group]
        t = sum(mass for _, mass in atoms)
        ones = [sum(mass*x[i] for x, mass in atoms) for i in range(len(ns))]
        cost = 0
        for i, n in enumerate(ns):
            u, u0 = ones[i]/(n*t), (n*t-ones[i])/(n*t)
            cost += n*(u-p)**2/(p*q)
            for j, l in enumerate(ns):
                count = n*(l-int(i == j))
                if not count:
                    continue
                v, v0 = ones[j]/(l*t), (l*t-ones[j])/(l*t)
                both = sum(mass*x[i]*(x[j]-int(i == j)) for x, mass in atoms)
                first = ones[i]*(l-int(i == j))-both
                second = ones[j]*(n-int(i == j))-both
                den = count*t
                none = den-both-first-second
                cost -= count*(divergence(first/den, u*v0)
                               +divergence(second/den, u0*v)
                               -q/p*divergence(both/den, u*v)
                               -p/q*divergence(none/den, u0*v0))
        curv.append(cost*t/norm)
        for x, cx in atoms:
            for y, cy in atoms:
                R = sum((u-v)**2*(1/(u+v)+1/(2*n-u-v))
                        for u, v, n in zip(x, y, ns) if u != v)
                moment.append(cx*cy/(t*norm)*2**(R/4))
    return fsum(curv), fsum(moment)


def examples():
    # For a mixed sign vector v, a generic positive weight vector
    # orthogonal to v has precisely its rational multiples as relations.
    tests = [
        ((10, 15), (2, -3)),
        ((7, 9), (6, -7)),
        ((4, 6, 3), (2, -3, 0)),
        ((4, 4, 6), (1, 2, -3)),
        ((3, 4, 2, 3), (-1, -2, 1, 1)),
        ((2, 3, 2, 2, 3), (1, 2, -1, 1, 2)),
        ((1, 2, 2, 1, 1, 1), (-1, 2, 1, -1, 1, 1)),
        ((1, 1, 1, 1, 1, 1, 2), (-1, 1, 1, 1, 1, 1, 2)),
    ]
    cases = []
    for ns, v in tests:
        j = next(i for i, u in enumerate(v) if u)
        cells = fibres(ns, lambda x: tuple(v[j]*u-w*x[j] for u, w in zip(x, v)))
        if rank(cells) != 1:
            raise ArithmeticError("unexpected rank")
        cases.append((ns, cells))
    for ns, weights in [((3, 3, 2), (10, 100, 1000)),
                        ((3, 3, 4), (1, 2, 3)),
                        ((2, 3, 3, 1), (1, 3, 4, 5)),
                        ((2, 1, 1, 2, 1), (1, 2, 3, 4, 5))]:
        cells = fibres(ns, lambda x: sum(u*w for u, w in zip(x, weights)))
        cases.append((ns, cells))
    print("Example checks. Columns k, rank, min J, max E[2^(R/4)].")
    for ns, cells in cases:
        r, k, n = rank(cells), len(ns), sum(ns)
        vals, copies = [], []
        for a in GRID + (625, 990):
            table = score_table(n, a)
            direct = curvature(aggregate(cells), n, a, table)
            conditional, exponential = conditional_test(cells, ns, a, table)
            if abs(direct-conditional) > 1e-8 or exponential > 2**r+1e-10:
                raise ArithmeticError((ns, a, direct, conditional, exponential))
            lower = k if r == 0 else (0.021 if k < 5 else (k-1)/4-39/40)
            if r <= 1 and direct < lower-1e-8:
                raise ArithmeticError((ns, a, direct, lower))
            vals.append(direct)
            copies.append(exponential)
        print(k, r, "%.8f %.8f" % (min(vals), max(copies)))


def scan():
    print("Search on primitive weight lists in 1..8 with rank at least two.")
    print("p numerators", GRID, "over", DEN)
    total = 0
    for n in range(3, 10):
        tables = [(a, score_table(n, a)) for a in GRID]
        best = (float("inf"), (), 0)
        count = 0
        for weights in combinations_with_replacement(range(1, 9), n):
            if gcd(*weights) != 1 or len(set(weights)) < 3:
                continue
            groups = Counter(weights)
            ns, ws = tuple(groups.values()), tuple(groups)
            cells = fibres(ns, lambda x: sum(u*w for u, w in zip(x, ws)))
            if rank(cells, stop=2) < 2:
                continue
            count += 1
            poly = aggregate(cells)
            for a, table in tables:
                J = curvature(poly, n, a, table)
                if J < best[0]:
                    best = (J, weights, a)
                if J < 0:
                    raise ArithmeticError(("possible counterexample", J, weights, a))
        total += count
        if count:
            print(n, count, "lists, min J %.8f" % best[0], "at", best[1], best[2]/DEN)
        else:
            print(n, 0, "lists")
    print("Total lists", total, "parameter evaluations", total*len(GRID))
    print("No negative value on this finite numerical grid.")


if __name__ == "__main__":
    examples()
    scan()
