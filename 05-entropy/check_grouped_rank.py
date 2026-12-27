"""Finite tests for the relation ranks and curvature, with integer arithmetic.

Compute the rank of differences of individual bit strings independently of
the rank on group counts. Check masses by two exact enumerations. Bound
the curvature from the derivatives of the mass polynomials, without the
posterior identity. A grid test is not a proof for all p or all weights.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, prod

SCALE = 1 << 64
TERMS = 20


def rank(rows, n):
    """Eliminate over Q without division. Weights give one known null vector."""
    pivots = {}
    for row in rows:
        for i in range(n):
            a = row[i]
            if not a:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            r = pivots[i]
            row = tuple(x*r[i]-a*y for x, y in zip(row, r))
        if len(pivots) == n-1:
            break
    return len(pivots)


def count_data(w, ns):
    masses = defaultdict(Counter)
    labels = defaultdict(list)
    for x in product(*(range(n+1) for n in ns)):
        y = sum(a*j for a, j in zip(w, x))
        masses[y][sum(x)] += prod(comb(n, j) for n, j in zip(ns, x))
        labels[y].append(x)
    diffs = {tuple(i-j for i, j in zip(x, z))
             for xs in labels.values() for x in xs for z in xs}
    feasible = {d for d in product(*(range(-n, n+1) for n in ns))
                if sum(a*j for a, j in zip(w, d)) == 0}
    assert diffs == feasible
    return masses, rank(sorted(diffs), len(w))


def bit_data(w, ns):
    weights = [a for a, n in zip(w, ns) for _ in range(n)]
    masses = defaultdict(Counter)
    base = {}
    for x in product((0, 1), repeat=len(weights)):
        y = sum(a*j for a, j in zip(weights, x))
        masses[y][sum(x)] += 1
        base.setdefault(y, x)

    def rows():
        for x in product((0, 1), repeat=len(weights)):
            y = sum(a*j for a, j in zip(weights, x))
            yield tuple(i-j for i, j in zip(x, base[y]))

    return masses, rank(rows(), len(weights))


def partial(a, b):
    """Lower bound for SCALE * 2 atanh(a/b), with error below 141.

    Floor the input and each multiplication to the SCALE grid. A power
    has error <3 grid units by induction (next error <= 3/9+2/3+1).
    Each of 20 summands therefore loses <7 units. The tail costs <1.
    """
    assert 0 <= 3*a <= b
    t = SCALE*a//b
    power = t
    out = 0
    for j in range(TERMS):
        out += (2*power)//(2*j+1)
        power = power*t*t//(SCALE*SCALE)
    return out


assert 2*SCALE*9 < 8*(2*TERMS+1)*3**(2*TERMS+1)
LOG_TWO = partial(1, 3)


@lru_cache(maxsize=32768)
def log_bounds(a):
    assert a > 0
    k = a.bit_length()-1
    b = 1 << k
    lo = k*LOG_TWO + partial(a-b, a+b)
    return lo, lo + (k+1)*(7*TERMS+1)


def curvature(masses, n, u, v):
    """Enclose -p(1-p)H'' at p=u/v using integer derivatives.

    Put b=u(v-u), D=v^n and g the probability of one sum. Compute
    A=Dg, B=(bD/v)g' and C=(b^2 D/v^2)g''. Then sum B^2/A+C log(A)
    over the support and divide by bD. The log(D) terms cancel.
    """
    assert 0 < u < v
    b, D = u*(v-u), v**n
    mass = [u**j*(v-u)**(n-j) for j in range(n+1)]
    score = [v*j-n*u for j in range(n+1)]
    square = [x*x-j*(v-u)**2-(n-j)*u*u for j, x in enumerate(score)]
    prob = prime = second = 0
    lo = hi = 0
    for coeff in masses.values():
        A = B = C = 0
        for j, mult in coeff.items():
            term = mult*mass[j]
            A += term
            B += term*score[j]
            C += term*square[j]
        prob += A
        prime += B
        second += C
        x, y = log_bounds(A)
        if C < 0:
            x, y = y, x
        val = SCALE*B*B//A
        lo += val+C*x
        hi += val+1+C*y
    assert (prob, prime, second) == (D, 0, 0)
    assert 0 < (hi-lo)*10**8 < b*D*SCALE
    return lo, hi, b*D*SCALE


def tests():
    for w in ((1, 2), (2, 3), (3, 7), (5, 17)):
        for ns in product(range(1, 7), repeat=len(w)):
            yield w, ns
    for w in ((1, 2, 3), (2, 3, 5), (1, 5, 6), (1, 2, 23, 107),
              (3, 7, 11, 17), (1, 2, 3, 4, 7)):
        for ns in product(range(1, 4), repeat=len(w)):
            yield w, ns


def main():
    grid = ((1, 1024), (1, 17), (1, 4), (9, 20), (1, 2), (13, 17), (1023, 1024))
    counts = Counter()
    words = fibres = checked = bounded = 0
    for w, ns in tests():
        n = sum(ns)
        grouped, r = count_data(w, ns)
        individual, full = bit_data(w, ns)
        assert individual == grouped
        assert full == n-len(w)+r
        counts[r] += 1
        words += 2**n
        fibres += len(grouped)
        for u, v in grid:
            lo, hi, den = curvature(individual, n, u, v)
            checked += 1
            assert lo > 0
            if r <= 1:
                assert 50*lo >= den
                bounded += 1
    print("Grouped ranks and number of boxes", sorted(counts.items()))
    print("Boxes", sum(counts.values()), "bit strings", words, "output fibres", fibres)
    print("Exact rank and mass comparisons passed.")
    print("Positive curvature enclosures of width below 1e-8", checked)
    print("Of these, rank at most one and lower endpoint at least 1/50", bounded)


if __name__ == "__main__":
    main()
