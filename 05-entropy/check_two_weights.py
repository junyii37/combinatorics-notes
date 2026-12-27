"""Independent checks of the curvature identities, using only Python's standard library.

The certificates are verify_two_weights_exact.cpp and verify_two_weights.cpp.
These regression checks use exact rational probabilities and Decimal logarithms.
"""

from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb

getcontext().prec = 70


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def cost(p, r, s, covariance):
    """Construct all four conditional cells from the moments."""
    q = 1 - p
    total = Decimal(0)
    for a, b in product(range(2), repeat=2):
        y = (r if a else 1-r) * (s if b else 1-s)
        x = y + (covariance if a == b else -covariance)
        assert 0 <= x <= 1 and (not x or y)
        term = dec(y-x) + (dec(x) * dec(x/y).ln() if x else Decimal(0))
        total -= dec((a-p)*(b-p)/(p*q)) * term
    return total


def curvature(weights, sizes, p):
    """Compute both sides of (1), grouping equal-weight bits as specified."""
    q = 1 - p
    lam = p*q
    n = sum(sizes)
    table = defaultdict(list)
    for counts in product(*(range(m+1) for m in sizes)):
        w = sum(a*i for a, i in zip(weights, counts))
        prob = F(1)
        for m, i in zip(sizes, counts):
            prob *= comb(m, i) * p**i * q**(m-i)
        ones = sum(counts)
        score = ones/p - (n-ones)/q
        prime = prob * score
        second = prob * (score**2 - ones/p**2 - (n-ones)/q**2)
        table[w].append((counts, prob, prime, second))

    direct = Decimal(0)
    posterior = Decimal(0)
    mean_trace = total_var = fourth = F(0)
    expected_Q = [F(0) for _ in sizes]
    for rows in table.values():
        mass = sum(row[1] for row in rows)
        prime = sum(row[2] for row in rows)
        second = sum(row[3] for row in rows)
        direct += dec(lam * prime**2 / mass) + dec(lam * second) * dec(mass).ln()

        def mean(fn):
            return sum(fn(t)*b for t, b, _, _ in rows) / mass

        r = [mean(lambda t: t[i])/m for i, m in enumerate(sizes)]
        X = [mean(lambda t: (t[i]-m*r[i])**2)/(m*lam)
             for i, m in enumerate(sizes)]
        trace = sum(m*(s-p)**2/lam for m, s in zip(sizes, r))
        mean_trace += mass*trace
        total_var += mass*sum(X)
        fourth += mass*sum(max(0, v-F(1, 2))**2 for v in X)
        posterior += dec(mass*trace)
        for i, m in enumerate(sizes):
            for j, b in enumerate(sizes):
                if i == j and m == 1:
                    continue
                multiplicity = m*(b-(i == j))
                joint = mean(lambda t: t[i]*(t[j]-(i == j))) / multiplicity
                cov = joint-r[i]*r[j]
                if i == j:
                    u = r[i]*(1-r[i])/lam
                    assert (m-1)*cov == lam*(X[i]-u)
                    A = (m-1)*(joint-2*p*r[i]+p*p)/lam
                    expected_Q[i] += mass*m*A*A/(m-1)
                elif len(sizes) == 2:
                    assert cov <= 0 and m*b*cov**2 == lam**2 * X[i]*X[j]
                posterior -= dec(mass*multiplicity)*cost(p, r[i], r[j], cov)
    assert abs(direct-posterior) < Decimal("1e-55")
    assert mean_trace + total_var == len(sizes)
    assert mean_trace >= 1
    assert all(x <= 2 for x in expected_Q)
    if len(sizes) == 2:
        assert fourth <= F(9, 4) + max(0, 1/lam-6)
        assert direct > Decimal("0.01")


def main():
    base = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(18))
    tail = F(18, 8*37*3**37)
    assert F.from_float(.69314718055994) < base
    assert base+tail < F.from_float(.69314718055995)
    print("Rational log(2) bounds verified.")
    parameters = [F(1, 8191), F(1, 1024), F(1, 10), F(2, 5), F(1, 2), F(6, 7)]
    cases = [
        ((1, 1), (1, 1)),
        ((1, 1), (6, 8)),
        ((1, 6), (6, 1)),
        ((1, 2), (9, 9)),
        ((2, 3), (13, 8)),
        ((5, 7), (18, 13)),
        ((1, 2, 3, 4, 7), (1, 1, 1, 1, 1)),
        ((1, 2, 3, 5, 8), (2, 1, 1, 1, 1)),
    ]
    for weights, sizes in cases:
        for p in parameters:
            curvature(weights, sizes, p)
    print(f"Direct curvature and conditional-moment checks passed for {len(cases)*len(parameters)} cases.")


if __name__ == "__main__":
    main()
