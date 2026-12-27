"""Regression examples for unit-relation.md and group-overlap.md.

Run with check_two_weights.py and check_unit_relation.py alongside this file.
All masses and moments are rational. Only logarithms, signed square roots
and their comparisons use 70-digit Decimal arithmetic. The examples have
no role in the certificates.
"""

from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, prod

from check_two_weights import cost, dec
from check_unit_relation import shape

tolerance = Decimal("1e-53")


def families(k):
    # Each primitive direction has a step of magnitude one. Move one such
    # coordinate to the end and choose the sign so that its step is -1.
    kinds = [(-2, 2), (-1, 1), (-1, 2), (1, 1), (1, 2), (2, 2)]
    seen = set()
    for head in combinations_with_replacement(kinds, k-1):
        if head[-1][0] < 1:
            continue
        for n in (1, 2):
            data = head+((-1, n),)
            key = min(tuple(sorted(data)), tuple(sorted((-a, b) for a, b in data)))
            if key not in seen:
                seen.add(key)
                yield tuple(zip(*data))


def fibres(steps, sizes, p):
    # The largest power of eight has positive coefficient. Any admissible
    # difference v gives a zero combination of the powers with coefficients
    # v_i + steps_i*v_last of magnitude at most six. All must vanish.
    weights = tuple(8**j for j in range(len(sizes)-1))
    weights += (sum(x*y for x, y in zip(steps, weights)),)
    assert min(weights) > 0 and sum(x*y for x, y in zip(steps, weights)) == 0
    groups = defaultdict(list)
    q, lam, total = 1-p, p*(1-p), sum(sizes)
    for x in product(*(range(n+1) for n in sizes)):
        s = sum(v*z for v, z in zip(weights, x))
        mass = prod(comb(n, t)*p**t*q**(n-t) for n, t in zip(sizes, x))
        score = (sum(x)-total*p)/lam
        prime = mass*score
        second = mass*(score**2-sum(x)/p**2-(total-sum(x))/q**2)
        groups[s].append((x, mass, prime, second))
    return groups.values()


def one_fibre(rows, steps, sizes, p, unit):
    lam = p*(1-p)
    mass = sum(y for x, y, d, e in rows)
    prime = sum(d for x, y, d, e in rows)
    second = sum(e for x, y, d, e in rows)
    direct = dec(lam*prime**2/mass)+dec(lam*second)*dec(mass).ln()
    assert unit or len(rows) <= 2
    base = rows[0][0]
    for x, y, d, e in rows:
        assert all(v-u == (base[-1]-x[-1])*step
                   for v, u, step in zip(x, base, steps))
    r = [sum(y*x[i] for x, y, d, e in rows)/(n*mass)
         for i, n in enumerate(sizes)]
    var = [sum(y*(x[i]-r[i]*n)**2 for x, y, d, e in rows)/mass
           for i, n in enumerate(sizes)]
    M = var[-1]
    assert all(M*t*t == v for v, t in zip(var, steps))
    X = [v/(n*lam) for n, v in zip(sizes, var)]
    trace = sum(n*(h-p)**2/lam for h, n in zip(r, sizes))
    total = Decimal(0)
    for i, ni in enumerate(sizes):
        for j in range(i+1):
            nj = sizes[j]
            if i == j and ni == 1:
                continue
            count = ni*(nj-(i == j))
            joint = sum(x[i]*(x[j]-(i == j))*y for x, y, d, e in rows)/(count*mass)
            cov = joint-r[i]*r[j]
            if i == j:
                assert cov <= (0 if abs(steps[i]) == 1 else M)
            else:
                assert count*cov == steps[i]*steps[j]*M
            if cov == 0:
                continue
            C = cost(p, r[i], r[j], cov)
            if cov < 0:
                small = min(r[i]*(1-r[j]), (1-r[i])*r[j])
                assert C <= dec(-cov)*dec(1-cov/(2*small)).ln()+tolerance
                if not unit and i != j:
                    assert small >= -cov*M
            else:
                assert C <= dec(2*cov)+tolerance
            total += (1+(i != j))*count*C
            if i == j and abs(steps[i]) == 1:
                assert C <= tolerance
            if i != j and unit:
                Q = (dec((ni*(r[i]-p)**2+nj*(r[j]-p)**2)/lam)
                     -dec(F(4, 3)*(r[i]-p)*(r[j]-p)/lam)*Decimal(count).sqrt())
                if steps[i] == steps[j]:
                    upper = dec((X[i]+X[j])/4)+21*Q/500
                else:
                    upper = 11*Q/500
                assert count*C <= upper+tolerance
    return mass*M, direct, mass*trace, dec(mass)*total


def verify(steps, sizes, p):
    k = len(sizes)
    c = sum(abs(x) == 2 for x in steps)
    a, b = sum(max(x, 0) for x in steps), -sum(min(x, 0) for x in steps)
    length = k+c
    assert length == a+b and min(a, b) >= 1
    groups = fibres(steps, sizes, p)
    results = [one_fibre(rows, steps, sizes, p, c == 0) for rows in groups]
    expected_M, direct, trace, pair_cost = map(sum, zip(*results))
    assert abs(dec(trace)-pair_cost-direct) < tolerance and trace >= k-1
    if c == 0:
        assert direct >= dec(shape(max(a, b), min(a, b)))-tolerance
    else:
        V = F(1, 2)/F(14142, 10000)**(k+3*c)
        if k == 2:
            lam = p*(1-p)
            exact = lam**2 if sum(sizes) == 3 else 2*lam**2*(1+2*lam)/(2+lam)
            assert expected_M == exact
            V = F(1, 12)
        assert expected_M <= V
        upper = dec(2*(length**2-length-2*a*b)*V)+dec(2*a*b*V)*dec(1+1/(2*V)).ln()
        assert pair_cost <= upper+tolerance and upper < k-1
    return len(results)


def main():
    tests = points = 0
    for k in range(2, 5):
        cases = list(families(k))
        for steps, sizes in cases:
            for p in (F(1, 29), F(1, 4), F(1, 2), F(4, 5)):
                points += verify(steps, sizes, p)
                tests += 1
        print(f"k={k}: {len(cases)} signed step and multiplicity patterns.")
    assert (tests, points) == (284, 10408)
    print(f"Curvature and pair bounds passed for {tests} examples and {points} fibres.")


if __name__ == "__main__":
    main()
