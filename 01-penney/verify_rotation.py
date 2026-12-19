#!/usr/bin/env python3
"""Exact finite certificates for the pointwise rotation advantage (Python 3.9+).
No data files or external modules are needed. Run without -O.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import comb, factorial as fac

TARGET = Q(1174, 11127)
ETA = Q(37, 40)


def st(seq):
    ranks = {x: i for i, x in enumerate(sorted(seq), start=1)}
    return tuple(ranks[x] for x in seq)


def rotation(a):
    return a[-1:] + a[:-1]


def overlap(u, v, d):
    """Formula (2). The gaps are numbered by the count of common values below."""
    left, right = u[d:], v[:-d]
    if st(left) != st(right):
        return 0
    alpha = Counter(sum(y < x for y in left) for x in u[:d])
    beta = Counter(sum(y < x for y in right) for x in v[-d:])
    result = 1
    for i in alpha:
        result *= comb(alpha[i] + beta[i], alpha[i])
    return result


def score(a):
    b, k = rotation(a), len(a)

    def X(v, d):
        return overlap(a, v, d) + overlap(b, v, d)

    D = X(a, 1) - X(b, 1)
    values = tuple(X(b, d) for d in range(2, k))
    E = Q(2 * (k + 1), fac(k))
    E += sum(Q(fac(k + 1) * val, fac(k + d))
             for d, val in enumerate(values, start=2))
    return D - E / ETA, a, D, values


def R(k, pair):
    x, y = pair
    return Q((k + 1) * (y - x), 2 * (x + y))


def layers(a, limit):
    """Formula (7). Keys are actual ranks, not just a relative pattern."""
    k, b = len(a), rotation(a)
    prev = {p[:-1]: (int(p == a), int(p == b))
            for p in permutations(range(1, k + 1))}
    for n in range(k + 1, limit + 1):
        new = {}
        for w in permutations(range(1, n + 1), k - 1):
            sa = sb = 0
            for x in range(1, n + 1):
                if x in w or st(w + (x,)) in (a, b):
                    continue
                tail = tuple(y - int(y > w[0]) for y in w[1:] + (x,))
                u, v = prev[tail]
                sa += u
                sb += v
            new[w] = (sa, sb)
        yield n, new
        prev = new


def small(k, limit):
    totals, states, equal = [], [], []
    for a in permutations(range(1, k + 1)):
        for n, layer in layers(a, limit):
            total = tuple(map(sum, zip(*layer.values())))
            assert sum(total) > 0
            value = R(k, total)
            totals.append(value)
            if value == TARGET:
                equal.append((a, n, total))
            if n == limit:
                states += [R(k, t) for t in layer.values() if sum(t)]
    assert min(totals) >= TARGET and min(states) > TARGET
    print(f"k={k}, L={limit}: min aggregate R={min(totals)}, "
          f"min nonzero terminal-state R={min(states)}")
    return min(totals), min(states), equal


def analytic_bounds():
    regular = Q(1,10) + Q(3,7) + Q(20,56)*(1 + Q(3,2)*Q(4,5))
    special = Q(14,720) + Q(2,8) + Q(2,72) + Q(3,2)*Q(70,720)*Q(11,7)
    k5 = max(Q(1,10) + Q(x,7) + Q(y,56) + Q(z,504)
             for x,y,z in [(1,1,71),(2,2,51)])
    assert 2 - regular/ETA == Q(150,259)
    assert 1 - special/ETA == Q(287,666)
    assert 1 - k5/ETA == Q(338,777)
    assert min(2-regular/ETA, 1-special/ETA, 1-k5/ETA) > Q(43,100) > 4*TARGET
    assert 1 - Q(9*4,4*fac(5)) == ETA and 2/ETA <= Q(9,4)
    for k in range(5,102):
        a = tuple(range(2,k+1)) + (1,)
        b = rotation(a)
        assert all(overlap(a,b,d)+overlap(b,b,d)==1 for d in [2,3])
        if k % 2:
            t = k//2
            a = tuple(j//2+1 if j%2==0 else t+2+j//2 for j in range(k))
            b = rotation(a)
            assert overlap(a,b,1)==1 and overlap(b,a,1)==2
            assert overlap(b,b,2)==overlap(a,b,3)==2
            assert overlap(a,b,2)==overlap(b,b,3)==0
    print("k>=5: rational lower bounds for J =", Q(150,259), Q(287,666), Q(338,777))
    print("Additional structural-family checks k=5..101 passed.")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the verification checks are active.")
    exceptional = [((1, 3, 2), 9, (5270, 5857)), ((3, 1, 2), 9, (5270, 5857))]
    assert small(3, 14) == (TARGET, Q(33338, 314809), exceptional)
    assert small(4, 11) == (Q(10, 33), Q(55, 254), [])
    print("Equality cases (A, n, (a_n,b_n)):", exceptional)
    certificates = {
        5: (Q(338, 777), (1, 4, 2, 5, 3), 1, (2, 2, 51)),
        6: (Q(88, 111), (2, 3, 4, 5, 6, 1), 1, (1, 1, 1, 253)),
        7: (Q(721817, 999999), (1, 5, 2, 6, 3, 7, 4), 1, (2, 2, 6, 6, 484)),
    }
    for k, expected in certificates.items():
        case = min(score(a) for a in permutations(range(1, k + 1)))
        assert case == expected and case[0] > Q(43, 100)
        print(f"k={k}: {fac(k)} permutations, min J={case[0]}, "
              f"A={case[1]}, D={case[2]}, X={case[3]}")
    analytic_bounds()
    print("PASS: exact certificates and rational endpoint inequalities.")


if __name__ == "__main__":
    main()
