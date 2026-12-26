#!/usr/bin/env python3
"""Integer certificate for collision probabilities on spiders. See note.md."""
from fractions import Fraction
from math import comb

M = 10**50           # fixed-point units per unit of probability
H = 8                # time mesh
E = 10**24           # relative quadrature error at most 1/E
D = 1800             # retained remaining lengths
WINDOW = 2000        # time range around arm lengths
RADIUS = 2000        # Poisson indices on either side of the mode


def ceildiv(a, b):
    return -(-a // b)


def poisson(t):
    """Return lo, the floored relative Poisson weights, and an upper normalizer."""
    a = RADIUS
    lo, hi = t - a, t + a
    if lo <= 0:
        raise ValueError("invalid window")
    w = [0] * (2*a+1)
    w[a] = M
    for i in range(1, a+1):
        w[a-i] = w[a-i+1] * (t-i+1) // t
        w[a+i] = w[a+i-1] * t // (t+i)
    norm = sum(w) + a*(a+1)
    norm += ceildiv((w[0]+a)*lo, t-lo)
    norm += ceildiv((w[-1]+a)*t, hi+1-t)
    return lo, w, norm


def remaining(lengths, multiplicities):
    n = sum(c*m for c, m in zip(lengths, multiplicities))
    r = sum(multiplicities)
    if not (r >= 3 and min(lengths) >= D and all(m > 0 for m in multiplicities)):
        raise ValueError("outside the certificate range")
    if 4 * E * (r*H)**40 > comb((n-D)//2, 20) * 6**40:
        raise ValueError("mesh too coarse")
    sums = [[0] * (D+1) for _ in lengths]
    for t in range(H*ceildiv(min(lengths)-WINDOW, H), max(lengths)+WINDOW+1, H):
        lo, w, norm = poisson(t)
        # Lower bounds for the rate-one gamma CDF and PDF, scaled by M.
        cdf = [M*sum(w[max(0, c-lo):]) // norm for c in lengths]
        pdf = [M*w[c-1-lo] // norm if 0 <= c-1-lo < len(w) else 0 for c in lengths]
        for i, c in enumerate(lengths):
            # Density of the maximum completion time of the other arms.
            coef = 0
            for j, m in enumerate(multiplicities):
                other = m - (j == i)
                if other == 0:
                    continue
                term = other * pdf[j]
                for k, count in enumerate(multiplicities):
                    term *= cdf[k] ** (count - (k == i) - (k == j))
                coef += term
            coef = coef * multiplicities[i] // M**(r-2)
            for d in range(max(1, c-lo-len(w)+1), min(c-lo, D)+1):
                sums[i][d] += coef * w[c-d-lo] // norm
    return [[v*H*E // (E+1) for v in row] for row in sums]


def depths(row):
    # Horner evaluation at (1+z)/2 with all coefficients rounded down.
    p = [row[-1]]
    for v in reversed(row[:-1]):
        p = [v + p[0]//2] + [(a+b)//2 for a, b in zip(p, p[1:])] + [p[-1]//2]
    return p


def collision(groups):
    lengths, multiplicities = zip(*groups)
    n = sum(m*c for c, m in groups)
    ps = list(map(depths, remaining(lengths, multiplicities)))
    deficit = M - sum(map(sum, ps))
    if deficit < 0:
        raise ArithmeticError("negative missing mass")
    hub = sum(row[0] for row in ps)
    lower = hub**2 + sum(Fraction(sum(x*x for x in row[1:]), m)
                         for row, m in zip(ps, multiplicities))
    largest = max([hub] + [Fraction(max(row[1:]), m)
                            for row, m in zip(ps, multiplicities)])
    upper = lower + 2*largest*deficit + deficit**2
    path_lo = path_hi = M
    for j in range(1, n+1):
        path_lo = path_lo*(2*j-1) // (2*j)
        path_hi = ceildiv(path_hi*(2*j-1), 2*j)
    return (Fraction(deficit, M), lower / M**2, upper / M**2,
            Fraction(path_lo, M), Fraction(path_hi, M))


def check(groups, expect):
    delta, lo, hi, path_lo, path_hi = collision(groups)
    unit = 10**21
    print(f"arms (length, multiplicity) = {groups}, edges = {sum(c*m for c,m in groups)}")
    print("missing mass, units 1e-50:", delta*M)
    print("spider interval, units 1e-21:", int(unit*lo), ceildiv(unit*hi, 1))
    print("path interval, units 1e-21:  ", int(unit*path_lo), ceildiv(unit*path_hi, 1))
    if expect and not hi < path_lo:
        raise ArithmeticError("failed to certify reversal")
    if not expect and not lo > path_hi:
        raise ArithmeticError("failed to certify non-reversal")
    print("PASS:", "spider < path" if expect else "spider > path")


if __name__ == "__main__":
    check([(17363, 16)], True)
    check([(17362, 16)], False)
    for j in range(1, 16):
        check([(17362, 16-j), (17363, j)], False)
