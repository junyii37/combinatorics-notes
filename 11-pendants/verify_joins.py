"""Exact checks for uniform pendant attachments. Standard library only."""
from math import comb
from fractions import Fraction


def exact(s, t, d, z, e, k):
    # G = s K_1 joined to the disjoint union of t K_d and z K_e.
    n = s + t*d + z*e
    assert t+z < s//2 and s % 2 == 0
    current = 1
    prev = 0
    # Coefficients of (1+d*x)^t (1+e*x)^z via the logarithmic derivative.
    side = [1]
    for j in range(t+z):
        nxt, rem = divmod((t*d+z*e-(d+e)*j)*current
                          + d*e*(t+z-j+1)*prev, j+1)
        assert rem == 0
        prev, current = current, nxt
        side.append(current)
    assert side[-1] == d**t * e**z
    assert sum(side) == (1+d)**t * (1+e)**z
    base = 1
    prev = 1
    for j in range(1, t+z+2):
        base = base*(s-j+1)//j
        value = base + (side[j] if j < len(side) else 0)
        assert value > prev
        prev = value
    # Beyond t+z only the binomial coefficients from s K_1 remain.
    print(f"Input strictly unimodal, n={n}, transformed vertices={4*n}, k={k}")
    total = left = right = 0
    empty = comb(3*n, k)
    for r in (s, t+z):
        term = empty
        for j in range(r+1):
            h, v = 3*(n-j), k-j
            assert 0 < v < h
            weight = term if r == s else side[j]*term
            if r == s or j > 0:
                total += weight
                below, r1 = divmod(weight*v, h-v+1)
                above, r2 = divmod(weight*(h-v), v+1)
                assert r1 == r2 == 0
                left += below
                right += above
            if j < r:
                mul, den = (s-j, j+1) if r == s else (1, 1)
                term, rem = divmod(term*mul*v*(h-v)*(h-v-1), den*h*(h-1)*(h-2))
                assert rem == 0
    assert left > total < right
    assert (10**12*(left-total)//total, 10**12*(right-total)//total) == (26019, 2403)
    print("Scaled increases (left, right), floor of 10^12 times relative increase:",
          (10**12*(left-total)//total, 10**12*(right-total)//total))


def family(a, b):
    u = (a+1)**b
    m = 32816*u
    if (2*m+1) % (u+1) == 0:
        m += 112*u
    assert (2*m+1) % (u+1) != 0 and m % (112*u) == 0
    n = 5*u*m
    p = Fraction(a, a+1)
    delta = b*p - 1
    radius = m*delta/16
    mean1 = b*n*p - m*delta
    mean2 = b*n*p - 3*m*delta/4
    assert mean2-mean1 == 4*radius
    assert all(v.denominator == 1 for v in (mean1, mean2, radius))
    assert 0 <= mean1-radius < mean2+radius <= b*n
    bound = Fraction(b*n, 4) + m*delta**2/2
    assert bound*8 <= radius**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep assertions enabled.")
    assert 2*1401*746496**100 < 823543**100
    assert 1415*746496 < 1401*823543
    exact(14826, 930, 28, 223, 30, 70694)
    for a in range(1, 21):
        for b in range(3, 31):
            family(a, b)
    print("Window and concentration checks passed for 1 <= a <= 20, 3 <= b <= 30.")
