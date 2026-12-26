"""Exact checks for uniform pendant attachments. Standard library only."""
from math import comb
from fractions import Fraction
from itertools import combinations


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
    # The example in Section 6 has a strictly unimodal but non-log-concave input.
    triple = [comb(s, j) + side[j] for j in (1086, 1087, 1088)]
    ratio = 10**8 * triple[0] * triple[2] // triple[1]**2
    assert ratio == 104505775
    print(f"Input peak at {s//2}, scaled adjacent-product ratio at 1087: {ratio}")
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


def check_orders():
    """Test the rounding and the two signs of delta in Theorem 7."""
    polynomials = set()
    for p in range(1, 6):
        edges = [(1 << i) | (1 << j) for i, j in combinations(range(p), 2)]
        for mask in range(1 << len(edges)):
            graph = [e for i, e in enumerate(edges) if mask >> i & 1]
            sizes = [s.bit_count() for s in range(1 << p)
                     if all(s & edge != edge for edge in graph)]
            polynomials.add(tuple(sizes.count(i) for i in range(max(sizes) + 1)))

    orders = skipped = 0
    signs = set()
    for f in sorted(polynomials):
        q = sum(f)
        mu = Fraction(sum(i * v for i, v in enumerate(f)), q)
        variance = Fraction(sum(i*i*v for i, v in enumerate(f)), q) - mu**2
        delta = mu - 1
        assert (delta == 0) == (len(f) == 3 and f[2] == 1)
        if delta == 0:
            continue
        signs.add(delta > 0)
        bound = 10240 * q * variance / delta**2 + 1024
        minimum = 5*q * (bound + 448*q)
        step = 112*q
        first = -(-minimum // 1)
        # Sample both sides of the rounding boundaries for a full period.
        stride = 5*q * step
        candidates = {first, first+1}
        for i in range(q+2):
            boundary = (first // stride + i + 1) * stride
            candidates.update((boundary-1, boundary))
        for n in sorted(candidates):
            m = n // stride * step
            if (2*m+1) % (q+1) == 0:
                m -= step
                skipped += 1
            s = n - 5*q*m
            assert (2*m+1) % (q+1) and m >= bound + 224*q
            assert 0 <= s < 1120*q*q < 5*q*m
            radius = m*abs(delta)/16
            assert radius.denominator == 1 and radius > 0
            assert 8 * (n*variance + delta**2*m/2) <= radius**2
            orders += 1
    assert skipped and signs == {True, False}
    print(f"Prescribed orders: {len(polynomials)} attachment polynomials, "
          f"{orders} order checks, {skipped} uses of the preceding multiple.")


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
    check_orders()
