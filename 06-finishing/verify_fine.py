"""Rational tests of the integer comparison and clique construction."""
from fractions import Fraction as F
from math import isqrt
from verify_collision import formula


def objective(k, h):
    return F(2*k, 3)+F(1, 2)+(2*h-F(1, 6))/k


def minimizing_length(h):
    b2 = 3*h-F(1, 4)
    k = max(1, isqrt(b2.numerator//b2.denominator))
    if b2 > k*(k+1):
        k += 1
    assert k*(k-1) <= b2 <= k*(k+1)
    return k


def harmonic_bounds(bits):
    """Interval for H_n at n=2^bits, without iterating up to n."""
    m = 1 << 16
    n = 1 << bits
    assert n >= m
    scale = 10**26
    partial = F(sum(scale//j for j in range(1, m+1)), scale)
    # Truncate log 2 = 2 atanh(1/3). Use the geometric tail.
    k = 38
    log2 = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(k))
    log_error = F(9, 4*(2*k+1)*3**(2*k+1))
    # On [j,j+1], the trapezoid error for 1/x is in [0, 1/(6j^3)].
    # Summing the integral comparison for j >= m gives this upper bound.
    trap_error = F(1, 12*(m-1)**2)
    lo = partial+(bits-16)*log2-F(1, 2*m)+F(1, 2*n)
    hi = lo+F(m, scale)+(bits-16)*log_error+trap_error
    return lo, hi


def loss(m, l, q):
    """Use the ordinary row error q and the induced error at the hub."""
    r = (1+q*l*(m-1))/(1+l*(m-1))
    # Path starts j=0,...,l from the tip, including the hub at j=l.
    mass = (1-r)*F(l+1, 2)
    sq = (1-r)**2*F((l+1)*(2*l+1), 6*l)
    path = l+1-sq-(l+1-2*mass+sq)/(m-1)
    ordinary = (m-1)*(2*q-(1+F(1, m-2))*q*q)
    return path+ordinary


def construction_bounds(m, l, h_lo, h_hi):
    """Bound the exact formula (32) in collision.md."""
    # Subtract the last l+2 reciprocals from bounds on H_{m+l}.
    t_lo = (h_lo-F(l+2, m-1))/(1+l*m)
    t_hi = (h_hi-F(l+2, m+l))/(1+l*m)
    # 1+t <= product(1+beta/j) <= exp(t), hence t/(1+t) <= q <= t.
    q_lo, q_hi = t_lo/(1+t_lo), t_hi
    assert 0 <= q_lo <= q_hi <= F(1, 2)
    # For every path position except the tip, the y-column is at least
    # 1/m throughout the interval. Its loss is increasing in q.
    assert (1-q_hi)*(m-1)/(1+l*(m-1)) >= F(1, m)
    return loss(m, l, q_lo), loss(m, l, q_hi)



def small():
    checks = 0
    for m in range(3, 25):
        for l in range(1, 16):
            p = formula(m, l)
            d = m+l-sum(x*x for row in p for x in row)
            assert d == loss(m, l, 1-p[1][-1])
            checks += 1
    print("loss compared with all matrix entries", checks)
    chords = 0
    h = sum(F(1, k) for k in range(1, 101))
    for l in range(1, 100):
        for d in range(1, 101):
            r = F(1, d)
            a = l*(1-r)/(l+r)
            v = 1/(l+r)
            total = l+1-F(l*(l+1)*(2*l+1), 6)*v*v+2*h*v
            gap = (2*l+1)*r*(1-r)/(6*(l+r)**2)
            assert total == a*objective(l, h)+(1-a)*objective(l+1, h)+gap
            chords += 1
    print("quadratic chord identities", chords)
    h = F(0)
    for n in range(1, 1001):
        h += F(1, n)
        length = minimizing_length(h)
        assert objective(length, h) == min(objective(k, h) for k in range(1, n+5))
    print("integer minimizers checked against exhaustive length search", n)


def adjacent():
    """Find the orders at which adjacent integer costs change order."""
    scale = 10**24
    l = 2
    lower = 0
    for n in range(1, 2000001):
        prev_upper = lower+n-1
        lower += scale//n
        threshold = (4*l*(l+1)+1)*scale
        if 12*lower > threshold:
            if (n, l) == (5, 2):
                # H_4=25/12 is an exact tie between lengths 2 and 3.
                exact = sum(F(1, j) for j in range(1, 5))
                assert objective(2, exact) == objective(3, exact)
                prev_upper = exact*scale
                print("adjacent tie in the formula for lengths 2 and 3 at order 4")
            else:
                assert 12*prev_upper < threshold
            assert minimizing_length(F(lower, scale)) == l+1
            if n > 1:
                assert minimizing_length(F(prev_upper, scale)) == l
            if l >= 3:
                assert 0 < 12*lower-threshold <= 12*scale//n
            print("first order preferring", l+1, "over", l, "in the formula", n)
            l += 1
            if l == 7:
                return
    raise AssertionError("Missing adjacent transition")


def dec(x):
    a, b = divmod(round(x*10**8), 10**8)
    return f"{a}.{b:08d}"


def large():
    print("log2(n) length integer_minimum clique_path_loss")
    for bits in (64, 128, 256, 512, 1024, 2048, 4096, 8192):
        low, high = harmonic_bounds(bits)
        k = minimizing_length(low)
        assert k == minimizing_length(high)
        a, b = objective(k, low), objective(k, high)
        c, d = construction_bounds((1 << bits)-k, k, low, high)
        assert dec(a) == dec(b) and dec(c) == dec(d)
        print(bits, k, dec(a), dec(c))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    small()
    adjacent()
    large()
    print("PASS")
