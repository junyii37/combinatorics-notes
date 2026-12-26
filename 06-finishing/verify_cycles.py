"""A fixed-point interval check for the cycle-component lemma.

Every endpoint represents an integer times 2^-BITS. Positive and
negative errors are rounded outwards. Only the standard library is used.
"""
from fractions import Fraction as R
from verify_siblings import separate

BITS = 256
Q = 1 << BITS
END = 200
GRID = 32
STOP = 4


def decay(x):
    """Enclose exp(-x) for a rational 0 <= x <= 32."""
    assert 0 <= x <= 32
    a, b = x.numerator, 32*x.denominator
    # exp(-x/32) = 1 - (x/32)/1 * (1 - (x/32)/2 * (1 - ...)).
    # Each exact tail lies in [0,1] by alternating series.
    lo, hi = 0, Q
    for k in range(72, 0, -1):
        lo, hi = Q + (-a*hi)//(b*k), Q - (a*lo)//(b*k)
    for _ in range(5):
        lo, hi = (lo*lo)//Q, -((-hi*hi)//Q)
    return lo, hi


def scale(u, a):
    """An interval u multiplied by a nonnegative rational a."""
    assert a >= 0
    return ((u[0]*a.numerator)//a.denominator,
            -((-u[1]*a.numerator)//a.denominator))


def h(l):
    # h_l = 1 - (F_{2l}+1)/F_{2l+2}; equivalently solve
    # 3 r_i - r_{i-1} - r_{i+1}=1 on 1..l with zero endpoints.
    a, b = 0, 1
    for _ in range(l):
        a, b = a+b, a+2*b
    return R(b-1, a+b)


H = [h(l) for l in range(END+2)]


def covering(t):
    """Conditional probability H_l(t) of covering the l interior sites."""
    x0, x1 = decay(t)
    w0, w1, a0, a1, v0, v1 = [], [], [], [], [], []
    out = []
    for l in range(END+1):
        w = decay(2*t*H[l])
        a = scale(w, 1+H[l])
        b = scale(a, 1+H[l])
        w0.append(w[0])
        w1.append(w[1])
        a0.append(a[0])
        a1.append(a[1])
        sw0 = sw1 = sa0 = sa1 = 0
        for i in range(l):
            j = l-1-i
            sw0 += w0[i]*v0[j]
            sw1 += w1[i]*v1[j]
            sa0 += a0[i]*v0[j]
            sa1 += a1[i]*v1[j]
        v0.append(max(0, a[0] + ((-x1*sw1) >> (2*BITS))))
        v1.append(a[1] - ((x0*sw0) >> (2*BITS)))
        assert 0 <= v0[-1] <= v1[-1]
        d0 = b[0] + ((-x1*sa1) >> (2*BITS))
        d1 = b[1] - ((x0*sa0) >> (2*BITS))
        lo = max(0, (Q*d0)//b[1])
        hi = min(Q, -((-Q*d1)//b[0]))
        assert lo <= hi
        out.append((lo,hi))
    return out


def tail(l, t):
    """One-sided lower and upper bounds for the unweighted tail integral."""
    lam = 2 + 2*H[l]
    lam_y = 1 + 2*H[l+1]
    D = (1+H[l])**2/(lam-lam_y)
    a = scale(decay(t*lam_y), 1/lam_y)
    b = scale(decay(t*lam), D/lam)
    return a[0]-b[1], a[1]-b[0]


def main():
    for n in range(4,12):
        cycle = tuple({(i-1)%n, (i+1)%n} for i in range(n))
        separate(cycle)
    print("PASS: cycles of orders 4 through 11 by separation")
    total = [0]*(END+1)
    prev = covering(R(0))
    for j in range(1, STOP*GRID+1):
        t = R(j,GRID)
        curr = covering(t)
        for l in range(10, END+1):
            # Kernel has at most one sign change, from minus to plus.
            c = tail(l,t-R(1,GRID))[0]-tail(l,t)[1]
            total[l] += c*(prev[l][0] if c >= 0 else curr[l][1])
        prev = curr
    for l in range(10, END+1):
        c = tail(l,R(STOP))[0]
        assert c > 0
        total[l] += c*prev[l][0]
        if total[l] <= 0:
            print("Uncertified length", l)
    d = min(total[10:])
    assert d > 0
    print(f"PASS: cycles of orders 12 through {END+2}, grid 1/{GRID}")
    print("Integral lower bound times 10^9, rounded down:", d*10**9//Q**2)


if __name__=='__main__':
    main()
