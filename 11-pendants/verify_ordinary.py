"""Rational certificate for ordinary log-concavity under pendant extension.

See mixed-ordinary.tex.  No grid samples occur in this proof.  The tests
bound the entire parameter box, including its boundary.  Use Python 3.10+
with assertions enabled.  All divisions have at least one Fraction operand.
"""

from collections import Counter
from fractions import Fraction as F
from math import isqrt


# The last size band is unbounded above.  b=None denotes all b >= B0.
B0 = 10
BANDS = ((2, 2), (3, 3), (4, 4), (5, 5), (6, 6),
         (7, 8), (9, 12), (13, 20), (21, 40), (41, None))
SCALE = 10**6
STEPS = 8


def ceil_upper(x):
    """Only used for bounds passed from one refinement to the next."""
    return F(-(-x.numerator*SCALE // x.denominator), SCALE)


def sqrt_upper(x):
    """An upper bound from the integer square root."""
    return F(1+isqrt(x.numerator*SCALE*SCALE // x.denominator), SCALE)


def exp_upper(x):
    """An upper bound for exp(-x) on x >= 0."""
    assert x >= 0
    return (1+x/16)**(-16)


def large_test(c, h, v, g, gv, d, H, omega):
    """Seven sufficient comparisons. gv bounds g/v separately, even near v=0."""
    assert H < 1 and omega > 0
    k = g*g/omega
    f = 1-H
    A = h*k+(g+h*k*d)/f
    eta = min(1/(4*v), 5*f**2/c**3)
    return (8*h**2*k*c**2 <= f and 4*h*A <= f and v*(3*A+h*k) <= 1
            and 30*h*k <= eta and 6*h*A**2 <= eta*f
            and A*c*k <= 128*f**2*eta**3
            and (A*c*gv)**2 <= 128**2*omega*f**3*eta**6)


def certify_box(b, nlo, nhi, cl, ch, bl, bh):
    """Prove one box for c in [cl,ch] and beta in [bl,bh], else return None.

    w and u are upper bounds on 1/n and 1/(nv).  Unless marked otherwise
    we use upper bounds.  c, beta and h occur in some denominators, so the
    corresponding lower endpoints are kept separately.
    """
    assert F(1) <= cl < ch <= (b or 12)
    assert F(0) <= bl < bh <= 1
    w = F(1, nlo)
    wlo = F(1, nhi) if nhi else F(0)
    hl, h = cl-1, ch-1
    if h < wlo:  # h*n = s-gamma_n > 1
        return 'empty'
    if b:
        dl, du = b-ch, b-cl
        if bl > du:
            return 'empty'
        bh = min(bh, du)
        # v <= c(1-c/b) and q_* <= min(1,D,(D+(b-1)*beta)/b).
        if cl <= F(b, 2) <= ch:
            v = F(b, 4)
        else:
            v = max(cl*du, ch*dl)/b
        q = min(1, du, (du+(b-1)*bh)/b)
        qd = min(1, q/dl) if dl else F(1)
        factor = max(F(1), F(b, b-1)**(b-1)/cl)
        loss = (1-bl/ch)/(1+bl/du)
    else:
        v = ch
        q = F(1)
        qd = 1/(B0-ch) if ch < B0-1 else F(1)
        factor = max(F(1), F(11, 4)/cl)
        loss = 1-bl/ch

    u = None
    long_range = False
    for _ in range(STEPS):
        # Lower bound for c_n = 1+(s-1)/n.  The two phi values bound
        # y_n^(b-1)/(b*y) and y_n^(b-1)/(b*y^2), respectively.
        low = max(1+wlo, cl-q*w)
        if b:
            y = 1-low/b
            phi1 = (1+w*qd)*y**(b-2)/b
            phi2 = (1+w*qd)**2*y**(b-3)/b
        else:
            phi1 = (1+w*qd)*exp_upper((1-F(2, B0))*low)/B0
            phi2 = (1+w*qd)**2*exp_upper((1-F(3, B0))*low)/B0

        # r controls each deletion ratio.  For g alone we may also
        # interpolate between the two bounds when nh+beta >= 3.
        R = phi1*factor*loss
        r = min(F(1, b or B0), v*R)
        if long_range or hl >= (3-bl)*w:
            R = min(R, phi1*sqrt_upper(factor*(1+2*w)))
        mul = cl/(cl-(1-bl)*w)
        g = mul*R
        gv = mul*phi2*factor/cl
        E2 = g*(h+bh)
        if 5*E2 < 4:
            cap = ceil_upper(E2/(1-F(5, 4)*E2))
            u = min(u, cap) if u is not None else cap
        if u is None:
            return None

        a = h*g
        d = bh*(1+g*v/cl)
        H = min(E2, a+u*d)
        if nhi and H*(nhi*v+F(5, 4)) < 1:
            return 'mean'
        if H >= 1:
            return None

        alpha = g*(h+bh*w/cl)
        sigma = r*min(3, 1+8*(1+r)*w/(1+w))
        T = ((h+bh)*(1+sigma)+2*v*(H+sigma))/(1-w)
        W = (1-H)**3/(1+F(5, 4)*u)  # lower bound
        if nhi and nhi*v*E2**2/4+E2*T < W:
            return 'variance'
        omega = 4*(W-alpha*T)-2*a*d-d*d*u  # lower bound
        if nhi and omega > nhi*v*a*a:
            return 'omega'

        old = (u, w, long_range)
        if omega > 0:
            k = g*g/omega
            if large_test(ch, h, v, g, gv, d, H, omega):
                return 'analytic'
            u = min(u, ceil_upper(h*h*k))
            if 3*v*h*k <= 1:
                long_range = True
        w = min(w, ceil_upper(v*u))
        if old == (u, w, long_range):
            return None
    return None


def cover(b, bands=BANDS):
    """Start at unit squares and bisect the longer side until certified."""
    count = Counter()
    for nlo, nhi in bands:
        stack = [(F(c), F(c+1), F(0), F(1), 0) for c in range(1, b or 12)]
        while stack:
            cl, ch, bl, bh, depth = stack.pop()
            reason = certify_box(b, nlo, nhi, cl, ch, bl, bh)
            if reason is not None:
                count[reason] += 1
                continue
            if depth >= 28:
                raise ArithmeticError('Uncertified box', b, nlo, nhi, cl, ch, bl, bh)
            if ch-cl >= bh-bl:
                mid = (cl+ch)/2
                stack.extend(((cl, mid, bl, bh, depth+1), (mid, ch, bl, bh, depth+1)))
            else:
                mid = (bl+bh)/2
                stack.extend(((cl, ch, bl, mid, depth+1), (cl, ch, mid, bh, depth+1)))
    return count


def boundary():
    """Clear denominators in the eight rows for s=1.  Drop a positive cubic."""
    rows = [(2, 3, F(1, 3)), (2, 4, F(3, 10)), (3, 3, F(36, 125)),
            (4, 3, F(23, 100)), (5, 3, F(1, 5)), (6, 3, F(113, 625)),
            (7, 3, F(17, 100)), (9, 3, F(31, 200))]
    for n, b, Q in rows:
        c = 1+F(1, n)
        if (n, b) == (2, 3):
            # 343 times the difference is 30 x^3 + 867 x^2 - 463 x + 72.
            def diff(x):
                u = 1+F(2, 7)*(1+x)
                a = u-1+x
                return Q*u*(b-u+x)*(n-1+a)-(u-x)*n*a
            for x in range(4):
                assert 343*diff(x) == 30*x**3+867*x*x-463*x+72
            A, B, C = 867, -463, 72
            v = F(3, 4)
        else:
            # Q c (b-c+x)(n-2+c+x) - n(c-x)(c-1+x)
            A = Q*c+n
            B = Q*c*(b+n-2)-n
            C = Q*c*(b-c)*(n-2+c)-n*c*(c-1)
            v = c*(b-c)/b
        assert A > 0 and B*B < 4*A*C
        first = F(7, 24) if (n, b) == (2, 3) else F(1, n)/(b-c)
        assert first < Q
        if n <= 6:
            assert Q*(n*v+F(5, 4)) <= 1
        else:
            t = F(8, 9) if n == 7 else F(1)
            K = F(4, 3)*t*t+F(5, 9)*t
            assert c*c*K*Q < (1-F(5, 4)*Q)**2*(1-Q)**3
    print('s=1: all eight boundary estimates verified.')


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    boundary()
    assert BANDS[0][0] == 2 and BANDS[-1][1] is None
    assert all(right+1 == left for (_, right), (left, _) in zip(BANDS, BANDS[1:]))
    total = Counter()
    print('    b   empty    mean     var   omega    tail   total')
    for b in [*range(3, B0), None]:
        counts = cover(b)
        total.update(counts)
        order = ('empty', 'mean', 'variance', 'omega', 'analytic')
        assert set(counts) <= set(order)
        label = str(b) if b else f'>={B0}'
        print(f'{label:>5}'+''.join(f'{counts[k]:8}' for k in order)
              +f'{sum(counts.values()):8}')
    print(f'PASS. All {sum(total.values())} terminal boxes certified.')


if __name__ == '__main__':
    main()
