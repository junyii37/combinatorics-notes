"""Rational certificate for pendant extensions of geometric mean at least one.

Run with Python 3.10+ and assertions enabled. See mixed-ordinary.tex for the proof.
All exponentials and square roots are bounded from above by rationals.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt


# b=None stands for all b >= B0. The last band of n has no upper endpoint.
B0 = 8
BANDS = ((2, 2), (3, 3), (4, 4), (5, 5), (6, 6),
         (7, 8), (9, 12), (13, 20), (21, 40), (41, None))
LIMIT = 12
GAP = F(9, 8)
E = F(68, 25)  # upper bound for exp(1)
SCALE = 10**6
NCUT = 10
NSTEP = 12
DEPTH = 32


def up(x):
    """Round upwards to the nearest multiple of 1/SCALE."""
    return F(-(-x.numerator*SCALE//x.denominator), SCALE)


def root(x):
    """Upper bound for sqrt(x)."""
    assert x >= 0
    return F(isqrt(x.numerator*SCALE*SCALE//x.denominator)+1, SCALE)


@lru_cache(None)
def exp_upper(x):
    """Upper bound for exp(x). For positive x use a Taylor tail."""
    if x <= 0:
        return up((1-x/32)**(-32))
    assert x <= 2
    a = F(1)
    for i in range(9, 0, -1):
        a = 1+x*a/i
    return up(a + x**10/(3628800*(1-x/11)))


def v_max(b, cl, ch):
    """Upper bound for v0=c(1-c/b)."""
    if not b:
        return ch
    if cl <= F(b, 2) <= ch:
        return F(b, 4)
    return max(cl*(b-cl), ch*(b-ch))/b


@lru_cache(None)
def perspective(n, j):
    """Upper bound for (ell/n) exp(2/ell) at ell=n-j+1."""
    if n is None:
        return F(1)
    ell = n-j+1
    assert ell >= 1
    return up(F(ell, n)*exp_upper(F(2, ell)))


def small_box(b, nlo, nhi, cl, ch, ll, lh):
    """Certify a rectangle in (c,lambda) for lambda <= LIMIT, all s."""
    assert 1 <= cl < ch <= (b or 12) and 0 <= ll < lh <= LIMIT
    wmin = F(1, nhi) if nhi else F(0)
    v0 = v_max(b, cl, ch)
    vmin = ll*wmin
    vmax = min(v0, lh/nlo)
    if vmin > vmax:
        return 'empty'
    beta = min(F(1), root(2*(v0-vmin)))
    if b:
        beta = min(beta, b-cl)
        y = 1-cl/b
        v0lo = min(cl*(1-cl/b), ch*(1-ch/b))
        y2 = y*y-max(F(0), v0lo-vmax)/(b*(b-1))
        if y2 <= 0:
            return 'empty'
        rho = y**(b-3)*min(y, root(y2))/b
    else:
        rho = exp_upper(-(1-F(2, B0))*cl)/B0

    # Necessary lower bounds for the first two moments of epsilon.
    T = 1/(lh+GAP)
    T2 = T*T+T*(1-T)**3-(T*max(0, 3*(1-T)**2-2))**2/4

    # z is the current unnormalized weight of the dominating law.
    z = Z = F(1)
    e = E2 = eps = F(0)
    end = min(nhi, NCUT) if nhi else NCUT
    for j in range(1, end+1):
        lo = max(nlo, j)
        theta = lh*rho*max(perspective(lo, j), perspective(nhi, j))
        if nhi:
            theta = min(theta, F(nhi-j+1, b or B0))
        z *= up(theta/j)
        Z += z
        Y = (ch-1)*j+beta
        cap = min(1, Y/(ll*(1-F(j, lo)+Y/(lo*ch)))) if ll else F(1)
        eps = max(eps, cap)
        e += z*eps
        E2 += z*eps**2

    if nhi is None or nhi > end:
        # Extend by a geometric tail with score one throughout.
        ratio = lh*rho*max(exp_upper(F(2, nlo)), exp_upper(F(2))/nlo)/(end+1)
        if ratio >= 1:
            return None
        tail = z*ratio/(1-ratio)
        e += tail
        E2 += tail
        Z += tail
    if e < T*Z:
        return 'mean'
    if E2 < T2*Z:
        return 'second'
    return None


def analytic(c, h, v, g, g3v, d, H, omega):
    """Test the seven sufficient inequalities. g3v bounds g^3/v."""
    assert H < 1 and omega > 0
    k = g*g/omega
    f = 1-H
    A = h*k+(g+h*k*d)/f
    eta = min(1/(4*v), 5*f**2/c**3)
    return (8*h*h*k*c*c <= f and 4*h*A <= f and v*(3*A+h*k) <= 1
            and 30*h*k <= eta and 6*h*A*A <= eta*f
            and A*c*k <= 64*f**2*eta**3
            and (A*c*h*g3v)**2 <= 64**2*omega**3*f**3*eta**8)


def large_box(b, cl, ch, bl, bh):
    """Certify a rectangle in (c,beta) for lambda >= LIMIT and s >= 2."""
    assert 1 <= cl < ch <= (b or 12) and 0 <= bl < bh <= 1
    h, hl = ch-1, cl-1
    v = v_max(b, cl, ch)-bl*bl/2
    if v <= 0:
        return 'empty'
    if b:
        if bl > b-cl:
            return 'empty'
        bh = min(bh, b-cl)
        y = 1-cl/b
        rho = y**(b-2)/b
        rho3v = y**(2*(b-3))/(b**3*cl)
    else:
        rho = exp_upper(-(1-F(2, B0))*cl)/B0
        rho3v = exp_upper(-2*(1-F(3, B0))*cl)/(B0**3*cl)
    r = min(F(1, b or B0), E*rho*v)
    u = F(1, LIMIT)
    wh = F(1)  # upper bound for w/h
    for _ in range(NSTEP):
        w = min(F(1, 2), up(v*u), up(h*wh))
        if hl > 0:
            wh = min(wh, up(w/hl))
        m = cl/(cl-(1-bl)*w)
        mult = max(m*exp_upper(2*w), 2*E*ch*wh/(1+(1+bl)*wh))
        g = mult*rho
        g3v = mult**3*rho3v
        a = h*g
        d = bh*(1+g*v/cl)
        H = min(g*(h+bh), a+d*u)
        if H >= 1:
            return None
        alpha = g*(h+bh*w/cl)
        sigma = r*min(3, 1+8*(1+r)*w/(1+w))
        T = ((h+bh)*(1+sigma)+2*v*(H+sigma))/(1-w)
        W = (1-H)**3/(1+GAP*u)
        omega = 4*(W-alpha*T)-2*a*d-d*d*u
        if omega <= 0:
            return None
        if analytic(ch, h, v, g, g3v, d, H, omega):
            return 'analytic'
        k = g*g/omega
        old = u, wh
        u, wh = min(u, up(h*h*k)), min(wh, up(v*h*k))
        if old == (u, wh):
            return None
    return None


def cover(b, band=None):
    """Bisect unresolved boxes along the longer scaled side."""
    count = Counter()
    upper = F(LIMIT if band else 1)
    scale = 3 if band else 1
    stack = [(F(1), F(b or 12), F(0), upper, 0)]
    while stack:
        cl, ch, yl, yh, depth = stack.pop()
        if band:
            reason = small_box(b, *band, cl, ch, yl, yh)
        else:
            reason = large_box(b, cl, ch, yl, yh)
        if reason:
            count[reason] += 1
            continue
        if depth >= DEPTH:
            raise ArithmeticError('Uncertified box', b, band, cl, ch, yl, yh)
        if ch-cl >= (yh-yl)/scale:
            mid = (cl+ch)/2
            stack.extend(((cl, mid, yl, yh, depth+1), (mid, ch, yl, yh, depth+1)))
        else:
            mid = (yl+yh)/2
            stack.extend(((cl, ch, yl, mid, depth+1), (cl, ch, mid, yh, depth+1)))
    return count


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    assert BANDS[0][0] == 2 and BANDS[-1][1] is None
    assert all(r+1 == l for (_, r), (l, _) in zip(BANDS, BANDS[1:]))
    print('    b   empty    mean  second   empty    tail   total')
    total = 0
    for b in [*range(3, B0), None]:
        small = sum((cover(b, band) for band in BANDS), Counter())
        large = cover(b)
        assert set(small) <= {'empty', 'mean', 'second'}
        assert set(large) <= {'empty', 'analytic'}
        row = (small['empty'], small['mean'], small['second'],
               large['empty'], large['analytic'])
        label = str(b) if b else f'>={B0}'
        print(f'{label:>5}' + ''.join(f'{a:8}' for a in row) + f'{sum(row):8}')
        total += sum(row)
    print(f'PASS. All {total} terminal boxes certified.')


if __name__ == '__main__':
    main()
