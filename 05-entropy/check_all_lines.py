"""Exact rational verification for the fourth moment argument.

Run with python3 -B check_all_lines.py. Only the Python standard library is needed.
"""

from fractions import Fraction as Q
from itertools import product

A = Q(3,8)
LARGE = Q(13,40)
PLUS = Q(11,100)



def support(k):
    """Tangent to A H in the variable t^2 + 1/t^2."""
    c = A*(k-1)/(k+1)
    d = A*(k-1)**3-c*(k**3-3*k)
    return c,d


LINES = tuple(support(k) for k in (2,3,4,6,10,20))


def square_gap(lo,hi):
    """Minimum of (1-z)^2 on the argument interval."""
    return max(0,lo-1,1-hi)**2


def below_square_root(x,y):
    return x<0 or x*x<y


def common_positive(p,P,x,X,y,Y,mixed):
    q,Qhi = 1-P,1-p
    r,R = p*x,P*X
    w,W = q*y,Qhi*Y
    if r+w>1:
        return True
    t = Q(1) if R+W>=1 else R*W/((1-R)*(1-W))
    g = max(P*q,Q(1,3)-p*Qhi)
    lhs = g*(1+(t+t*t)/2-q*q*y/P/(2-4*w/3)-p*p*x/Qhi/(2-4*r/3))
    if lhs<=0:
        return True
    b = PLUS
    m,n = square_gap(x,X),square_gap(y,Y)
    if mixed:
        remainder = lhs-LARGE*x*y
        if remainder<=0:
            return True
        # beta^2 = 5K/(16(K+4)) decreases with p in [0,1/2].
        beta2 = Q(5,16)*max(Q(3,7),(1-3*P*q)/(1+P*q))
        T = (x*y)**2+m*n
        D = x*x*n+y*y*m
        lower1 = Q(9,25)*max(m,n,x*x,y*y)
        lower2 = min(T+Q(19,27)*D,Q(19,18)*T+Q(7,12)*D,
                     Q(7,6)*T+Q(13,27)*D,Q(13,9)*T+Q(27,64)*D)
        return remainder**2 < beta2*max(lower1,lower2)
    for c,d in LINES:
        offset = (d+b)*(x*y if d+b>=0 else X*Y)+b*m*n/(X*Y)
        radicand = 4*(c*x*x+b*m)*(c*y*y+b*n)
        if below_square_root(lhs-offset,radicand):
            return True
    return False


def positive(*box):
    return common_positive(*box,False)


def mixed_positive(*box):
    return common_positive(*box,True)


def log_unit(v):
    """Enclose log(v) on [1,2] by the arctanh series and geometric tail."""
    if not 1<=v<=2:
        raise ArithmeticError("logarithm argument outside reduced interval")
    z = (v-1)/(v+1)
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(16))
    return lo,lo+2*z**33/(33*(1-z*z))


def log_bounds(v):
    h = 0
    while v>2:
        v /= 2
        h += 1
    lo,hi = log_unit(v)
    lo2,hi2 = log_unit(Q(2))
    return lo+h*lo2,hi+h*hi2


def verify(test,initial,max_depth=23):
    stack = [(initial,0)]
    leaves = [0]*(max_depth+1)
    while stack:
        box,depth = stack.pop()
        if test(*(v for pair in box for v in pair)):
            leaves[depth] += 1
        elif depth>=max_depth:
            raise ArithmeticError((test.__name__,box))
        else:
            children = []
            for lo,hi in box:
                mid = (lo+hi)/2
                children.append(((lo,mid),(mid,hi)))
            stack.extend((child,depth+1) for child in product(*children))
    print(test.__name__,sum(leaves),"terminal boxes, maximum depth",
          max(i for i,x in enumerate(leaves) if x))


# Entries are p_low, p_high, a, b, d in multiples of 1/10000.
ROWS = [
    (0,1000,2570,0,500),
    (1000,1500,2570,0,500),
    (1500,3500,2570,0,500),
    (3500,4000,2830,160,160),
    (4000,4400,3000,190,105),
    (4400,4700,3060,220,60),
    (4700,4850,3090,240,40),
    (4850,5000,3090,240,40),
]


def tangent(u):
    lo,hi = log_bounds(1+1/u)
    return u-u*u*lo,(1+2*u)*hi-2,u,1/u


TANGENTS = tuple(tangent(Q(2)**j*Q(l,4)) for j in range(-25,8) for l in range(4,8))


def row_checks(row):
    p,P,a,b,d = (Q(v,10000) for v in row)
    gamma = max(P*(1-P),Q(1,3)-p*(1-p))
    lines = []
    for v in (2,Q(5,2),3,4,6,10,20):
        c = a*(v-1)/(v+1)
        lines.append((c,a*(v-1)**3-c*(v**3-3*v)))
    if 3*a+4*d+Q(3,2)*b>Q(979,1000):
        raise ArithmeticError("row budget")

    epsilon = Q(1,256)
    if (1+epsilon)**4>=4*a:
        raise ArithmeticError("small diagonal corner")

    def diagonal(t,T,z,Z):
        if max(T,Z)<=epsilon:
            return True
        m = max(t,z)
        rhs = a/3*(t+m+(t*t/m if m else 0))
        def f(u):
            return (15+7*u)/(30+24*u+3*u*u)
        U = 1+Z
        V = t*f(Z*t)
        W = f(Z/T)/T
        p0 = min(P,max(p,(U+2*V)/(2*(U+V+W))))
        lhs = gamma*(1+T)**2*(p0*(1-p0)*U-(1-p0)**2*V-p0*p0*W)
        return lhs<rhs

    def negative(x,X,y,Y):
        if y>P/(1-P):
            return True
        if max(X,Y)<=Q(1,2**20):
            return True
        alpha = (1-P)*y/(1-(1-P)*y)
        beta = p*x/(1-p*x)
        A0 = (1-P)/P*alpha
        B0 = p/(1-p)*beta
        phi = (A0+B0-A0*B0)/2
        psi = (A0*alpha+B0*beta)/6
        zeta = (A0*alpha**2+B0*beta**2)/12
        m = (1-X)*(1-Y)
        h,H = x*y,X*Y
        D = (1-X)**2*y*y+(1-Y)**2*x*x

        def enough(lhs):
            if lhs<(a+d+b)*h:
                return True
            for c,e in lines:
                offset = (e+d+b)*(h if e+d+b>=0 else H)
                if below_square_root(lhs-offset,4*c*(c*h*h+d*D)):
                    return True
            return False

        if enough(gamma*(Q(1,2)-phi)):
            return True
        if m==0:
            return False
        # Select nearby tangents by bisection. Validity depends only on
        # the final comparison for the chosen tangent.
        sq = (b+d)*m*m/H
        linear = 2*b*m
        left,right = 0,len(TANGENTS)
        while left<right:
            mid = (left+right)//2
            I,L,u,r = TANGENTS[mid]
            slope = gamma*(L+psi*r*r+2*zeta*r**3)-linear
            if slope>2*sq*u:
                left = mid+1
            else:
                right = mid
        best = None
        for j in range(max(0,left-2),min(left+2,len(TANGENTS))):
            I,L,u,r = TANGENTS[j]
            slope = max(0,gamma*(L+psi*r*r+2*zeta*r**3)-linear)
            lhs = gamma*(I-2*psi*r-3*zeta*r*r-phi)+slope*slope/(4*sq)
            if best is None or lhs<best:
                best = lhs
        return enough(best)

    print("p interval",p,P)
    verify(diagonal,((Q(0),Q(1)),)*2)
    verify(negative,((Q(0),Q(1)),)*2)


if __name__=="__main__":
    for row in ROWS:
        row_checks(row)
    verify(positive,((Q(0),Q(1,2)),(Q(0),Q(4)),(Q(0),Q(2))))
    verify(mixed_positive,((Q(0),Q(1,2)),(Q(0),Q(4)),(Q(0),Q(2))))
    print("All single relation checks passed.")
