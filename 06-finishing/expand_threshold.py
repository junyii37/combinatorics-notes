"""Standalone exact polynomial expansion for the scalar bound."""

from fractions import Fraction as Q
from collections import defaultdict
from math import comb


class Poly:
    def __init__(self, x):
        if isinstance(x, Poly):
            self.c = x.c
        elif isinstance(x, dict):
            self.c = {i: Q(v) for i, v in x.items() if v}
        else:
            self.c = {(0,0): Q(x)}

    def __add__(self, other):
        c = defaultdict(Q, self.c)
        for i,v in Poly(other).c.items():
            c[i] += v
        return Poly(c)
    __radd__ = __add__

    def __mul__(self, other):
        c = defaultdict(Q)
        other = Poly(other)
        for (a,b),v in self.c.items():
            for (i,j),w in other.c.items():
                c[a+i,b+j] += v*w
        return Poly(c)
    __rmul__ = __mul__

    def __neg__(self):
        return (-1)*self

    def __sub__(self, other):
        return self+(-Poly(other))

    def __rsub__(self, other):
        return Poly(other)+(-self)

    def __truediv__(self, x):
        return self*Q(1,x)

    def __pow__(self, n):
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result


def numerator():
    L,w = Poly({(1,0):1}), Poly({(0,1):1})
    g = Q(36,125)
    p = 1+L/2+L**2/12
    h = p-L
    q = 1+L/2+L**2/10+L**3/120
    j = q-L-L**3/60
    z = 1-g*L/2+(g*L)**2/12
    b = (1+g)*(z+g*L)
    a = L*w
    d = 2*p-h*(1+w**4)
    y = b*p-z*(h+a)
    n = p*(1+g*L*Q(11,18))+g*L*a/2
    r = n+g*a
    return y*y*d*r*q-z*(d-(1+g)*a)*(L*n*b*p*p*q-j*y*r*p)


def transform(poly,a,b):
    c = defaultdict(Q)
    for (i,j),v in poly.c.items():
        if not (0 <= i <= 17 and 0 <= j <= 7):
            raise ArithmeticError("unexpected degree")
        for k in range(8):
            y = sum(comb(j,q)*a**(j-q)*b**q*comb(7-j,k-q)
                    for q in range(max(0,k+j-7),min(k,j)+1))
            x = Q(5,2)**i
            for l in range(i,18):
                c[l,k] += v*x*y*comb(17-i,l-i)
    return c


def verify():
    poly = numerator()
    for a,b in ((Q(0),Q(4,5)), (Q(4,5),Q(1))):
        c = transform(poly,a,b)
        zero = []
        for i in range(18):
            for j in range(8):
                if c[i,j] < 0:
                    raise ArithmeticError((a,b,i,j,c[i,j]))
                if c[i,j] == 0:
                    zero.append((i,j))
        if zero != ([] if a==0 else [(0,7)]):
            raise ArithmeticError(zero)
        print("w in",a,b,"positive coefficients",144-len(zero),"zero positions",zero)


if __name__ == "__main__":
    verify()
