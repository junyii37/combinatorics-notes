"""Integer polynomial certificates for the two scalar pair inequalities."""
from fractions import Fraction as F


class Poly(dict):
    """Sparse bivariate integer polynomials."""
    def __init__(self, value):
        super().__init__({(0, 0): value} if type(value) == int else value)

    def __add__(self, other):
        result = Poly(self)
        for key, value in Poly(other).items():
            result[key] = result.get(key, 0)+value
        return result

    __radd__ = __add__

    def __mul__(self, other):
        result = Poly({})
        for (a, b), x in self.items():
            for (c, d), y in Poly(other).items():
                key = a+c, b+d
                result[key] = result.get(key, 0)+x*y
        return result

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1)*other

    def __rsub__(self, other):
        return (-1)*self + other

    def __pow__(self, n):
        assert type(n) == int and n >= 0
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result


u = Poly({(1, 0): 1})
t = Poly({(0, 1): 1})


def transform(poly, axis, a, h):
    # x = (a + (a+1)y)/(h(1+y)), multiply by h^m (1+y)^m.
    m = max(key[axis] for key in poly)
    x = (u, t)[axis]
    terms = [(a + (a+1)*x)**j * (h*(1+x))**(m-j) for j in range(m+1)]
    result = Poly(0)
    for key, value in poly.items():
        if value:
            result += value * terms[key[axis]] * (t, u)[axis]**key[1-axis]
    return result


def verify(poly, h, vertical):
    for a in range(h):
        p = transform(poly, 0, a, h)
        for b in range(vertical):
            q = transform(p, 1, b, vertical)
            assert min(q.values()) >= 0


def positive(second=False):
    if second:
        return (300*u*u*(1+u)**2*(2*u-1) + 300*u**3*(1+u)
                + 200*u**4 + 7*(1-u*u)**2*(1+u)**2
                - 150*u**2*(1+u)**2*(u**2+u**4))
    return (3*(100*u*u+7*(1-u)**2)*(1+u)**2
            + 150*u*u*(1+u)+100*u**3
            - 75*u*(1+u)**2*(2+u**2+u**4))


def numerator(z, w):
    return 27*z*z+140*z*w+140*w*w


def denominator(z, w):
    return 60*(z+2*w)*(z*z+7*z*w+7*w*w)


def negative(second=False):
    d1 = denominator(t, u)
    d2 = denominator(t*u, 1)
    d3 = denominator(-1*t, 1)
    coeff = ((11*(1+u)**2-450*u*t) if second else (11-75*t))
    power = 900*u if second else 150
    return (coeff*(1-u)**2*d1*d2*d3
            + power*t*t*(numerator(t, u)*d2*d3
                       + u**3*numerator(t*u, 1)*d1*d3
                       + 2*u*numerator(-1*t, 1)*d1*d2))


def rational_minorant():
    # Integrate the square-completion lower bound, clearing a factor
    # 60*((t+2)*(t^2+7t+7))^2 first. u is the integration variable.
    den = (t+2)*(t*t+7*t+7)
    w = 9*t*t+21*t+14-7*t*(3*t+2)*u+14*t*t*u*u
    poly = 60*u*(1-u)*(2*w*den-(1+t*u)*w*w)
    integral = {}
    for (i, j), c in poly.items():
        integral[j] = integral.get(j, F(0)) + F(c, i+1)
    rhs = numerator(t, 1)*den
    for j in set(integral).union(j for _, j in rhs):
        assert integral.get(j, 0) == rhs.get((0, j), 0)


def evaluate(poly, x, y):
    return sum(c*x**i*y**j for (i, j), c in poly.items())


def check_clearance():
    """Match the cleared forms to (9) and (11) on an interpolation grid."""
    def branches(z):
        mu = z+1/z
        return F(10, 3)*(mu-2), F(5, 9)*(mu**2-4)

    def minorant(x):
        return (27*x*x+140*x+140)/(60*(x+2)*(x*x+7*x+7))

    # After clearing, each degree is at most ten. Eleven distinct rational
    # values per coordinate check the polynomial identities exactly.
    grid = [F(i, 11) for i in range(1, 12)]
    pos = positive(), positive(True)
    neg = negative(), negative(True)
    for poly in pos+neg:
        assert all(i <= 10 and j <= 10 for i, j in poly)
    assert all(j == 0 for poly in pos for _, j in poly)
    for x in grid:
        w = x/(1+x)
        part = 2*x+w+F(2, 3)*w*w-1-(x*x+x**4)/2
        for j, psi in enumerate(branches(x)):
            factor = (150*x, 300*x*x)[j]*(1+x)**2
            assert evaluate(pos[j], x, 0) == factor*(part+F(21, 500)*psi)
        z = 1/x
        for y in grid:
            part = -y*(z+x-2)/2+y*y*(z*z*minorant(y*z)
                                      +x*x*minorant(y*x)+2*minorant(-y))
            common = denominator(y, x)*denominator(y*x, 1)*denominator(-y, 1)
            for j, psi in enumerate(branches(z)):
                factor = (150*x, 900*x*x)[j]*common
                assert evaluate(neg[j], x, y) == factor*(part+F(11, 500)*psi)



def shape(a, b):
    k = a+b
    A = (a*(a-1)+b*(b-1))*F(21, 500)+2*a*b*F(11, 500)
    B = max(0, (a-1)*F(118, 500)-b*F(11, 500),
            (b-1)*F(118, 500)-a*F(11, 500))
    return k-1-2*(A+B)


def main():
    rational_minorant()
    check_clearance()
    print("The rational integral and all four polynomial identities passed.")
    for second in (False, True):
        verify(positive(second), 16, 1)
    print("Both positive-covariance polynomials passed on 16 intervals each.")
    for second in (False, True):
        verify(negative(second), 8, 8)
    print("Both negative-covariance polynomials passed on 64 boxes each.")
    for k in range(2, 13):
        gaps = [shape(k-b, b) for b in range(1, k//2+1) if k-b <= 7]
        print(f"k={k}: " + ", ".join(map(str, gaps)))
        assert min(gaps) >= F(17, 250)


if __name__ == "__main__":
    main()
