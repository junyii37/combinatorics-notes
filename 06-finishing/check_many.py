"""Deterministic checks for many-lengths.md. Python 3.10+."""
from math import (ceil, erf, exp, expm1, factorial, floor, fsum, lgamma,
                  log, log1p, prod, sqrt)


def integrals():
    def integrate(f, steps=16000, end=160.0):
        h = end/steps
        return h/3*(f(0)+f(end)+fsum((4 if k % 2 else 2)*f(h*k)
                                      for k in range(1, steps)))

    squared = []
    affinity = []
    for q, Q, s in ((.4, .7, .4), (2, 1.3, 1), (.7, .7, 1.5),
                    (3, 2.5, 2.25), (.12, .6, .8)):
        f = lambda v: sqrt(q*s)*exp(-s*v/2)
        h = lambda v: sqrt(Q)*exp(-v/2)
        numeric = integrate(lambda v: (f(v)-h(v))**2)
        rhs = (sqrt(q)-sqrt(Q))**2 + 2*sqrt(q*Q)*(sqrt(s)-1)**2/(1+s)
        assert abs(numeric-rhs) < 1e-8
        affinity_one = integrate(lambda v: f(v)*h(v))/sqrt(q*Q)
        series = fsum(sqrt(exp(-q-Q)*(q*Q)**k)*affinity_one**k/factorial(k)
                      for k in range(80))
        assert abs(series-exp(-rhs/2)) < 1e-8
        squared.append(rhs)
        affinity.append(series)
    assert abs(prod(affinity)-exp(-fsum(squared)/2)) < 1e-8
    print("Squared distances and Poisson affinities", len(squared))


def psi(h):
    return erf(h/(2*sqrt(2)))


def binomial(n, p):
    return [exp(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
                + k*log(p)+(n-k)*log1p(-p)) for k in range(n+1)]


def gamma_tail(n, t):
    """Upper tail for n independent exponentials, computed by Poisson sums."""
    if t <= 0:
        return 1.
    mode = min(n-1, floor(t))
    a = exp(-t+mode*log(t)-lgamma(mode+1))
    if not a:
        return 0.
    terms = [a]
    down = up = a
    for k in range(mode, 0, -1):
        down *= k/t
        terms.append(down)
        if down < 1e-19:
            break
    for k in range(mode+1, n):
        up *= t/k
        terms.append(up)
        if up < 1e-19:
            break
    return min(1., fsum(terms))


def two_marks(r, p=.5, low=-.5, high=1.5):
    """Compare two independent label laws and their ordered times exactly by sums."""
    b0 = low/sqrt(r)
    b1 = high/sqrt(r)
    Z = (1-p)*exp(b0)+p*exp(b1)
    p_star = p*exp(b1)/Z
    prob = binomial(r, p)
    alt = binomial(r, p_star)
    assert abs(fsum(prob)-1)<1e-9 and abs(fsum(alt)-1)<1e-9
    labels = .5*fsum(abs(x-y) for x,y in zip(prob,alt))
    # Likelihood exceeds one when the gamma variable is below the
    # threshold if Z>1 and above it if Z<1.
    if abs(Z-1) < 1e-13:
        joint = labels
    else:
        terms = []
        for k,(x,y) in enumerate(zip(prob,alt)):
            if max(x,y) < 1e-17:
                continue
            threshold = (k*b1+(r-k)*b0)/(Z-1)
            a = gamma_tail(r, threshold)
            b = gamma_tail(r, Z*threshold)
            terms.append(y*(1-b)-x*(1-a) if Z>1 else y*b-x*a)
        joint = fsum(terms)
    assert -.00000001<=labels<=joint+1e-8<=1.00000002
    return labels, joint


def limits():
    print("      r          labels           joint")
    for r in (16,64,256,1024,4096):
        labels,joint = two_marks(r)
        print(f"{r:7d}      {labels:10.7f}      {joint:10.7f}")
    print(f"  limit      {psi(1):10.7f}      {psi(sqrt(1.25)):10.7f}")
    assert abs(labels-psi(1))<.002 and abs(joint-psi(sqrt(1.25)))<.003
    for n in (1,2,8,32):
        assert two_marks(n,low=0,high=0)==(0.,0.)
        for c in (-.35,.35):
            a=n*c/expm1(c)
            expected=abs(gamma_tail(n,a)-gamma_tail(n,a*exp(c)))
            labels,joint=two_marks(n,low=c*sqrt(n),high=c*sqrt(n))
            assert labels<1e-11 and abs(joint-expected)<1e-11
    print("Zero-tilt and fixed-shift checks", 12)


def integer_center():
    tests = 0
    for m in (7,7.25,7.5,8.75,12,12.5):
        for d in (5,12,24):
            rho=d/expm1(d)
            a=-log(rho)
            Lambda=2*m*a
            K=ceil(2*Lambda/d)
            v=abs(round(m)-m)
            T=a*(m*m-v*v)
            assert abs(T-max(j*(Lambda-a*j) for j in range(1,K+1)))<1e-10
            z=[a/m*((j-m)**2-v*v) for j in range(1,K+1)]
            cn=log(fsum(exp(-zz) for zz in z))+a/d
            for u in (-3,0,1.25):
                t=T+m*(cn+u)
                for j,zz in enumerate(z,1):
                    actual=Lambda-a*j-(1/j-1/(j*j*d))*t
                    rhs=-m/j*(zz+cn+u)+t/(j*j*d)
                    assert abs(actual-rhs)<1e-10
                    tests+=1
    print("Integer saddle and log mass checks", tests)


if __name__ == "__main__":
    integrals()
    limits()
    integer_center()
