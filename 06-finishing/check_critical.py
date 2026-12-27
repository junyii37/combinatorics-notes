"""Independent numerical checks of the deterministic depth and cost laws.

Only log n is needed. It is a real parameter for this check of the
deterministic formula, not an order at which a graph was generated.
"""
from math import ceil, erf, exp, fsum, log, log1p, sqrt


def require(condition):
    if not condition:
        raise ArithmeticError("critical law check failed")


def degree(a):
    """Solve log((exp(d)-1)/d) = a without forming exp(d)."""
    lo, hi = a, 2*a
    for _ in range(70):
        d = (lo + hi)/2
        if d + log1p(-exp(-d)) - log(d) < a:
            lo = d
        else:
            hi = d
    return (lo+hi)/2


def depth_law(power, b):
    # r=2^power, r*rho=1, log n=(2b+1)*log r.
    a = power*log(2)
    d = degree(a)
    N = a*(2*b+1)
    require(abs(d + log1p(-exp(-d)) - log(d) - a) < 1e-10)
    K = ceil(2*N/d)
    m = N/(2*a)
    lengths = range(1, K+1)
    weights = [N - a*(j+1) for j in lengths]
    rates = [(1 - 1/(j*d))/j for j in lengths]

    def terms(u):
        return [x-y*u for x,y in zip(weights,rates)]

    def logsum(xs):
        high = max(xs)
        return high + log(fsum(exp(x-high) for x in xs))

    lo, hi = 0., N*N
    for _ in range(75):
        mid = (lo+hi)/2
        if logsum(terms(mid)) > 0:
            lo = mid
        else:
            hi = mid
        if hi-lo <= 2e-16*mid:
            break
    t = (lo+hi)/2
    logs = terms(t)
    require(abs(logsum(logs)) < 2e-7)
    z = logsum(logs)
    p = [exp(x-z) for x in logs]
    normal = [-a*(j-b)**2/b for j in lengths]
    z = logsum(normal)
    gamma = [exp(x-z) for x in normal]
    tv = .5*fsum(abs(x-y) for x,y in zip(p,gamma))
    for j,ell,rate in zip(lengths,logs,rates):
        require(abs(rate*t-(N-a-j*a-ell)) <= 1e-10*max(1.,rate*t))
    # Shifts relative to the leading exponents 1/2, 1/2 and 3/2.
    shifts = [0., a/2, log((d+2*exp(-a))*m)]
    tails = [fsum(q for q,rate in zip(p,rates) if rate*t+w>N/2)
             for w in shifts]
    return tv, p, tails, [rate*t-N/2 for rate in rates], shifts, N


def verify():
    print("Depth TV and one-parent tails at the leading exponent (set, order, steps)")
    for power in (8,16,32,64):
        q = power*log(2)
        # Here b~4a^2, hence d/sqrt(log n) tends to zero.
        tv,p,tails,center,shifts,N = depth_law(power, 4*q*q)
        print(f"wide {power:4d}", " ".join(f"{v:.5f}" for v in [tv]+tails))
        require(tv<.04)
        # Sum the probabilities directly, without a Gaussian approximation.
        for shift in shifts:
            for u in (-1.,-.5,0.,.5,1.):
                prob = fsum(w for w,x in zip(p,center)
                            if x+shift>u*sqrt(N))
                require(abs(prob-.5*(1-erf(u*sqrt(2)))) < 1.5/sqrt(q))
    for j in (10,30,100):
        tv,p,tails,_,_,_ = depth_law(round(j*j/log(2)), j+.25)
        print(f"grid {j:4d}", " ".join(f"{v:.5f}" for v in [tv]+tails))
        require(tails[0]<.03 and tails[1]>.97 and tails[2]<.03)
        for x in (-.7, 0., .7):
            power = round(j*j/log(2))
            a = power*log(2)
            b = j+.5+x/j
            tv,p,*_ = depth_law(power,b)
            second = 1/(1+exp((a/b)*(1-2*(b-j))))
            require(abs(p[j]-second)<1/j and tv<1/j)
    print("Gaussian comparisons 60, two-depth comparisons 9")
    print("PASS")


if __name__ == "__main__":
    verify()
