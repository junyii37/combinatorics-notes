"""Deterministic numerical checks for lengths.md.

Only the deterministic saddle equations are tested, independently of
random graphs. We work with Lambda=log n as a real parameter and do not
need to construct a graph. The center is solved in shifted coordinates
to avoid subtracting two values of order Lambda squared.
"""
from math import ceil, exp, fsum, log, pi, sqrt


def check(q,A,theta):
    assert q>=10 and 0 <= theta < 1
    m=q+theta
    a=A*m
    Lambda=2*a*m
    d=a
    for _ in range(35):
        d=a+log(d)
    assert abs(d-log(d)-a)<1e-12*a
    K=ceil(2*Lambda/d)
    assert K>q+1
    v=min(theta,1-theta)
    # log(mu_j exp[-lambda_j(T+m*c)]) = offset_j - slope_j*c.
    H=[(j-q-theta)**2-v**2 for j in range(1,K+1)]
    assert min(H)>=-1e-12
    raw=[exp(-A*h) for h in H]
    Z=fsum(raw)
    gamma=[p/Z for p in raw]
    c0=log(Z)+a/d
    rows=[]
    for j,h in enumerate(H,1):
        offset=-(m/j)*A*h+(a/d)*(m*m-v*v)/(j*j)
        slope=(m/j)*(1-1/(j*d))
        rows.append((offset,slope))

    def equation(c):
        return fsum(exp(x-y*c) for x,y in rows)

    lo,hi=0,2*log(K)+10
    assert equation(lo)>=1 and equation(hi)<1
    for _ in range(55):
        mid=(lo+hi)/2
        if equation(mid)>1:
            lo=mid
        else:
            hi=mid
    c=(lo+hi)/2
    assert abs(equation(c)-1)<1e-11
    w=[exp(x-y*c) for x,y in rows]
    discrepancy=fsum(abs(u-v) for u,v in zip(gamma,w))/2
    if A<=0.2:
        assert abs(Z*exp(-A*v*v)*sqrt(A/pi)-1)<1e-8
    if A>20:
        assert abs(gamma[q]-1/(1+exp(-2*A*(theta-0.5))))<1e-9
    print(f"{q:5d} {A:11.5f} {theta:10.7f} {abs(c-c0):10.3e} {discrepancy:10.3e}")
    return abs(c-c0),discrepancy


if __name__=="__main__":
    print("    q           A      theta  |B-b| / m   TV(w,g)")
    for params in (
        lambda q:(1/sqrt(q),1/3),lambda q:(2,1/3),
        lambda q:(q,0.5+1/(2*q)),lambda q:(q,0.5),
    ):
        results=[check(q,*params(q)) for q in (64,512,4096,32768)]
        assert max(results[-1])<0.001
        assert max(results[-1])<max(results[0])
