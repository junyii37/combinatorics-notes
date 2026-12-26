"""Exclude balanced spiders with many arms below a specified edge bound.
All comparisons use integers. See hubs.md for the proof.
"""
from math import isqrt

R, LIMIT = 30, 277807
S = 10**10
K, SCALE = 1250, 10**27
STEP = 2


def poisson(t):
    """Relative Poisson weights at counts t-j and upper normalizers."""
    j = min(t,K)
    a = [0]*(j+1)
    u = v = a[0] = SCALE
    total = SCALE
    for k in range(1,K+1):
        if k <= j:
            u = a[k] = u*(t-k+1)//t
            total += u
        v = v*t//(t+k)
        total += v
    lower_error = K*(K+1)//2
    if t>K:
        lower_error += (u+K)*t//K+1
    total += K*(K+1)//2+lower_error
    total += (v+K)*(t+K+1)//(K+1)+1
    return a,total,lower_error


def main():
    C = LIMIT//R
    power = S**(R-1)
    gh = [0]*(C+1)
    gd = [(i+1)*S for i in range(C+1)]
    hub = [0]*(C+1)
    mean = [(i+1)*S*S for i in range(C+1)]
    for t in range(1,C+5*isqrt(C)+1):
        a,total,error = poisson(t)
        sums = acc = 0
        for j in reversed(range(len(a))):
            c = t-j
            sums += a[j]
            acc = (acc+a[j])//2
            if c<1 or c>C or j>5*isqrt(c) or j%STEP:
                continue
            p = (sums-a[j])*S//total
            h = max(gh[c],acc*S//(sums+error))
            d = min(gd[c], (c+1-t)*S+t*(a[j]+K)*S//sums+1)
            survival = S - ((S-p)**(R-1)*(S+(R-1)*p)+power-1)//power
            hub[c] += (h-gh[c])*survival
            mean[c] -= (gd[c]-d)*survival
            gh[c],gd[c] = h,d

    worst = None
    for c in range(1,C+1):
        u = S*S
        # hub[c]/u <= true hub mass, mean[c]/u >= expected remaining length.
        m = u-1-isqrt(isqrt(100*u**4//(314*R*c)))
        h = hub[c]
        if m<=0 or mean[c]<=m:
            raise ArithmeticError('invalid first-moment bounds')
        # C(T) >= (A + B/r)/Z unless the true hub mass already suffices.
        A = 9*h*h*(mean[c]-m)
        B = 8*m**3
        Z = 9*u*u*(mean[c]-m)
        # Minimize r(A+B/r)^2 over R <= r <= LIMIT/c.
        if A*R>=B:
            w = (A*R+B)**2*314*c*10**8//(100*R*Z*Z)
        elif A*LIMIT<=B*c:
            w = (A*LIMIT+B*c)**2*314*10**8//(100*LIMIT*Z*Z)
        else:
            w = 4*A*B*314*c*10**8//(100*Z*Z)
        if w<=10**8:
            print('insufficient margin', c, w,flush=True)
        worst = min(worst or (w,c),(w,c))
    print(f'minimum second-branch test statistic >= {worst[0]}/10^8 at c={worst[1]}')
    if worst[0]<=10**8:
        raise ArithmeticError('too small')
    print(f'PASS  arms >= {R}, edges <= {LIMIT}, all {C} minimum lengths')


if __name__ == '__main__':
    main()
