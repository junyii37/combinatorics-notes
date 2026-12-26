"""Independent integer certificate for a local window of balanced spiders.

Usage: python3 verify_window.py  (standard library, Python 3.10+).
All comparisons and all bounds use integers or fractions.
"""
from fractions import Fraction as Q
from math import comb

S = 10**22
K = 2100
R = 16
BASE = 17363
DEPTH = 1100
A, PANELS = BASE-540, 125
W = 24                           # bytes per packed coefficient
OFFSETS = [0, 20, 40, 58, 75, 91, 104, 114, 122, 126, 128]
NODES = sorted(set(OFFSETS) | {-x for x in OFFSETS})


def quadrature():
    """Exact weights on [-6,6] integrating degree at most 20."""
    nodes = [Q(6*x, 128) for x in NODES]
    weights = []
    for x in nodes:
        poly = [Q(1)]
        for y in nodes:
            if x != y:
                poly = [(a-y*b)/(x-y) for a,b in zip([0]+poly, poly+[0])]
        weights.append(sum(c*12*6**k/(k+1) for k,c in enumerate(poly) if k%2==0))
    if min(weights) <= 0:
        raise ArithmeticError('a nonpositive weight')
    for k in range(21):
        moment = sum(c*x**k for c,x in zip(weights,nodes))
        if moment != Q(12*6**k*(1-k%2), k+1):
            raise ArithmeticError('quadrature moment')
    # Cauchy bound on a disc of radius 96 around the panel centre.
    if R*96**2 >= 5*2*(A-96) or R > 16:
        raise ArithmeticError('wrong analytic bound')
    error = 2*12*PANELS*15*3**5*Q(1,16)**21*Q(16,15)
    # Round down positive weights. Apply the error only once per integrated mass.
    return [(x, int(c*S)) for x,c in zip(nodes,weights)], int(error*S)+1


def poisson(t):
    """Lower bounds at scale S on masses near BASE and the required tails."""
    a,b = t.numerator,t.denominator
    m = a//b
    if not (0 <= m-K <= BASE-1-DEPTH and BASE+1 <= m+K):
        raise ValueError('expand Poisson window')
    # Relative mass at the mode. Moving outwards both ratios are <= 1.
    vals = [0]*(2*K+1)
    u = v = vals[K] = 10**34
    for k in range(1,K+1):
        u = vals[K-k] = u*((m-k+1)*b)//a
        v = vals[K+k] = v*a//((m+k)*b)
    # Dominating ratios at the two ends give geometric tail bounds.
    above = sum(vals) + K*(K+1)
    above += (u+K)*a//(a-(m-K)*b)+1
    above += (v+K)*((m+K+1)*b)//((m+K+1)*b-a)+1
    i = BASE-m+K
    vals_out = [w*S//above for w in vals[i-1-DEPTH:i+1]]
    F = sum(vals[i+1:])*S//above      # at shape BASE+1
    return vals_out, [F+vals_out[-1]+vals_out[-2],F+vals_out[-1],F]


def integrate(cases):
    """Accumulate positive quadrature sums packed into independent lanes."""
    nodes, err = quadrature()
    density = {(l,b,i):0 for l,b in cases for i in (0,1)
               if (b if i else R-b)}
    if (12*PANELS*R*S*S).bit_length() > 8*W:
        raise ArithmeticError('packed digits may carry')
    for j in range(PANELS):
        for shift,weight in nodes:
            t = A+6+12*j+shift
            p,F = poisson(t)
            # The packed low digit represents the smallest Poisson count.
            pack = int.from_bytes(b''.join(v.to_bytes(W,'little') for v in p),'little')
            powers = [[pow(v,k) for k in range(R+1)] for v in F]
            for key in density:
                l,b,i = key
                m = l-BASE+1
                short,long = R-b-1+i,b-i
                factor = 0
                if short:
                    factor += short*p[m-3]*powers[m][short-1]*powers[m+1][long]
                if long:
                    factor += long*p[m-2]*powers[m][short]*powers[m+1][long-1]
                density[key] += pack*(weight*factor//S**(R-1))
    for key,total in density.items():
        l,b,i = key
        block = total.to_bytes(W*(DEPTH+2),'little')
        values = [int.from_bytes(block[k:k+W],'little') for k in range(0,len(block),W)]
        idx = l+i-(BASE-1-DEPTH)
        density[key] = [0]+[max(0,values[idx-d]//S-err) for d in range(1,DEPTH+1)]
    return density


def binomial(masses):
    """Horner evaluation at (1+z)/2, rounding coefficients down."""
    q = [masses[-1]]
    for w in reversed(masses[:-1]):
        q = [w+q[0]//2]+[(a+b)//2 for a,b in zip(q,q[1:])]+[q[-1]//2]
    return q


def collision(density,l,b):
    hub = arm_norm = peak = rest = 0
    for i,n in enumerate((R-b,b)):
        if n == 0:
            continue
        q = binomial(density[l,b,i])
        hub += n*q[0]
        peak = max(peak,max(q[1:]))
        arm_norm += n*sum(x*x for x in q[1:])
        rest += n*sum(q[1:])
    residual = S-hub-rest
    if residual < 0:
        raise ArithmeticError('excess mass')
    lower = hub*hub+arm_norm
    return lower, lower+residual*(residual+2*max(peak,hub)), residual


def main():
    cases = [(l,b) for l in (BASE-1,BASE) for b in range(R)]
    density = integrate(cases)
    # Keep path collision in a fixed-point enclosure using the binomial recurrence.
    n = R*(BASE-1)
    p = q = comb(2*n,n)*S//(4**n)
    q += 1
    for l,b in cases:
        if n != R*l+b:
            raise ArithmeticError('case ordering')
        lo,hi,rem = collision(density,l,b)
        if hi < p*S:
            sign = '<'
        elif lo > q*S:
            sign = '>'
        else:
            raise ArithmeticError('inconclusive bound')
        if (sign == '<') != (l == BASE and b in (0,15)):
            raise ArithmeticError('unexpected sign')
        left,right = (lo-q*S)*10**15//S**2,(hi-p*S)*10**15//S**2+1
        print(f'N={n}  b={b:2d}  C(T) {sign} C(P)  gap*10^15 in [{left},{right}]  residual*10^22={rem}')
        p = p*(2*n+1)//(2*n+2)
        q = q*(2*n+1)//(2*n+2)+1
        n += 1
    print('PASS  all 32 comparisons by integer bounds')


if __name__ == '__main__':
    main()
