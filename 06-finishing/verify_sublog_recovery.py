"""Exact local checks for sublog-recovery.md, Python 3.10+.

All computations use integers or rational arithmetic. The finite checks
do not establish the asymptotic statements.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from verify_conditional_recovery import graph, lap, solve


def leakage():
    """Test reflecting and zero left endpoints against the path recurrence."""
    left_free = left_fixed = 0
    for m in range(1,33):
        for r in range(5):
            for leaks in combinations_with_replacement(range(m),r):
                e = [leaks.count(j) for j in range(m)]
                values = [1]
                delta = 0
                for j,x in enumerate(e):
                    delta += x*values[-1]
                    values.append(values[-1]+delta)
                end = values[-1]
                assert end == 1+sum((m-j)*values[j] for j in leaks)
                assert end <= (1+m)**r
                left_free += 1
                if r <= 1 and 0 not in leaks:
                    vals = [0,1]
                    delta = 1
                    for j in range(1,m):
                        delta += e[j]*vals[j]
                        vals.append(vals[-1]+delta)
                    assert vals[-1] == m+sum((m-j)*vals[j] for j in leaks)
                    assert vals[-1] <= (1+m)**2
                    left_fixed += 1
    print("grounded path tests",left_free,"free left",left_fixed,"fixed left")


def grounded():
    """Independently solve path systems with off-path grounded branches."""
    tests = 0
    for m in range(1,8):
        for anchors in combinations_with_replacement(range(m),2):
            for lengths in product((1,2,4),repeat=2):
                edges = [(i,i+1) for i in range(m)]
                n = m+1
                marks = set()
                for start,length in zip(anchors,lengths):
                    prev = start
                    for _ in range(length):
                        edges.append((prev,n))
                        prev = n
                        n += 1
                    marks.add(prev)
                g = graph(n,edges)
                low = sorted(set(range(n))-marks-{m})
                coeff = lap(g,low)
                volts = solve(coeff,[[int(m in g[i])] for i in low])
                v,inc = [1],0
                for j in range(m):
                    inc += anchors.count(j)*v[-1]
                    v.append(v[-1]+inc)
                for j in range(m):
                    assert volts[j][0] >= F(v[j],v[m])
                tests += 1
    print("off-path grounded comparisons",tests)


def radial():
    """Test the high-count supermartingale at each local arrangement."""
    tests = 0
    for minimum in (5,12,30,100):
        for K in range(1,minimum-2):
            theta = F(1,minimum-K-1)
            for d in (minimum,minimum+13,2*minimum):
                for low in range(K+1):
                    assert 1/theta+low+(d-low-1)*theta <= d
                    tests += 1
    print("radial multipliers",tests)


def rates():
    """Test the rooted path correction against finite regular-tree layers."""
    tests = 0
    for k,d,h in product(range(1,60),(4,5,10,32,101,997),(2,3,8,12)):
        resistance = F(1-F(1,d-1)**h,d-2)
        exact = 1/(k+resistance)
        approx = F(1,k)-F(1,k*k*d)
        assert abs(exact-approx)*k*k*d*d <= 4
        tests += 1
    print("two-term radial corrections",tests)


def lengths():
    """Verify the integer optimization gaps, including midpoint cases."""
    tests = 0
    for a in range(1,20):
        for L in range(2*a,80*a+1):
            left,r = divmod(L,2*a)
            J = {left,left+int(r>0)}
            T = max(j*(L-j*a) for j in J)
            for k in range(1,L//a+2):
                gap = T-k*(L-k*a)
                assert gap >= 0
                if k not in J:
                    assert gap >= a
                tests += 1
    print("integer length gaps",tests)


if __name__ == "__main__":
    leakage()
    grounded()
    radial()
    rates()
    lengths()
