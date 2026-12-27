"""Numerical check of the fourth-order term (N3) using exact arithmetic.

The complement has edges 01, 12, 23, 45, 56, 78, with isolated vertices
from label nine onwards. Compare starts 3, 4, 7 against column zero.
Their complement degrees all equal one. Starts 3 and 4 have one neighbor
of degree two and start 7 has one neighbor of degree one. Start 3 is the
only start at complement distance three from zero, the other distances
being infinite. Formula (N3) predicts
    n^4(P30-P40) = 1+o(1), n^4(P70-P40) = c_n+o(1).
The comparisons through order 11 also use an ungrouped computation.

The floor rounding error of each scaled probability is at most 128/10^18.
"""
from fractions import Fraction as F
from math import factorial, prod

SCALE = 10**18
STARTS = (3, 4, 7)
EDGES = ((0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (7, 8))


def solve(matrix):
    """Solve a system with one or more right hand sides."""
    a = [list(map(F, row)) for row in matrix]
    for i in range(len(a)):
        pivot = a[i][i]
        assert pivot > 0
        a[i] = [x / pivot for x in a[i]]
        for j in range(len(a)):
            if j != i and a[j][i]:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return [row[len(a):] for row in a]


def adjacency(n):
    graph = [set() for _ in range(n)]
    for x, y in EDGES:
        graph[x].add(y)
        graph[y].add(x)
    return graph


def supports(size):
    for mask in range(1 << (size - 1)):
        free = [i for i in range(1, size) if not (mask >> (i - 1)) & 1]
        if any(i in free for i in STARTS):
            yield free, (-1) ** mask.bit_count()


def full_column(n):
    """Inclusion-exclusion for first hits without any grouping."""
    f = adjacency(n)
    out = {x: F(0) for x in STARTS}
    for free, sign in supports(n):
        mat = [[n - 1 - len(f[i]) if i == j else -int(j not in f[i])
                for j in free] + [int(0 not in f[i])] for i in free]
        for i, (x,) in zip(free, solve(mat)):
            if i in out:
                out[i] += sign * x
    return {i: n**4 * x for i, x in out.items()}


def scaled_column(n):
    """Group the n-9 unexceptional labels using the beta integral.

    On the unmarked labels U, solve (nI - L_F[U,U]) w = adj_H(:,0)
    and (nI - L_F[U,U]) q = 1. The first-hit solution on U has the form
    w + q times the sum of its entries. Restricting w,q to labels 1..8
    gives vectors independent of the number k of marked generic labels.
    Each unmarked generic vertex has w=q=1/n. Thus the first-hit solution
    at a special start i is w_i-q_i plus
    q_i n (1+sum(w)-sum(q))/(xi+k), xi = 9-n sum(q), with sums over
    the remaining special labels only. Inclusion-exclusion over k kills
    the constant and replaces 1/(xi+k) by the beta function B(xi,n-8).
    """
    f = adjacency(9)
    u = n - 9
    assert u >= 1
    fac = factorial(u)
    result = {x: 0 for x in STARTS}
    for free, sign in supports(9):
        mat = [[n - len(f[i]) if i == j else int(j in f[i])
                for j in free] + [int(0 not in f[i]), 1] for i in free]
        w, q = zip(*solve(mat))
        xi = 9 - n * sum(q)
        assert xi > 0
        num, den = xi.numerator, xi.denominator
        beta = F(fac * den ** (u + 1), prod(num + k * den for k in range(u + 1)))
        coeff = sign * n**5 * (1 + sum(w) - sum(q)) * beta
        for i, entry in zip(free, q):
            if i in result:
                result[i] += (SCALE * entry * coeff) // 1
    out = {i: F(x, SCALE) for i, x in result.items()}
    if n <= 11:
        exact = full_column(n)
        assert all(out[i] <= exact[i] <= out[i] + F(128, SCALE) for i in out)
    return out


def c_n(n):
    harmonic = sum(F(1, j) for j in range(1, n))
    return n**2 * (harmonic - 2 + 4 * (harmonic - F(3, 2)) / (n - 3)) / ((n - 2) * (n - 1))


def decimal(value):
    r = round(abs(value) * 10**8)
    assert round((abs(value) + F(128, SCALE)) * 10**8) == r
    assert round((abs(value) - F(128, SCALE)) * 10**8) == r
    return ('-' if value < 0 else '') + f'{r // 10**8}.{r % 10**8:08d}'


if __name__ == '__main__':
    print('order n^4(P30-P40) n^4(P70-P40) c_n n^4(P70-P40)-c_n')
    for n in (10, 11, 16, 32, 64, 128, 256, 512, 1024):
        col = scaled_column(n)
        path = col[3] - col[4]
        degree = col[7] - col[4]
        c = c_n(n)
        assert path > 0 and degree > 0
        print(n, decimal(path), decimal(degree), decimal(c), decimal(degree - c))
