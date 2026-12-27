"""Small numerical illustration of the unequal-degree recovery rule.

Run python3 -B verify_estimator.py beside verify_cuts.py. Only Python's
standard library is required. Inclusion-exclusion is used here just for
convenience on small graphs. Its cost and cancellation grow exponentially.
The proof uses neither this program nor floating-point arithmetic.
"""

from itertools import combinations
from math import exp, fsum

from verify_cuts import finishing


def identity(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def solve(a, b):
    """Gauss-Jordan elimination with partial pivoting."""
    n = len(a)
    rows = [list(map(float, x + y)) for x, y in zip(a, b)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        if abs(rows[i][i]) < 1e-14:
            raise ArithmeticError("Ill-conditioned small example")
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [v - rows[j][i]*w for v, w in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def race(u):
    """Return probabilities, b_ij integrals and log-rate Hessian."""
    r = list(map(exp, u))
    n = len(u)
    v = range(n)
    w = [[] for _ in v]
    b = [[[] for _ in v] for _ in v]
    h = [[[] for _ in v] for _ in v]
    for k in range(1, n + 1):
        for s in combinations(v, k):
            z = fsum(r[i] for i in s)
            sign = (-1)**(k-1)
            for i in s:
                w[i].append(sign*r[i]/z)
            for i, j in combinations(s, 2):
                term = -sign*r[i]*r[j]/z
                b[i][j].append(term)
                h[i][j].append(-term/z)
    w = [fsum(row) for row in w]
    b = [[fsum(b[min(i, j)][max(i, j)]) for j in v] for i in v]
    h = [[fsum(h[min(i, j)][max(i, j)]) for j in v] for i in v]
    for i in v:
        h[i][i] = -fsum(h[i])
    return w, b, h


def fit(p):
    """Damped Newton iteration. Work modulo constant shifts in u."""
    n = len(p)
    u = [0.0]*n
    for _ in range(25):
        w, b, h = race(u)
        err = [wi-pi for wi, pi in zip(w, p)]
        if max(map(abs, err)) < 1e-12:
            return list(map(exp, u)), b, max(map(abs, err))
        step = solve([row[:-1] for row in h[:-1]], [[v] for v in err[:-1]])
        step = [row[0] for row in step] + [0.0]
        for trial in range(16):
            v = [a + 2**(-trial)*d for a, d in zip(u, step)]
            v = [a - fsum(v)/n for a in v]
            if max(map(abs, v)) >= 10:
                continue
            q = race(v)[0]
            if sum((a-b)**2 for a, b in zip(q, p)) < sum(a*a for a in err):
                u = v
                break
        else:
            raise ArithmeticError("No decreasing Newton step")
    raise ArithmeticError("Iteration limit")


def recover(matrix):
    n = len(matrix)
    v = range(n)
    p = [fsum(column)/n for column in zip(*matrix)]
    r, b, residual = fit(p)
    s = solve(matrix, identity(n))
    result = []
    for i in v:
        row = [b[i][j]/(r[i]*p[i]) for j in v]
        assert abs(fsum(row)-1) < 1e-8
        scores = [s[i][j]-fsum(row[k]*s[k][j] for k in v) for j in v]
        threshold = max(scores[j] for j in v if i != j)/2
        result.append({j for j in v if j != i and scores[j] > threshold})
    return result, r, residual


def main():
    print("graph    recovered   fitted rate ratio    true degree ratio")
    for a, b in [(2, 2), (3, 3), (2, 4), (3, 4), (3, 5), (4, 5), (4, 6)]:
        n = a + b
        adj = [{j for j in range(n) if (i < a) != (j < a)} for i in range(n)]
        out, rates, residual = recover(finishing(adj))
        assert residual < 1e-12
        assert (out == adj) == ((a, b) != (2, 2))  # Outcomes for this list only.
        ratio = rates[0]/rates[-1]
        print(f"K({a},{b})   {str(out == adj):<7}         {ratio:.6f}            {b/a:.6f}")


if __name__ == "__main__":
    main()
