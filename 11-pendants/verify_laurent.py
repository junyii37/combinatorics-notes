"""Exact arithmetic checks for the upper half of the Laurent-power array."""

from collections import Counter
from itertools import combinations_with_replacement


def multiply(f, g):
    out = [0] * (len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i+j] += a*b
    return out


def array(weights, n):
    B = [1]
    for a in weights:
        B = multiply(B, (1, a))
    powers = [[1]]
    for _ in range(n):
        powers.append(multiply(powers[-1], B))
    return B, powers


def transfer(e, n):
    """Use z*d/dz of -log(1-H) to compute G without rational arithmetic."""
    d = len(e)-2
    terms = [(i, j, e[i+j]) for i in range(1, d+1)
             for j in range(1, d+2-i)]
    G = [[0]*(n+1) for _ in range(d*n+1)]
    for s in range(1, d*n+1):
        for t in range(1, n+1):
            if t < len(e)-s:
                G[s][t] = t*e[s+t]
            G[s][t] += sum(w*G[s-i][t-j] for i, j, w in terms
                           if i < s and j < t)
    return G


def bareiss(rows):
    """Fraction-free determinant with row pivoting."""
    m = [list(row) for row in rows]
    prev = sign = 1
    for i in range(len(m)-1):
        if m[i][i] == 0:
            pivot = next((j for j in range(i+1, len(m)) if m[j][i]), None)
            if pivot is None:
                return 0
            m[i], m[pivot] = m[pivot], m[i]
            sign = -sign
        for j in range(i+1, len(m)):
            for k in range(i+1, len(m)):
                x = m[j][k]*m[i][i]-m[i][k]*m[j][i]
                m[j][k], rest = divmod(x, prev)
                assert rest == 0
        prev = m[i][i]
    return sign*m[-1][-1]


def check_kernel(weights, n, counts):
    e, powers = array(weights, n)
    G = transfer(e, n)
    d = len(weights)-1
    rows = [f[l:]+[0]*(d*(n-l)+n) for l, f in enumerate(powers)]
    for t in range(1, d):
        assert G[1][t]*G[2][t+1] > G[1][t+1]*G[2][t]
    for l in range(1, n+1):
        for s in range(1, d*n+1):
            assert rows[l][s] == sum(G[s][t]*powers[l][l-t] for t in range(1, l+1))
            counts["transfer identities"] += 1
    for l in range(n):
        for s in range(0, d*l+1):
            for size in range(2, min(6, n-l+1)+1):
                v = bareiss([row[s:s+size] for row in rows[l:l+size]])
                assert v > 0, (weights, l, s, size, v)
                counts[f"minors of order {size}"] += 1
    counts["lists"] += 1
    return powers


def check_family(weights, n, powers, counts):
    # The breakpoint family covers geometric, binomial and mixed inputs.
    # Test both endpoints and the midpoint of each parameter interval.
    for m in range(1, n+1):
        lo, hi = (n-m)*m, (n-m+1)*(m+1)
        denom = 2*m*(m+1)
        for numerator in (2*lo, lo+hi, 2*hi):
            if not numerator:
                continue
            p = [1]
            multiples = [1]
            for j in range(1, n+1):
                if numerator*j <= denom*(n-j+1):
                    u, v = numerator, denom
                else:
                    u, v = n-j+1, j
                p.append(p[-1]*u)
                multiples.append(multiples[-1]*v)
            p = [x*(multiples[-1]//z) for x, z in zip(p, multiples)]
            assert all(p[j]**2 >= p[j-1]*p[j+1] for j in range(1, n))
            assert all((j+1)*p[j+1] <= (n-j)*p[j] for j in range(n))
            out = [0]*(len(weights)*n+1)
            for j, w in enumerate(p):
                for k, x in enumerate(powers[n-j]):
                    out[j+k] += w*x
            assert all(y*y > x*z for x, y, z in zip(out, out[1:], out[2:]))
            counts["comparison outputs"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are checked.")
    counts = Counter()
    n = 8
    for b in range(2, 8):
        for weights in combinations_with_replacement((1, 2, 5, 19), b):
            powers = check_kernel(weights, n, counts)
            for size in (3, 6, n):
                check_family(weights, size, powers, counts)
    for weights in [(1, 2**20, 2**40), (1, 1, 1, 1, 1, 10**15),
                    (1, 3, 17, 23, 67, 101, 4096, 8191)]:
        powers = check_kernel(weights, n, counts)
        check_family(weights, n, powers, counts)
    for name in sorted(counts):
        print(f"  {name}: {counts[name]}")
    print("PASS. Laurent coefficients, transfer, consecutive minors and sampled inputs.")


if __name__ == "__main__":
    main()
