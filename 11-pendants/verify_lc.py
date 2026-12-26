#!/usr/bin/env python3
"""Log-concave inputs. Exact polynomial certificates, with no graph list."""
from itertools import combinations_with_replacement
from math import comb


def multiply(f, g):
    h = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i+j] += a*b
    return h


def at(f, k):
    return f[k] if 0 <= k < len(f) else 0


def check_walks():
    """Verify the first-hit recurrence, the ratio comparison and the center."""
    cases = steps = minors = 0
    for b in range(1, 7):
        for sizes in combinations_with_replacement((1, 2, 4, 11), b):
            B = [1]
            for a in sizes:
                B = multiply(B, (1, a))
            rows = [[1]]
            for _ in range(12):
                rows.append(multiply(rows[-1], B))

            def K(l, r):
                return at(rows[l], l-r)

            # Walks with increments 1-i of weight B[i], killed on reaching 1.
            tau = [0]
            alive = {0: 1}
            for d in range(1, len(rows)):
                nxt = {}
                for pos, mass in alive.items():
                    for i, w in enumerate(B):
                        v = pos+1-i
                        nxt[v] = nxt.get(v, 0) + mass*w
                tau.append(nxt.pop(1))
                alive = nxt
                for r in range(d):
                    assert K(d, r+1) == sum(tau[i]*K(d-i, r) for i in range(1, d+1))
                    steps += 1
                    assert K(d-1, r)*K(d, r+1) > K(d-1, r+1)*K(d, r)
                    minors += 1
            # Any nonnegative combination has a strict central inequality
            # if at least one positive-length row has positive weight.
            if b >= 2:
                for l in range(1, len(rows)):
                    for m in range(1, len(rows)):
                        assert K(l, 0)*K(m, 0) > K(l, -1)*K(m, 1)
            cases += 1
    print(f"Walk checks. {cases} lists, {steps} first-hit identities, {minors} strict minors.")


def kernel(n, b, k):
    """Columns for positions k-1,k,k+1, omitting identically zero triples."""
    end = min(n, (n*b-k+1)//(b-1))
    triples = []
    for j in range(end+1):
        row = b*(n-j)
        h = k-j
        triples.append((comb(row, h-1), comb(row, h), comb(row, h+1)))
    for j in range(end):
        a, x, _ = triples[j]
        c, y, _ = triples[j+1]
        assert x*c > y*a
    for j in range(end-1):
        a, x, u = triples[j]
        c, y, v = triples[j+1]
        d, z, w = triples[j+2]
        # The two consecutive secant slopes increase with the argument.
        assert (u*c-v*a)*(y*d-z*c) > (v*d-w*c)*(x*c-y*a)
    return triples


def positive_prefixes(triples, n, m, choose):
    """Test the whole interval 0 <= r <= (n-m+1)/m.

    On the required subinterval the comparison input has a geometric
    prefix and a binomial tail. Clear the common denominator C(n,m),
    and substitute r = (n-m+1) z / m. Multiply each of the three
    polynomials by m^m before taking the determinant.
    """
    p = n-m+1
    raw = [tuple(v*choose[m]*p**j*m**(m-j) for v in row)
           for j, row in enumerate(triples[:m])]
    if len(triples) > m:
        raw.append(tuple(p**m * sum(choose[j]*triples[j][h]
                                     for j in range(m, len(triples)))
                         for h in range(3)))
    # Trailing zeros need no storage. Use symmetry to combine the two
    # orders of the same pair of indices before summing equal powers.
    coeff = [0]*(2*len(raw)-1)
    for i, (a, b, c) in enumerate(raw):
        coeff[2*i] += b*b-a*c
        for j in range(i):
            u, v, w = raw[j]
            coeff[i+j] += 2*b*v-a*w-c*u
    partial = 0
    for power, term in enumerate(coeff):
        partial += term
        assert partial > 0, (n, m, power)
    return len(coeff)


def certify(max_n, max_b):
    cases = positions = sums = 0
    for b in range(3, max_b+1):
        count = 0
        for n in range(1, max_n+1):
            choose = [comb(n, i) for i in range(n+1)]
            for k in range(n+1, n*b):
                triples = kernel(n, b, k)
                for m in range(1, n+1):
                    sums += positive_prefixes(triples, n, m, choose)
                    count += 1
                positions += 1
        print(f"b={b}, 1 <= n <= {max_n}. {count} determinant polynomials certified.")
        cases += count
    print(f"PASS. {positions} positions, {cases} polynomials, {sums} positive prefix sums.")
    print("Every real a >= 1 is covered, for the indicated n and b.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    check_walks()
    certify(30, 10)
