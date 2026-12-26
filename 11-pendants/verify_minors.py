"""Exhaust all minors of selected finite submatrices, including gapped ones.

We use a signed permutation expansion by dynamic programming. This differs
from the fraction-free elimination in verify_laurent.py. For G we also
invert the triangular matrix of negative coefficients directly.
"""

from collections import Counter
from itertools import combinations

from verify_laurent import array, transfer


def minors(matrix, row_ids, col_ids, supported, counts):
    """Each determinant expands along its last row using the preceding layer."""
    # Subsets of the rows and columns use positions in the ambient matrix.
    previous = {((), ()): 1}
    for order in range(1, min(len(row_ids), len(col_ids))+1):
        layer = {}
        for rows in combinations(row_ids, order):
            for cols in combinations(col_ids, order):
                value = 0
                for j, col in enumerate(cols):
                    sign = 1 if (order-1-j) % 2 == 0 else -1
                    value += sign*matrix[rows[-1]][col]*previous[
                        rows[:-1], cols[:j]+cols[j+1:]]
                allowed = all(supported(i, j) for i, j in zip(rows, cols))
                assert (value > 0 if allowed else value == 0), (rows, cols, value)
                layer[rows, cols] = value
                counts["positive" if allowed else "zero"] += 1
                if rows[-1]-rows[0]+1 > order or cols[-1]-cols[0]+1 > order:
                    counts["gapped"] += 1
                counts["total"] += 1
        previous = layer


def check(weights, counts):
    d, n = len(weights)-1, 10
    e, powers = array(weights, n)
    K = [row[i:]+[0]*(d*(n-i)) for i, row in enumerate(powers)]
    G = transfer(e, n)
    # K[l,s] = sum_t K[l,-t]*G[s,t]. The last coefficient K[l,-l] is 1.
    for s in range(1, d*n+1):
        recovered = [0]
        for i in range(1, n+1):
            x = K[i][s]-sum(powers[i][i-t]*recovered[t] for t in range(1, i))
            recovered.append(x)
            assert x == G[s][i]
            if s <= n:
                assert s*x == i*G[i][s]

    first = tuple(range(8))
    pos = tuple(range(1, 9))
    far = (1, 2, 3, 4, 6, 7, 9, 10)
    offsets = (1, 2, 4, 5, 6, 7, 8, 10) if d == 1 else (
        1, 2, 4, d+4, 4*d, 6*d+1, 8*d, 10*d)
    # At d=2 the two middle values d+4 and 4*d are 6 and 8.
    assert all(i < j for i, j in zip(offsets, offsets[1:]))
    for I, J in ((first, first), (far, offsets)):
        minors(K, I, J, lambda i, j: j <= d*i, counts["K"])
    for I, J in ((pos, pos), (offsets, far)):
        minors(G, I, J, lambda i, j: j <= d*i and i <= d*j, counts["G"])


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    counts = {"K": Counter(), "G": Counter()}
    cases = [(1, 1), (2, 11), (1, 1, 1), (1, 2, 5), (1, 3, 11, 19),
             (1, 2, 2, 3, 8), (1, 1, 1, 5, 7, 13), (1, 2**20, 2**40)]
    for weights in cases:
        check(weights, counts)
    for key, c in counts.items():
        print(f"{key}: {c['total']} minors, {c['gapped']} gapped, "
              f"{c['positive']} positive, {c['zero']} zero.")
    print("PASS. All orders 1 to 8, both support tests and the triangular transfer.")


if __name__ == "__main__":
    main()
