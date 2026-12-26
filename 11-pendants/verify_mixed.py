"""Exact finite checks for mixed pendant sizes (Python 3.10+, no dependencies).

For B = prod_i (1 + a_i x), put A = B^m and D = x B^(m-1).
Write Delta(A + u D) = Delta(A) - u L + u^2 Delta(D) at a fixed index.
The uniform threshold is u < 5m. The proof gives Delta(A) >= 6m L for
m >= 2. These checks complement the all-parameter argument.
"""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, lcm


def choose(n, r):
    return comb(n, r) if 0 <= r <= n else 0


def cross_count(ell, z):
    s = 2 * ell - z
    return choose(s, ell - 1) + choose(s, ell + 1) - 2 * choose(s, ell)


def catalan(ell):
    return comb(2 * ell, ell) // (ell + 1)


def check_scalar_bound():
    pairs = 0
    for ell in range(2, 141):
        for z in range(2 * ell + 1):
            k = cross_count(ell, z)
            assert k * ell * (ell + 1) == (
                choose(2 * ell - z, ell - 1) * (z * (z + 1) - 2 * (ell + 1))
            )
            assert 12 * ell * max(k, 0) <= z * (z + 1) * catalan(ell)
            pairs += 1
    assert cross_count(0, 0) == -2
    assert [max(cross_count(1, z), 0) for z in range(3)] == [0, 0, 1]
    print(f"Scalar bound: {pairs} pairs with 2 <= ell <= 140, plus ell = 0, 1.")


def add_product(out, left, right, sign):
    """Monomial key = (mask of squared variables, mask of linear variables)."""
    for x in left:
        for y in right:
            out[x & y, x ^ y] += sign


def check_marks():
    instances = transfers = 0
    # Slot (i,t) denotes copy t of factor i. Mark one slot per factor independently.
    for b, m in ((1, 2), (2, 2), (3, 2), (4, 2), (2, 3), (3, 3)):
        n = b * m
        a = [[] for _ in range(n + 1)]
        for mask in range(1 << n):
            a[mask.bit_count()].append(mask)
        unit = lcm(*range(1, b + 1))  # common denominator for splitting charges
        for j in range(1, n):
            delta = Counter()
            add_product(delta, a[j], a[j], 1)
            add_product(delta, a[j - 1], a[j + 1], -1)
            for (_, singles), coeff in delta.items():
                assert coeff == catalan(singles.bit_count() // 2)

            total = Counter()
            for marks in product(range(m), repeat=b):
                marked = sum(1 << (i * m + t) for i, t in enumerate(marks))
                # D has an extra factor x and excludes every marked slot.
                d = [[]] + [[s for s in level if not s & marked] for level in a]
                cross = Counter()
                add_product(cross, a[j + 1], d[j - 1], 1)
                add_product(cross, a[j - 1], d[j + 1], 1)
                add_product(cross, a[j], d[j], -2)

                moved = Counter()
                for (doubles, singles), coeff in cross.items():
                    if coeff <= 0:
                        continue
                    eligible = singles & marked
                    assert eligible and not (doubles & marked)
                    share = coeff * (unit // eligible.bit_count())
                    while eligible:
                        bit = eligible & -eligible
                        target = (doubles | bit, singles ^ bit)
                        assert target in delta
                        moved[target] += share
                        transfers += 1
                        eligible ^= bit

                # Test the closed formula against the direct monomial expansion.
                for target in delta:
                    doubles, singles = target
                    expected = 0
                    if (doubles & marked).bit_count() == 1:
                        ell = singles.bit_count() // 2
                        z = (singles & marked).bit_count()
                        expected = max(cross_count(ell, z), 0) * (unit // (z + 1))
                    assert moved[target] == expected
                total.update(moved)
                instances += 1
            for target, coeff in delta.items():
                assert 6 * m * total[target] <= coeff * unit * m**b
    assert transfers > 0
    print(f"Marked monomials: {instances} choices of (b,m,j,marks), "
          f"{transfers} individual transfers.")


def expand(sizes):
    f = [1]
    for a in sizes:
        f = [x + a * y for x, y in zip(f + [0], [0] + f)]
    return f


def minor(f, j):
    return f[j] ** 2 - f[j - 1] * f[j + 1]


def check_polynomials():
    cases = indices = 0
    ties = []
    for b in range(1, 8):
        for sizes in combinations_with_replacement((1, 2, 3, 5, 10, 100), b):
            for m in range(1, 7):
                a = expand(sizes * m)
                d = [0] + expand(sizes * (m - 1)) + [0] * (b - 1)
                u = 5 * m
                f = [x + u * y for x, y in zip(a, d)]
                for j in range(1, b * m):
                    cross = a[j + 1] * d[j - 1] + a[j - 1] * d[j + 1] - 2 * a[j] * d[j]
                    da, dd = minor(a, j), minor(d, j)
                    assert da > 0 and dd >= 0
                    assert da >= (5 if m == 1 else 6 * m) * cross
                    slack = minor(f, j)
                    assert slack == da - u * cross + u * u * dd >= 0
                    if slack == 0:
                        ties.append((m, sizes, j))
                        assert minor([x + (u + 1) * y for x, y in zip(a, d)], j) < 0
                    indices += 1
                cases += 1
    assert ties == [(1, (1,) * b, 2) for b in (4, 5)]
    print(f"Polynomial checks: {cases} blocks and {indices} internal indices.")
    print("Equality at u = 5m in the tested grid: m = 1, b = 4 or 5, "
          "all sizes 1, j = 2. Both fail at u = 6.")


def check_extensions():
    """Enumerate sets directly, then compare with the factored transform."""
    from verify import brute, multiply, strict
    from itertools import combinations

    count = equal = 0
    for n, sizes in ((1, (1, 1, 1)), (2, (1, 2, 3)), (3, (1, 1, 2)),
                     (3, (1, 2)), (3, (1, 1, 1))):
        edges = [sum(1 << i for i in edge) for k in range(2, n+1)
                 for edge in combinations(range(n), k)]
        pendant = []
        total = n
        for root in range(n):
            for size in sizes:
                pendant.append((1 << root) | (((1 << size) - 1) << total))
                total += size
        for mask in range(1 << len(edges)):
            base = [e for i, e in enumerate(edges) if mask >> i & 1]
            p = brute(n, base)
            result = [0] * (n * len(sizes) + 1)
            power = [1]
            for j in reversed(range(n+1)):
                if j < len(p):
                    for k, coefficient in enumerate(power):
                        result[j+k] += p[j] * coefficient
                power = multiply(power, expand(sizes))
            assert result == brute(total, base + pendant)
            assert strict(result)
            if len(set(sizes)) == 1:
                degree = len(result) - 1
                k = degree - len(sizes) + 2
                assert result[k]**2 * comb(degree, k-1) * comb(degree, k+1) < (
                    result[k-1] * result[k+1] * comb(degree, k)**2
                )
                equal += 1
            count += 1
    print(f"Direct counts: {count} extensions, including {equal} Newton violations "
          "for equal sizes.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    check_scalar_bound()
    check_marks()
    check_polynomials()
    check_extensions()
