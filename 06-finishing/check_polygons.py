"""Check the exact simplex results against all pairwise intersections of lines."""
from fractions import Fraction
from itertools import combinations
from random import Random

from reconstruct_diverging import Simplex


def vertices(rows):
    """All vertices, including those of lower-dimensional intersections."""
    for (a, b, c), (d, e, f) in combinations(rows, 2):
        det = a*e - d*b
        if not det:
            continue
        x = Fraction(c*e - f*b, det)
        y = Fraction(a*f - d*c, det)
        if all(g*x + h*y <= i for g, h, i in rows):
            yield x, y


def main():
    rng = Random(1234567)
    feasible = extrema = 0
    tests = 3000
    for _ in range(tests):
        # The square bounds ensure every nonempty intersection has a vertex.
        rows = [(-1, 0, 0), (0, -1, 0), (1, 0, 1), (0, 1, 1)]
        for _ in range(rng.randrange(8)):
            rows.append(tuple(rng.randrange(-8, 9) for _ in range(3)))
        points = set(vertices(rows))
        try:
            lp = Simplex(2, [({0: a, 1: b}, c) for a, b, c in rows])
        except ValueError as err:
            assert not points and "Infeasible" in str(err), (points, rows, err)
            continue
        assert points
        feasible += 1
        for j in (1, 0, 1, 0):
            for sign in (-1, 1):
                actual = lp.extremum(j, sign)
                expected = sign*max(sign*v[j] for v in points)
                assert actual == expected, (rows, j, sign, actual, expected)
                extrema += 1
    print("systems", tests, "feasible", feasible, "repeated extrema", extrema)


if __name__ == "__main__":
    main()
