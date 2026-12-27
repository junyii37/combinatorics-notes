"""Construct Section 20 trees. The theorem is asymptotic, with no finite cutoff.

python3 degree_tree.py 1000000000             # compressed representation
python3 degree_tree.py 1000000000 --threshold 50  # Section 21 choice
python3 degree_tree.py 10000 --degree 4 --edges  # every edge, vertices 0..n
"""

from argparse import ArgumentParser
from fractions import Fraction
from math import log


def constant(d):
    """The core collision constant C_d in (45)."""
    if d < 3:
        raise ValueError("degree must be at least three")
    q = d - 1
    return Fraction(q*(q**4 + 4*q**3 + 4*q*q + 4*q + 1),
                    (q-1)*(q+1)**2*(q*q+q+1))


def range_arms(n, m, d=3):
    """Choose r for a whole range 1..m as in (52), for m growing and o(sqrt(n))."""
    if m < 1 or n < d or d < 3:
        raise ValueError("require positive threshold and 3 <= degree <= number of edges")
    scale = n*(2*m-1)**2 / (2*m*m-2*m+1)**2
    if scale <= 1:
        raise ValueError("the Section 21 scale L must be greater than one")
    target = (3*scale / (8*log(scale)))**(1/3)
    return max(d, min(round(target), (n+2)//2))


def construct(n, d=3, arms=None):
    """Return core parent indices and (attachment, length) pairs for n edges."""
    if not 3 <= d <= n:
        raise ValueError("require 3 <= degree <= number of edges")
    if arms is None:
        target = (3*n / (8*log(n)*float(constant(d))**2))**(1/3)
        arms = max(d, min(round(target), (n+2)//2))
    if not d <= arms <= n:
        raise ValueError("require degree <= arms <= number of edges")
    parent = [-1]
    counts = [arms]
    bases = []
    for v, total in enumerate(counts):
        slots = d if v == 0 else d-1
        small, extra = divmod(total, slots)
        for i in range(min(slots, total)):
            size = small + (i < extra)
            if size == 1:
                bases.append(v)
            else:
                parent.append(v)
                counts.append(size)
    assert len(bases) == arms and len(parent) < arms
    unit, extra = divmod(n - len(parent) + 1, arms)
    if unit < 1:
        raise ValueError("not enough edges to attach this many arms")
    return parent, [(v, unit + (i < extra)) for i, v in enumerate(bases)]


def edges(parent, paths):
    """Stream an unweighted edge list, with each child preceded by its parent."""
    for v in range(1, len(parent)):
        yield parent[v], v
    fresh = len(parent)
    for u, length in paths:
        for _ in range(length):
            yield u, fresh
            u = fresh
            fresh += 1


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="total edge count")
    parser.add_argument("--degree", type=int, default=3)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--arms", type=int, help="override the asymptotic choice")
    choice.add_argument("--threshold", type=int, help="use the Section 21 range choice")
    parser.add_argument("--edges", action="store_true", help="print all n edges")
    args = parser.parse_args()
    try:
        arms = args.arms
        if args.threshold is not None:
            arms = range_arms(args.n, args.threshold, args.degree)
        parent, paths = construct(args.n, args.degree, arms)
    except ValueError as error:
        parser.error(str(error))
    if args.edges:
        for u, v in edges(parent, paths):
            print(u, v)
        return
    print("edges", args.n, "maximum degree", args.degree,
          "core vertices", len(parent), "arms", len(paths))
    for v in range(1, len(parent)):
        print("core", parent[v], v)
    for u, length in paths:
        print("arm", u, length)


if __name__ == "__main__":
    main()
