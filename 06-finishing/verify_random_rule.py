"""End-to-end checks for reconstruct_random.py, including finite failures."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations

from reconstruct_random import Infeasible, maximize_sum, reconstruct
from verify_cuts import connected, finishing
from verify_window_recovery import graph


def optimizer_examples():
    # A nonintegral optimum requiring a feasibility phase.
    lhs = [({0: 2, 1: 1}, 2), ({1: 2, 0: 1}, 2), ({1: -1}, Q(-1, 2))]
    assert maximize_sum(2, lhs) == [Q(2, 3), Q(2, 3)]
    for k in range(1, 13):
        c = Q(2*k-1, 2*k)
        assert maximize_sum(1, [({0: 1}, c), ({0: -1}, -c)]) == [c]
        try:
            maximize_sum(1, [({0: 1}, c), ({0: -1}, -1)])
        except Infeasible:
            pass
        else:
            raise AssertionError("An infeasible problem was accepted.")
    print("optimizer examples 13 optimal, 12 infeasible")


def check(e, p):
    recovered, branch = reconstruct(p)
    if branch == "cuts":
        assert recovered == e
    return branch, recovered == e


def small():
    for n in range(3, 6):
        pairs = list(combinations(range(n), 2))
        counts = Counter()
        short = Counter()
        for mask in range(1 << len(pairs)):
            e = {pair for j, pair in enumerate(pairs) if mask >> j & 1}
            a = graph(n, e)
            if connected(a, set(range(n))):
                p = finishing(a)
                counts[check(e, p)] += 1
                other, branch = reconstruct(p, one_inverse=True)
                short[branch, other == e] += 1
        total = sum(counts.values())
        right = sum(c for (_, ok), c in counts.items() if ok)
        print("order", n, "tested", total, "recovered", right, "other", total-right)
        for label in ("inverse", "cuts", "linear", "outside"):
            t = counts[label, True]+counts[label, False]
            if t:
                print(f"  {label} {counts[label, True]}/{t}")
        assert all(short["inverse", ok] == counts["inverse", ok] for ok in (True, False))
        print("  one inverse", short["inverse", True]+short["selected", True],
              "of", total, "selected successes", short["selected", True])


def examples():
    # K_m missing the edges of an induced path, with one extra leaf at 0.
    for m in (5, 6, 7):
        e = set(combinations(range(m), 2))
        e.difference_update((j, j+1) for j in range(1, m-1))
        e.add((0, m))
        branch, ok = check(e, finishing(graph(m+1, e)))
        print("path complement with leaf, order", m+1, branch, "recovered", ok)
    e = set(combinations(range(4), 2)) | {(0, 4)}
    branch, ok = check(e, finishing(graph(5, e)))
    assert branch == "linear" and ok
    e = {(i, i+1) for i in range(6)} | {(0, 6)}
    a = graph(7, e)
    candidate, branch = reconstruct(finishing(a))
    assert branch == "inverse" and candidate == set(combinations(range(7), 2))
    print("K4 plus leaf recovered, C7 interpreted as K7")
    for n, e, expected in (
        (6, {(3, 4)} | {(i, 5) for i in range(5)}, "selected"),
        (6, {(i, j) for i in range(3) for j in range(3, 6)}, "inverse"),
        (8, {(i, j) for i, j in combinations(range(8), 2)
             if (i ^ j).bit_count() == 1}, "inverse"),
    ):
        candidate, branch = reconstruct(finishing(graph(n, e)), one_inverse=True)
        assert branch == expected and candidate == e
    print("one inverse recovered a triangle with three leaves at a vertex, K3,3 and the cube")


if __name__ == "__main__":
    optimizer_examples()
    small()
    examples()
