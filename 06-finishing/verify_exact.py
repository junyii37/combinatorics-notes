"""Compare all answers on orders 2 through 6 with a labelled census."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path

from reconstruct_exact import candidate_graphs, matches, passes_pair_tests
from reconstruct_conditioned import certified
from reconstruct_fixed import passes_flux_test, reconstruct
from verify_conditional_recovery import connected, finishing, graph
from verify_forest_recovery import all_graphs, true_edges
from verify_siblings import grow


def key(p):
    return tuple(map(tuple, p))


def record(g):
    return tuple(sorted(true_edges(g)))


def reference_table(n, inputs):
    """List labelled graphs independently of the inverse search."""
    truth = defaultdict(set)
    remaining = {record(g) for _, g in all_graphs(n) if connected(g, range(n))}
    if n < 6:
        for edges in remaining:
            truth[key(finishing(graph(n, edges)))].add(edges)
        return truth

    # Use all permutations of each type at order six to avoid solving
    # the same visited-set equations up to 720 times. Each permutation
    # maps a new label to an old one, both for edges and for P.
    assert len(remaining) == 26704
    for g, p in inputs:
        orbit = set()
        for perm in permutations(range(n)):
            edges = tuple((i, j) for i, j in combinations(range(n), 2)
                          if perm[j] in g[perm[i]])
            if edges in orbit:
                continue
            orbit.add(edges)
            remaining.remove(edges)
            matrix = tuple(tuple(p[i][j] for j in perm) for i in perm)
            truth[matrix].add(edges)
    assert not remaining
    return truth


def census():
    reps = [(frozenset(),)]
    for n in range(2, 7):
        reps = grow(reps)
        inputs = [(g, finishing(g)) for g in reps]
        truth = reference_table(n, inputs)
        answers = 0
        checked_fast = 0
        for g, p in inputs:
            assert passes_pair_tests(p, g)
            found = [tuple(edges) for edges in matches(p)]
            assert len(found) == len(set(found))
            assert set(found) == truth[key(p)]
            answers += len(found)
            if n == 6 and any(not any(column) for column in zip(*p)):
                guess, branch = reconstruct(p)
                assert guess == true_edges(g), (record(g), branch, guess)
                checked_fast += 1
        print("order", n, "labelled graphs", sum(map(len, truth.values())),
              "representatives tested", len(reps), "total exact answers", answers)
        if n == 6:
            assert len(reps) == 112 and checked_fast == 56
            print("order 6 fast recovery on representatives with a cut", checked_fast)


def star_and_wheel():
    """A zero column forces a cut even when all the other columns fit."""
    spokes = [(0, i) for i in range(1, 5)]
    wheel = spokes + [(1, 2), (2, 3), (3, 4), (1, 4)]
    p = finishing(graph(5, spokes))
    g = graph(5, wheel)
    assert certified(p, g)
    assert all(row[0] == 0 for row in p)
    assert connected(g, {1, 2, 3, 4})
    assert finishing(g)[1][0] == F(1, 7)
    assert not passes_pair_tests(p, g)
    assert not passes_flux_test(p, wheel)


def sibling_edge():
    """The two-step correction is essential for this false sibling edge."""
    edges = [(0, 1), (0, 2), (0, 3), (3, 4)]
    p = finishing(graph(5, edges))
    g = graph(5, edges + [(1, 2)])
    assert certified(p, g)
    assert connected(g, {0, 3, 4})
    z = 2 * p[1][2] - p[0][2]
    assert z == F(13, 30) < F(1, 2) < z + F(1, 3)
    assert not passes_pair_tests(p, g)


def false_survivor():
    """At six vertices an extra leaf edge meets the corrected bound exactly."""
    spokes = [(0, i) for i in range(1, 6)]
    p = finishing(graph(6, spokes))
    extra = spokes + [(1, 2)]
    g = graph(6, extra)
    assert passes_flux_test(p, extra)
    assert 2 * p[1][2] - p[0][2] + F(1, 5) == F(1, 2)
    assert any(record(h) == tuple(extra) for h in candidate_graphs(p))
    assert finishing(g)[0][1] == F(43, 420) < p[0][1] == F(1, 5)
    assert list(matches(p)) == [spokes]


def cases():
    for n, name in ((5, "fixed-example"), (6, "six-example")):
        rows = json.loads(Path(__file__).with_name(name+".json").read_text())
        p = [[F(x) for x in row] for row in rows]
        expected = ([(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(2,3)] if n == 5 else
                    [(0,1),(0,2),(0,3),(0,4),(1,5),(2,5)])
        assert p == finishing(graph(n, expected))
        assert list(matches(rows)) == [expected]
        pool = list(candidate_graphs(p))
        survivors = [record(g) for g in pool if passes_pair_tests(p, g)]
        assert survivors == [tuple(expected)]
        guess, branch = reconstruct(p)
        assert guess == set(expected)
        if n == 6:
            raw, _ = reconstruct(p, retry=False)
            assert raw == set(expected) | {(1,2)}
            assert certified(p, graph(n, raw)) and not passes_flux_test(p, raw)
            assert branch == "retry LP+2SAT"
            assert {record(g) for g in pool} == {
                tuple(sorted(expected + extra))
                for extra in ([], [(1,2)], [(3,4)], [(1,2), (3,4)])}
            assert finishing(graph(n, raw))[0][1] == F(322,6435)
            assert p[0][1] == F(11,105)
        print(name, "candidates", len(pool), "after pair tests", len(survivors), "exact answers 1",
              "default correct", set(expected) == guess)
    impossible = [[0,1,0],[0,0,1],[1,0,0]]
    assert list(matches(impossible)) == []
    print("Directed cyclic input correctly rejected.")
    print("PASS")


if __name__ == "__main__":
    census()
    star_and_wheel()
    sibling_edge()
    false_survivor()
    cases()
