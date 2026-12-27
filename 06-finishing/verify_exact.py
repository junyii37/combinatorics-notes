"""Compare all answers on orders 2 through 5 with a labelled census."""
from collections import defaultdict
from fractions import Fraction as F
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


def census():
    reps = [(frozenset(),)]
    for n in range(2, 6):
        truth = defaultdict(set)
        for _, g in all_graphs(n):
            if connected(g, range(n)):
                p = finishing(g)
                truth[key(p)].add(record(g))
        reps = grow(reps)
        answers = 0
        for g in reps:
            p = finishing(g)
            found = [tuple(edges) for edges in matches(p)]
            assert len(found) == len(set(found))
            assert set(found) == truth[key(p)]
            answers += len(found)
        print("order", n, "labelled graphs", sum(map(len, truth.values())),
              "representatives tested", len(reps), "total exact answers", answers)

    # At order six check the necessary conditions independently of
    # candidate generation, with the visited-set recursion as oracle.
    reps = grow(reps)
    assert len(reps) == 112
    for g in reps:
        assert passes_pair_tests(finishing(g), g)
    print("order 6 true graphs passing pair tests", len(reps))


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
    sibling_edge()
    cases()
