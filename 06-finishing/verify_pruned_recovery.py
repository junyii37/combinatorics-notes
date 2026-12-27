"""Local checks for pruned-recovery.md using the Python 3.10+ standard library.

These are finite tests of the geometry and electrical identities. No
simulation or finite test is used in the asymptotic proof.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from reconstruct_terminal import adjacency, core, edge, terminals
from verify_conditional_recovery import (
    classify, connected, eye, graph, lap, pieces, reachable, solve,
)
from verify_forest_recovery import all_graphs, true_edges


def thresholds():
    tests = losses = 0
    for n in range(3,6):
        V = set(range(n))
        for _,g in all_graphs(n):
            if not connected(g,V):
                continue
            for t in range(2,5):
                H = core(g,V,t)
                U = V-H
                assert all(len(g[i]&H)<t for i in U)
                unknown = {e for e in true_edges(g) if set(e)<=U}
                partial = adjacency(n,true_edges(g)-unknown)
                for t2 in range(t,6):
                    assert core(partial,V,t2)==core(g,V,t2)
                    assert terminals(partial,t2)==terminals(g,t2)
                    tests += 1
                    losses += bool(unknown)
    print("peeling thresholds",tests,"with omitted edges",losses)


def planted():
    """A deterministic 10-cube with a nontrivial second deletion.

    Three separate pendant paths are joined to one extra vertex. Another
    chain connects two noncuts. High contacts have Hamming separation four.
    """
    d = 10
    n = 2**d
    cube = set(range(n))
    g = [{x^(1<<j) for j in range(d)} for x in range(n)]
    ports = []
    for x in range(n):
        if all((x^v).bit_count()>=4 for v in ports):
            ports.append(x)
    ports = iter(ports)

    def add(neighbors):
        x = len(g)
        g.append(set(neighbors))
        for y in g[x]:
            g[y].add(x)
        return x

    v = add([next(ports)])
    roots,tail,leaves = [],set(),[]
    for length in (1,2,3):
        root = add([v]+[next(ports) for _ in range(3)])
        roots.append(root)
        for _ in range(length):
            root = add([root])
            tail.add(root)
        leaves.append(root)
    x = add([next(ports) for _ in range(4)])
    y = add([next(ports) for _ in range(4)])
    a = add([x])
    b = add([a,y])

    V = set(range(len(g)))
    high = core(g,V,4)
    low = V-high
    assert low == tail | {a,b}
    U1 = low | set().union(*(g[i] for i in low))
    Y = set(terminals(g,4))
    U2 = V-Y
    assert Y == cube and U2-U1 == {v}
    B,C = map(set,classify(g))
    assert C == (tail-set(leaves)) | set(roots)
    bw = B & U2
    assert bw == set(leaves) | {x,a,b,y,v}
    forest = adjacency(len(g),[e for e in true_edges(g) if set(e)&U2])
    for T in pieces(forest,V):
        assert sum(len(forest[z]) for z in T) == 2*len(T)-2
        assert T & Y

    # Exact trace adjacency by joining boundary vertices of each cut component.
    trace = [row&B for row in g]
    indirect = set()
    for D in pieces(g,C):
        boundary = set().union(*(g[z]&B for z in D))
        for i,j in combinations(boundary,2):
            assert j not in g[i] and edge(i,j) not in indirect
            trace[i].add(j)
            trace[j].add(i)
            indirect.add(edge(i,j))
    checked=0
    for i in Y:
        N = trace[i]
        O = g[i]&B
        E = Y-N-{i}
        assert connected(g,E)
        assert all(g[z]&E for z in Y-{i})
        outside = B-N-{i}
        assert reachable(trace,E,outside) == outside
        outside = B-O-{i}
        assert reachable(trace,outside & Y,outside) == outside
        assert all((trace[z]-{i}) and not (trace[z]-{i})&O for z in O&U2)
        for z in g[i]&Y:
            assert edge(i,z) not in indirect
            assert not (trace[z]&N&U2)
        checked += 1
    print("planted",len(g),"initial lows",len(low),"enlarged",len(U2),
          "cuts",len(C),"trace roots",checked)


def long_branches():
    """A low leaf behind an off-path mark can give a cubic loss.

    Set a high boundary at distance m from a fork. The fork also meets a
    grounded mark by a single edge and a free leaf at distance b. Compare
    currents at the boundary before and after grounding the leaf.
    """
    def current(g,source,grounded):
        active = sorted(set(range(len(g)))-grounded-{source})
        volts = solve(lap(g,active),[[int(source in g[i])] for i in active])
        v = {x:r[0] for x,r in zip(active,volts)}
        return sum(1-v.get(i,0) for i in g[source])

    cases = 0
    for m,b in product(range(1,9),repeat=2):
        high,leaf,mark = 0,m+b,m+b+1
        g = graph(mark+1,[(i,i+1) for i in range(leaf)]+[(m,mark)])
        before = current(g,high,{mark})
        after = current(g,high,{mark,leaf})
        assert before == F(1,m+1)
        assert after-before == F(1,(m+1)*(m*(b+1)+b))
        cases += 1
    print("off-path mark increments",cases)


def radial():
    """Check the high-count radial inequality and a single terminal root."""
    tests = 0
    for minimum in (3,5,23,50):
        theta=F(1,minimum-1)
        for high,low in product(range(minimum-1,minimum+5),(0,1,5,100,10000)):
            assert 1/theta+low+high*theta <= 1+high+low
            tests += 1
        # m high children, then m-1 per deeper level. Arbitrarily many
        # hanging branches off the root have zero steady current.
        for length,h in product(range(1,50),(2,4,12)):
            r = F(0)
            for _ in range(h-1):
                r = (1+r)/(minimum-1)
            resistance = (1+r)/minimum
            chance = resistance/(length+resistance)
            assert chance <= F(1,length*minimum)/(1-theta)
            tests += 1
    print("weighted radial checks",tests)


if __name__ == "__main__":
    thresholds()
    planted()
    long_branches()
    radial()
