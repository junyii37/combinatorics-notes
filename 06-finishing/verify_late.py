"""Finite rational checks for late-clocks.md. No limit theorem is inferred."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import lcm, prod

from late_parameters import clock_rates, hit_tables
from verify_forest_recovery import all_graphs, connected


def test_hits():
    """Compare the backwards calculation with forward first-return counts."""
    graphs = labels = checks = cells = 0
    steps = 7
    tolerance = F(1, 3)
    for n in range(2, 6):
        for _, adj in all_graphs(n):
            if not connected(adj, range(n)):
                continue
            graphs += 1
            deg = list(map(len, adj))
            scale = lcm(*deg)
            exact = clock_rates(adj, steps)
            approx = clock_rates(adj, steps, tolerance)
            for i in range(n):
                labels += 1
                mass = {i: 1}
                tables = hit_tables(adj, i, steps-1, 0, scale)
                dropped = hit_tables(adj, i, steps-1, tolerance, scale)
                for ell, ((t, den), (s, sd)) in enumerate(zip(tables, dropped)):
                    assert den == sd == scale**ell
                    assert sum(deg[z]*v for z, v in t.items()) <= (ell+1)*deg[i]*den
                    assert sum(deg[z] for z in s)*tolerance <= (ell+1)*deg[i]
                    for z in range(n):
                        err = t.get(z, 0)-s.get(z, 0)
                        assert 0 <= err <= ell*tolerance*den
                        cells += 1
                    # Forward one step without returning to i.
                    new = defaultdict(int)
                    for z, value in mass.items():
                        for v in adj[z]-{i}:
                            new[v] += value*(scale//deg[z])
                    mass = new
                    assert deg[i]*sum(mass.values()) == scale*(
                        deg[i]*den-sum(t.get(v, 0) for v in adj[i]))
                    checks += 1
                assert F(deg[i]*sum(mass.values()), scale**steps) == exact[i]
                assert 0 <= approx[i]-exact[i] <= deg[i]*(steps-1)*tolerance
    print("connected graphs", graphs, "targets", labels)
    print("first return comparisons", checks, "truncation cells", cells)


def subsets(items):
    items = sorted(items)
    for size in range(len(items)+1):
        for group in combinations(items, size):
            yield frozenset(group)


def test_gaps():
    """A killed walk with an explicit nonconstant positive eigenfunction."""
    live = set(range(15))
    killed = {15, 16}
    g = [2]*3 + [1]*12 + [0]*2
    adj = [set() for _ in g]
    for i in range(3):
        adj[i].update({0, 1, 2}-{i})
    for i in range(3, 15):
        adj[i].update(killed | {(i-3)//4})
        for j in adj[i]:
            adj[j].add(i)
    deg = list(map(len, adj))
    theta = F(2, 3)
    doob = [{j: F(g[j], g[i]*deg[i])/theta for j in adj[i]-killed}
            for i in range(len(live))]
    assert all(sum(row.values()) == 1 for row in doob)
    gaps = hazards = 0
    for marks in subsets({0, 3, 5, 8, 11}):
        if not marks:
            continue
        for z in live-marks:
            orig = {z: F(1)}
            transformed = {z: F(1)}
            for ell in range(10):
                if not transformed:
                    assert not orig
                    break
                d1 = sum(transformed.values())
                d2 = sum(v*g[j] for j, v in orig.items())
                assert d2 == theta**ell*g[z]*d1
                a, b = defaultdict(F), defaultdict(F)
                for j, v in orig.items():
                    for h in adj[j]-killed:
                        a[h] += v/deg[j]
                for j, v in transformed.items():
                    for h, p in doob[j].items():
                        b[h] += v*p
                for i in marks:
                    # Equation (20), compared to the direct transformed kernel.
                    rate = g[i]*sum(orig.get(v, F(0))/deg[v] for v in adj[i])/(theta*d2)
                    assert rate == b.get(i, F(0))/d1
                    hazards += 1
                orig = {j: v for j, v in a.items() if j not in marks}
                transformed = {j: v for j, v in b.items() if j not in marks}
                gaps += 1
    print("surviving gap states", gaps, "individual hazards", hazards)


def test_parent_model():
    """Invert the exceptional inclusions as measures on ordinary subsets."""
    cases = inversions = 0
    for trial in range(1, 7):
        children = set(range(3))
        parents = set(range(3, 6))
        siblings = {6, 7}
        extra = parents | siblings
        q = [F(1, trial+i+1) for i in range(3)]
        q += [q[i]*F(i+1, trial+3) for i in range(3)]
        q += [F(2, trial+5), F(1, trial+5)]
        y = {p: p-3 for p in parents}
        first = prod(1-q[p] for p in parents)
        total = mismatch = ef = ef2 = paired = F(0)
        for d in subsets(children):
            base = prod(q[i] if i in d else 1-q[i] for i in children)
            f = prod(1-q[p]/q[y[p]] for p in parents if y[p] in d)
            ef += base*f
            ef2 += base*f*f
            masses = {}
            for j in subsets(extra):
                actual = independent = base
                for p in sorted(extra):
                    t = q[p] if p in siblings else (q[p]/q[y[p]] if y[p] in d else 0)
                    actual *= t if p in j else 1-t
                    independent *= q[p] if p in j else 1-q[p]
                masses[j] = actual
                total += actual
                mismatch += abs(actual-independent)/2
                if any(p in j and y[p] not in d for p in parents):
                    assert actual == 0
                    paired += independent
                cases += 1
            # Inclusion measures computed directly from the claimed marginal law.
            inc = {}
            for i in subsets(extra):
                forced = {y[p] for p in i & parents}
                val = prod(q[p] for p in i) * int(forced <= d)
                val *= prod(q[t] if t in d else 1-q[t] for t in children-forced)
                assert val == sum(v for j, v in masses.items() if i <= j)
                inc[i] = val
            for j, actual in masses.items():
                inverted = sum((-1)**len(i-j)*v for i, v in inc.items() if j <= i)
                assert inverted == actual
                inversions += 1
        bound = sum(q[p]**2/q[y[p]] for p in parents)
        assert total == 1 and ef == first and ef2-ef**2 <= bound
        assert 1-first-sum(q[p]*q[y[p]] for p in parents) <= paired <= mismatch
        assert 4*max(F(0), mismatch-1+first)**2 <= bound
    print("parent model atoms", cases, "inclusion inversions", inversions)


if __name__ == "__main__":
    test_hits()
    test_gaps()
    test_parent_model()
