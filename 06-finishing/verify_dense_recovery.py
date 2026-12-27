"""Independent rational checks for dense-recovery.md. Python 3.10+."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb

from verify_cuts import connected, finishing, solve


def subsets(labels):
    v = sorted(labels)
    for k in range(len(v)+1):
        for subset in combinations(v, k):
            yield set(subset)


def graph(n, edges):
    a = [set() for _ in range(n)]
    for i, j in edges:
        a[i].add(j)
        a[j].add(i)
    return a


def trace(a, y, z):
    """Trace until the first hit of y or z. z=-1 means no second mark."""
    b = sorted(a[y] - {z})
    s = sorted(set(range(len(a))) - set(b) - {y, z})
    boundary = b + [z]
    lap = [[len(a[u]) if u == v else -int(v in a[u]) for v in s] for u in s]
    hit = solve(lap, [[int(j in a[u]) for j in boundary] for u in s])
    extra = {(i, j): sum((hit[k][l] for k, u in enumerate(s) if u in a[i]), Q())
             for i in b for l, j in enumerate(boundary)}
    assert all(extra[i, j] == extra[j, i] for i in b for j in b)
    kill = {i: int(z in a[i])+extra[i, z] for i in b}
    assert sum(kill.values()) <= (len(a[z]) if z >= 0 else 0)
    assert all(sum(extra[i, j] for j in boundary) == len(set(s) & a[i]) for i in b)
    return b, extra, kill


def proposals(a, y, z):
    """Compare all no-proposal probabilities in full and traced walks."""
    b, extra, kill = trace(a, y, z)
    v = sorted(set(range(len(a)))-{y, z})
    count = 0
    coupons = dict.fromkeys(b, Q())
    for d in subsets(a[y]):
        if not set(b)-d:
            continue
        # A proposal aimed at a nonneighbor (including oneself) is fatal
        # if it is forbidden. All proposals are paused off B.
        full = []
        for i in v:
            row = []
            for j in v:
                if i == j:
                    rate = len(a[i]) + (len(d-a[i]) if i in b else 0)
                else:
                    rate = -int(j in a[i] and (i not in b or j not in d))
                row.append(rate)
            full.append(row)
        u = solve(full, [[int(y in a[i])] for i in v])
        tr = []
        for i in b:
            row = []
            for j in b:
                if i == j:
                    rate = 1+kill[i]+len(d-a[i])+sum(
                        int(k in a[i])+extra[i, k] for k in b if k != i)
                else:
                    rate = -int(j in a[i] and j not in d)-extra[i, j]
                row.append(rate)
            tr.append(row)
        w = solve(tr, [[1] for _ in b])
        for j, i in enumerate(b):
            assert u[v.index(i)] == w[j]
            count += 1
            if i not in d:
                coupons[i] += (-1)**len(d)*w[j][0]
    assert all(0 <= p <= Q(1, len(a[y])) for p in coupons.values())
    if z == -1:
        assert all(p == Q(1, len(a[y])) for p in coupons.values())
    return count


def substitution(f, x, y, q):
    """Check the three signed sums in (17) before any integration."""
    n = len(f)
    v = set(range(n))
    remaining = v-{x, y}
    cut = endpoints = outside = Q()
    for d in subsets(remaining):
        a = d | {x, y}
        w = (-q)**len(d)/(1-q)**(n-2)
        outside += w*(n-len(a))
        endpoints += w*(len(f[x]-a)+len(f[y]-a))
        cut += w*sum(len(f[i]-a) for i in a)
    g = q/(1-q)
    h = 1+g
    pair = len(f[x])+len(f[y])
    assert outside == (n-2)*h
    assert endpoints == h*(pair-2*int(y in f[x]))
    assert cut == h*(1+2*g)*pair-2*h*h*int(y in f[x])-g*h*sum(map(len, f))


def exact_tests():
    for n in range(3, 6):
        v = set(range(n))
        pairs = list(combinations(range(n), 2))
        trials = sums = marks = 0
        for edges in subsets(pairs):
            a = graph(n, edges)
            if not connected(a, v):
                continue
            f = [v-a[i]-{i} for i in range(n)]
            # All labelled graphs are used. Fixing the first mark at 0
            # already tests every choice up to permutation.
            for z in [-1, 1]:
                trials += proposals(a, 0, z)
                marks += 1
            for q in [Q(1, 7), Q(2, 3)]:
                substitution(f, 0, 1, q)
                sums += 1
        print("order", n, "traces", marks, "probabilities", trials,
              "substitutions", sums)


def special_column(n):
    """Complement edges 01, 12, 34. Group indistinguishable universal vertices.

    For column 0 use inclusion-exclusion on sets of forbidden vertices.
    Five special vertices are distinguished and the other n-5 have all
    possible neighbors. Also return the probability for a universal start.
    """
    f = graph(5, [(0, 1), (1, 2), (3, 4)])
    u = n-5
    vals = [Q() for _ in range(6)]
    for subset in subsets({1, 2, 3, 4}):
        left = sorted({1, 2, 3, 4}-subset)
        for k in range(u+1):
            # Solve for the probability of hitting 0 before any other
            # marked vertex. The last variable represents an unmarked
            # universal start whenever one is available.
            a = [[n-1-len(f[i]) if i == j else -int(j not in f[i])
                  for j in left]+[k-u] for i in left]
            a.append([-1]*len(left)+[k+5])
            h = solve(a, [[int(0 not in f[i])] for i in left]+[[1]])
            sign = (-1)**(len(subset)+k)
            for i, row in zip(left, h):
                vals[i] += sign*comb(u, k)*row[0]
            if k < u:
                vals[5] += sign*comb(u-1, k)*h[-1][0]
    return vals


def decimal(x):
    scale = 10**6
    r = round(abs(x)*scale)
    return ("-" if x < 0 else "")+f"{r // scale}.{r % scale:06d}"


def small_complement():
    print("order n^2(P10-P50) n^3(P30-P50) n^3(P20-P30)")
    for n in [6, 7, 8, 16, 32, 64, 128, 256, 512]:
        w = special_column(n)
        if n <= 8:
            f = graph(n, [(0, 1), (1, 2), (3, 4)])
            a = [set(range(n))-f[i]-{i} for i in range(n)]
            p = finishing(a)
            assert w == [r[0] for r in p[:6]]
        print(n, decimal(n*n*(w[1]-w[5])), decimal(n**3*(w[3]-w[5])),
              decimal(n**3*(w[2]-w[3])))


if __name__ == "__main__":
    exact_tests()
    small_complement()
