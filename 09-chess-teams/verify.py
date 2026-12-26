"""Finite checks for note.md. Run with Python 3.10+ without optimization."""

from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path
import re

from boards import render


def grid_check(board, teams, size, knight=False):
    n = len(board)
    assert all(len(row) == n for row in board)
    pieces = [(x, y, c) for x, row in enumerate(board)
              for y, c in enumerate(row) if c != "."]
    assert Counter(c for _, _, c in pieces) == Counter({c: size for c in teams})
    if knight:
        for (x, y, a), (r, s, b) in combinations(pieces, 2):
            if a != b:
                assert abs((x-r)*(y-s)) != 2
    else:
        for sign in [-1, 1]:
            labels = {}
            for x, y, c in pieces:
                assert labels.setdefault(x+sign*y, c) == c


def construction(n):
    k = (n+1)//3
    target = n*n//6
    count = Counter()
    out = [["."]*n for _ in range(n)]
    for x, y in product(range(n), repeat=2):
        p = (x+y) % 2
        i = abs(x-y) + int(x >= y)
        j = n - abs(x+y-(n-1)) + int(x+y > n-1)
        assert 1 <= i <= j <= n
        assert i != j or (i-1) % 2 == p
        if i <= k and j <= n-k:
            label = "AC"[p]
        elif i > k and j > n-k:
            label = "BD"[p]
        else:
            continue
        count[label] += 1
        if count[label] <= target:
            out[x][y] = label
    assert all(target <= count[c] <= target+1 for c in "ABCD")
    return ["".join(row) for row in out]


def knight_graph(cycles):
    adj = [{j for j in range(25)
            if (i//5-j//5)**2 + (i%5-j%5)**2 == 5} for i in range(25)]
    parts = [{5*i+j for i, j in product(range(5), repeat=2)
              if (i+j) % 2 == p} for p in [0, 1]]
    assert adj[12] <= parts[1] and len(adj[12]) == 8
    for arm in (7, 11, 13, 17):
        assert arm not in adj[12] and len(adj[arm]) == 6 and adj[arm] <= parts[0]
    used = {12}
    for expected, text in zip([16, 8], cycles, strict=True):
        cycle = [5*int(x)+int(y) for x, y in text.split()]
        assert len(set(cycle)) == len(cycle) == expected
        assert set(cycle).isdisjoint(used)
        assert all(cycle[i-1] in adj[v] for i, v in enumerate(cycle))
        used.update(cycle)
    assert used == set(range(25))

    hist = Counter()
    for holes in combinations(range(25), 5):
        left = set(range(25)).difference(holes)
        largest = 0
        while left:
            queue = [left.pop()]
            for v in queue:
                fresh = adj[v] & left
                left -= fresh
                queue.extend(fresh)
            largest = max(largest, len(queue))
        hist[largest] += 1
    assert sum(hist.values()) == comb(25, 5) and min(hist) == 10
    print("Knights: largest occupied component over 53,130 hole sets",
          dict(sorted(hist.items())))


def endpoint_check(f, g, A, B, delta):
    """Twice the excess over F and G, after choosing the stated orientation."""
    if sum(g) < sum(f):
        f = [1-v for v in f]
        g = [1-v for v in g]
        A, B = B, A
    h = [0]
    for v, w in zip(f, g):
        h.append(h[-1]+w-v)
    W = max(h)-min(h)
    if not W:
        assert A*B == 0
        return
    a, b = -min(h), max(h)-h[-1]
    r, s = sum(g)+a-W, len(f)-sum(f)+b-W
    assert min(r, s) >= 0 and r+s+W == len(f)
    assert 2*A-r*r-2*r*W <= ((a == 0)*delta[0]+(b == W)*delta[-1]
                              - max(0, a*a-1))
    assert 2*B-s*s-2*s*W <= ((b == 0)*delta[-1]+(a == W)*delta[0]
                              - max(0, b*b-1))


def binary_check(n, p):
    delta = [(i % 2 == p) for i in range(n)]
    xs = list(product(range(2), repeat=n))

    def group_key(bits, rows):
        # Number of 1 labels on each set of identical rows or columns.
        totals = [0]*(n+1)
        for i, bit in enumerate(bits):
            k = i+int(delta[i] != rows)
            totals[k] += bit
        return tuple(totals)

    rows = [(f, group_key(f, True)) for f in xs]
    cols = [(g, group_key(g, False)) for g in xs]
    best = {}
    prod_max = 0
    for f, kf in rows:
        for g, kg in cols:
            a = b = A = B = lo = hi = 0
            for i in range(n):
                if g[i]:
                    A += a+delta[i]*f[i]
                else:
                    B += i-a+delta[i]*(1-f[i])
                a += f[i]
                b += g[i]
                lo, hi = min(lo, b-a), max(hi, b-a)
            prod_max = max(prod_max, A*B)
            key = kf, kg
            if key not in best or hi-lo > best[key][0]:
                best[key] = hi-lo, f, g, A, B
    for _, f, g, A, B in best.values():
        endpoint_check(f, g, A, B, delta)
    if n % 2 == 0:
        assert 36*prod_max < (n*n+2)**2
    else:
        assert 36*prod_max <= (n*n+3*(p == 0))**2
    return len(rows)*len(cols), len(best), prod_max


def binary_dp(limit):
    """Keep the nondominated (A,B) pairs at each number of A rows."""
    root = {0: [(0, 0)]}
    for p in [0, 1]:
        state = root
        for i in range(limit):
            diag = i % 2 == p
            new = {r: set() for r in range(i+2)}
            for r, frontier in state.items():
                for f in (0, 1):
                    x, y = r+diag*f, i-r+diag*(1-f)
                    dest = new[r+f]
                    for a, b in frontier:
                        dest.add((a+x, b))
                        dest.add((a, b+y))
            state = {}
            for r, pairs in new.items():
                frontier = []
                high = -1
                for a, b in sorted(pairs, reverse=True):
                    if b > high:
                        frontier.append((a, b))
                        high = b
                state[r] = frontier
            n = i+1
            if n >= 4:
                m = max(a*b for pairs in state.values() for a, b in pairs)
                if n % 2 == 0:
                    assert 36*m < (n*n+2)**2
                else:
                    assert 36*m <= (n*n+3*(p == 0))**2
                yield n, p, m


def profiles(n, p):
    """Achievable four-team counts, using actual diagonals and no upper lemma."""
    cells = [(x, y) for x, y in product(range(n), repeat=2) if (x+y) % 2 == p]
    rows = sorted({x-y for x, y in cells})
    cols = sorted({x+y for x, y in cells})
    pairs = [(rows.index(x-y), len(rows)+cols.index(x+y)) for x, y in cells]
    labels = [0]*(len(rows)+len(cols))
    counts = set()

    def visit(i, used):
        # Canonical naming in order of first appearance removes team permutations.
        if i == len(labels):
            v = [0]*4
            for a, b in pairs:
                if labels[a] == labels[b]:
                    v[labels[a]] += 1
            counts.add(tuple(sorted(v)))
            return
        for label in range(min(used+1, 4)):
            labels[i] = label
            visit(i+1, max(used, label+1))

    visit(0, 0)
    return counts


def exact_four(n):
    # Opposite sorting maximizes the minimum pair sum over all team matchings.
    # If a_i+b_{5-i} < q, the i smallest a's have only i-1 adequate partners.
    left, right = profiles(n, 0), profiles(n, 1)
    return max(min(x+y for x, y in zip(a, reversed(b))) for a in left for b in right)


def pareto(values):
    """Four-coordinate maxima. The sorted first coordinate is nonincreasing."""
    kept = []
    for value in sorted(values, reverse=True):
        _, b, c, d = value
        if not any(x >= b and y >= c and z >= d for _, x, y, z in kept):
            kept.append(value)
    return kept


def four_dp(p, limit):
    """Canonicalize the four teams by sorting (row count, piece count)."""
    states = {(0, 0, 0, 0): [(0, 0, 0, 0)]}
    for i in range(limit):
        diag = i % 2 == p
        new = {}
        for counts, frontier in states.items():
            for f in range(4):
                nr = list(counts)
                nr[f] += 1
                for value in frontier:
                    for g in range(4):
                        score = list(value)
                        score[g] += counts[g] + diag*(f == g)
                        rows, pieces = zip(*sorted(zip(nr, score)))
                        new.setdefault(rows, set()).add(pieces)
        states = {rows: pareto(values) for rows, values in new.items()}
        yield pareto({tuple(sorted(v)) for s in states.values() for v in s})


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the checks are enabled.")
    note = Path(__file__).with_name("note.md").read_text(encoding="utf-8")
    big, small, ring, corners = re.findall(r"~~~text\n(.*?)\n~~~", note, re.S)
    assert len(big.splitlines()) == 12 and len(small.splitlines()) == 5
    grid_check(big.splitlines(), "ABCD", 24)
    grid_check(small.splitlines(), "ABCDE", 3, knight=True)
    svg = Path(__file__).with_name("teams.svg").read_text(encoding="utf-8")
    assert render(big.splitlines(), small.splitlines()) == svg
    knight_graph([ring, corners])
    for n in range(1, 61):
        grid_check(construction(n), "ABCD", n*n//6)
    print("Bishops: diagrams and constructions for n = 1 through 60 passed")
    exact = {(n, p): m for n, p, m in binary_dp(80)}
    print("Two-team DP: both shades and all sides from 4 through 80 passed")
    for n in range(4, 10):
        for p in [0, 1]:
            total, reps, m = binary_check(n, p)
            assert exact[n, p] == m
            print(f"Two teams: n={n} shade={p} labelings={total} "
                  f"representatives={reps} max_product={m}")
    vals = [exact_four(n) for n in range(1, 7)]
    assert vals == [n*n//6 for n in range(1, 7)]
    print("Independent four-team maxima for n = 1 through 6:", vals)
    opt = []
    for left, right in zip(four_dp(0, 12), four_dp(1, 12), strict=True):
        opt.append(max(min(x+y for x, y in zip(a, reversed(b)))
                       for a in left for b in right))
    assert opt[:6] == vals
    assert opt == [n*n//6 for n in range(1, 13)]
    print("Four-team DP maxima for n = 1 through 12:", opt)
    print("PASS")


if __name__ == "__main__":
    main()
