"""Local witnesses and finite identification for three-move subtraction games.

Run with Python 3.10+ and assertions enabled. The mex word is computed first.
No assumption about a period of the three-move game enters the general check.
"""

import argparse
from collections import Counter
from itertools import combinations
from math import comb, lcm

from verify import prefix, pure_word


def alternative_example():
    """Outcome equality need not survive as nim equality for larger tables."""
    original = (4, 11, 14)
    word = pure_word(original)
    assert len(word) == 25
    assert all(word[i] or word[i-12] for i in range(25))
    assert word[36 % 25] == word[24] == 2
    assert prefix((4, 11, 12, 14), 37)[36] == 3


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


class Check:
    """Use ordinary, finite prefixes for both collisions and required moves."""

    def __init__(self, moves, end):
        self.word = prefix(moves, end+1)
        self.zeros = [i for i, v in enumerate(self.word) if not v]
        self.mask = sum(1 << x for x in self.zeros)
        # Independently reconstruct outcomes, using no nonzero nim-values.
        blocked = 0
        steps = sum(1 << d for d in moves)
        for i in range(end+1):
            assert bool(blocked >> i & 1) == bool(self.word[i])
            if not (blocked >> i & 1):
                blocked |= steps << i

    def zero(self, *locations):
        for x in locations:
            assert 0 <= x < len(self.word) and not self.word[x], x

    def shift(self, x, y, w):
        self.zero(x+w, y+w)

    def force(self, x, d, end=None, full=False):
        """At x test every distance reaching zero against all earlier data."""
        assert self.word[x] and x >= d
        self.zero(x-d)
        end = len(self.word)-1 if end is None else end
        assert x <= end < len(self.word)
        rows = [self.mask]
        if full:
            rows += [sum(1 << i for i, v in enumerate(self.word) if v == j)
                     for j in range(1, 4)]
        rows = [r & ((1 << (end+1))-1) for r in rows]
        possible = [x-y for y in self.zeros if y < x and
                    all(not r & (r >> (x-y)) for r in rows)]
        assert possible == [d], (x, d, end, full, possible)

    def agrees_through(self, table, end, full):
        """All requirements met and no forbidden pair in [0,end]."""
        below = (1 << (end+1))-1
        left = below
        for j in range(4 if full else 1):
            row = sum(1 << i for i, v in enumerate(self.word[:end+1]) if v == j)
            reaches = 0
            for d in table:
                reaches |= row << d
            left &= ~row
            assert not reaches & row
            assert not left & ~reaches


def additive(a, b, m, e):
    """Exact identification horizons, including counterexamples one heap short."""
    c, L = a+b, m*a+e
    Q = lcm(a, L)
    p = 2*Q + b*(Q//L)
    check = Check((a, b, c), p)
    W = [n+a*(n//a)+b*(n//L) for n in range(Q+1)]
    assert check.zeros == W
    check.force(a, a, a)
    check.force(b, b, b)
    rows = [set() for _ in range(4)]
    for x, v in enumerate(check.word[:-1]):
        rows[v].add(x)
    assert rows[1] == {(x+a) % p for x in rows[0]}
    assert rows[2] == {(x-b) % p for x in rows[0]}
    assert rows[3] == {(x+a) % p for x in rows[2]} - rows[0]
    if m == 1:
        kz = kg = c+2*a-1
        x = c
        T = {a, b, c-1, c+1}
    else:
        kz, kg = p, p-b
        x = c+a-1
        T = {a, b, c+1, (2*m-1)*a}
        T.update(W[i]+c for i in range(1, Q) if i % a == 0 or i % L == 0)
    assert c not in T
    assert kz < 3*c or 25*kz < 8*c*c
    for full, end in ((False, kz), (True, kg)):
        check.force(x, c, end, full)
        check.agrees_through(T, end-1, full)
    return "additive m=1" if m == 1 else "additive m>=2"


def pair(check, a, b):
    """Check a nonredundant pair as the forced core in a reduction."""
    check.force(a, a, a)
    e = (b-1) % (2*a)+1
    assert e != a
    check.force(b if e < a else a+b-1, b, a+b)


def large_c(check, a, b, c, m, e, r):
    """The proof for c>H. Check every proposed common translation separately."""
    H, M, f = a+b, 2*m*a, e-a
    j, u = divmod(r, 2*a)
    v = u-a

    def base(s):
        return s % H < b and s % H % (2*a) < a

    B = [y for y in range(b) if base(y)]
    C = [not check.word[c+s] for s in range(H)]
    assert [y for y in check.zeros if y < c] == [y for y in range(c) if base(y)]
    for s in range(H):
        if s >= b:
            assert C[s] != C[s-a]
            assert not base(r+s) or C[s]
        elif base(s):
            assert not C[s]
        else:
            assert C[s] != base(r+s+a)
    gap = (range(M-a+e, M) if f < 0 else range(M+a, b))
    assert [s for s in range(H) if not base(s) and not base(s+a)] == list(gap)

    if f == 0:
        z = c % (2*a)
        ell = z+1 if z < a else z-a
        check.zero(*range(b+c, b+c+a))
        check.force(b+c-a-ell, b)
    else:
        pair(check, a, b)

    def certify(label, t, shift):
        x = c+t
        assert t in B and base(r+t)
        assert all((l-r) % H >= t or base(l-r) for l in gap)
        check.zero(x-H)
        check.force(x, c)
        for y in check.zeros:
            if y >= x:
                break
            if y == t:
                continue
            w = -H if y >= H else shift(y)
            check.shift(x, y, w)
        return "large " + label

    if not m:
        if r < a:
            return certify("small left", 0, lambda y: -1)
        return certify("small right", a-1, lambda y: 1)

    if r == H:
        if f < 0:
            return certify("wrap short", 0,
                           lambda y: H-2*a if y >= 2*a else max(M-y, M-a+e))
        w = H-2*a if f else -2*a
        return certify("wrap full", a-1, lambda y: w if y >= 2*a else M+1)

    if r > b and r != M+a:
        d, h = r-b, r-M
        def tail(y):
            if f < 0 and y == b-1:
                return -a-max(e, d)
            if y % (2*a) != a-1:
                return 1
            return -2*a-(h if h < a else max(0, h-2*a))
        return certify("tail", a-1, tail)

    if r < b and u < a:
        if f > 0 and j == 0:
            return certify("first", M,
                           lambda y: -1 if y % (2*a) else 2*a+max(0, f-u))
        if u:
            return certify("interior", 0, lambda y: -1 if y % (2*a) else
                           (-2*a if j else -min(a+e+u, 2*a)))
        if f < 0:
            def short(y):
                if y >= 2*a:
                    return -2*a
                return M-r-1 if j < m else max(2*a-y, a+e)
            return certify("start short", 0, short)
        w = M-r+1 if f > 0 else M+1
        return certify("start full", a-1, lambda y: -2*a if y >= 2*a else w)

    assert v >= 0
    if f < 0:
        if not v:
            return certify("short boundary", M-a-1, lambda y: a+e+1
                           if y % (2*a) == a-1 or y == b-1 else 1)
        if j == m-1 and v == e:
            return certify("short fit", M-a-1, lambda y: 2*a if y < M-2*a or
                           y >= M else max(a+e+1, M-y))
        if j == m-1 and v > e:
            return certify("short overflow", M, lambda y: -1 if y % (2*a) else e)
    if f > 0 and (not v or j == m):
        return certify("full boundary", M, lambda y: 2*a if y < M
                       else (H-1-M if v == 0 else -1))
    return certify("ordinary", a-1, lambda y: -2*a if y >= 2*a else 1)


def triple(a, b, c):
    H = a+b
    m = (b-1)//(2*a)
    M, e = 2*m*a, b-2*m*a
    r = (c-1) % H+1
    moves = (a, b, c)
    if c == H and e < a:
        return additive(a, b, m, e)

    if c <= 2*a or c > H and (r in (a, b) or (not m and a < r < b)
                             or (e == a and c % (2*a) == a)):
        target = (a, c) if c <= 2*a else ((a,) if e == a else (a, b))
        length = sum(target) if len(target) == 2 else 2*a
        check = Check(moves, c+length-1)
        assert check.word == prefix(target, c+length)
        assert check.word[:-length] == check.word[length:]
        if len(target) == 1:
            check.force(a, a, a)
            return "singleton"
        pair(check, *target)
        return "pair"

    if c == H or (c < H and not m):
        h = (M+2*a) if c == H else 2*a
        q = c-a
        assert h-a <= q <= h and q > a
        expected = bytearray(x//a % 2 for x in range(h))
        expected.extend(2+(x//a % 2) for x in range(q))
        assert prefix(moves, 2*(h+q)) == 2*expected
        return "two-part"

    if c > H:
        check = Check(moves, c+H-1)
        check.force(a, a, a)
        return large_c(check, a, b, c, m, e, r)

    assert m and b < c < H
    delta = c-b
    end = max(b+M+2*a, b+c+max(0, a-e-delta))
    assert end < 3*c
    check = Check(moves, end)
    check.force(a, a, a)
    assert all(check.word[b:c+a])
    if e < a:
        check.force(b, b, b)
        t = M-a-1
        x = c+t
        z = b+c+max(0, a-e-delta)
        check.force(x, c)
        check.zero(x+1, z)
        for y in check.zeros:
            if y < t:
                check.shift(x, y, z-x if y % (2*a) == a-1 else 1)
        return "close short"

    x = b+M
    check.force(x, b)
    check.zero(x-1, x+2*a)
    for y in check.zeros:
        if y < b and y != M:
            check.shift(x, y, -1 if y % (2*a) else 2*a)
    x = c+a-1
    check.force(x, c)
    check.zero(x+1)
    for y in check.zeros:
        if y >= b or y == a-1:
            continue
        if y % (2*a) != a-1:
            check.shift(x, y, 1)
        else:
            d = x-y
            i = (y-a+1)//(2*a)
            q = M-2*(i-1)*a
            check.zero(max(d, q), max(d, q)-d)
    return "close full"


def main(limit):
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    alternative_example()
    counts = Counter()
    for moves in combinations(range(1, limit+1), 3):
        try:
            counts[triple(*moves)] += 1
        except Exception:
            print("Failed on", moves)
            raise
    assert sum(counts.values()) == comb(limit, 3)
    print(f"All {comb(limit, 3):,} triples with 1 <= a < b < c <= {limit}.")
    for key in sorted(counts):
        print(f"  {key:<23} {counts[key]:>6}")
    print("PASS. Forced moves, shifts, reductions and both additive horizons.")
    print("PASS. The larger-table example preserves outcomes and changes g(36).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", nargs="?", type=int, default=40)
    main(parser.parse_args().limit)
