"""Exact finite checks for note.md. Python 3.10+ standard library only."""

from collections import Counter
from itertools import combinations
from math import gcd
import sys


def step(values, moves):
    """Produce one nim value without assuming a period."""
    n = len(values)
    seen = {values[n - d] for d in moves if d <= n}
    j = 0
    while j in seen:
        j += 1
    values.append(j)


def prefix(moves, length):
    values = bytearray()
    for _ in range(length):
        step(values, moves)
    return values


def pure_word(moves):
    """Detect the first repeated state of length max(moves).

    This test uses no period formula from the classification. If the
    initial state is on the cycle, the first repetition is of that state.
    """
    width = max(moves)
    values = prefix(moves, width)
    first = bytes(values)
    seen = {first}
    while True:
        step(values, moves)
        state = bytes(values[-width:])
        if state in seen:
            return values[:-width] if state == first else None
        seen.add(state)


def safe_moves(word):
    """All safe positive moves less than one period, as a bit mask."""
    p = len(word)
    rows = [0] * (max(word) + 1)
    for i, symbol in enumerate(word):
        rows[symbol] |= 1 << i
    limit = (1 << p) - 1
    return sum(
        1 << d for d in range(1, p)
        if all(not (row & (((row << d) & limit) | (row >> (p - d))))
               for row in rows)
    )


def witnesses(word, safe):
    """Generate all mex requirements, bits indexing actual move sizes."""
    previous = [0] * (max(word) + 1)
    for n, value in enumerate(word):
        for j in range(value):
            options = previous[j] & safe
            assert options, (n, value, j)
            yield (n, j, options)
        for j in range(len(previous)):
            previous[j] = (previous[j] | (j == value)) << 1


def inclusion_minimal(masks):
    """Discard a mask if it contains an already retained subset."""
    out = []
    for x in sorted(set(masks), key=int.bit_count):
        if not any((x & y) == y for y in out):
            out.append(x)
    return out


def minimal_tables(requirements):
    """Enumerate all minimal transversals by imposing one constraint at a time."""
    tables = [0]
    for options in inclusion_minimal(requirements):
        extended = set()
        for t in tables:
            if t & options:
                extended.add(t)
            else:
                rest = options
                while rest:
                    extended.add(t | (rest & -rest))
                    rest &= rest - 1
        # Any discarded superset can be obtained again if a future
        # constraint requires one of its extra moves.
        tables = inclusion_minimal(extended)
    return tables


def moves_of(mask):
    return tuple(i for i in range(mask.bit_length()) if (mask >> i) & 1)


def sharp_example():
    short = (2, 11, 13)
    long = (2, 6, 11, 12, 17)
    word = bytearray(map(int, "00110011001122332233223"))
    assert pure_word(short) == pure_word(long) == word
    assert max(word) == 3
    for d, n in zip(long, (2, 14, 19, 13, 18), strict=True):
        assert word[n] > 0
        assert [x for x in long if x <= n and word[n - x] == 0] == [d]
    print("Sharp example passed: period 23, shortest size 3, minimal size 5.")


def check_triple(moves, word, counts):
    a, b, c = moves
    H = a + b
    k, e = divmod(b, a)
    odd_multiple = k % 2 == 1 and e == 0
    p = len(word)
    safe = safe_moves(word)
    requirements = {(n, j): options for n, j, options in witnesses(word, safe)}
    tables = minimal_tables(requirements.values())
    for table in tables:
        trial = moves_of(table)
        assert prefix(trial, 2 * p) == word * 2, (moves, trial)
    if min(t.bit_count() for t in tables) < 3:
        counts["shorter"] += 1
        return
    counts["shortest=3"] += 1
    if gcd(a, b, c) != 1:
        counts["shortest=3, nonprimitive"] += 1
    largest = max(t.bit_count() for t in tables)
    counts[f"largest={largest}"] += 1
    assert 3 <= largest <= 5, (moves, largest)

    def forced(n, d):
        assert requirements[n, 0] == 1 << d, (moves, n, d)

    forced(a, a)
    if (c == H and (k % 2 or not e)) or (c < H and b <= 2 * a):
        counts["two-part"] += 1
        if c < H:
            assert 2 * a < c < 3 * a
            h, r = 2 * a, c - 2 * a
        else:
            h = (k + k % 2) * a
            r = c - h
        q = h - a + r
        expected = bytearray((i // a) % 2 for i in range(h))
        expected.extend(2 + (i // a) % 2 for i in range(q))
        assert expected == word
        return

    assert tables == [sum(1 << d for d in moves)], moves
    if odd_multiple:
        counts["odd multiple"] += 1
        z = c % (2 * a)
        r = z + 1 if z < a else z - a
        forced(b + c - a - r, b)
        x = c if z < a else c + 2 * a - z
        forced(x if c > H else c + a - 1, c)
        return

    forced(b if k % 2 == 0 and e else H - 1, b)
    if c == H:
        counts["additive even quotient"] += 1
        forced(c + a - 1, c)
    elif c < H:
        counts["below H even quotient"] += 1
        forced(c + k * a - a - 1, c)
    else:
        counts["above H"] += 1
        assert p in (c + a, c + b)
        if b <= 2 * a:
            t = a - 1 if p == c + a else 0
        elif p == c + a:
            t = a - 1 if k % 2 else 0
        else:
            t = (k - 1) * a - (k % 2 == 0)
        forced(c + t, c)


def main(limit):
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    sharp_example()
    counts = Counter()
    for moves in combinations(range(1, limit + 1), 3):
        counts["tested"] += 1
        word = pure_word(moves)
        if word is not None:
            counts["pure"] += 1
            check_triple(moves, word, counts)
    print(f"All triples 1 <= a < b < c <= {limit}")
    for label in sorted(counts):
        print(f"  {label}: {counts[label]}")
    print("All minimal table sizes and forced-move witnesses passed.")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 36)
