"""Cross-check counts.md by enumerating minimal tables from the mex requirements."""

from collections import Counter
from math import comb

from verify import minimal_tables, moves_of, pure_word, safe_moves, witnesses


def counts(a, m, r):
    """Predicted counts in sizes three, four, five."""
    if r == 0:
        return 1, 0, 0
    if m == 1:
        return a - r + 1, comb(r, 2), 0
    t = comb(m - 1, 2)
    f = comb(r + 1, 2) if r < a else comb(a - 1, 2)
    four = r * (a + m - 1) - comb(r + 1, 2) + (r == a) * t
    five = (m - 1) * ((a - 1) * comb(r, 2) - comb(r + 1, 3)) + t * f
    return 1, four, five


def covers(a, m, r, moves):
    h = 2 * m * a
    p = 2 * h - a + r
    if a not in moves:
        return False
    i = max(d // (2*a) + 1 for d in moves if d <= h-a)
    j = max(((p-d) // (2*a) + 1 for d in moves if d >= h+r), default=0)
    U = [d-h+a for d in moves if h-a < d < h+r]
    if not j or any(not any(t < u <= t+a for u in U) for t in range(r)):
        return False
    if i < m and min(U, default=2*a) > r:
        return False
    if j < m and max(U, default=0) < a:
        return False
    return i+j > m or (bool(U) and max(U)-min(U) >= a)


def check(a, m, r):
    h = 2*m*a
    q = h-a+r
    word = pure_word((a, q, h+r))
    assert word is not None and len(word) == h+q
    p = len(word)
    left = set(range(a, h, 2*a))
    safe = safe_moves(word)
    assert set(moves_of(safe)) == left | {p-d for d in left} | set(range(h-a+1, h+r))
    zero = sum(1 << i for i, value in enumerate(word) if not value)
    safe_zero = sum(1 << d for d in range(1, p)
                    if not zero & ((zero << d) | (zero >> (p-d))))
    assert safe == safe_zero
    requirements = list(witnesses(word, safe))
    tables = minimal_tables(s for _, _, s in requirements)
    assert set(tables) == set(minimal_tables(s for _, value, s in requirements if value == 0))
    expected = Counter(dict(zip((3, 4, 5), counts(a, m, r))))
    assert expected == Counter(t.bit_count() for t in tables), (a, m, r)
    for mask in tables:
        D = set(moves_of(mask))
        assert covers(a, m, r, D)
        assert all(not covers(a, m, r, D - {d}) for d in D)
    return len(tables)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    runs = [check(a, m, r) for m in range(1, 6) for a in range(1, 8)
            for r in range(int(m == 1), a+1)]
    print("All admissible triples with 1 <= m <= 5 and 1 <= a <= 7.")
    print(f"PASS. {len(runs)} words and {sum(runs)} minimal tables.")
    print("The counts, deletion checks and losing-position tests agree.")
