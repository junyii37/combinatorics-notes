"""Independent prefix enumeration for the minimal-table and counting theorems.

This check does not use the case split or any forcing witness. It finds all
minimal tables fitting the finite data by enumerating minimal hitting sets.
For the small ranges used here the uniform quadratic horizon is affordable.
"""

import argparse
from collections import Counter
from itertools import combinations
from math import comb

from verify import minimal_tables, moves_of, prefix, witnesses
from verify_counts import counts


def families(word):
    rows = [sum(1 << x for x, g in enumerate(word) if g == i) for i in range(4)]
    safe_g = safe_z = 0
    for d in range(1, len(word)):
        if not (rows[0] & (rows[0] >> d)):
            safe_z |= 1 << d
            if all(not (r & (r >> d)) for r in rows[1:]):
                safe_g |= 1 << d
    goals = set()
    outcomes = set()
    for _, value, options in witnesses(word, safe_z):
        if value == 0:
            outcomes.add(options)
        goals.add(options & safe_g)
    tables = set(minimal_tables(goals))
    assert tables == set(minimal_tables(outcomes))
    return tables


def predict_from_word(word, a, c):
    # Recognize the two parts by their actual letters rather than the input table.
    if max(word) < 3:
        return None
    h = word.index(2)
    if h % (2*a) or word[:h] != bytearray(x//a % 2 for x in range(h)):
        return None
    n = h//(2*a)
    p = word.index(0, h) if 0 in word[h:] else len(word)
    r = p-2*h+a
    if not 0 <= r <= a or p-h <= a or p > 2*c:
        return None
    period = word[:h] + bytearray(2+x//a % 2 for x in range(p-h))
    if word != (period * (1+len(word)//p))[:len(word)]:
        return None
    return counts(a, n, r)


def run(limit):
    counter = Counter()
    for moves in combinations(range(1, limit+1), 3):
        a, b, c = moves
        end = max(3*c-1, (8*c*c)//25)
        word = prefix(moves, end+1)
        tables = families(word)
        largest = max(mask.bit_count() for mask in tables)
        counter[largest] += 1
        assert largest <= 5, moves
        prediction = predict_from_word(word, a, c)
        if prediction is not None:
            observed = Counter(mask.bit_count() for mask in tables)
            assert observed == Counter(dict(zip((3, 4, 5), prediction))), moves
        else:
            assert len(tables) == 1 and set(moves_of(next(iter(tables)))) <= set(moves)
        for mask in tables:
            assert prefix(moves_of(mask), len(word)) == word
    assert sum(counter.values()) == comb(limit, 3)
    print(f"All {comb(limit, 3):,} triples with 1 <= a < b < c <= {limit}.")
    for d in sorted(counter):
        print(f"  largest minimal size {d} in {counter[d]} inputs")
    print("PASS. Both minimal families and the predicted multiplicities agree.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", nargs="?", type=int, default=20)
    run(parser.parse_args().limit)
