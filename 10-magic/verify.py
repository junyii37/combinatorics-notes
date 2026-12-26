"""Independent line counts by pair sums and direct order-nine checks."""
from itertools import combinations, combinations_with_replacement
from pathlib import Path


def admissible(line):
    n = len(line)
    # Repeated summands are allowed in the Sidon test, but not the third condition.
    return (sum(line) == n*(n*n+1)//2 and len(set(line)) == n
            and all(x+1 not in line for x in line)
            and all(x+y not in line for x, y in combinations(line, 2))
            and len({x+y for x, y in combinations_with_replacement(line, 2)}) == n*(n+1)//2)


def count(n):
    def visit(a, sums, target):
        k = n-len(a)
        lo = a[-1]+2 if a else 1
        # Use only the minimum gap here, without the distinct-gap bound of lines.cpp.
        hi = min(n*n, target//k - (k-1))
        lo = max(lo, target-(k-1)*(n*n-k+2))
        acc = 0
        for x in range(lo, hi+1):
            if x in sums and not (x % 2 == 0 and x//2 in a):
                continue
            extra = {x+y for y in a} | {2*x}
            if extra & sums:
                continue
            if k == 1:
                assert x == target and admissible(a+(x,))
                acc += 1
            else:
                acc += visit(a+(x,), sums | extra, target-x)
        return acc
    return visit((), set(), n*(n*n+1)//2)


def main():
    if not __debug__:
        raise SystemExit("Use Python without optimization flags.")
    for n, expected in enumerate([2, 7, 67, 384, 2128], 3):
        result = count(n)
        assert result == expected
        print(f"n={n}  admissible lines by pair sums = {result}")
    data = Path(__file__).with_name("order9.txt").read_text(encoding="utf-8")
    examples = set()
    for block in data.strip().split("\n\n"):
        partition = [tuple(map(int, line.split())) for line in block.splitlines()]
        assert len(partition) == 9
        assert sorted(x for row in partition for x in row) == list(range(1, 82))
        assert all(len(row) == 9 and admissible(row) for row in partition)
        examples.add(frozenset(map(frozenset, partition)))
    assert len(examples) == 4
    for a, b in combinations(examples, 2):
        assert any(len(r & c) != 1 for r in a for c in b)
    print("Order-nine samples: 4 distinct partitions, 6 pairs, none orthogonal.")
    print("The order-ten checks require the C++17 programs.")


if __name__ == "__main__":
    main()
