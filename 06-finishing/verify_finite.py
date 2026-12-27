"""Compare both modular matrices with a rational computation on small graphs.

Run: python3 -ESB verify_finite.py ./verify_finishing [7]
The executable must be built from verify_finishing.cpp.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import subprocess

from verify_cuts import finishing

PRIMES = (2147483647, 1000000007)


def graph(n, key):
    """Read the triangle as a string from top to bottom."""
    bits = format(key, f"0{n*(n-1)//2}b")
    assert len(bits) == n*(n-1)//2
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i):
            if bits[i*(i-1)//2+j] == '1':
                adj[i].add(j)
                adj[j].add(i)
    return adj


def residue(x, q):
    return x.numerator*pow(x.denominator, -1, q) % q


def check(exe, limit):
    raw = subprocess.check_output([str(exe), str(limit), "--dump"], text=True)
    counts = Counter()
    moments = defaultdict(dict)
    checks = Counter()
    for line in raw.splitlines():
        n, key, *val = map(int, line.split())
        counts[n] += 1
        adj = graph(n, key)
        matrix = finishing(adj)
        assert val == [residue(x, q) for row in matrix for x in row for q in PRIMES]
        uniform = all(len(a) == n-1 for a in adj) or all(len(a) == 2 for a in adj)
        score = sum(x*x for row in matrix for x in row)/n
        if uniform:
            assert score == Fraction(1, n-1)
            continue
        assert score > Fraction(1, n-1)
        assert score not in moments[n]
        moments[n][score] = key
        # An intentionally exhaustive check without vertex colours.
        if n <= 6:
            for perm in permutations(range(n)):
                checks[n] += 1
                if all(matrix[i][j] == matrix[perm[i]][perm[j]]
                       for i in range(n) for j in range(n)):
                    assert all({perm[j] for j in adj[i]} == adj[perm[i]] for i in range(n))
    for n in range(2, limit+1):
        assert counts[n] == len(moments[n]) + 1 + (n >= 4)
        print(f"n={n} rational_matrices={counts[n]} residues={2*n*n*counts[n]} "
              f"distinct_scores={1+len(moments[n])} permutations={checks[n]}")
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("order", nargs="?", type=int, choices=range(2, 8), default=6)
    args = parser.parse_args()
    check(args.executable.resolve(), args.order)
