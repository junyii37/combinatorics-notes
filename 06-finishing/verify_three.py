"""Resolve every tie from verify_three.cpp by exact rational arithmetic."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import subprocess
from verify_cuts import finishing


def arms(n, x, y, t):
    z = n-1-2*t-x-y
    assert 0 <= t <= 1 and 1-t <= x <= y <= z
    return x, y, z


def score(n, x, y, t):
    a = arms(n, x, y, t)
    length = [u+F(t, 3) for u in a]
    row = [[r/(sum(length)-s) if i != j else F(0)
            for j, r in enumerate(length)] for i, s in enumerate(length)]
    denom = sum(1/r for r in length)
    hub = [sum(row[i][j]/length[i] for i in range(3))/denom for j in range(3)]

    def dot(u, v):
        return sum(h*k for h, k in zip(u, v))

    total = F(0) if t else dot(hub, hub)
    for i, u in enumerate(row):
        b = a[i]-1+t
        v = [(r-s)/length[i] for r, s in zip(u, hub)]
        total += ((b+1)*dot(u, u)-b*(b+1)*dot(u, v)
                  + b*(b+1)*(2*b+1)//6*dot(v, v))
    return total


def direct(n, x, y, t):
    adj = [{1, 2}, {0, 2}, {0, 1}] if t else [set()]
    for i, size in enumerate(arms(n, x, y, t)):
        v = i if t else 0
        for _ in range(size):
            adj[v].add(len(adj))
            adj.append({v})
            v = len(adj)-1
    assert len(adj) == n
    return sum(p*p for row in finishing(adj) for p in row)


def residue(x):
    p = 2147483647
    return x.numerator*pow(x.denominator, -1, p) % p


def verify(executable, limit):
    text = subprocess.check_output([str(executable), str(limit)], text=True)
    n = 2
    checked = total = pairs = small = 0
    for line in text.splitlines():
        kind, *fields = line.split()
        data = list(map(int, fields))
        if kind == "order":
            k, count = data
            assert k == n+1
            n = k
            # Partitions into three positive parts for a tree and
            # partitions into at most three parts for a triangle.
            assert count == ((n-1)**2+3)//12 + (n**2+3)//12
            total += count
            if k <= 10:
                small += count
        elif kind == "small":
            h, *a = data
            amount = score(n, *a)
            assert n <= 10 and residue(amount) == h and amount == direct(n, *a)
            checked += 1
        elif kind == "pair":
            h, x, y, t, u, v, w = data
            a, b = score(n, x, y, t), score(n, u, v, w)
            assert residue(a) == h == residue(b)
            assert a != b, (n, data, a)
            pairs += 1
        else:
            raise AssertionError(line)
    assert n == limit and checked == small
    print(f"orders=3..{n} types={total} modular_ties={pairs} rational_ties=0")
    print(f"direct first-hit checks through order {min(n, 10)}: {checked}")
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("order", nargs="?", type=int, default=1000)
    args = parser.parse_args()
    verify(args.executable.resolve(), args.order)
