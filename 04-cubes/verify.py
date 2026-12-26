#!/usr/bin/env python3
"""A second, independent obstruction through seven slabs. Standard library only."""
from functools import lru_cache
from itertools import product
from math import prod


def dimensions(n, side):
    """Use possible prefix volumes as bit sets. Enumerate each multiset once per label."""
    options, reachable = [], [1]
    goal = side**3
    for k in range(1, n + 1):
        choices = [(k, a, b) for a in range(k, side + 1, k)
                   for b in range(a, side + 1, k)]
        options.append(choices)
        mask = 0
        for box in choices:
            mask |= reachable[-1] << prod(box)
        reachable.append(mask & ((1 << (goal + 1)) - 1))

    def visit(i, residual):
        if i == 0:
            yield ()
            return
        for box in options[i-1]:
            rest = residual - prod(box)
            if rest >= 0 and (reachable[i-1] >> rest) & 1:
                for prefix in visit(i-1, rest):
                    yield prefix + (box,)

    if (reachable[n] >> goal) & 1:
        yield from visit(n, goal)


def supports(choices, target):
    """For each i, each option there must occur in some sum equal to target."""
    for i, values in enumerate(choices):
        mask = 1
        for j, other in enumerate(choices):
            if j != i:
                old = mask
                for value in other:
                    mask |= old << value
        if any(not ((mask >> (target - v)) & 1) for v in values):
            return False
    return True


@lru_cache(maxsize=200000)
def lines(lengths, side):
    return supports([(v,) for v in lengths], side)


def triples(boxes, side):
    volumes = tuple(map(prod, boxes))
    widths = [set(box) for box in boxes]
    areas = [[v // w for w in choices] for choices, v in zip(widths, volumes)]
    if not supports(areas, side**2):
        return False
    axes = {d for d in product(*widths)
            if lines(d, side)
            and supports([(v // w,) for v, w in zip(volumes, d)], side**2)}
    for x in axes:
        for y in axes:
            if any(i == j and box.count(i) < 2 for box, i, j in zip(boxes, x, y)):
                continue
            z = tuple(sum(box) - i - j for box, i, j in zip(boxes, x, y))
            if z in axes:
                return True
    return False


def main():
    print("n side volume triples (nonempty volume rows)")
    for n in range(1, 8):
        for s in range(2*n-1, n*(n+1)//2 + 1):
            total = survivors = 0
            for boxes in dimensions(n, s):
                total += 1
                survivors += triples(boxes, s)
            if total:
                print(n, s, total, survivors)
            if survivors != int((n, s) in {(1, 1), (3, 6)}):
                raise SystemExit(f"unexpected result at n={n}, side={s}")


if __name__ == "__main__":
    main()
