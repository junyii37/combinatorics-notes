"""Finite checks for the neighborhood-inclusion and three-color argument.

Run python3 -B verify_closure.py. Membership of one pair in F and G
simultaneously is allowed. No regularity assumption is used here.
"""

from itertools import combinations


def component(adj, start):
    seen = start
    todo = start
    while todo:
        bit = todo & -todo
        todo -= bit
        extra = adj[bit.bit_length() - 1] & ~seen
        todo |= extra
        seen |= extra
    return seen


def largest(adj, mask):
    answer = 0
    while mask:
        block = component(adj, mask & -mask)
        answer = max(answer, block.bit_count())
        mask &= ~block
    return answer


def check(n):
    v = range(n)
    pairs = list(combinations(v, 2))
    all_edges = (1 << len(pairs)) - 1
    all_vertices = (1 << n) - 1
    graphs = []
    connected = []
    for mask in range(all_edges + 1):
        adj = [0]*n
        for k, (i, j) in enumerate(pairs):
            if mask >> k & 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
        graphs.append(adj)
        connected.append(component(adj, 1) == all_vertices)
    candidates = 0
    good = 0
    nonempty = 0
    for f, red in enumerate(graphs):
        target = all_edges ^ f
        if not connected[target]:
            continue
        h = graphs[target]
        for g, adj in enumerate(graphs):
            if not connected[g]:
                continue
            missing = target & ~g
            green = graphs[missing]
            if any((green[i] >> j & 1) and
                   (adj[i] & ~h[j] or adj[j] & ~h[i]) for i, j in pairs):
                continue
            candidates += 1
            assert connected[g & target]
            if connected[f]:
                good += 1
                nonempty += int(missing != 0)
                assert not connected[missing]
                assert largest(green, all_vertices) <= max(row.bit_count() for row in red)
    print(f"n={n}  closure pairs={candidates}  F connected={good}"
          f"  F connected with missing edges={nonempty}")


if __name__ == "__main__":
    for order in range(2, 6):
        check(order)
    print("PASS  all labelled pairs through order five")
