"""Compare the two-walk integral in Section 9 with a full-graph recursion.

The first calculation pushes probability forward through the core, indexing
sojourns by the set of marks. The full-graph recursion works backward and
retains the entire pendant path.
"""
from fractions import Fraction as Q

from check_shannon_upper import connect, require, solve, walk
from verify_forest_recovery import all_graphs, connected


def forward(adj, marks, kill=Q(0)):
    n = len(adj)
    full = (1 << n)-1
    arrival = {marks: [Q(1)] + [Q(0)]*(n-1)}
    occupation = {}
    last = [Q(0)] * n
    for mask in range(marks, full):
        if mask not in arrival:
            continue
        states = [i for i in range(n) if mask >> i & 1]
        block = [[len(adj[i])+kill*(i == 0) if i == j else -int(i in adj[j])
                  for j in states] for i in states]
        flow = solve(block, [[arrival[mask][i]] for i in states])
        occupation[mask] = sum(row[0] for row in flow)
        for i, (value,) in zip(states, flow):
            for j in adj[i]:
                nxt = mask | (1 << j)
                if nxt == full:
                    last[j] += value
                elif nxt != mask:
                    arrival.setdefault(nxt, [Q(0)]*n)[j] += value
    return occupation, last


def verify():
    cases = entries = comparisons = 0
    for n in range(2, 5):
        for _, adj in all_graphs(n):
            if not connected(adj, range(n)):
                continue
            continuation = {}
            for length in (1, 2, 3):
                cases += 1
                times, _ = forward(adj, 1, Q(1, length))
                integral = [Q(0)]*n
                for mask, duration in times.items():
                    if mask not in continuation:
                        continuation[mask] = forward(adj, mask)[1]
                        require(sum(continuation[mask]) == 1)
                    for z, p in enumerate(continuation[mask]):
                        integral[z] += duration*p

                g = [set(row) for row in adj]+[set() for _ in range(length)]
                for j in range(n,n+length):
                    connect(g, 0 if j == n else j-1, j)
                rows = [v[2:] for v,_ in walk(g)]
                for z in range(n):
                    require(length*sum(row[z] for row in rows[:n]) == integral[z])
                    entries += 1
                for i in range(n):
                    for z in range(n+length):
                        if i == z:
                            continue
                        require(len(g[i])*rows[i][z] >= sum(rows[j][z] for j in g[i]))
                        comparisons += 1
    print("cores with pendant length 1, 2 or 3", cases)
    print("two-walk integral entries", entries)
    print("first-step comparisons", comparisons)
    print("PASS")


if __name__ == "__main__":
    verify()
