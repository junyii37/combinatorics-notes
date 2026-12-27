"""Finite checks for the direct Shannon construction, using exact arithmetic.

Run python3 -ESB check_shannon_upper.py. No third-party packages are used.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations


def require(test):
    if not test:
        raise ArithmeticError("verification failed")


def solve(block, rhs):
    n = len(block)
    a = [list(map(Q, row+vec)) for row, vec in zip(block,rhs)]
    for i in range(n):
        h = a[i][i]
        require(h > 0)
        a[i][i:] = [x/h for x in a[i][i:]]
        for j in range(n):
            if j == i or not a[j][i]:
                continue
            h = a[j][i]
            a[j][i:] = [x-h*y for x,y in zip(a[j][i:],a[i][i:])]
    return [row[n:] for row in a]


def walk(neighbors, kill=Q(0), moments=False):
    """Cover means, root occupations and terminal laws by visited sets."""
    n = len(neighbors)
    full = (1 << n)-1

    @lru_cache(None)
    def advance(mask):
        vertices = [i for i in range(n) if mask >> i & 1]
        mat = [[len(neighbors[i]) if i == j else -int(j in neighbors[i])
                for j in vertices] for i in vertices]
        if 0 in vertices:
            mat[0][0] += kill
        rhs = [[1,int(i==0)]+[0]*n for i in vertices]
        sec = [[0] for _ in vertices]
        for row, i in enumerate(vertices):
            for j in neighbors[i]:
                new_mask = mask | (1 << j)
                if new_mask == mask:
                    continue
                if new_mask == full:
                    rhs[row][2+j] += 1
                    continue
                future, second = advance(new_mask)[j]
                rhs[row] = [a+b for a,b in zip(rhs[row],future)]
                sec[row][0] += second
        values = solve(mat,rhs)
        if moments and 0 in vertices:
            sec[0][0] += 2*values[0][1]
        squares = [v[0] for v in solve(mat,sec)] if moments else [0]*len(vertices)
        return dict(zip(vertices,zip(values,squares)))

    answer = [advance(1 << i)[i] for i in range(n)]
    advance.cache_clear()
    return answer


def connect(graph,i,j):
    require(i != j and j not in graph[i])
    graph[i].add(j)
    graph[j].add(i)


def check():
    cases = rows = entries = 0
    for size in (3,4,5):
        for patterns in (((1,),), ((1,2),), ((1,), (1,2)), ((1,2),(1,2))):
            core = [set() for i in range(size+len(patterns))]
            B = len(core)
            for i,j in combinations(range(size),2):
                connect(core,i,j)
            for j,targets in enumerate(patterns):
                for i in targets:
                    connect(core,size+j,i)
            ordinary = walk(core,moments=True)
            base = [row[0] for row in ordinary]
            root_mean = base[0][0]
            local = [v[1] for v in base]
            squares = [row[1] for row in ordinary]
            require(sum(local) == root_mean)
            require(all(x*x <= y <= 2*x*max(local) for x,y in zip(local,squares)))
            for length in (1,2,3):
                full = [set(v) for v in core]+[set() for j in range(length)]
                path = [0]+list(range(B,B+length))
                for i,j in zip(path,path[1:]):
                    connect(full,i,j)
                p = [v[0][2:] for v in walk(full)]
                killed = [v[0][2:] for v in walk(core,Q(1,length))]
                require(all(sum(v)==1 for v in p))
                require(p[-1] == base[0][2:]+[0]*length)
                for x in range(B):
                    q = 1-p[x][-1]
                    require(q <= local[x]/length)
                    require(q >= local[x]/length-squares[x]/(2*length**2))
                    require(q == sum(p[x][:B]))
                    for z in range(B):
                        require(p[x][z] == base[x][2+z]-killed[x][z])
                        entries += 1
                    # Cauchy-Schwarz for the total probability of ending in the clique.
                    require((length*sum(p[x][:size]))**2
                            <= squares[x]*sum(base[x][2:2+size]))
                    rows += 1
                for j,v in enumerate(path):
                    expected = [((length-j)*a+j*b)/length for a,b in zip(p[0],p[-1])]
                    require(p[v] == expected)
                cases += 1
    print("Graphs with a clique, extra vertices and a path",cases)
    print("Core rows with both occupation bounds and the clique error bound",rows)
    print("Core entries matching the differences of terminal laws",entries)
    print("Root occupation reversal and all path interpolations passed.")
    print("PASS")


if __name__ == "__main__":
    check()
