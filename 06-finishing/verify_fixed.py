"""Independent finite checks of the fixed-degree rule. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product as cartesian
from random import Random
import json
from pathlib import Path

from reconstruct_fixed import (candidates, choose, clauses, incidence_data, optim_row,
                               passes_flux_test, possible, reconstruct)
from reconstruct_diverging import Simplex, system
from verify_conditional_recovery import (classify, connected, eye, finishing, graph,
                                          lap, product, solve)
from verify_forest_recovery import all_graphs, true_edges


def brute(n, forbidden):
    answers = [False]*(2*n)
    for assignment in cartesian(range(2), repeat=n):
        chosen = {2*i+a for i,a in enumerate(assignment)}
        if not any(x in chosen and y in chosen for x,y in forbidden):
            for m in chosen:
                answers[m] = True
    return answers


def boolean_tests():
    rng = Random(10783)
    total = 0
    for n in range(1,8):
        for _ in range(600):
            count = rng.randrange(5*n)
            bad = [(rng.randrange(2*n),rng.randrange(2*n)) for _ in range(count)]
            assert brute(n,bad) == possible(n,bad)
            total += 1
    print("Boolean systems, all feasible literals against brute force", total)


def objective_tests():
    """Minimize sum of selected x, 0<=x<=1, weights.x>=target."""
    rng = Random(87012)
    total = 0
    for n in range(1,7):
        for _ in range(35):
            w = [rng.randint(1,10) for _ in range(n)]
            target = F(rng.randrange(3*sum(w)+1),3)
            lp = Simplex(n,[({i:1},1) for i in range(n)]
                         +[({i:-v for i,v in enumerate(w)},-target)])
            for _ in range(12):
                chosen = {i for i in range(n) if rng.randrange(2)}
                opt = optim_row(lp,chosen)
                left = target-sum(v for i,v in enumerate(w) if i not in chosen)
                expected = F(0)
                for v in sorted((w[i] for i in chosen),reverse=True):
                    value = max(0,min(1,left/v))
                    left -= value*v
                    expected += value
                assert left <= 0 and sum(opt.values()) == expected
                assert all(0<=x<=1 for x in opt.values())
                total += 1
    print("weighted covering LP row minima, exact", total)


def psd(a):
    """Schur recursion with exact arithmetic."""
    if not a:
        return True
    if a[0][0] < 0:
        return False
    if not a[0][0]:
        return not any(a[0]) and psd([r[1:] for r in a[1:]])
    return psd([[a[i][j]-F(a[i][0]*a[0][j],a[0][0]) for j in range(1,len(a))]
                for i in range(1,len(a))])


def green_checks(g,p):
    n = len(g)
    deg = list(map(len,g))
    pi = [F(d,sum(deg)) for d in deg]
    L = lap(g,range(n))
    inv = solve([[v+pi[i]*pi[j] for j,v in enumerate(row)] for i,row in enumerate(L)],
                eye(n))
    t = [[x-1 for x in row] for row in inv]
    assert product(L,t)==[[int(i==j)-pi[i] for j in range(n)] for i in range(n)]
    assert all(sum(pi[i]*t[i][j] for i in range(n))==0 for j in range(n))
    z = product(L,p)
    # Exact numerator identity behind (26), including zero cut columns.
    assert product(t,z)==[[p[i][j]-sum(pi[k]*p[k][j] for k in range(n))
                           for j in range(n)] for i in range(n)]
    count = 0
    nonzero_sign = 0
    if n < 4:
        return count,nonzero_sign
    S = range(3)
    T = [row[:3] for row in t[:3]]
    lower = (1-sum(pi[:3]))/(2*max(deg))
    assert psd([[x-lower*(i==j) for j,x in enumerate(row)] for i,row in enumerate(T)])
    for w in cartesian((-1,0,1), repeat=3):
        D = [[0]*3 for _ in S]
        for (i,j),v in zip(combinations(S,2),w):
            D[i][i] += v
            D[j][j] += v
            D[i][j] = D[j][i] = -v
        m = product(D,T)
        eta = max([F(0)]+[m[i][j] for i in S for j in S if i!=j])
        assert not any(map(sum,zip(*m)))
        assert psd([[D[i][j]+(i==j)*6*eta/lower for j in S] for i in S])
        if not eta and any(w):
            nonzero_sign += 1
        count += 1
    return count,nonzero_sign


def check_lp(g,p):
    n = len(g)
    B,C = classify(g)
    true = true_edges(g)
    _, indirect = incidence_data(p,B,C)
    rows, fixed = candidates(p,B,C)
    exact = [[int(j in g[i]) for j in range(n)] for i in range(n)]
    assert all(exact[i][j]==x for (i,j),x in fixed.items())
    bad = list(clauses(p,rows,fixed))
    valid = possible(n,bad)
    assert brute(n,bad)==valid
    try:
        out, feasible = choose(p,rows,fixed)
        assert valid==feasible
        status = "correct" if out==true else "wrong"
    except ValueError:
        status = "failure"
    needed = sum(a!=exact[i] and b==exact[i] for i,(a,b) in enumerate(rows))
    return status, len(true & indirect), needed


def graphs():
    checks = resolved = total = 0
    original, forced, results = Counter(), Counter(), Counter()
    for n in range(3,6):
        summary = Counter()
        before = original.copy()
        for _,g in all_graphs(n):
            if not connected(g,range(n)):
                continue
            p = finishing(g)
            c,r = green_checks(g,p)
            checks += c
            resolved += r
            total += 1
            _,C = classify(g)
            if C:
                result, triangle, needed = check_lp(g,p)
                truth = true_edges(g)
                lp, branch = reconstruct(p, lp_only=True)
                assert branch == "LP+2SAT" and lp == truth and result == "correct"
                forced[n] += 1
                raw, branch = reconstruct(p, retry=False)
                small_cut = len(C)**8 < n
                assert (branch == "LP+2SAT") == (not small_cut)
                original[small_cut, raw == truth] += 1
                assert passes_flux_test(p, truth)
                out, chosen = reconstruct(p)
                assert out == truth
                if small_cut and not passes_flux_test(p, raw):
                    assert raw != truth and chosen == "retry LP+2SAT"
                    results["retried"] += 1
                else:
                    assert (out, chosen) == (raw, branch)
                results["correct"] += 1
                summary[result] += 1
                summary["with indirect true edge"] += bool(triangle)
                summary["requiring degree candidate"] += bool(needed)
        print("LP+2SAT on cut graphs of order",n,dict(summary))
        counts = original - before
        for small_cut, name in ((True,"one inverse"), (False,"LP+2SAT")):
            print("  unfiltered", name, counts[small_cut,True], "correct of",
                  counts[small_cut,True]+counts[small_cut,False])
    assert sum(forced.values()) == sum(original.values()) == 521
    for small_cut, name in ((True,"one inverse"), (False,"LP+2SAT")):
        success = original[small_cut,True]
        print("Unfiltered on cut graphs,", name, success, "correct of",
              success + original[small_cut,False])
    print("Unfiltered total correct",
          original[True,True]+original[False,True], "of", sum(original.values()))
    assert results["retried"] == 137 and results["correct"] == 521
    print("Default on cut graphs, retried", results["retried"],
          "correct", results["correct"], "of", sum(original.values()))
    example = graph(5, list(combinations(range(4), 2))+[(0,4)])
    p = finishing(example)
    fixture = Path(__file__).with_name("fixed-example.json")
    assert p == [[F(x) for x in row] for row in json.loads(fixture.read_text())]
    assert reconstruct(p, retry=False)[0] == {(0,i) for i in range(1,5)}
    assert reconstruct(p) == (true_edges(example), 'retry LP+2SAT')
    assert reconstruct(p, lp_only=True)[0] == true_edges(example)
    print("K4 plus one leaf, unfiltered returns the star, default and LP+2SAT return the input")
    tree = graph(5, [(0,1),(0,2),(0,3),(3,4)])
    p = finishing(tree)
    B,C = classify(tree)
    assert (1,2) in incidence_data(p,B,C)[1]
    rows, fixed = candidates(p,B,C)
    edges, lp = system(p, fixed, (len(p)-1).bit_length())
    pos = edges.index((1,2))
    assert (lp.extremum(pos,-1), lp.extremum(pos)) == (0,1)
    assert rows[1][0][2] == rows[1][1][2] == 0
    assert reconstruct(p)[0] == true_edges(tree)
    print("Two sibling leaves, second-stage LP range [0,1], both candidates exclude the pair")
    print("Green identities on connected labelled graphs",total)
    print("three-row sign bounds",checks,"nonzero cases with no positive off-diagonals",resolved)
    for n in range(6,10):
        cycle = [(i,(i+1)%(n-2)) for i in range(n-2)]
        g = graph(n,cycle+[(0,n-2),((n-2)//2,n-1)])
        p = finishing(g)
        s,triangle,needed = check_lp(g,p)
        out, branch = reconstruct(p)
        assert (out==true_edges(g))==(s=="correct")
        print("cycle with two leaves",n,s,"degree-only rows",needed)
    for k in range(3,6):
        # A pendant triangle at a vertex of K_k and two successive leaf edges.
        n = k+4
        g = graph(n,list(combinations(range(k),2))
                  +[(0,k),(0,k+1),(k,k+1),(1,k+2),(k+2,k+3)])
        p = finishing(g)
        s,triangle,needed = check_lp(g,p)
        assert triangle >= 1
        out, branch = reconstruct(p)
        assert (out==true_edges(g))==(s=="correct")
        print("clique with pendant triangle and length-two tail",n,s,
              "indirect true edges",triangle,"degree-only rows",needed)


if __name__ == "__main__":
    boolean_tests()
    objective_tests()
    graphs()
