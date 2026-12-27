# Uniform leaf deletion on trees

[All finite trees (PDF)](trees.pdf) · [Source](trees.tex) · [Spiders and stability (PDF)](spiders.pdf) · [Source](spiders.tex) · [First balanced counterexample](balanced.md)

In [Drake's problem](https://mathoverflow.net/questions/519876), each deletion chooses uniformly among current leaves. Write $X,Y$ for independent survivors on the same tree. We use $n$ for the number of **edges**, written $N$ in the earlier paper. There are $n+1$ vertices. A spider has at least three arms. It is balanced when their lengths differ by at most one.

## Sharp minimum over all trees

[Ranbaixin](https://github.com/Ranbaixin/lean-m519876-383c1d94) gives an explicit counterexample to path optimality. [Xiao Yichen](https://aixiv.online/abs/2612.10207) also disproved path optimality and proved that one tree can beat the path by a vanishing factor simultaneously over a range of short distances. That paper gives matching order bounds in the balanced family for both collisions and the simultaneous comparison. The [all-tree draft](trees.pdf) treats arbitrary trees and any constraint on the maximum degree. It is a research manuscript for independent review. See the [comparison with earlier work (Chinese)](../PRIOR-WORK-2026-12-27.zh.md).

For two independent runs on the same tree put $D_k(T)=\Pr(d_T(X,Y)<k)$. For $1\le k=o(\sqrt n)$ let $A=2k-1$, $B=k^2+(k-1)^2$ and $L=nA^2/B^2$. [Theorem 1](all-trees.md) gives
$$
\min_{|E(T)|=n}D_k(T)\sim (3A^2B)^{1/3}(\log L/n)^{2/3}.
$$
A balanced spider with about $(3L/(8\log L))^{1/3}$ arms attains the bound. For $k=1$ this is the collision probability $3^{1/3}(\log n/n)^{2/3}$ to leading order.

[Theorems 2 and 3](degree-distance.md) give the corresponding result under $\Delta(T)\le d$ for $d\ge3$. Replace the factor $B$ in $3A^2B$ by the explicit constant $C_{d,k}$ in (31), retaining the original $L$. For $d=3$ this gives $C_{3,1}=146/63$ and $C_{3,2}=530/63$. The construction optimized for $k=m$ also attains the sharp leading value of the maximum ratio to the path over all thresholds $1\le k\le m$.

### Proof guide

* [Sections 1–4](all-trees.md) place a root at a median of the survivor law. Independent branch times beyond a cut give a sharp tail bound for the survivor depth. [Appendix A](branch-hazard.md) gives the needed density estimates for maxima of overlapping path sums.
* [Sections 5–8](all-trees.md#5-a-common-measure-on-the-cut) combine a [two-density inequality](overlap.md), the three pairings of four cut labels and a comparison of nearby survivors on paths. At optimal height the inner and outer events contribute one third and two thirds.
* [Sections 9–13](degree-distance.md) express the inner cost in terms of edge pairs. A recursive splitting inequality gives its sharp minimum with bounded degree. [Appendix C](balanced-core.md) proves attainment at every sufficiently large size.
* [Sections 14–18](tree-stability.md) prove stability at the sharp bounds. Almost all edges are on disjoint long paths. The survivor law is close in total variation to choosing a path uniformly and drawing the depth from an exponential profile. At a fixed threshold, the center disperses mass into arbitrarily many directions in the unrestricted problem. With maximum degree $d$ it approaches the regular tree with equal splitting at each fixed depth.

For collision minimizers to leading order, the expected common length of the paths from a survivor median to $X$ and $Y$ tends to $1/2$ without a degree restriction and to $115/63$ at maximum degree three. [Theorem 4](trees.pdf#page=15) gives the corresponding formula for all short-distance thresholds.

These are asymptotic statements. They do not identify the first finite counterexample among all trees.

## The entire distance profile

[Research draft (16 pages)](all-tree-profile.pdf) · [LaTeX](all-tree-profile.tex) · [Proof](all-tree-profile.md) · [Shorter argument for $j\le k$](simultaneous-short.md) · [Common paths](common-tail.md)

If a sequence attains the sharp leading term for one $k=o(\sqrt n)$, [Theorem 5](all-tree-profile.md#19-a-consequence-of-near-equality) gives the whole distance profile. For example, with $h$ the height from a survivor median, $R=(3L/(8\log L))^{1/3}$ and $\beta=\sqrt{2\log R/h}$, for any $j/k\to\infty$,
$$
 D_j(T)\sim 1-(1+2\beta j)e^{-2\beta j}.
$$
This includes cases where the right side tends to zero. The same sequence attains the simultaneous optimum for $1\le j\le k$. [Theorem 6](all-tree-profile.md#24-a-converse-from-height-and-common-path-length) characterizes these sequences by the height and the mean length of the shared path from the median to the two survivors. For each fixed $t>0$ the probability of a shared path of length at least $t/\beta$ is asymptotic to $(h/n)e^{-4t}$.

## Several survivors and power sums

[Research draft (13 pages)](powers.pdf) · [LaTeX](powers.tex) · [Proof](powers.md) · [Exact checks](check_powers.py) · [Transcript](check_powers.txt)

Let $p_v$ be the probability of surviving at $v$. [The main result](powers.md#1-constants-and-statement) gives the asymptotic minimum of $\sum_v p_v^s$ for every fixed real $s>1$ over all trees, also with any fixed maximum degree $d\ge3$. Without a degree bound, balanced spiders attain the optimum for $1<s\le2$. For every $s>2$ the best leading constant among [all spiders](powers.md#8-further-consequences-for-degrees-and-spiders) is strictly larger than the unrestricted minimum.

For example, the smallest probability of three independent survivors all agreeing is asymptotic to $\lambda(\log n/n)^{6/5}$. The unrestricted constant satisfies
$$
 0.687911027<\lambda<0.687911039.
$$
An [independent full scan](check_powers_direct.md) of the lower bound checks 6,250,375,000 candidates using only C++17. It reproduces the same rational lower endpoint without the convex hull or binary search. See the [source](check_powers_direct.cpp) and [output](check_powers_direct.txt).

The [rational certificate](powers.md#9-numerical-bounds-for-three-runs-without-a-degree-restriction) uses a one-dimensional mesh. For maximum degree three [an exact formula](powers.md#7-three-runs-with-maximum-degree-three) gives $\lambda\approx0.73808814$. For spiders it is about $0.77574768$.

The leading constant strictly decreases with every increase in a finite degree bound. At fixed $d$, [Section 10](powers.md#10-an-exact-finite-minimization-at-bounded-degree) gives an exact finite optimization and proves algebraicity of the energy for integer $s>1$. Its depth bound can be very large. The three-run calculation above uses a separate argument.

~~~sh
python3 -ESB check_powers.py | diff -u check_powers.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf powers.tex
~~~

## Companion paper on spiders and central subtrees

The [earlier argument](arbitrary.md) gives sharp leading constants for **all spiders**, with no restriction on the arm lengths. In particular
$$
\min_{T\ \mathrm{spider}}\Pr(X=Y)\sim 3^{1/3}\left(\frac{\log N}{N}\right)^{2/3}.
$$
Near equality concentrates almost all edges on about $(3N/(8\log N))^{1/3}$ long arms. At the optimum the hub accounts for one third of the leading collision probability. The [balanced local limit](asymptotic.md) proves attainment.

[An exact asymptotic criterion](profile.md) determines whether a sequence is optimal from the lengths alone. Choose $z$ so the expected number of unfinished arms at time $z$ is one and let $a_i$ be the individual probabilities of remaining unfinished. For collisions, put $R=(3N/(8\log N))^{1/3}$. Asymptotic optimality is equivalent to $z\sim N/R$ and $R\sum_i a_i^2\to1$. [A single exceptional arm](profile.md#one-exceptional-arm) can change the leading constant even when it contains a vanishing fraction of all edges.

The argument covers every integer distance threshold $1\le k=o(\sqrt N)$. [Section 9](arbitrary.md#9-one-spider-for-a-whole-range-of-distance-thresholds) treats simultaneous comparison to the path. [Section 10](arbitrary.md#10-prescribing-the-total-number-of-arms) treats prescribed numbers of arms. These arguments are analytic.

### Several branching vertices

[Theorem 3](core.md) allows the hub to be replaced by a tree of any fixed bounded size. The same sharp minimum holds. The cost of splitting the hub is an explicit nonnegative term determined by the distances among four independent attachment points. Splitting the mass equally between two adjacent hubs raises the asymptotic collision probability of an optimal spider by a factor of $25/24$.

[Theorem 4](growing.md) allows the central tree to grow. With $b$ vertices, diameter $\Delta$ and the scales in the paper, it suffices that $b=O(R^{3/2})$ and $\Delta\sqrt b=O(kR)$. The same four-point statistic characterizes asymptotic optimality.

### Maximum degree three

For every sufficiently large number $n$ of edges, the [construction in Section 20](degree.md#20-a-construction-at-every-large-size) gives a tree of maximum degree three with
$$
\Pr(X=Y)\sim (146/21)^{1/3}(\log n/n)^{2/3}=o(n^{-1/2}).
$$
This beats the path, whose collision probability is asymptotic to $1/\sqrt{\pi n}$. [Theorem 5](degree.md) gives the matching lower bound for the class satisfying (39), and the corresponding constant at every fixed degree bound $d\ge3$. The [new lower bound](degree-distance.md#12-sharp-lower-bounds-with-a-degree-restriction) removes the assumption (39).

[Section 21](degree.md#21-one-subcubic-tree-for-a-growing-range-of-thresholds) gives one maximum-degree-three tree that beats the path simultaneously for all distances $1\le k\le m$ when $m\to\infty$ and $m=o(\sqrt n)$. It attains the sharp asymptotic maximum-ratio bound in the class satisfying (39) at $m$.

[Generate a tree](degree_tree.py) with `python3 -ESB degree_tree.py 1000000000` for a compact list of core edges and arm lengths. Use `--threshold 50` to optimize the leading simultaneous ratio through $m=50$ using Section 13 of the all-tree paper, `--degree 4` for degree four or `--edges` to stream every edge. The argument is asymptotic and gives no certified finite cutoff for this family.

## Finite results

The [integer scan](balanced.md) proves that the only balanced spider with $N\le277808$ and collision probability at most that of the path has 16 arms of length 17,363. This finite result has a different scope from the asymptotic one. We do not establish the first counterexample among arbitrary spiders or general trees.

* [High-precision bounds](note.md) certify the counterexample and all 16 ways to shorten arms by one up to symmetry.
* [Independent quadrature](window.md) checks 32 consecutive balanced sizes for 16 arms.
* [A hub bound](hubs.md) excludes $r\ge30$ for all the sizes in the finite theorem.

## Checks

Rebuild the all-tree paper with `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf trees.tex all-tree-profile.tex`. The [all-tree regression test](check_trees.py) checks the clock criterion and winning-path gap on 200 unlabelled trees, the edge decomposition on 220,022 weighted quartets, the expected common length, the constants, the splitting inequalities, boundary terms and a polynomial case of the variance inequality. Run `python3 -ESB check_trees.py` and compare the [transcript](check_trees.txt). The proofs of the limiting estimates are analytic.

Run the commands in [the finite proof](balanced.md#reproduction) for its certificates. Rebuild the companion paper with `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf spiders.tex`. The [optional regression test](check_spider.py) independently computes the unfinished-arm distribution by leaf deletion and by integrated clock probabilities for 834 spiders with at most 16 edges. It also tests the depth estimates on explicit mixtures of conditional distributions. Run `python3 -ESB check_spider.py` and compare the [counts](check_spider.txt).

The [core check](check_core.py) compares exact probabilities from exponential clocks and direct deletion at 4,393 vertices of all 435 unlabelled trees of orders 2–11. It also tests 2,394 contractions and 65,736 combinations of a quartet and a threshold. Run `python3 -ESB check_core.py` and compare the [counts](check_core.txt). The [degree check](check_degree.py) recomputes 8,924 rational splits, 380 factorizations, 1,910 constructions, 40 regular cores and 30 choices of the distance range. Run `python3 -ESB check_degree.py` and compare the [output](check_degree.txt). All these regression tests run under `python3 verify_all.py --extended` in the repository root.
