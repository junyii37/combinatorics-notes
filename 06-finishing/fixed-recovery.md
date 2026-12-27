# Recognition at large fixed mean degree

**Research draft for independent review.** For a connected simple labelled graph $H$ let $P_H(x,y)$ denote the probability that a simple random walk from $x$ discovers $y$ last, counting $x$ as visited at time zero. Say that $H$ is *determined* if every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$.

**Theorem 1.** There is an absolute $D_0$ such that for every fixed real $d\ge D_0$ the following holds. If $H$ has the law of $G(n,d/n)$ conditioned on connectivity, then $H$ is determined with probability tending to one.

**Theorem 2.** In the same range, a single algorithm given only the exact $P_H$ recovers $H$ with probability tending to one. Its running time is polynomial in the length of the rational input.

Corollary 3 in Section 9 combines these theorems with the case of diverging mean degree. The lower bound on $d$ in this proof is large. There is no restriction on the competing graph beyond its labels and graph type. Simultaneous relabelling also gives the corresponding determination assertion up to isomorphism.

The estimates in [the earlier fixed-degree bound](fixed-large.md) left an error that need not vanish with $n$. In particular cycles through vertices of low degree can persist. We retain components with one cycle and control all of them together. One ingredient is the bridge comparison in [the argument for diverging degree](all-diverging.md), abbreviated **A**. Another is a spectral sign constraint on changes in a small group of rows. Applied in both directions this forces equality of the two Laplacians on the exceptional components. Applied only in the forward direction it gives the algorithm a second candidate for each row. A Boolean feasibility test chooses the correct candidates.

We also refer to [the forest argument](forest-recovery.md) as **F** and [the decorated path argument](decorated.md) as **D**. Equation numbers with a prefix refer to that note. We give details of the probabilistic inputs at fixed degree and of the deterministic arguments affected by cycles. The algorithm appears in Section 9.

For the underlying inverse problem see [Weiss](https://mathoverflow.net/questions/519774). We use the symmetry credited to Astra by [McKay](https://mathoverflow.net/questions/519774#comment1357447_519774). The public discussion of the problem also contains the [first entrance law](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086910027) and [cut incidences](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099449801) used in Section 5. Our question here is recovery from the full matrix for a random connected graph in a range where small cycles in the exceptional pieces need to be retained.

## 1. Counting under connectivity

Throughout the proof let
$$
 \Lambda=\log n,\qquad p=d/n,\qquad K=\lceil 2\Lambda/d\rceil,
 \qquad g=\lceil\log\log\Lambda\rceil .
$$
All bounds are for sufficiently large $n$ at fixed sufficiently large $d$. A negligible quantity will mean one of absolute size $\Lambda^{-\omega(1)}$, smaller than every fixed inverse power of $\Lambda$. This convention will only be used where polynomial losses in $\Lambda$ suffice. The slow growth of $g$ gives $g^g=\Lambda^{o(1)}$. We can increase $D_0$ by absolute amounts to meet any of the finitely many constant inequalities below.

### Local witnesses

We use the conditional upper bound D(9). If edges $E$ are prescribed present on labels $B$ and $\mathcal A$ is decreasing in the other bits, then
$$
 \Pr(E\text{ present},\mathcal A\mid\mathcal C)
 \le p^{|E|}(1-2q_n)^{-|B|}
          \Pr(\mathcal A\mid E\text{ present}),\qquad
 q_n=(1-p)^{n-1},
 \tag{1}
$$
where $\mathcal C$ denotes connectivity. For clarity, under the ordinary law the probability that a given label is outside a component larger than $n/2$ is at most $2q_n$ for large fixed $d$ and large $n$. The isolated case costs $q_n$, size two costs $O(de^{-2d})+o(1)$, and the tree upper bound of F, Section 2, for larger sizes is at most $d^{-1}\sum_{j\ge3}(ed e^{-d/2})^j$. These latter costs together are less than $q_n$. The event that all of $B$ belong to the large component is increasing and has probability at least $(1-2q_n)^{|B|}$ by positive association. On this event adding $E$ cannot connect components. Positive association again, with connectivity after adding $E$, bounds the cost of prescribing $E$. Conditional on the prescribed edges, connectivity is increasing in the remaining bits, giving (1).

Use $\beta=10^{-5}$ and $\alpha=10^{-10}$. Suppose a connected witness on $l\le\Lambda^4$ vertices has $j$ marked vertices, each with fewer than $\alpha d$ neighbors outside those $l$ vertices. Its *excess* here is the number of edges beyond a spanning tree. For $a=0,1,2$ the expected number of witnesses specified by a spanning tree, the marks and $a$ extra edges is at most
$$
 n(10d)^l e^{-(1-\beta)jd}(l^2p)^a .
 \tag{2}
$$
Indeed rooted plane tree shapes cost at most $4^{l-1}$, by recording an edge traversal. Assign distinct labels, choose marks in at most $2^l$ ways and specify the extra edges. The external tests are independent and decreasing before conditioning, each costing at most $e^{-(1-\beta)d}$ by the binomial lower tail, since $\alpha(1-\log\alpha)<\beta/4$ and $lp=o(1)$. In (1) the correction is at most $e^{O(e^{-d})l}$, absorbed into $10^l$.

We will retain all the low vertices of any low component touched by a witness. The following three consequences of (2) apply for $1\le j\le l\le100j$, subject to $l\le\Lambda^4$.

1. With high probability there is no such connected witness with $j>K$.
2. With high probability there is no such witness of excess at least two.
3. The expected sum of the sizes $l$ of all such specified witnesses with one extra edge is bounded independently of $n$.

For the first, the sum is bounded by $\sum_{j>K}100j\, n e^{-0.8jd}=o(1)$ since $100\log(10d)<d/10$ for sufficiently large $d$ and $Kd\ge2\Lambda$. For the second sum from $j=1$ and replace $n$ by $d^2(100j)^4/n$. For the third replace it instead by $d(100j)^3$. The resulting sum is finite. The last assertion is a tightness bound, with no need to exclude all cycles.

### Many long paths

We need a family of at least $n^{0.45}$ pendant paths of length
$$
 k=\lfloor K/4\rfloor\in[K/5,K/3]
$$
from a leaf to a root, with interior degrees two and with pairwise disjoint vertex sets. No condition on the degree of a root is needed. We give the argument since a constant relative error in the second moment would not suffice.

Write $c_N$ for the ordinary probability of connectivity on $N$ labels at the same $p$. For $0\le s\le2K$ we claim uniformly
$$
 \frac{c_{n-s}}{c_n}=(1+o(1))R^s,\qquad
 R=\frac{\exp(-d q/(1-q))}{1-q},\qquad q=e^{-d}.
 \tag{3}
$$
Use the exploration identity of [van der Hofstad and Spencer, Section 1](https://arxiv.org/pdf/math/0502579#page=3), also recalled in D, Section 2. In breadth-first search each of the $N-1$ nonroot vertices uses independent Bernoulli trials indexed by the stages until first success. Conditional on at least one success among $N$ trials for each such vertex, the first success times are independent truncated geometric variables on $1,\ldots,N$. Let $F_N$ be the probability that by each time $1\le t<N$ at least $t$ first successes have occurred. This is precisely queue survival, so
$$
 c_N=(1-(1-p)^N)^{N-1} F_N.
$$

For $N\in[n-2K,n]$, $F_N$ converges to the same positive constant depending on $d$. Indeed for any fixed $h$ the counts of first successes in the first $h$ and last $h$ bins converge jointly to independent Poisson variables, with means $d/(1-q)$ in the first bins and $dq/(1-q)$ in the last. This follows from the multinomial generating function since each bin probability is $O(1/N)$ and its product by $N-1$ has the stated limit. Queue survival for the first $h$ stages and the last $h$ tests uses just these counts, since the test at $N-j$ permits at most $j-1$ successes in the last $j$ bins. For the intermediate stages use the bounds of D, Section 2. For $t\le1/p$ the mean number of successes by $t$ is at least $(N-1)pt/2$, giving failure at most $e^{-c d t}$ with absolute $c>0$. For $1/p<t\le N/2$ the total error is $o(1)$. For $t=N-j>N/2$, the mean still waiting is at most $2dj e^{-d/3}$ and the failure probability is at most $(2ed e^{-d/3})^j$. Thus the error from stages more than $h$ from the ends tends to zero as $h\to\infty$ after $n\to\infty$. The same estimates summed from one give a positive lower bound on $F_N$ for fixed sufficiently large $d$. All arguments apply to every sequence of allowed $N$, giving uniformity. For $u=-\log(1-p)$ the derivative of $(t-1)\log(1-e^{-ut})$ at $n$ is $\log(1-q)+dq/(1-q)+O_d(1/n)$ and the second derivative throughout the interval is $O_d(1/n)$. Taylor expansion gives (3).

Count all ordered paths as above, initially allowing arbitrary roots, and let their number be $M_k$. An individual path requires $k$ edges and all other edges meeting its $k$ nonroot vertices absent. Its conditional probability is
$$
 p^k(1-p)^{\binom n2-\binom{n-k}2-k} c_{n-k}/c_n.
$$
The graph left after removal of the pendant vertices must be connected and this suffices. Thus
$$
 \mathbb E M_k=(1+o(1))\mu,\qquad
 \mu=n(d e^{-d}R)^k,\qquad
 \frac{\log\mu}{\Lambda}=1+\frac{\log d-d+\log R}{2d}+o(1)>0.47 .
 \tag{4}
$$
Two distinct such paths in a connected graph with $n>2k+1$ have disjoint nonroot sets with neither root among those sets. Indeed each starts at a distinct leaf and a meeting through their forced degree-two interiors, or reaching the other root in such an interior, would exhaust a leaf-to-leaf path without any exit. More explicitly, if one root is an internal vertex of the other path, its two edges are fixed by the latter. Following the first path backwards toward its leaf must then lead either along the second path to its leaf in fewer than $k$ steps, or toward its root, giving a leaf-to-leaf chain with no exit. Both are impossible. The roots may coincide. The same count at $2k$ with (3) shows
$$
 \mathbb E [M_k(M_k-1)]\le (1+o(1))\mu^2,
$$
where using at most $n^{2k+2}$ label choices includes coincident roots. The logarithmic errors from all falling factorials and edge absences are $O(K^2/n+K^2p+Knp^2)=o(1)$. Chebyshev's inequality yields $M_k\sim\mu$ with high probability. The maximum degree is at most $10\Lambda$ with high probability by (1) and a star bound $n(ed/(10\Lambda))^{10\Lambda}e^{O(e^{-d}\Lambda)}=o(1)$. Thus retaining just one path per root gives the required family. In particular their leaves have no sibling leaf since the immediate parent has degree two and $k\ge3$.

## 2. A core and a smaller set of terminals

Use $m_0=\lceil n/d^{3/4}\rceil$ and $m_*=\lceil n/d^8\rceil$. All graph properties below hold with high conditional probability.

### Expansion and deletion

Every set of $j\le m_0$ vertices spans at most $\sqrt d\,j$ edges. Every set of $m_*\le j\le n/2$ vertices has boundary at least $dj/4$, and every set of $j\ge m_*$ vertices has volume at most $20dj$. Two disjoint sets of size $m_0$ have a joining edge. Any two labels have at most two common neighbors.

For the first assertion use (1) and the bound
$$
 \sum_{j\le m_0}(en/j)^j(ej\sqrt d/(2n))^{\lceil\sqrt d\,j\rceil} e^{4q_nj}
$$
over feasible $j$. The second base has log at most $-\log(n/j)/4$ for large fixed $d$ since $\log(n/j)\ge(3/4)\log d-o(1)$. Split the sum at $\sqrt n$ to see it tends to zero. For large sets the boundary assertion uses a decreasing binomial tail bounded by $\sum_{j\ge m_*}(en/j)^j e^{-dj/16}$ over the required sizes. For the volume upper bound prescribe $\lceil10dj\rceil$ incident edges. The bound becomes $e^{4q_n n}\sum_{j\ge m_*}(en/j)^j(e/10)^{10dj}$. Both costs tend to zero since $\log(en/j)=O(\log d)$ and $nq_n\ll d m_*$ for large fixed $d$ in the sense that their ratio is bounded by an arbitrarily small fixed constant by choosing $D_0$ large. The two remaining failures cost at most $(en/m_0)^{2m_0}e^{-p m_0^2}$ and $O(n^5p^6)$ respectively, by (1). These estimates also give the degree sum $V\asymp nd$.

Repeatedly delete any vertex with fewer than $\alpha d$ remaining neighbors. Call the deleted set $U$ and the remaining graph $H_0$, with vertices called high. The low vertices are those of $U$. The high graph is the unique largest induced graph of minimum degree at least $\alpha d$. This follows since the first deletion in any such graph is impossible. If $m_*$ vertices were deleted, the set of the first $m_*$ would have boundary at most $\alpha d m_*$, violating expansion. Hence $|U|<m_*$. At every stage, each component of the deleted graph has fewer than $\alpha d$ outside neighbors per vertex, since any earlier deleted neighbor is in that component. On first exceeding size $K$ the component would have at most $1+10\Lambda K$ vertices. The connected exclusion after (2) therefore gives a contradiction. Every low component has size at most $K$ and at most one cycle. In addition there are at most two indirect simple paths via low interiors with distinct first steps from any high vertex to any other specified label. Otherwise retain all low components on three such paths and the endpoints. Their connected union has at most $3K$ low labels and at most two high labels, and excess at least two. Indeed three paths with distinct first steps from the same vertex to the same target give at least two independent cycles by taking pairwise differences with the first path. This contradicts the excess-two exclusion.

Write $U_1$ for all vertices within distance two of $U$. The first neighborhood including $U$ has size at most $(1+\alpha d)m_*\le2d m_*$. Enlarge it to at least $m_*$ labels if needed to use the volume bound. This gives $|U_1|\le42d^2m_*$. These deterministic bounds replace estimates on expectations of exceptional fractions.

### Enlargement permitting one cycle

Start with $U_1$ and apply either of the following operations until neither is possible. Call the resulting set $W$ and its complement $Y$.

* Add one outside vertex having fewer than $\alpha d/2$ neighbors still outside.
* If a simple cycle meets the current set and has between one and four vertices outside it, add all those outside vertices of that cycle.

Every current component contains some entire original low component and includes in full every original low component it touches. To control its size, assign $U_1$ to the original lows by simultaneous breadth-first search to depth two, with each low a separate root. Retain the assigned trees throughout. For a component containing $j$ original lows and $r$ vertices added after $U_1$, contract these depth-two trees, leaving $j+r$ nodes. A spanning tree and up to two independent surplus links, including possible loops or parallel links, can be lifted to a connected witness on at most
$$
 5(j+r)+8
 \tag{5}
$$
vertices by retaining all lows and added vertices and each link together with the paths from its endpoints to their assigned roots. The witness retains the chosen excess since contracted edges form a forest. Every original low has fewer than $\alpha d$ neighbors outside the witness. We may similarly retain $b$ extra uncontracted terminal vertices by adding $b$ inside the parentheses in (5).

Initially no component contains more than $K$ lows. Otherwise in the quotient by assigned trees and then by entire original low components choose a connected collection of the latter with total low count $K<j\le2K$, adding one at a time. Lifting as in (5) contradicts the connected exclusion. Initial excess at least two is also excluded by (5). Each addition of the first kind has at least $\alpha d/2\ge2$ neighbors in the old set by the minimum degree of $H_0$. Each of the second kind produces at least one new independent cycle since that cycle has a new edge.

In any component of excess $a$ we have $r\le j-1+4a$. This follows by induction. When $t$ old components join, the excess is at least the sum of their excesses. If one vertex is added and $t=1$ the excess increases by at least one. When at most four cycle vertices are added it also increases by at least one. Substitution in the claimed inequality proves the induction in each case. At a first failure of $j\le K$ or $a\le1$, at most $4\Delta$ old components join where $\Delta\le10\Lambda$. Thus $j\le4\Delta K$ and $r\le4j+4\le8j$ by the previous bounds. Formula (5) yields a witness of size at most $100j$ and at most $\Lambda^4$, contradicting (2) and its exclusions. This proves the assertions throughout the enlargement.

Consequently $|W|\le |U_1|+4|U|\le 46d^2m_*$ and $|Y|\ge3n/4$. Each component of $H[W]$ has size $O(K\Lambda^2)$ and diameter at most $30K$ by lifting paths in a spanning tree of the contraction. Every vertex of $Y$ and each of its neighbors is high with no low neighbor, hence noncut since $H_0$ stays connected after any one deletion as justified below. No cycle meeting $W$ has between one and four vertices in $Y$. Cycles wholly inside $W$ are permitted.

### Small components and their terminals

Let $\mathcal F$ be the spanning graph formed by all edges with at least one end in $W$, including isolated labels of $Y$. Its components will be called pieces. Their vertices in $Y$ are terminals. Each piece meets $Y$ by connectivity. Every piece has size at most $\Lambda^5$ and is a tree or has exactly one cycle. The total size of all pieces with a cycle is at most $g$ with high probability.

Indeed consider incidences between whole components of $H[W]$ and vertices of $Y$. In a connected part there are at most $K$ original lows. Otherwise choose a connected collection of $W$ components joined through terminals with total low count $K<j\le2K$, adding one component at a time. At most $j-1$ terminals are needed for these connections, so (5) with $r\le4j$ gives a forbidden connected witness. The maximum degree bound now gives the size bound, since each piece has $O(K\Lambda^2)$ labels of $W$ and at most $\Delta$ terminals per such label.

In a piece with $t$ component nodes from $H[W]$ and $j\ge1$ lows, take a spanning tree of the bipartite incidence graph and up to two additional links, keeping only enough extra links to exhibit the excess of the piece truncated at two, accounting also for the internal excesses of the $W$ components. Prune terminal leaves. If $b$ terminals remain, then $2b\le t+b+1$, so $b\le t+1\le j+1$. Formula (5), with these extra terminals, yields a witness of size at most $5(6j+1)+8\le100j$. This excludes excess two. In the case of one cycle it gives a cyclic witness retaining all original lows and all vertices added after $U_1$. Every label of that piece lies at distance at most three from the witness, by the assigned trees and one terminal edge. Adjoin a shortest path to any specified such label. This gives a cyclic witness still of size at most $100j$, with the same external tests. By the third consequence of (2), the expected sum of these witness sizes over all specified cyclic witnesses is bounded independently of $n$. Their union covers all vertices of the cyclic pieces on the events already proved. Markov's inequality with $g\to\infty$ proves the assertion.

### Properties of both high graphs

Both $H_0$ and $H[Y]$ have normalized spectral gap bounded below by an absolute constant. They have induced minimum degree at least $\alpha d/2$. For at most $m_0$ vertices the spanned-edge bound gives a boundary at least a fixed fraction of their induced volume. For $m_0\le j\le n/2$ the original bound $dj/4$ loses at most the volume of $W$, at most $20d(46d^2m_*+1)\le dm_0/20$ for large fixed $d$. The volume upper bound $20dj$ then suffices. Taking the smaller side by cardinality and using the level-set inequality of F, Section 4 gives the gaps. Every nonempty induced graph of minimum degree at least $\alpha d/4$ has diameter $O(\Lambda/\log d)$. Indeed a ball of size $j$ growing to size $l\le m_0$ satisfies $\sqrt d\,l\ge\alpha d j/8$, so grows by a factor at least $d^{1/3}$ for sufficiently large $d$. Larger balls intersect or have a joining edge. In particular both high graphs remain connected after any one vertex deletion.

## 3. Walk estimates allowing changes in the small pieces

Let $C$ and $B$ denote the sets of cuts and noncuts in $H$. Write $E$ for the union of the pieces of $\mathcal F$ having one cycle, and set
$$
 I=E\cap W\cap B,\qquad |I|\le g .
$$
A selected path of Section 1 lies in a tree piece, since its $k$ nonroot vertices have original degree one or two, so are all low, and $k>g$.

We will work with $X=H$ and also some modified graphs $X$. Throughout this section and the next a modified graph means any connected simple graph with the same cuts as $H$, preserving all edges and nonedges incident to $Y$ or $C$, with the following additional conditions.

* Within each original tree piece, all edges remain. Additional edges there are allowed only inside a single original component of $H[W]$.
* All other changes are confined to pairs in $I$ in a common original cyclic piece. In particular there are no changes between pieces.
* The selected pendant paths of Section 1 keep all specified degrees at their nonroot vertices.

We will prove these properties for an arbitrary competitor before using the modified-graph bounds on it. The sets and pieces used to specify the modifications always come from $H$. In each case choose a core $J$. Use the vertex set of $H_0$ when $X=H$, and $Y$ in the modified case. Then $X[J]$ has the gap, induced minimum degree and small-set edge bound of Section 2. Every component outside $J$ has an edge to $J$. Choose one such edge per component, with core endpoint its assigned root. Each vertex of the component has a path to its root of length at most $100K$ in that component and the chosen edge. Indeed for $H$ the outside components have size at most $K$. In the modified case use the original $30K$ diameter in a tree piece, and size at most $g$ in a cyclic one.

Partition the labels into groups, one per core vertex, joining to it all outside components assigned to it. Each group has at most $\Lambda^7$ labels. For $H$ we use $1+K\Delta$ and for modified graphs each group is in a single original piece of $\mathcal F$. In either case the maximum degree is at most $\Lambda^6$, and the volume $V_X=\sum_i d_X(i)$ is between $n$ and $n\Lambda^6$.

### Gap and killed kernels

The normalized spectral gap of $X$ is at least $\Lambda^{-30}$. For any cut of its vertex set with $b$ crossing edges, take the side with fewer core labels, say $j$ of them. The core boundary estimate from Section 2 gives $j=O(b)$. Any other label there either belongs to one of the $j$ groups, or is in a group with a path to its root that crosses the cut. Such paths from different groups are disjoint. The size of this side is thus at most $\Lambda^7(j+b)$ and its volume at most $\Lambda^{14}b$. The level-set inequality of F, Section 4 gives the claim.

Use a continuous-time walk with jump rate $V_X$, stationary law $\pi_i=d_X(i)/V_X$ and first-hit times $\tau_A$. Write $K_A(t)$ for the kernel killed on hitting $A$, extended by zeros on $A$. Let $r_A$ be its principal decay rate and $g_A$ the nonnegative principal eigenfunction extended by zero, normalized by $\sum_i\pi_i g_A(i)=1$. For $1\le|A|\le n^{1/10}$ we have uniformly
$$
\begin{gathered}
 r_A\le 2\sum_{i\in A}d_X(i),\qquad
 \|g_A-1\|_\pi^2=O(\Lambda^{30}r_A/V_X),\qquad
 \max_i g_A(i)\le 1+o(1),\\
 g_A(i)=\Pr_i(\tau_A>s_0)+o(1),\qquad s_0=\Lambda^{60}/V_X,\\
 K_A(i,j,t)=e^{-r_A t}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-50})\right)
 \quad (t\ge s_0).
\end{gathered}
 \tag{6}
$$
These are the estimates of A(4) with a larger gap loss. The constant test off $A$ gives the rate bound. By the full gap,
$$
 V_X\Lambda^{-30}\|g_A-1\|_\pi^2\le r_A\|g_A\|_\pi^2,
$$
which gives the variance estimate since $r_A\Lambda^{30}/V_X=o(1)$. On adding killing, the second eigenvalue of the positive generator stays at least $V_X\Lambda^{-30}$ by the variational principle. In particular the principal eigenvalue is simple even if $X-A$ is disconnected. The spectral expansion gives the kernel bound since $\pi_i^{-1}\le n\Lambda^6$ and $(V_X\Lambda^{-30}-r_A)s_0\ge\Lambda^{30}/2$. Summing its rows at $s_0$ and using $r_As_0=o(1)$ gives both the maximum and survival estimates.

### A core minimum even after modifications

For one or two marked labels,
$$
 m_A=\min_{z\in J\setminus A}g_A(z)\ge \Lambda^{-1/100}.
 \tag{7}
$$
Replace $g_A$ off $J\cup A$ by the harmonic extension of its boundary values. This extension is at most $g_A$ by superharmonicity. The new Laplacian at each surviving core vertex is therefore nonnegative. In the trace on the boundary, let $w_{zu}$ be the symmetric conductances between surviving core vertices and $\kappa_z$ the total conductance from $z$ to the marks. Thus
$$
 \sum_{u\in J\setminus(A\cup\{z\})}w_{zu}(g_A(u)-g_A(z))
     \le\kappa_z g_A(z).
 \tag{8}
$$
Symmetry follows by taking the Schur complement. The weights have the first-hit description of A, Section 2. An ordinary core edge contributes one. A trip beginning with a step out of the core contributes at most one per first step and can reach a mark before returning to the boundary only along a path with interior outside $J\cup A$.

For $H$ there are at most two distinct first steps for indirect paths from a given core label to any single mark by Section 2. Hence $\kappa_z\le6$ including direct edges. For modified graphs, a component of $H[W]$ in a tree piece has at most one original edge to a given terminal. Two terminals cannot both touch two such common components. These facts follow either from the tree property or from the forbidden mixed cycles. The allowed additions in tree pieces do not change those incidences or join different components of $H[W]$. This bounds $\kappa_z$ by four outside $E$ in the modified case, including possible direct edges to marks. Within $E$ we allow all original incidences into its at most $g$ vertices and up to two direct edges. Thus in all cases
$$
 \sum_{z\in S}\kappa_z\le 6|S|+g^2
$$
for $S\subseteq J\setminus A$.

For $0\le t\le1/2$, define $S_t=\{z\in J\setminus A:g_A(z)\le t\}$. If $s=|S_t|>0$, then $s\le \Lambda^{40}$ by (6), using $\pi_i\ge1/V_X$ and $r_A\le4\Lambda^6$. At least $\alpha d s/4$ ordinary edges lead to other surviving core vertices, by minimum degree, the two deletions and the small-set edge bound. Sum (8) over $S_t$. Terms inside cancel, and nonnegative terms to its complement sum to at most $t(6s+g^2)$. This rules out $m_A=0$. For $t>0$ at least $\alpha d s/8$ of the ordinary boundary edges end at values at most
$$
 t'=t\left(1+\frac{64}{\alpha d}(1+g^2/s)\right).
$$
If $t'\le1/2$ the small-set edge bound therefore gives $|S_{t'}|\ge d^{1/3}s$ for large enough fixed $d$. Iterate from $m_A$ when $m_A\le1/2$. Within $O(1+\log\Lambda/\log d)$ steps the threshold must exceed $1/2$. The steps begun before $s\ge g^2$ cost at most $O((1+\log g)^2)=o(\log\Lambda)$ in the logarithm of the ratio of thresholds. The later steps cost at most $O((1+\log\Lambda/\log d)/d)$ in total, with an absolute implied constant since $\alpha$ is fixed. Choosing $D_0$ large proves (7).

### Lower bounds outside the core

In $H$, every surviving low label that can reach a surviving high label in $H-A$ satisfies
$$
 g_A(z)\ge \Lambda^{-1/100}/(K+5)^5,\qquad 1\le |A|\le2.
 \tag{9}
$$
Its surviving low component has size $s\le K$ and at most $s$ edges. Each mark is met by at most two edges from this component. Indeed three such edges together with the component would give excess at least two. If the mark is low use the original whole low component, and otherwise include it as a single additional label together with the original low component. Both cases are excluded by Section 2 and (2).

Keep all the ground edges to marks and just one boundary edge to a surviving high vertex, prescribing value $m_A$ there. The harmonic solution on the component is at most $m_A$. Restoring the omitted edges to high vertices of value at least $m_A$ makes this solution a subsolution, hence it lies below $g_A$. At voltage one on the kept high edge its values are strictly positive and have common denominator dividing the determinant of the grounded Laplacian. This determinant is at most $\binom{s+5}s\le(K+5)^5$. To see this, identify all boundary vertices for the purpose of forming the coefficient matrix. There are at most $s+5$ edges in the resulting multigraph. The grounded Laplacian is the product of the oriented incidence matrix with boundary row removed and its transpose. Each square minor using $s$ columns is zero or has absolute value one, by a cycle dependence or tree leaf elimination. Cauchy--Binet proves the bound. Now Cramer's rule and positivity prove (9).

For a noncut $y$ write $g_y,r_y$ for singleton quantities. For $x\ne y$ put $\delta_{yx}=r_{\{y,x\}}-r_y$. By F(15),
$$
 \delta_{yx}\langle g_y,g_{\{y,x\}}\rangle_\pi
       =g_y(x)\sum_{z\sim_X x} g_{\{y,x\}}(z).
 \tag{10}
$$
The inner product is $1+o(1)$ by (6). In $H$ we have
$$
 \delta_{yx}\ge \Lambda^{-12}\quad(y\in B),\qquad
 \delta_{yx}\ge d\Lambda^{-1/25}\quad(y\in B,\ x\text{ high}).
 \tag{11}
$$
For high $x$ use (7) at $x$ and its at least $\alpha d-1$ surviving high neighbors. For low $x$ use a simple path from $x$ to a surviving high vertex in the connected $H-y$. The first neighbor on that path still reaches a high label on deleting $x$ too. Apply (7) or (9) to the two factors on the right of (10).

We need better bounds in two cases, namely $X=H$ with $y\in Y\cup I$, or modified $X$ with $y\in I$. Then
$$
 \min_{x\ne y}g_y(x)\ge\Lambda^{-1/50},\qquad
 \delta_{yx}\ge K^{-1}\Lambda^{-1/10}\quad(x\ne y).
 \tag{12}
$$
For $x$ in the core the proof using (7) still applies with core minimum degree $\alpha d/2$. Consider an outside component that neither contains $y$ nor has an edge to $y$. All its boundary values for the singleton eigenfunction are at least $m_y$, so all its values are at least $m_y$. For the pair eigenfunction, ground $x$ there and prescribe $m_{\{y,x\}}$ at its core boundary. The harmonic solution is at most the pair eigenfunction by superharmonicity. The sum of the neighbor values at $x$ in this solution is at least $m_{\{y,x\}}/(100K)$ by retaining a path to the boundary for the effective conductance, proving (12) in this case.

In $H$, $y\in Y$ has no low neighbor. If $y\in I$, every affected low component is inside $E$, since all its edges to $y$ meet $W$. The same is true of affected outside components for modified $X$ since $y\in W$ and its entire piece has size at most $g$. For any surviving $x$ in such a component there is a simple path to the core avoiding $y$ by connectivity after deleting $y$. Before reaching the core this path stays in that piece, of size at most $g$. The degrees of the outside vertices there are at most $g$, as all edges incident to them are in the piece. Superharmonicity along the path from $x$ gives $g_y(x)\ge m_y g^{-g}$, and starting at its first neighbor gives the corresponding pair bound $m_{\{y,x\}}g^{-g}$. Since $g^g=\Lambda^{o(1)}$, (10) gives (12).

### A conditioning probability

For $X=H$ and $y\in B$, or for a modified graph and $y\in I$, uniformly for $u\ne y$,
$$
 P_X(u,y)\ge e^{-\Lambda^{20}} .
 \tag{13}
$$
Use the transformed walk on $X-y$ with kernel
$$
 K^y(u,v,t)=e^{r_y t}K_{\{y\}}(u,v,t)g_y(v)/g_y(u).
 \tag{14}
$$
The singleton eigenfunction is positive since $y$ is a noncut, and this kernel is stochastic by the eigenfunction equation. Its path density has the same endpoint ratio by telescoping. By (6), (7), (9), (11) and (12) the transformed probability to miss a specified $x\ne y$ up to time $\Lambda^{16}$ is at most $\Lambda^{O(1)}e^{-\delta_{yx}\Lambda^{16}}$. Indeed replace the singleton kernel in (14) by the pair kernel for that event and sum over final states. The union bound gives probability $1-o(1)$ of covering the complement. Converting back by (14), using $r_y\le2\Lambda^6$ and the polynomial bounds on the singleton eigenfunction, would give the exponent $O(\Lambda^{22})$ with the crude global degree bound. Here we have the sharper $d_X(y)\le10\Lambda$ for the cases used. It holds for $H$ and also for modified $y\in I$ by the size of its piece. Thus $r_y\le20\Lambda$, proving (13) because $y$ is eventually hit.

## 4. Spreading the penultimate discovery

For any connected simple graph $X$ write $L_X$ for its combinatorial Laplacian and $Z_X=L_XP_X$. By the path reversal identity F(29), $Z_X$ is symmetric with nonnegative off-diagonals and zero sums. Its cut rows and columns vanish. For a noncut $y$ use
$$
 c^X_y=-Z_X(y,y)=\sum_{u\sim_X y}P_X(u,y)>0,\qquad
 R^X_y(x)=Z_X(y,x)/c^X_y\quad(x\ne y),\qquad R^X_y(y)=0.
$$
Thus each $R^X_y$ is a probability row on noncuts extended by zeros to all labels. From the first-step calculation in A(16) one has exactly
$$
 Z_X(y,x)=\sum_{u\sim_X y}
 \Pr_u(y\text{ is last and }x\text{ penultimate}).
 \tag{15}
$$
This holds for $x\ne y$ in our range $n\ge3$. Indeed, start at $y$, give it credit as visited, step to $u$, then cover all labels other than $x,y$ before hitting $x$ and hit $x$ before returning to $y$. With a fresh start at $u$ this says that $x$ is penultimate and $y$ last. The degree in F(29) cancels the initial step probability.

The estimates we will use are
$$
\begin{aligned}
 R^H_y(x)&\le e^{-\Lambda^{1.8}} &&(y\in B,\ x\text{ high}),\\
 \max_x R^H_y(x)&\le e^{-\Lambda^{0.8}} &&(y\in Y\cup I),\\
 \max_x R^X_y(x)&\le e^{-\Lambda^{0.8}} &&(y\in I,\ X\text{ modified}).
\end{aligned}
 \tag{16}
$$
The first estimate will allow losses from propagating over long paths and summing over all vertices. The other two can absorb any fixed power of $\Lambda$.

### Two unconditional tail bounds

Take
$$
 t_0=10^{-6}K\Lambda,\qquad t_1=t_0/2,\qquad
 M=\lfloor n^{1-10^{-12}}\rfloor.
$$
For either type of $X$, uniformly in its starting label, each probability below is at most $e^{-\Lambda^{24}}$,
$$
\begin{gathered}
 \Pr(\text{at most two labels remain unseen at }t_0),\\
 \Pr(\text{more than }M\text{ labels remain unseen at }t_1).
\end{gathered}
 \tag{17}
$$

For the second bound take a set $A$ of $h=\lceil\Lambda^{30}\rceil$ marked labels from distinct groups of Section 3. We have $r_A\ge h/(200K)$. Here are details using the core energy and the group paths. By (6), the mean $\bar g$ of $g_A$ on the core with its internal degree weights is $1+o(1)$. Indeed the core volume is $\Omega(n)$, its internal degrees are at most the full degrees, and the unnormalized weighted squared deviation in (6) is $O(\Lambda^{30}r_A)=o(n)$. By the core gap and minimum degree, the total energy on core edges is at least $c d\sum_{v\in J}(g_A(v)-\bar g)^2$ for some absolute $c>0$. For a mark outside the core take its path of length $l\le100K$ to its assigned root $v$. Its energy is at least $g_A(v)^2/l$. Adding $c d(g_A(v)-\bar g)^2$ and minimizing in $g_A(v)$ gives at least $\bar g^2/(l+1/(cd))$. For a core mark take $l=0$ and just the core term there. Paths are disjoint and the root terms distinct. The entire energy equals $r_A\|g_A\|_\pi^2$, proving the lower bound.

By (6) the probability to miss all of $A$ up to $t_1$ is at most $2e^{-h t_1/(200K)}$. More than $M$ missing labels imply at least $\lfloor M/\Lambda^7\rfloor$ distinct groups with a missing label. Counting the choices of $h$ missing labels in distinct groups gives an upper bound
$$
 \frac{2\binom nh e^{-h t_1/(200K)}}
      {\binom{\lfloor M/\Lambda^7\rfloor}h}
 \le 2\exp\{h\Lambda(10^{-12}+o(1)-10^{-6}/400)\}.
$$
This proves the second bound of (17).

For the first bound use the selected paths. Write $a_{ij}=\Pr_i(\tau_j\le s_0)$ including time zero. Then $\sum_j a_{ij}\le1+\Lambda^{60}$ by expected jump count. Given the start $u$, choose $S$ of size $\lfloor n^{1/20}\rfloor$ among the selected leaves, with $a_{ui}\le n^{-1/10}$ for $i\in S$ and $a_{ij}\le n^{-1/10}$ for distinct $i,j\in S$. First discard the at most $n^{1/10}(1+\Lambda^{60})$ bad labels for $u$. Then the graph joining pairs violating either directed bound has average degree at most $2n^{1/10}(1+\Lambda^{60})$ in every induced subgraph. Greedy selection at minimum degree gives the desired set from the $n^{0.45}$ selected leaves.

Observe the successive discoveries in $S$. At the start of a gap let $z$ be the start or the last discovery, and $A$ the still undiscovered subset of $S$. At elapsed gap time $b$ the conditional discovery rate of $i\in A$ is
$$
 \frac{\sum_{v\sim_X i}(V_X/d_X(v))K_A(z,v,b)}
      {\sum_v K_A(z,v,b)} .
 \tag{18}
$$
This is the density to make the first discovery at $i$ divided by gap survival. For $b\ge s_0$ it is at most $20/K$. Indeed $g_A(z)=1+o(1)$ by (6) and the bounds on $a_{ij}$. After factoring out the exponential in (6), (18) equals $g_A(v)+O(n^{-40})$ at the sole neighbor $v$ of $i$. On its path of length $k$ the interior deviations from neighbor averages are $O(r_A/V_X)$. Stopping at either end takes expected at most $k^2$ jumps, by the elementary quadratic solution on an interval. Thus the eigenfunction differs from the linear interpolation from zero to the root value by $O(k^2 r_A/V_X)=o(1/K)$. The selected paths are disjoint and the marks are leaves only. The root value is at most $1+o(1)$ and $k\ge K/5$, proving the rate bound.

Before $s_0$, gap survival is at least $1-|S|n^{-1/10}$. Hence the integral of (18) for a given $i$ over this early part is at most $2n^{-1/10}$, by its hitting probability from $z$. Across all gaps, up to time $t_0$ or discovery, the cumulative rate of any label of $S$ is thus at most
$$
 20t_0/K+2(|S|+1)n^{-1/10}\le10^{-4}\Lambda.
$$
Represent these rates by independent mean-one exponential thresholds. This gives the gap laws since before the next discovery the rates are deterministic given the past discoveries, and the survival and first-discovery densities are obtained by integrating the rates. Conditional on that discovery the other residual thresholds stay independent exponentials by memorylessness. This inductively constructs a process with the required law as in F, Section 6. Seeing all but at most two labels of $S$ by $t_0$ requires all but two thresholds to be below $10^{-4}\Lambda$. The probability is at most $|S|^2(1-n^{-10^{-4}})^{|S|-2}\le e^{-\Lambda^{24}}$. This proves (17).

### Conditional comparison using the bridges

Consider $y$ in the range of (13) and any other $x$. On each bridge of length $3s_0$ between two surviving endpoints conditioned to avoid $y$, the chance of a visit to $x$ during the middle $s_0$ is at least $\delta_{yx}s_0/4$. Indeed the law of the bridge is unchanged by (14). The transformed walk has stationary law $\pi^y_i=\pi_i g_y(i)^2/\|g_y\|_\pi^2$. At times $s_0,3s_0$ its transition probabilities to any survivor $i$ are $(1+O(n^{-40}))\pi^y_i$ by (6), (7), (9) and (12). Prepending and appending the two mixing intervals and dividing by the endpoint transition probability therefore bounds any middle event below by half its stationary transformed probability. The stationary transformed probability of missing $x$ in this interval is
$$
 \frac{e^{r_y s_0}}{\|g_y\|_\pi^2}
   \langle g_y,K_{\{y,x\}}(s_0)g_y\rangle_\pi
 \le e^{-\delta_{yx}s_0}
$$
by the operator norm. Since $\delta_{yx}s_0=o(1)$, the desired bound follows.

Use $N=\lfloor(t_0-t_1)/(3s_0)\rfloor$ such consecutive bridges starting at $t_1$. Then $M=o(N)$. For a start $u\sim_X y$ let $Q_y$ mean that $y$ is last and $J_x$ that $x$ is penultimate. On $Q_y\cap J_x$, apart from the two events of (17), at most $M$ labels are unseen by $t_1$ and both $x,y$ are first visited after $t_0$. Expose the trajectory outside the bridges, including endpoints and the future through the next visit to $y$ after $t_0$. Discard configurations with an outside visit to $y$ by $t_0$ or with more than $M$ labels unseen at $t_1$. Require the bridges to avoid $y$. Given the exposed information and this avoidance, they are independent with the endpoint laws just considered by the Markov property.

The event $Q_y$ now requires that all labels other than $y$ be covered before the specified outside visit to $y$. On every successful outcome retain one witnessing bridge for each label not covered outside, at most $M$ bridges. All other bridges can be changed arbitrarily within their conditional laws while retaining $Q_y$. The independent-object comparison A(14) therefore gives
$$
 \Pr_u(Q_y\cap J_x)\le
 e^{-(N-M)\delta_{yx}s_0/4}\,P_X(u,y)+2e^{-\Lambda^{24}} .
 \tag{19}
$$
For clarity, if the specified events on the objects have probabilities $p_i\ge p_*$, sample each conditional on failure and independently replace it by a success with probability $p_i$. Conditional on initial success of $Q_y$, the probability to retain any chosen certificate is at least $\min_{|D|\le M}\prod_{i\in D}(1-p_i)$. Multiplying the resulting comparison by the probability of all failures gives a factor at most $(1-p_*)^{N-M}$. Apply this to middle hits of $x$, with $p_*=\delta_{yx}s_0/4$. If some $p_i=1$ the all-failures probability is already zero. Integrating over the exposed information and avoidance gives at most the full probability $P_X(u,y)$ for the first term. The two bad events in (17) are charged unconditionally. There is no conditioning of individual bridges on early or late coverage.

Now $(N-M)s_0\gtrsim K\Lambda$ with an absolute constant. Divide (19) by (13) for its additive error, and use (11) or (12) for the multiplicative bound. Since $dK\ge2\Lambda$, the exponents from the latter are at least a constant times $\Lambda^{2-1/25}$ or $\Lambda^{1-1/10}$ respectively. Summing over $u$ via (15) proves (16).

## 5. Recovery of terminal rows

From now on write $P=P_H$, $L=L_H$ and omit superscripts $H$ on $Z,c_y,R_y$. We consider both an arbitrary connected simple competitor $G$ with $P_G=P$ and certain weighted arrays used for reconstruction.

### Cut recovery and linear constraints

The zero columns of $P$ identify exactly the cuts, since finishing at $y$ is possible from another start exactly when $H-y$ is connected. There is at least one cut, for example the parent of a selected leaf. The support of $Z[B,B]$ off its diagonal is connected. Indeed choose any cut $c$ and two noncuts $x,y$ in different components of $H-c$. Each such component contains a noncut, by taking a spanning tree through $c$ and using a leaf in the component. Deleting $x,y$ leaves a connected graph, since in either affected component paths to $c$ can be taken avoiding the deleted vertex there, stopping at $c$ before reaching the other component. Thus there is a path covering all interior labels from $x$ to $y$ without revisiting $x$ or reaching $y$ early. This gives $Z(x,y)>0$ by F(29).

Write $Q=P[B,B]$. It is invertible. In fact $Qv=0$ implies $Z[B,B]v=0$ by harmonicity at cuts, so $v$ is constant by connected support and the Laplacian energy. Since $Q$ is stochastic, $v=0$. The first-hit matrix of $B$ is
$$
 U_*=P[\cdot,B]Q^{-1}.
$$
Harmonicity at cuts follows from $Z[C,\cdot]=0$, and the first-hit formula follows by uniqueness of harmonic extension. These identities hold also in $G$. We use the second inverse of F, Section 8 to determine all incidences at cuts. In detail the matrix on $C$ with entries
$$
 T^{\rm hit}_{vc}=\min_{b\in B:\,U_*(c,b)>0}U_*(v,b)/U_*(c,b)
$$
gives hitting $c$ before $B$. Split at the first hit of $c$ or $B$ for the lower bound. For equality choose $b$ reached first from $c$ in a component of the deletion of $c$ away from $v$ when $v\ne c$. The diagonal is one. For $M=L[C,C]^{-1}$, harmonicity gives $T^{\rm hit}=M\operatorname{diag}(M_{cc})^{-1}$. Negative off-diagonals of $(T^{\rm hit})^{-1}$ and positive entries of $(T^{\rm hit})^{-1}U_*[C,B]$ therefore give the cut-cut and cut-noncut edges respectively. All cut incidences agree with $G$.

Let $b=\lceil\log_2 n\rceil$. Consider symmetric arrays $a$ with entries $a_{ij}\in[0,1]$, $a_{ii}=0$, and weighted Laplacian $L_a$. Use the linear conditions
$$
\begin{gathered}
 1\le\sum_j a_{ij}\le20b,\qquad
 L_aP=(L_aP)^{\mathsf T},\qquad
 (L_aP)_{ij}\ge0\quad(i\ne j),\\
 a_{ij}\text{ fixed at all known incidences on cuts}.
\end{gathered}
 \tag{20}
$$
The true adjacency matrix is feasible. In particular we allow a direct edge even in the presence of an indirect path through cuts, since some cyclic pieces may have both. We also allow $a$ to be the adjacency matrix of $G$, with no upper bound on degree in that case. Let $Z_a=L_aP$.

The trace $K_a$ of $L_a$ on $B$ has conductances
$$
 w_a(i,j)=a_{ij}+k_{ij},\qquad
 k_{ij}=\sum_{c\in C:\,c\sim_H i}U_*(c,j),\qquad i\ne j .
 \tag{21}
$$
The fixed cut block makes this Schur complement well-defined even for disconnected arrays. The cut rows of $L_aU_*$ vanish, and its noncut rows are $K_a$. Thus $K_a Q=Z_a[B,B]$ is symmetric with nonnegative off-diagonal entries. Use $K_H,w_H$ for the true trace. Its degree at $i$ is at most $d_H(i)$, and its positive edges are supplied by paths with only cuts in the interior.

### Potential comparison

We prove that for any terminal $x\in Y$ and any of the allowed $a$, there is a scale $b_x>0$ with
$$
 \left|b_xa_{ix}-\mathbf1_{\{i\sim_H x\}}\right|
       \le e^{-\Lambda^{1.7}}\qquad (i\ne x).
 \tag{22}
$$
The terminal has no incident cut, so its trace conductances are just ordinary weights. Its true trace neighbors $N$ are high noncuts. Set $Y'=Y\setminus(N\cup\{x\})$. Every $z\in Y\setminus\{x\}$ has at least $\alpha d/2-3$ ordinary neighbors in $Y'$ by the common-neighbor bound. Thus $Y'$ has diameter $O(\Lambda/\log d)$ by Section 2.

Every vertex of $B\setminus(N\cup\{x\})$ reaches $Y'$ by an ordinary path of length $O(K)$ avoiding $N\cup\{x\}$. Indeed a component of the deletion lying wholly in $W$ could have exits only in $N$. Two distinct exits would close a simple cycle through $W$ and $x$ with at most three terminals, forbidden by the enlargement. A single exit would make that member of $N$ a cut. For the length bound, before first reaching $Y'$ a simple path is inside one component of $H[W]$. When this is a tree we have its diameter bound, and otherwise its entire piece has size at most $g$.

Solve $K_Hu=K_a e_x$ and translate and scale to obtain
$$
 u_x=1,\qquad\max_{i\ne x}u_i=0,\qquad
 K_Hu=b_x K_a e_x,\qquad b_x>0 .
$$
Indeed $K_H$ is a connected Laplacian and the right side has sum zero. The maximum is strict at $x$ before normalization. Otherwise it propagates from any off-$x$ maximizer throughout the true trace with $x$ removed, by the nonpositive right side off $x$. That trace is connected since $H-x$ is connected and ordinary paths can be compressed through cuts. Propagation contradicts a strictly negative entry off $x$, present by the degree lower bound.

Use symmetry to get $Z[B,B]u=b_x Z_a[B,B]e_x$ by multiplying by $Q^{\mathsf T}$. Put $f_i=-u_i\ge0$ off $x$ and take $y\ne x$ with $u_y=0$. The off-diagonal sign gives
$$
 \sum_{i\in B\setminus\{x\}}R_y(i) f_i\le R_y(x)\le e^{-\Lambda^{1.8}} .
$$
By the first bound of (16), all high labels together carry at most $n e^{-\Lambda^{1.8}}=o(1)$ mass of this row. Some low noncut $j$ therefore has $R_y(j)\ge1/(2n)$. It is outside $N$ and $f_j\le2n e^{-\Lambda^{1.8}}$.

At every $i\ne x$ of the trace we have
$$
 \sum_{z\in B\setminus\{i,x\}} w_H(i,z) f_z
    =\deg_{K_H}(i) f_i+w_H(i,x)-b_xa_{ix}.
 \tag{23}
$$
Outside $N$ the final two terms sum to a nonpositive quantity. Propagate the small bound from $j$ to $Y'$, throughout $Y'$ and back to all other noncuts outside $N\cup\{x\}$ along the paths just constructed. An ordinary path of length $l$, compressed through cuts, costs at most $\Delta^l$ in this estimate. A segment of length $s$ with only cuts in its interior gives trace weight at least $\Delta^{-(s-1)}$ by following those steps after entering its first cut. The trace degree is at most $\Delta$. Multiplying gives the claimed cost.

An additional ordinary edge from $Y'$ handles $N\cap Y$. For $i\in N\cap W$, connectivity of the trace without $x$ gives a trace neighbor other than $x$. It cannot be in $N$, since a direct edge or a path via cuts between members of $N$ meeting $W$ closes a forbidden mixed cycle through $x$. This trace edge has a supplying simple path of length $O(K)$, using the same tree diameter or cyclic piece size bound on its cut interior. Propagate from its other endpoint to $i$. Thus the total logarithmic loss everywhere is $O((K+\Lambda/\log d)\log\Lambda)=O(\Lambda\log\Lambda)$. Substituting the resulting uniform small bounds into (23) proves (22), including cut incidences which were fixed from the start.

In a simple competitor $G$, (22) forces every true edge at $x$ present, $b_x=1+o(1)$ and all its other edges absent. For any solution of (20), the upper bound $a_{ix}\le1$ along a true edge gives $b_x\ge1-o(1)$. Summing (22) over the row and using weighted degree at least one gives $b_x\le\Delta+o(1)$. Hence the following first stage of the algorithm fixes all terminal rows.

**First stage.** In (20) determine separately the minimum and maximum of each $a_{ij}$. Require $a_{ij}=1$ if its minimum exceeds $1/(100b)$ and $a_{ij}=0$ if its maximum is below $1/2$. Impose these decisions simultaneously in (20), calling the result the second-stage system. All decisions are correct since $H$ was feasible. The argument does not require that the algorithm know $Y$.

## 6. Integer potentials on the pieces

For either the arbitrary competitor or an array satisfying the second-stage system put $D=L_a-L$. It has zero rows and columns on $Y\cup C$. The product $DP$ is symmetric and therefore vanishes on the columns in $Y$. We first control the absolute row sums of $D$ in the unrestricted case and transfer harmonic tests to all feasible arrays.

### The Green matrix

For either type of graph $X$ in Section 3, write $W_X$ for its jump matrix and $M_X=(\operatorname{Id}+W_X)/2$. Use the symmetric matrix
$$
 T^X_{ij}=\frac1{2d_X(j)}
      \sum_{l\ge0}(M_X^l(i,j)-\pi_j).
 \tag{24}
$$
Writing $D_X$ for the degree diagonal, conjugate $M_X$ by $D_X^{1/2}$ to a symmetric matrix. Its stationary projection is onto the unit vector $(\sqrt{\pi_j})_j$, and its remaining eigenvalues are in $[0,1-\Lambda^{-30}/2]$ by Section 3. Thus $T^X$ is the series of powers minus that projection in the symmetric coordinates, multiplied on both sides by $D_X^{-1/2}$ and by the scalar $1/2$. In particular its Euclidean operator norm is at most $\Lambda^{30}$ and its series tail past $\lceil8\Lambda^{60}\rceil$ has norm $O(n^{-50})$. For any set $S$ and any vector $v$ supported there the same expansion gives
$$
 v^{\mathsf T}T^X v
 \ge \tfrac12(1-\pi(S))\|D_X^{-1/2}v\|_2^2
 \ge \frac{1-\pi(S)}{2\Delta_X}\|v\|_2^2
 \tag{25}
$$
where $\Delta_X$ is the maximum degree. Indeed the projection squared norm at the stationary vector costs at most a fraction $\pi(S)$ by Cauchy--Schwarz.

For $X=H$ write $T=T^H$. We have $LT=\operatorname{Id}-\pi\mathbf1^{\mathsf T}$ and $TL=\operatorname{Id}-\mathbf1\pi^{\mathsf T}$, using $\pi$ as a column vector. From $LP=Z$ we obtain for any $y\in B$
$$
 q(y)=\frac{\mathbf1\sum_z\pi_zP_{zy}-P_{\cdot y}}{c_y}
       =T e_y-T R_y^{\mathsf T}.
 \tag{26}
$$
The corresponding formula holds for modified $X$ with its own $P_X$. For $y\in Y\cup I$ the last term is negligible in Euclidean norm by (16), since $\|R_y\|_2\le\sqrt{\max_x R_y(x)}$. In particular
$$
 Dq(y)=0\quad(y\in Y),\qquad
 q(y)=T e_y+\text{negligible error}\quad(y\in Y\cup I).
 \tag{27}
$$

### A degree bound in an unrestricted competitor

Every $i\in W$ has $T_{iy}\ge\Lambda^{-O(1)}$ for some $y\in Y$. To see this let $s$ be the size of its component in $H[W]$, with $s\le\Lambda^5$. Ground the Laplacian there on $Y$. Each diagonal of its inverse is at most $s$, since retaining a path to the boundary bounds effective resistance above by $s$. Equivalently, a vector of value one at the vertex and zero at the boundary has energy at least $1/s$ along that path. Positive definiteness then bounds every inverse entry in absolute value by $s$. The mean hitting times of the lazy walk solve this grounded system with right side twice the degrees. Thus their maximum is at most $20s^2\Lambda$. With probability at least half there is a hit by $40s^2\Lambda$ steps, with at most $10s\Lambda$ possible first terminals. For some $y$ the expected number of visits by the series truncation in (24) is therefore at least $1/(20s\Lambda)$. Subtracting the stationary terms through the truncation costs $O(\Lambda^{61}/n)$, and the series tail is negligible. Division by $2d_H(y)$ gives the claim.

For this $y$, only $\Lambda^{O(1)}$ labels $z$ have $|T_{zy}|\ge T_{iy}/2$, by the operator norm. At every other label $q_i(y)-q_z(y)$ is positive and at least $\Lambda^{-O(1)}$ by (27). All differences are bounded by $\Lambda^{O(1)}$. The equality $Dq(y)=0$ says the sum of these differences over neighbors of $i$ in $G$ equals the sum in $H$. The latter and the possible negative contributions in $G$ are polynomially bounded in $\Lambda$, since $G$ is simple. This bounds the number of remaining neighbors in $G$ by a polynomial in $\Lambda$. We have proved
$$
 \max_i\sum_j|D_{ij}|\le\Lambda^{O(1)}
 \tag{28}
$$
in the unrestricted case. The bound is immediate from (20) for second-stage arrays.

### Potentials and their consequences

For the transpose $a'$ of any row of $D$, put $v=Ta'$. Then $Lv=a'$ by the zero sum, and $v_y$ is negligible at every $y\in Y$ by (27) and (28). Let $f$ be supported on one piece of $\mathcal F$, bounded by its size and harmonic on $W$. The vector $Lf$ is supported on $Y$ with absolute sum polynomial in $\Lambda$ since there are at most $\Lambda^5$ vertices in the piece and the degrees are bounded. Hence
$$
 (Df)_i=(a')^{\mathsf T}f=v^{\mathsf T}Lf
           =\Lambda^{-\omega(1)} .
 \tag{29}
$$
Here and below estimates are uniform over the indicated choices of arrays, tests and indices. The right side denotes an error in absolute value. For integer $a$ and integer $f$ the result is exactly zero.

The indicator of any piece, including a cyclic one, is such a test. At every vertex of $W$ in the piece this gives negligible total weight on any edges going to other pieces, by nonnegativity and the absence of such edges in $H$. Thus an integral solution has no new edges between pieces.

Within a tree piece let $S$ be the minimal subtree spanning its terminals, and project each label $z$ to its closest vertex $p(z)$ of $S$. A tree with one terminal has that single projection. For any path of $S$ between two distinct terminals take as $f$ the integer distance along the path from the first terminal to the closest point on the path, extended by zero off the tree. This function is harmonic on $W$, since along the path changes of size one cancel at interior vertices in $W$, and it is constant along each branch. For each positive integer level up to the length of the path sum (29) over all vertices at or above that level. Only polynomially many terms in $\Lambda$ occur. The common edges inside $Y$ cancel. In $H$ the remaining current across that level is one, from the single path edge there. In $a$ each contribution is nonnegative. Hence
$$
 \sum_{\substack{ij\text{ crossing the level}\\ \{i,j\}\cap W\ne\varnothing}}
       a_{ij}|f_i-f_j|=1+\Lambda^{-\omega(1)} ,
 \tag{30}
$$
counting each unordered pair once. For integral solutions the sum is exactly one.

First consider integral solutions, including the arbitrary competitor. Any two distinct vertices of $S$ lie on a common terminal path, since every edge of $S$ separates terminals. For an edge with different projections, apply (30) on a path containing both projections. They must be adjacent. At each edge $uv$ of $S$ a terminal path through it then forces an edge across the corresponding level whose projections are exactly $u,v$. Indeed adjacent projections on opposite sides of this level can only be $u,v$. If $u,v$ are both noncuts of $W$, neither has an attached pendant branch, so their projection classes are singletons. Every other edge of $S$ is already fixed by a terminal or cut. All edges outside $S$ in the tree piece are also fixed, since a pendant branch attaches at a cut and every internal vertex of the branch is a cut. These cut statements hold in $H$ since leaving the tree piece is possible only at its terminals. Thus every original edge of the tree piece persists. Any additions can only join leaves of the pendant part with equal projection, since a second edge crossing any level would violate (30). This includes the case of a single terminal. In any nonsingleton class only its leaves are available noncuts of $W$.

For fractional arrays, a false pair with projections at distance at least two has weight at most $1/2+o(1)$ by (30) using a level where its drop is at least two. For adjacent projections, the original edge either is fixed and takes the full unit current at that level, leaving $o(1)$ for a false pair, or the two classes are singletons so there is no false pair. Two distinct noncuts of $W$ with equal projection are leaves in the same class. Their path has only cut interiors, so $k_{ij}>0$ in (21). Conversely a true edge in a tree piece with both endpoints noncuts of $W$ cannot have $k_{ij}>0$, since the indirect path and direct edge would form a cycle there. Thus (30) plus this simple path test recognizes all tree rows by thresholding maxima, as used in Section 9.

## 7. A sign constraint on the cyclic pieces

We now prove, for any second-stage array or the unrestricted competitor,
$$
 D[I,I]\succeq-\varepsilon_n\operatorname{Id},
 \qquad \varepsilon_n=\Lambda^{-\omega(1)} .
 \tag{31}
$$
The notation means the quadratic form is bounded below by $-\varepsilon_n$ times the squared norm. The statement is vacuous for $I=\varnothing$. It uses the signs of $L_aP$ on the exceptional block and an upper bound on the individual entries of $R_y$ for $y\in I$. No hypothesis on the rank of a matrix of terminal values within a cyclic piece is needed.

For distinct $i,j\in I$, (26) and the zero row sums of $D$ give
$$
 0\le\frac{(L_aP)_{ij}}{c_j}
    =R_j(i)-(DT)_{ij}+(DTR_j^{\mathsf T})_i .
 \tag{32}
$$
The first and last terms on the right are negligible by (16), (24) and (28). Also for $i\in I$,
$$
 \sum_{z\notin I}|D_{iz}|=\Lambda^{-\omega(1)} .
 \tag{33}
$$
Indeed the rows and columns at cuts and terminals agree exactly, and the remaining terms come from edges going to other pieces, handled by the indicator tests of Section 6. Set $D_*=D[I,I]$, $T_*=T[I,I]$, $M_*=D_*T_*$. Equations (32) and (33) show that every off-diagonal entry of $M_*$ is bounded above by a negligible error. Each column sum is negligible as well. This follows from symmetry and zero sums of $D$, (33), the Green bound, and $|I|\le g$.

Choose one negligible bound $\eta$ on positive off-diagonals and absolute column sums. For each column $j$,
$$
 (M_*)_{jj}-\sum_{i\ne j}|(M_*)_{ij}|
     \ge -(1+2|I|)\eta .
 \tag{34}
$$
Every eigenvalue therefore has real part at least this lower bound by the column disk estimate, or by taking a largest coordinate of an eigenvector of the transpose. By (25) the matrix $T_*$ is positive definite with smallest eigenvalue at least $\Lambda^{-O(1)}$ since $|I|\le g$. The product $M_*$ is similar to the symmetric matrix $T_*^{1/2}D_*T_*^{1/2}$. That matrix is bounded below in quadratic form by $-(1+2|I|)\eta\operatorname{Id}$. Conjugating the inequality by $T_*^{-1/2}$ therefore proves (31).

Two consequences will be used. First, for $i\in I$, every integral solution has degree there at least $d_H(i)$ by integrality and (31). Second, any solution with $D_{ii}\le0$ satisfies
$$
 |D_{ij}|^2\le (D_{ii}+\varepsilon_n)(D_{jj}+\varepsilon_n)
     \le\varepsilon_n \Lambda^{O(1)}
          \qquad(j\in I\setminus\{i\})
 \tag{35}
$$
by the two-by-two principal minors and (28). Thus such a row agrees with the true row after rounding individual weights at $1/2$, also using (33). In particular an integral solution with equal degree has exactly the true row.

## 8. Proof of determination

Let $G$ be the unrestricted competitor. By Sections 5 and 6 its adjacency matrix agrees with $H$ at the terminals and cuts. There are no deletions on tree pieces and all possible additions there are between pendant leaves of a single projection class. These lie in the same component of $H[W]$ since the attachment is a cut and hence in $W$, and the paths to it have no terminal. Elsewhere changes are confined to pairs of $I$ in a common cyclic piece.

The selected paths keep their specified degrees at nonroot vertices. Their interior vertices are degree-two cuts, whose incidences are fixed. A selected leaf $a$ cannot receive an extra edge. If it did, its other endpoint would be another pendant leaf in the same tree and hence reachable in the original tree from the other neighbor of the parent of $a$, avoiding that parent. The parent has degree two and its only two neighbors would then still be connected after deleting it in $G$, so it would cease to be a cut. This contradicts equality of cut sets. These facts prove that $G$ satisfies all modification hypotheses of Section 3.

We can now apply the sign argument in the reverse direction. Use $G$ as the base graph in (24)--(26), and $L-L_G=-D$ as the difference. The two graphs have the same $P$. Thus (32) holds with $G$ as base and $L P=Z$ supplying the off-diagonal sign, with its own denominator $c_j^G>0$. The last bound of (16) is exactly the row estimate for $R^G_j$ on $I$. The polynomial row bound for $-D$ is unchanged, and (33) holds with left side zero since no cross-piece changes remain. Bounds (24) and (25) for $G$ hold by Section 3. Repeating (34) gives
$$
 -D[I,I]\succeq-\Lambda^{-\omega(1)}\operatorname{Id}.
$$
Together with (31) this forces $D[I,I]=0$ by integrality. Therefore the only possible changes anywhere are the additions between leaves of a common projection class in the tree pieces.

### Excluding additions between leaves

We give the excursion argument of F, Section 10 to clarify its applicability in the presence of the other pieces. Write $F_+$ for the added graph including its isolated vertices, so $D=L_{F_+}$. For every union $A$ of components of $F_+$ one has $D\mathbf1_A=0$. By symmetry of $DP$ this implies $DP\mathbf1_A=0$. Thus $p_z(A)=\sum_{y\in A}P_{zy}$ is constant on each component of $F_+$.

Suppose an added edge joins leaves $a,b'$ with different parents. Choose $a$ so its parent $c$ is off the terminal spanning subtree, possible since the class has only one attachment. In $H-c$ each component is joined to $c$ by a single edge because $c$ lies in a pendant branch. Since $c$ remains a cut in $G$, there is a component $A$ of $G-c$ disjoint from $a,b'$. It is a union of components both of $F_+$ and of $H-c$ since $c$ has no added edges. In $H-c$ write $D'$ for the component containing $b'$ and $R'$ for all remaining components outside $A,D',\{a\}$.

Use independent rate-one clocks on outgoing edges of $c$ in $H$, triggering independent excursions until returning to $c$ and freezing clocks during excursions. The next edge is uniform, so this realizes the jump chain. In this clock time let $F_A,F_{D'},F_{R'}$ be the distribution functions of times to cover those sets from $c$, with value one for an empty set. They are independent across the disjoint families of excursions. Write $F_{D'}^{b'}$ for coverage including an initial walk from $b'$ to $c$. Then
$$
 \begin{aligned}
 p_a(A)&=\int_0^\infty F_{R'}(t)F_{D'}(t)\,dF_A(t),\\
 p_{b'}(A)&=\int_0^\infty F_{R'}(t)(1-e^{-t})F_{D'}^{b'}(t)\,dF_A(t).
 \end{aligned}
$$
The completion time of $A$ is positive, finite and continuous in law. For $t>0$ take $N\sim\operatorname{Poisson}(t)$. Let $q_j$ be the probability to cover $D'$ in $j$ excursions along its unique edge. These probabilities increase weakly to one, with $q_0=0$ and $q_1<1$ since the neighbor can return immediately without visiting $b'$. The initial walk from $b'$ must hit that neighbor before $c$, and its suffix supplies a full independent excursion. Thus $F_{D'}^{b'}(t)\ge\mathbb E q_{1+N}$. The mass ratio of $1+N$ to $N$ conditioned positive is $j(1-e^{-t})/t$ at $j\ge1$, strictly increasing from below one to above one. Hence
$$
 F_{D'}(t)=(1-e^{-t})\mathbb E(q_N\mid N>0)
           <(1-e^{-t})F_{D'}^{b'}(t).
$$
Because $F_{R'}(t)>0$ for $t>0$ this gives $p_{b'}(A)>p_a(A)$, a contradiction.

Only additions between siblings remain. Couple the walks by expanding each visit to a leaf in $H$ to an excursion in its sibling set in $G$ up to the return to the parent, almost surely finite. The collapsed walk has the original law because only leaf transitions changed. A selected leaf $z$ has no sibling. If it is last in $H$ it remains last in $G$. If a sibling edge $ab'$ has been added, start at its parent, cover $H-\{a,z\}$, then visit $z$ before $a$. Such a trajectory has positive probability since removing two leaves preserves connectivity. During the earlier visit to $b'$ the expanded walk can visit $a$ and return to the parent, with other expansions up to $z$ returning immediately. This gives strictly greater probability of finishing at $z$ in $G$, a contradiction. We conclude $G=H$, proving Theorem 1. $\square$

## 9. A polynomial algorithm

The algorithm obtains the cut incidences and indirect weights (21), sets up (20), and uses the first stage at the end of Section 5. It need not know $d$, the core, the terminals, the pieces or which pieces contain cycles. In the second-stage system construct two binary candidate rows at each vertex $i$.

1. **Tree candidate.** Retain every fixed entry. For any remaining pair $ij$, put one precisely when $k_{ij}=0$ and the maximum possible $a_{ij}$ exceeds $3/4$.
2. **Degree candidate.** Minimize $\sum_{j\ne i}a_{ij}$ over that system. Take any optimizer and round its entries in row $i$ individually to one for values exceeding $1/2$ and to zero otherwise.

For every $i\notin I$ the tree candidate is correct by Section 6 and the fixed rows of cuts and terminals. For every $i\in I$ the degree candidate is correct, since the true array is feasible, so the minimizer has $D_{ii}\le0$ and (35) applies. Thus the original array can be obtained by selecting one of the candidates at each vertex.

Test these binary choices for feasibility in the second-stage system. Each condition requires only one or two rows. In particular the row of $L_aP$ depends only on the same row of $a$. Symmetry of $a$ and of $L_aP$ can therefore be imposed by forbidding individual pairs of choices at two vertices. Degree, fixed entries and off-diagonal signs give unary constraints. Each forbidden choice or pair is one clause on at most two Boolean variables. Consequently one can test whether any specified candidate at a given vertex can occur in a feasible selection by a two-satisfiability test with that choice fixed.

At each vertex independently take a feasible candidate of least degree. This is consistent. In fact every feasible selection is an integral solution of the second-stage system. On the tree pieces all true edges persist, and the only possible extra weights are additions. At the cuts and terminals the rows are fixed. For $i\in I$ the degree is at least the true degree by (31), and equality gives the exact true row by (35). Since one simultaneous selection yields $H$, the least attainable degree in every row is exactly the true degree and every tie at that degree gives the same row. The graph returned is $H$.

There are $O(n^2)$ linear programs of polynomial size and $O(n)$ Boolean feasibility tests of polynomial size. Rational linear programming, including finding an optimizer, is polynomial in bit length by the ellipsoid theorem, see [the ellipsoid theorem, Theorem 1](https://resources.mpi-inf.mpg.de/departments/d1/teaching/ss10/opt/handouts/lecture14-ellipsoid.pdf#page=1). For the Boolean step one can use the implication graph algorithm of [Aspvall, Plass and Tarjan](https://mathweb.ucsd.edu/~sbuss/CourseWeb/Math268_2007WS/2SAT.pdf#page=1). The cut calculations use rational elimination and a bounded number of further layers of arithmetic, comparisons and inversions. Denominators can be cleared and the bit lengths of minors bounded by the determinant expansion. All costs are therefore polynomial in the length of the supplied rational input. Undefined inverses, missing cuts, infeasibility or inconsistent outputs may be reported as failure. The input preparation problem is separate. This proves Theorem 2. $\square$

### One rule across the two degree ranges

**Corollary 3.** For any sequence $0\le p=p_n\le1$ with $np\ge D_0$, take $H$ with the law of $G(n,p)$ conditioned on connectivity. Then the probability of determination is $1-p^{\binom n2}+o(1)$. A single polynomial-time algorithm, given only $P_H$, recovers $H$ with probability $1-o(1)$.

Use the one-inverse branch of A, Section 8, when $|C|^8<n$, and the algorithm of this section otherwise. The first probability refers to uniqueness against all competitors. The second concerns the random input graph, for which one can return the complete graph on its matrix even when a cycle shares that matrix.

It suffices to pass from every subsequence to a further one on which $d_n=np_n$ tends to a finite $d_*\ge D_0$ or to infinity. In the finite case Sections 1–9 apply with $d=d_n$ throughout. To spell out the uniformity, in (3) keep $R$ at $d_n$ before taking the power $s$. The first and last bin counts converge with the Poisson means evaluated at $d_*$, the tail bounds are summable uniformly for large $D_0$, and the Taylor bounds are uniform on compact degree intervals. The witness sums use strict exponential margins for all $d\ge D_0$. The expansion, walk and matrix estimates use the actual thresholds at $d_n$, with the remaining constants bounded on this compact interval. No convergence of the rounded thresholds is needed. The selected paths ensure $|C|^8\ge n$ with high probability, and $p^{\binom n2}=o(1)$.

In the diverging case determination follows from A, Theorem 1. Its small-cut branch is unchanged. In the ranges where A proves its linear programming branch, use (20) in place of A(19). We have dropped the constraint setting $a_{ij}=0$ when $k_{ij}>0$. The proof of A(20) uses the fixed cuts, signs, symmetry, degree bounds and the absence of cut neighbors at the terminals, so it still fixes every terminal row. The estimate A(21) for the integer tree tests also holds unchanged. Its level argument bounds every false pair with distinct projections by $1/2+o(1)$, and the indicators control pairs in different trees. The remaining false pairs with equal projection have $k_{ij}>0$. The tree candidate therefore excludes them, and includes every true edge since the true array satisfies A(19).

For an integral solution of the relaxed second stage, each level of a terminal path has total current exactly one after cancelling fixed edges inside the terminal set. A crossing with drop at least two is impossible. For adjacent projections the original edge is fixed if incident to a cut or terminal, and otherwise both projection classes are singletons. Hence every original edge persists. All pieces here are trees, so only additions are possible. Every least-degree feasible row is the true row, as required for the Boolean selection above. The ranges and subsequence argument of A, Section 8, now give the algorithmic conclusion. $\square$

## 10. Finite checks

The [reference implementation](reconstruct_fixed.py) accepts the JSON format of A. It uses the earlier one-inverse rule when $|C|^8<n$. For fixed $d$ in Theorems 1 and 2 this branch occurs with probability tending to zero because the selected paths have at least $n^{0.45}$ distinct cut parents.

The program adds a safeguard when $0<|C|^8<n$. For the one-inverse guess $G$, check connectivity and require $L_GP$ to be symmetric with nonnegative off-diagonal entries. If a check fails, run the linear programs and Boolean selection instead. The flux conditions in (20) hold for every true graph. No correct answer is lost and Corollary 3 still applies. These are only necessary tests. The option `--lp-only` forces the LP branch. The example uses exact simplex, which can take exponentially many pivots.

Run `python3 -ESB verify_fixed.py` for the [checks](verify_fixed.py). The [transcript](fixed-recovery.txt) records 4,200 Boolean systems checked against brute force, 2,520 rational covering objectives, Green identities on all 770 connected labelled graphs of orders three through five and 20,682 three-row sign tests. The safeguard rejected all 137 incorrect one-inverse guesses. Both the default and the LP branch alone recovered all 521 graphs with cuts and seven specified examples of orders six through nine. These finite checks do not establish an asymptotic assertion.

The table reports successes over inputs. The two initial branches use disjoint samples.

| Order | One inverse | LP and 2-SAT | Unfiltered total | Default with safeguard |
| --- | ---: | ---: | ---: | ---: |
| 3 | 3/3 | — | 3/3 | 3/3 |
| 4 | 4/16 | 12/12 | 16/28 | 28/28 |
| 5 | 125/250 | 240/240 | 365/490 | 490/490 |
| Total | 132/269 | 252/252 | 384/521 | 521/521 |

To see the effect of the safeguard use the [matrix of the clique with a leaf](fixed-example.json). The first command returns the four edges incident to vertex 0. The second also returns the three edges among vertices 1, 2 and 3.

~~~sh
python3 -ESB reconstruct_fixed.py --no-retry < fixed-example.json
python3 -ESB reconstruct_fixed.py < fixed-example.json
~~~

### Why the indirect weights still matter

The tree with edges $01,02,03,34$ illustrates a consequence of relaxing A(19). Its leaves $1,2$ have the same parent, so $k_{12}>0$. Write $v=e_1-e_2$. Interchanging the leaves gives $v^{\mathsf T}P=-P_{12}v^{\mathsf T}$. Adding the edge $12$ changes the flux by $-P_{12}vv^{\mathsf T}$, which is symmetric and has nonnegative off-diagonal entries. In particular the $12$ entry increases from $1/10$ to $13/30$, preserving (20). The cut incidences and degree bounds allow both arrays. The second-stage range on the false pair is the full interval $[0,1]$. Both candidates exclude it, one by the indirect weight and the other by degree. Thus testing the maximum alone could accept a false edge.
