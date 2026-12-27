# Recognition after conditioning below logarithmic mean degree

**Research draft for independent review.** For a finite connected simple graph $H$ let $P_H(x,y)$ be the probability that a simple random walk starting at $x$ discovers $y$ last, counting $x$ as visited at time zero. Call $H$ *determined* if every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$.

**Theorem 1.** Let $H$ have the law of $G(n,p)$ conditioned on connectivity. Suppose
$$
 d=np=o(\log n),\qquad d/\log\log n\longrightarrow\infty .
 \tag{1}
$$
Then $H$ is determined with probability tending to one.

**Corollary.** Under just $np/\log\log n\to\infty$, the conditional probability of determination is $1-p^{\binom n2}+o(1)$.

Indeed if $np/\log n$ is bounded below by a fixed positive constant, use the corollary of [the forest argument](forest-recovery.md), hereafter **F**. When $np/\log n\to0$ use Theorem 1 and $p^{\binom n2}=o(1)$. Passing to further subsequences covers the full range. The competitors in these conclusions have no degree assumptions. The same conclusions hold up to isomorphism by simultaneous relabelling.

The [question of Philip Weiss](https://mathoverflow.net/questions/519774) concerns recognition from last discoveries. For the cover time of the giant component under the independent-edge law, [Cooper and Frieze](https://doi.org/10.1002/rsa.20201) identified the importance of long pendant paths. Here connectivity itself is imposed and we compare probabilities at specified labels. Theorem 2 below gives a limit law for the last discoveries in (1).

The proof uses F for deterministic identities, the comparison with exponential thresholds and the integer potentials on a forest. We cite its equations as F(3), F(4) and so on. The [intermediate argument](sublog-recovery.md) gives an explicit two-inverse rule when $d^2/(\log n\log\log n)\to\infty$. The present proof of recognition does not require an accurate inverse row at every label.

## 1. Why two sets of vertices are used

Put
$$
 \Lambda=\log n,\quad a=d-\log d,\quad K=\lceil 2\Lambda/d\rceil,\quad
 k_0=\Lambda/(2a),\quad
 T=\max_{k\in\mathbb Z_{\ge1}} k(\Lambda-ka).
 \tag{2}
$$
Let $k_*$ be a maximizing integer. Then
$$
 K\to\infty,\qquad k_*\sim k_0\sim K/4,\qquad
 T\sim K\Lambda/8\sim K^2d/16,\qquad K\log\Lambda=o(\Lambda).
 \tag{3}
$$
We have $e^{-\Omega(d)}=\Lambda^{-\omega(1)}$, where the latter notation means smaller in absolute value than every fixed inverse power of $\Lambda$ eventually. All constants below are absolute. All estimates are uniform in the indicated vertices and sets.

We first remove vertices of low remaining degree. The high vertices left behind have many high neighbors even when $K$ exceeds $d$. For walk estimates, count distance by the number of high vertices on a path. A long string of removed vertices can then be treated in the same ball as its root. For the algebraic argument we later enlarge the removed set to include every immediate neighbor of a removed vertex. The remaining high vertices will supply the columns of $P_H$ used to test the forest. This second enlargement allows us to dispense with sharp relative estimates near all possible singleton marks.

## 2. Geometry of the first deletion

Fix $\beta=10^{-5}$, $\nu=10^{-7}$ and $0<\alpha<1/10$ with $\alpha(1-\log\alpha)<\beta/4$. Let
$$
 h=\lfloor\nu d/\log d\rfloor,\qquad m=\lceil n/d^{3/4}\rceil .
$$
Repeatedly delete any vertex with fewer than $\alpha d$ neighbors in the remaining graph, until no such vertex exists. Call the deleted set $U$ and its vertices *low*. Call the others *high*. This is independent of the deletion order, since no deleted vertex can belong to any induced graph of minimum degree at least $\alpha d$, as seen from the first deletion in that graph. Each low vertex has fewer than $\alpha d$ neighbors in the final high set.

Write $\delta(x,y)$ for the minimum number of high vertices on a path from $x$ to $y$, counting the endpoints when high, and set $\delta(x,x)=0$. This symmetric nonnegative function satisfies the triangle inequality and can vanish on distinct low vertices. Use minimum distances for sets. A ball includes all edges between its vertices. Group the low vertices by connected components under the relation $\delta\le20h$.

With conditional probability $1-e^{-\Omega(d)}$ these properties hold.

1. The maximum degree is at most $10\Lambda$, the degree sum $V$ is of order $nd$, and any two distinct vertices have at most two common neighbors.
2. We have $|U|\le n e^{-(1-2\beta)d}$. Each group contains at most $K$ low vertices. The ball of $\delta$-radius $5h$ about every low vertex is a tree.
3. Every set of $j\le m$ vertices spans at most $\sqrt d\,j$ edges. For $m\le j\le n/2$, each set of size $j$ has at least $dj/4$ outgoing edges and volume at most $20dj$. Two disjoint sets of size $m$ have a joining edge.

### Conditional counting

F(3) uses only $d\to\infty$ and $np^2=o(1)$ here. With $\mathcal C$ denoting connectivity and $q=(1-p)^{n-1}\sim e^{-d}$, the resulting bound for prescribed edges $E$ on labels $R$ and a decreasing test $\mathcal A$ on the other edges is
$$
 \Pr(E\text{ present},\mathcal A\mid\mathcal C)
 \le p^{|E|}(1-2q)^{-|R|}\Pr(\mathcal A\mid E\text{ present}).
 \tag{4}
$$
Indeed adding the edges is unnecessary for connectivity if their endpoints already lie in the component larger than half the graph. That event has probability at least $(1-2q)^{|R|}$ and is positively associated with connectivity after the additions. For every fixed power of $\Lambda$ the correction in (4) is $1+o(1)$ on sets of that size.

The bounds for stars of size $\lceil10\Lambda\rceil$ and for pairs having three common neighbors are $(1+o(1))n(ed/(10\Lambda))^{10\Lambda}$ and $O(n^5p^6)$ for the first two local failures. For $j\le m$, the small-set calculation in F, Section 2 gives summands at most $\exp[-c\sqrt d\,j\log(n/j)]$, with $j\ge\sqrt d$ for feasible choices. They sum to $e^{-\Omega(d)}$. The two decreasing failures for larger sets have the unconditional bounds
$$
 \sum_{m\le j\le n/2}(en/j)^j e^{-dj/16},\qquad
 (en/m)^{2m} e^{-pm^2}.
$$
To exceed volume $20dj$ requires at least $\lceil10dj\rceil$ distinct incident edges among at most $nj$ possibilities. By (4) the failure probability over $m\le j\le n$ is at most
$$
 e^{4qn}\sum_{j\ge m}(en/j)^j(e/10)^{10dj}=e^{-\Omega(dm)}.
$$
These bounds include the upper bound on $V$.

For the low sets use the following witness count. Suppose a connected subgraph has $l$ vertices with $j$ of them marked, each mark having fewer than $\alpha d$ neighbors outside those $l$ vertices. For $l$ bounded by any fixed power of $\Lambda$, the expected number of witnesses with a spanning tree is at most
$$
 n(10d)^l e^{-(1-\beta)jd}.
 \tag{5}
$$
Choose a rooted plane tree shape in at most $4^{l-1}$ ways by its edge traversal, assign distinct labels and choose a subset of marks in at most $2^l$ ways. The external degree tests are independent before conditioning and decreasing, each with probability at most $e^{-(1-\beta)d}$ by the binomial lower tail, since $lp=o(1)$. Apply (4). If the graph is also required to contain a cycle, the bound in (5) can be multiplied by $l^2p$, by prescribing an extra edge. The counts are bounds on witnesses and need no independence of the chosen deletion process.

### Sizes, groups and cycles

Every component of the deleted set at any stage has all its vertices eligible as marks in (5). A vertex had fewer than $\alpha d$ remaining neighbors on its deletion and can have no previously deleted neighbor outside its present component. If a component first exceeds size $K$, it has size at most $1+10\Lambda K$ by the maximum degree. Summing (5) with $j=l>K$ through this size gives $e^{-\Omega(\Lambda)}$. The expected number of vertices in witnesses of size at most $K$ with all vertices marked is at most $n e^{-(1-\beta-o(1))d}$. Markov's inequality gives the asserted bound on $|U|$ and thus the remaining volume bound.

If a group is larger than $K$, take a connected union in its auxiliary graph of whole components of $H[U]$ giving $K<j\le2K$ low vertices. Such components are joined by paths with at most $20h$ high vertices and no low interior, by splitting any connecting path at its low vertices. The witness uses at most $l\le j+20hj$ vertices. It includes the entire low components, so all $j$ lows have the required external degree bound. By (5), summing over these sizes costs at most
$$
 \Lambda^{O(1)} n\exp[-(1-\beta-21\nu+o(1))Kd]=e^{-\Omega(\Lambda)}.
$$

If a low-centered ball of $\delta$-radius $5h$ contains a cycle, choose a spanning tree of shortest paths from its center, breaking ties by the fewest total edges. Such paths exist by minimizing the pair of costs lexicographically, using positive second costs for every step. Two tree paths and one extra edge give a connected cyclic witness using at most $10h$ high vertices. Include the entire low components encountered. This adds no high vertices, and the total number $j$ of low vertices is at most $K$ by the group property. The cyclic version of (5) with $l\le j+10h$ bounds the failure probability by
$$
 \Lambda^{O(1)}\sum_{j=1}^K(10d)^{j+10h} e^{-(1-\beta)jd}
 =e^{-\Omega(d)}.
$$
This proves the geometry.

The high graph is connected and has diameter $O(\Lambda/\log d)$, even after deleting any fixed number of high vertices. More generally the same holds for every nonempty induced graph of minimum degree at least $\alpha d/4$. Indeed if a ball of $j$ vertices grows by one step to size $l\le m$, then $\sqrt d\,l\ge\alpha dj/8$ by the spanned-edge bound. Thus each ball grows by at least $d^{1/3}$ until exceeding $m$, after which any two meet or have a joining edge.

The edges meeting $U$ form a forest after discarding isolated high vertices. Here is a useful justification including components with many high contacts. Contract each component of $H[U]$ to a node. A cycle in the resulting bipartite incidence multigraph would use at most $K$ such nodes by the group property, but $K$ may exceed $h$. Instead apply the cyclic version of (5). The cycle uses at most $j$ high vertices if the total size of its low components is $j$. Including those whole low components gives $l\le2j$, $1\le j\le K$, with all external tests available. Summation gives $e^{-\Omega(d)}$. Cycles within a low component are already excluded. The cut description of F, Section 3 now applies. In particular every high cut has an adjacent low vertex in a pendant tree. Hereafter include this forest property among the typical properties.

## 3. Path counts and the cost of extra branches

Let $M_j$ count the oriented paths of length $j$ beginning at a leaf, with all internal degrees two and no condition on the root. For $1\le j\le K$, let $D_j$ be the set of leaves on these paths whose root is high and whose low group consists of exactly the $j$ nonroot vertices. All nonroot path vertices are low since $\alpha d>2$ eventually. Set
$$
 D=\bigcup_{j=1}^K D_j,\qquad \mu_j=n d^j e^{-jd}=e^{\Lambda-ja}.
$$
Distinct members of $D$ have $\delta$-distance greater than $20h$. With high conditional probability simultaneously,
$$
 |D_j|\le\Lambda^2\mu_j,\qquad
 |D_j|=(1+o(1))\mu_j\quad\text{if }\Lambda-ja\ge\Lambda/8 .
 \tag{6}
$$

For the proof let $c_{n-j}$ be the unconditioned probability of connectivity on $n-j$ vertices at the same $p$. We have
$$
 c_{n-j}/c_n=1+O(e^{-cd})\qquad(0\le j\le2K)
 \tag{7}
$$
for some $c>0$. The upper bound follows by connecting the extra vertices directly to the remainder at cost $(1-(1-p)^{n-j})^j=1-e^{-\Omega(d)}$ in probability. Under connectivity, a fixed set of $j$ labels misses the closed neighborhood of $U$ with probability $1-e^{-\Omega(d)}$ by exchangeability and Section 2. Also with this probability no vertex loses two neighbors on deleting these labels. Indeed on the maximum-degree event the union bound for a uniform $j$-set is $O(n\Lambda^2(j/n)^2)$, and exchangeability gives the same bound for any fixed list. Thus the remaining high graph is connected by its internal minimum degree, and all lows are still attached. This proves the lower bound in (7).

Prescribing a counted path leaves the connected law on the remaining $n-j$ vertices, including its root. As in F, Section 3,
$$
 \mathbb E(M_j\mid\mathcal C)=(1+O(e^{-cd}))\mu_j,\qquad
 \mathbb E(M_j(M_j-1)\mid\mathcal C)\le(1+O(e^{-cd}))\mu_j^2.
$$
The errors in logarithms of the edge and label factors are $O(K^2/n+K^2p+Knp^2)$, and (7) applies to one or two paths. The second moment counts paths with disjoint nonroot sets, neither root among those sets. Other pairs of distinct counted paths are impossible on a connected graph of more than $2j+1$ vertices, since two forced chains meeting before their roots would have no exit. The roots may coincide. Chebyshev's inequality gives relative error $o(1)$ simultaneously for the large means in (6), for instance with tolerance $1/\Lambda$. Markov's inequality gives the simultaneous upper bound for $M_j$.

### A path with another low vertex nearby

We give the counting details because a low vertex need not have small total degree. A counted path missing $D_j$ either has low root or leads from its high root to another low vertex within $20h$ high steps. In the first case include its entire low component. In the second take a shortest such continuation with no low interior and include the entire new low component. In either case there are $r\ge1$ extra low vertices, with $r\le K$ on the typical properties, and $0\le b\le20h$ high vertices in the continuation including the original root if high. The original $j$ nonroot vertices have their forced degrees. Mark the $r$ extra lows by their external tests.

The $j$ path edges, $b$ further path edges and $r-1$ tree edges on the extra lows give a connected witness on $j+b+r$ vertices. If the original root is low, the $r$ extra lows are connected after dropping the $j$ pendant vertices. Choose the ordered paths first and require the tree on the remaining extra labels. There are at most $n^{j+b+r} r^{O(r)}$ choices, using the elementary tree count. By (4), after requiring the edges, the missing edges touching the first $j$ vertices cost $e^{-jd+o(1)}$. They are disjoint from the external tests of the $r$ extra lows. The expected count on the typical properties is bounded by
$$
 (1+o(1))\mu_j
 \sum_{b=0}^{20h}d^b\sum_{r=1}^K d^{r-1}r^{O(r)}e^{-(1-\beta)rd}
 \le\mu_j e^{-0.9d}.
 \tag{8}
$$
Here $\log\Lambda=o(d)$. Thus the loss is negligible with high conditional probability, proving (6). In particular $M_1\sim |D_1|\sim\mu_1$, and $|D_1|\le |C|\le K M_1$ by the distinct roots and F(4).

### Counting by shortest escape distance

For $i\in U$, let $l$ be the ordinary number of edges on a shortest path to the high graph, and $j$ the size of its component of $H[U]$. Then $l\le j\le K$. For $i\notin D$ use two classes.

* Class I has $j>l$, or $j=l$ with only one final high exit.
* Class II has $j=l$ with at least two final high exits.

When $j=l$ the path already uses every low vertex of this component. Only its last low vertex can have a high neighbor. The tree property gives no additional internal edges. Write $N_l^{\rm I},N_l^{\rm II}$ for the two counts. With high conditional probability simultaneously,
$$
 N_l^{\rm I}\le\mu_l e^{-d/2},\qquad
 N_l^{\rm II}\le\mu_l e^{3\beta d}.
 \tag{9}
$$
For this bound choose an ordered shortest path, including its high end, then the $r=j-l$ additional lows. A tree spanning the low component and containing the low part of the path can be specified by choosing a parent toward the path for each additional low, in at most $j^r$ ways. Require these edges, all $l$ path edges, and the absence of all edges from the first $l-1$ low vertices of the path to the outside of this witness. Every other low vertex has fewer than $\alpha d$ external neighbors. These tests are decreasing, using disjoint bits. The witness bound from (4) is thus
$$
\begin{aligned}
 &(1+o(1))n^{j+1}j^r p^j
 e^{-(l-1)d-(r+1)(1-\beta)d}\\
 &\hspace{18mm}=(1+o(1))\mu_l e^{\beta d}
               (jd e^{-(1-\beta)d})^r .
\end{aligned}
 \tag{10}
$$
For $r\ge1$ summation saves $(1-2\beta-o(1))d$ in the exponent relative to $\mu_l$. For $r=0$ the loss is at most $(\beta+o(1))d$. The class I case with $r=0$ is also a counted path missing $D_l$, covered by (8). Markov's inequality proves (9). Only the $r$ additional labels incur the parent-choice factor.

## 4. Spectral estimates on two graphs

Use $L$ for the combinatorial Laplacian, $D_H$ for the diagonal degree matrix, $W$ for the jump matrix and $\pi_i=d_i/V$. Give the walk total jump rate $V$. Allow a killed set $A$ consisting of an arbitrary subset of $D$ and at most three other vertices. Use the killed kernel $K_A$, smallest eigenvalue $r_A$ of $V(I-W[A^c,A^c])$, and nonnegative eigenfunction $g_A$ with $\pi$-mean one extended by zero, as in F, Section 4.

### Conductance

Consider first the chain recording successive distinct high vertices of the walk, ignoring repetitions until reaching a different high label. For high $x\ne y$ its conductances are
$$
 w^*_{xy}=\mathbf1_{\{xy\in E(H)\}}+
 \sum_{z\in U:\,z\sim x}\Pr_z(\text{first high hit is }y).
$$
This follows by repeating attempts from $x$. Symmetry follows by path reversal, or by eliminating the low vertices. The sum has at most one contributing term by the forest property. The weights are at most two and the weighted degrees satisfy $\alpha d\le d_x^*\le10\Lambda$.

This weighted graph has a constant normalized spectral gap. For $j\le m$ high vertices the ordinary internal edges number at most $\sqrt d\,j$. The additional internal conductance is at most $2j$. Indeed contract each low component to a node in the forest and retain just the incidence graph with these $j$ high vertices. Components touching fewer than two of them contribute nothing internally. The remaining low nodes each have at least two incidences, so their total number of incidences is at most $2j$ by acyclicity. Each incidence contributes at most one to the sum of the directed indirect weights. Thus the high boundary is at least a fixed fraction of the weighted volume. For $m\le j\le n/2$ the ordinary high boundary is at least $dj/4-10\Lambda |U|\ge dj/5$, while the weighted volume is at most $20dj$. Applying the level-set proof of F, Section 4 gives the gap. The same boundary estimates apply to the ordinary induced high graph.

For the full graph the normalized gap is at least $c\Lambda^{-4}$ for some $c>0$. For any cut choose the side with fewer high vertices, say $j$, and let $b$ be the total boundary. The high boundary bounds give $b\gtrsim d j$. Its high volume is at most $10\Lambda j$. Each component of the low vertices on this side has size at most $K$, induces a tree, and has an edge to the rest. Hence the low volume is at most $(2K+1)(b+10\Lambda j)$ by counting the internal low edges and the other incidences. The side volume is $O(\Lambda^2 b)$, sufficient by the same level-set argument.

### Killed walks and high marks

Set $s_0=\Lambda^{10}/V$, $l_0=\lceil8\Lambda^{10}\rceil$ and $M=(I+W)/2$. Then for some fixed $c>0$,
$$
\begin{gathered}
 r_A\le2\sum_{i\in A}d_i,\qquad
 r_A/V+\|g_A-\mathbf1\|_\pi^2\le e^{-cd},\\
 K_A(i,j,t)=e^{-r_A t}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-50})\right)
 \quad(t\ge s_0),\\
 \max_i g_A(i)\le1+e^{-cd},\qquad
 g_A(i)=\Pr_i(\tau_A>s_0)+O(e^{-cd}).
\end{gathered}
 \tag{11}
$$
As in F(10), test the constant on the complement and use $\pi(A)\le e^{-\Omega(d)}$. The variance estimate loses only a factor $O(\Lambda^4)$ by the full spectral gap. Interlacing gives simplicity and the relative spectral remainder bounded by $V\exp[-(c' V/\Lambda^4-r_A)s_0]\le n^{-50}$. For the maximum and survival estimates use the eigenfunction equation at $s_0$ and the unrestricted kernel there. The low stationary mass absorbs every polynomial loss in $\Lambda$. Running lazy steps at Poisson rate $2V$ gives the continuous-time chain, with more than $l_0$ steps by $s_0$ having probability $O(n^{-100})$.

From a high vertex the chance of hitting any other prescribed high vertex within $s_0$ is $o(1)$. It suffices to bound hits in $l_0$ steps of the distinct high chain, allowing the Poisson error. Couple this with its lazy version run for $3l_0$ steps, since the probability of fewer than $l_0$ actual steps is $e^{-\Omega(l_0)}$. Let $W_*,M_*,\pi^*$ denote its jump matrix, lazy matrix and stationary law. The expected number of actual moves from the evolving walk into $y$ from a start $z$ is
$$
 \tfrac12\sum_{l<3l_0}(M_*^l W_*)(z,y).
$$
Every entry of $W_*$ is at most $2/(\alpha d)$. Thus the first $B_0\log\Lambda$ terms cost $O(\log\Lambda/d)=o(1)$ for fixed $B_0$. For the rest, by the constant gap on the distinct high graph,
$$
 |(M_*^l W_*)(z,y)-\pi^*_y|\le
 \sqrt{d_y^*/d_z^*}\,(1-c_0)^l
$$
with some $c_0>0$, by symmetric conjugation. Choose $B_0$ large. The ratio is polynomial in $\Lambda$, so the sum of these errors is $o(1)$, as is $l_0\pi^*_y$.

## 5. Escape estimates in the new distance

In the tree of $\delta$-radius $h$ about a low vertex $i$, use the function $\theta^{\delta(i,z)}$ with $\theta=(\alpha d-1)^{-1}$. At a low vertex no step increases it. At a high vertex at least $\alpha d-1$ high children decrease it by the multiplier $\theta$, one parent increases it by $\theta^{-1}$, and low children do not change it. Thus it is superharmonic at every interior vertex other than the center. These are all the moves there since neighboring distances change by at most one and shortest paths in the ball are unique.

From a start at $\delta$-distance at least $h$ the probability to come within $\delta$-distance one of $i$ by $l_0$ lazy steps is at most
$$
 l_0\theta^{h-2}=e^{-(\nu+o(1))d}.
 \tag{12}
$$
Indeed stop on reaching distance one or returning to distance $h$ after each inward crossing from $h$ to $h-1$. There are at most $l_0$ crossings. This also works for any subset of $D$ together since their balls are disjoint. From an initial high vertex already inside one ball the additional chance to reach its center is at most $\theta$. Consequently the chance from any high start to hit a fixed low vertex or the union of all of $D$ by $s_0$ is $O(1/d)$. The high-mark estimate and (11) give
$$
 g_A(z)=1+o(1)\quad(z\notin A\text{ high}).
 \tag{13}
$$

Reversing occupation probabilities by detailed balance gives
$$
\begin{aligned}
 \Pr_z(\tau_{\{y\}}\le s_0)&\le e^{-\Omega(d)}
 &&(i\in U,\ \delta(i,z)\le1,\ \delta(i,y)\ge3h),\\
 \sum_{z\in D\setminus\{i\}}\Pr_z(\tau_{\{i\}}\le s_0)&\le e^{-\Omega(d)}
 &&(i\in D).
\end{aligned}
 \tag{14}
$$
In the first bound use (12) from $y$ toward the ball of $i$. In the second reverse from $i$ toward all the other selected leaves together. The losses are at most $10\Lambda(l_0+1)$ in the occupation bounds and at most $O(n^{-99})$ for the Poisson tails. This sums the error over all possible previous discoveries.

### A sharper bound at the high boundary

Let $i\in U$ be at ordinary distance $l$ from the nearest high vertex. If $b$ is any high vertex adjacent to its low component, we have
$$
 \Pr_b(\tau_{\{i\}}\le s_0)\le C/(ld).
 \tag{15}
$$
In the tree at $i$, the path to $b$ has length $l'\ge l$ and no high vertex before $b$. During a departure from $b$, the probability to hit $i$ before returning to $b$ or reaching $\delta$-distance $h$ is at most $1/(l'd_b)$. The first step must take the unique path edge, and the chance after it is at most $1/l'$ by the linear gambler's-ruin probability. Excursions off the path either return to their departure point or reach the boundary and are discarded. The chance instead to escape to the boundary without a return is at least $\alpha d(1-\theta)/d_b$, since every high neighbor of $b$ is a child and from there the chance of returning to depth one before the boundary is at most $\theta$. Summing over successive departures gives a hitting probability at most $1/(l'\alpha d(1-\theta))$ before the boundary. Use (12) after reaching it, proving (15).

For $i\in D_k$ with root $b(i)$ this also gives the expansion
$$
 r_i=1/k-1/(k^2d_{b(i)})+O(1/(k^2d^2)).
 \tag{16}
$$
Indeed the first-excursion success probability from $b=b(i)$ is exactly $1/(kd_b)$ before the boundary, as the path is unbranched. Every other neighbor of $b$ is high by separation. The probability of a return before success or escape is at most $1/d_b+\theta=O(1/d)$. Thus the sum over excursions changes the first probability by $O(1/(k d^2))$. The first excursion into the path resolves by $s_0$ except with probability $O(n^{-100})$, using the Poisson lower tail and mean absorption time at most $K^2$. The latter follows from the solution $j(k-j)$ at position $j$, and successive blocks of $2K^2$ steps give a geometric tail. Apply (11) and (12) to get $g_i(b)=1-1/(k d_b)+O(1/(k d^2))$. By F(14) the successive slopes on the path change by $O(1/V)$, since $r_i\le2$. The first slope is $r_i$ by F(15) with the empty initial set. It differs from $g_i(b)/k$ by $O(K/V)$, proving (16).

## 6. Increments of the killed eigenvalue

The component of $H-A$ containing all surviving high vertices is the positive component. The eigenfunction is positive there by (13) and the eigenvalue equation, and zero elsewhere by simplicity. On the positive component
$$
 g_A(z)\ge1/(2(K+1)^4).
 \tag{17}
$$
Here are details for low vertices. Each component of surviving lows has at most four edges to killed labels, at most one to each of the three extra marks by acyclicity and at most one to a member of $D$ by separation. Take a path from $v_0=z$ through lows to a surviving high $v_m$, $m\le K$. Put voltage $1/2$ at $v_m$ and use a free left endpoint. At each $v_j$ ground each directly incident edge to a mark and also the first edge of any off-path low branch containing a killed boundary edge. There are at most four grounded edges. Extend the path voltage constantly on ignored low branches and by zero on grounded ones, with surviving high boundary voltages $1/2$ and killed vertices zero. This comparison is subharmonic at surviving lows and lies below $g_A$ at the boundary. The latter is superharmonic by F(14), so dominates the comparison. With $e_j$ grounded edges at $v_j$, the path equations give
$$
 w_l=w_0+\sum_{0\le j<l}(l-j)e_jw_j.
$$
Expanding recursively and bounding each length by $K$ gives $1/2=w_m\le w_0(1+K)^{\sum e_j}$, as required.

For every $i\notin A$ with both sets allowed, use F(15),
$$
 (r_{A\cup\{i\}}-r_A)\langle g_A,g_{A\cup\{i\}}\rangle_\pi
 =g_A(i)\sum_{z\sim i}g_{A\cup\{i\}}(z).
 \tag{18}
$$
The inner product is $1+O(e^{-cd})$ by (11). For a high vertex $i$ we have
$$
 r_{A\cup\{i\}}-r_A\ge c d,
 \tag{19}
$$
since at least $\alpha d-3$ high neighbors survive and (13) applies.

If $i\in D$ and $\delta(i,A)\ge3h$, (11), (12), (14) give
$$
 g_A(i)=1+O(e^{-cd}),\qquad
 \sum_{z\sim i}g_{A\cup\{i\}}(z)=r_i+O(e^{-cd}).
 \tag{20}
$$
Compare survival from $i$ with no marks, and from its neighbor with killing only at $i$. The many other marks in $D$ are handled together by (12). There is also a useful estimate for any low $i$ with $\delta(i,A)\ge3h$ when $|A|\le2$. Its own survival gives $g_A(i)=1+O(e^{-cd})$ by (11) and (14). At every high vertex adjacent to its low component the new eigenfunction $g_{A\cup\{i\}}$ is at least $1-C/(ld)$ by (15) and (14). Here $l$ is the ordinary shortest escape distance from Section 3. Compare on the low component with voltage zero at $i$, one at the high boundary, harmonic elsewhere. The sum of comparison values at neighbors of $i$ equals the effective conductance to the high boundary, as proved by the energy minimization in F, Section 5. It is at least $1/l$ by retaining one path and at least $1/(l-1/2)$ for class II by retaining two final exits. Superharmonicity and (18) now give
$$
 r_{A\cup\{i\}}-r_A\ge
 \begin{cases}
 (1-C'/(ld))/(l-1/2),&i\text{ in class II},\\
 (1-C'/(ld))/l,&\text{otherwise}.
 \end{cases}
 \tag{21}
$$
In particular $r_i\ge1/(2K)$ for every label by taking $A$ empty and using (19).

### Singleton marks with a uniform increment

Call a mark $y$ suitable if it is either a high vertex with no low neighbor or a selected leaf in $D$. Such a vertex is noncut by Section 2. Uniformly for $i\in U\setminus\{y\}$,
$$
 r_{\{y,i\}}-r_y\ge c/K^2 .
 \tag{22}
$$
For a high $y$ with no low neighbor the high boundary of every low component survives. Thus $g_y(i)\ge1-o(1)$ by (13) and superharmonicity. After killing $i$ the comparison just used with surviving high boundary at least $1/2$ gives a sum of neighbor values at least $1/(2K)$, sufficient in (18). For a selected leaf $y$ the same reasoning covers every other low component. In its own pendant path, $g_y(i)\ge1/(2K)$ by linear comparison between zero and the high root. After deleting also $i$ the first surviving neighbor toward the root has value at least $1/(2K)$ by the shorter path comparison. Apply (18) again.

For an arbitrary noncut mark we will only use (19), (21) and a separate lower bound for a distant selected leaf. It is important here that (22) is not required for all noncuts.

## 7. Full coverage and two last jumps

For $S\subseteq D$ put $F_S(t)=\prod_{i\in S}(1-e^{-r_i t})$, $F=F_D$, and set
$$
 t_-=T-100K\log\Lambda,\quad t_+=T+100K\log\Lambda,
 \quad t_{\max}=10K\Lambda .
$$
Then
$$
\begin{gathered}
 F_{D\setminus E}(t_-)\le e^{-\Lambda^{40}}\quad(|E|=O(1)),\qquad
 F(t_+)=1-O(\Lambda^{-80}),\\
 \sum_{i\in D} e^{-r_i t}\le \Lambda^{O(1)}\qquad(t\ge t_--1).
\end{gathered}
 \tag{23}
$$
For $k\ge K/32$, (16) gives a bounded multiplicative correction to $e^{-t/k}$ at $t\asymp T$. Now $\mu_k e^{-T/k}\le1$, with equality at $k_*$, and (6) applies with its lower bound there since $\Lambda-k_*a\sim\Lambda/2$. The time shifts multiply the exponentials by $\Lambda^{\pm100K/k}$. For $k<K/32$, (16) gives $r_i(t_--1)\ge3\Lambda$ for $i\in D_k$. These estimates give (23).

### The selected leaves with both endpoints prescribed

Use F(21), the transformed chain on the positive component, for $|A|\le3$. The path density up to time $s_0$ is bounded by $\Lambda^{O(1)}$ by (11), (17). The kernel after $s_0$ divided by its stationary mass is $1+O(n^{-49})$ by (11) and (17). We verify the hypotheses of the relative-error argument in F, Section 6 with the new distance.

Observe first visits to $S\subseteq D$ at $\delta$-distance at least $3h$ from $A$ and the start. The exact next-label rates are F(23), with the enlarged killed set consisting of $A$ and all remaining unseen leaves. Such additions preserve the positive component on the remaining vertices since the new leaves are far from the marks and the gap start. For elapsed gaps at least $s_0$ each rate equals $r_i+O(e^{-cd})$ by (11) and (20), since the denominator after extracting the principal exponential is at least $\Lambda^{-O(1)}$. In the first $s_0$ of a gap any new label has total probability $e^{-\Omega(d)}$ by (12) and the path density. Hence the integral of each individual rate on that part is at most twice the corresponding probability of hitting its label by $s_0$. Each gap start occurs at most once. The sum of this bound for a fixed label over the initial start and every possible subsequent start is $e^{-\Omega(d)}$ by (12), (14) and the density bound. The constant-rate comparison on these parts costs $O((|D|+1)s_0)=e^{-\Omega(d)}$ since each leaf rate is at most two.

Thus each cumulative rate up to its discovery or time $t\le t_{\max}$ differs from the constant-rate integral by $e^{-\Omega(d)}$. The independent exponential thresholds of F, Section 6 realize the observed law by memorylessness in each gap. The resulting two bounding products have log ratios to $F_S(t)$ at most $e^{-\Omega(d)}$ in absolute value by (23) for $t_--1\le t\le t_{\max}$. This proves the analogue of F(22).

To prescribe the final endpoint apply the induction in F(25). In the transformed chain, after discarding at most two selected leaves within $3h$ of the ends, the reversed segment of length $s_0$ visits $j$ or more new labels with probability at most $\eta^j$, $\eta=e^{-\Omega(d)}$, by (12) and the strong Markov property using the path density. In the induction the reversed contribution divided by the stationary mass and product is at most $16\eta/(1-2\eta)$. The intervals starting at $t_--1+|S|s_0$ cover the needed range. Dropping a bounded number of factors costs relative $e^{-\Omega(\Lambda)}$ and shifting by $s_0$ costs relative $O(|D|s_0)$. This closes the constant-eight upper bound and yields relative upper error $e^{-\Omega(d)}$ in F(25). The lower bound there when $S$ is far from the starting vertex follows by mixing in the last interval.

### Omissions

Write $W_A(u,v,t)$ for $K_A(u,v,t)$ with the extra requirement of visiting every vertex outside $A$ by $t$. For $|A|\le2$ and $t_-\le t\le t_{\max}$ we obtain
$$
 W_A(u,v,t)\le C\pi_v e^{-r_A t}F(t).
 \tag{24}
$$
Indeed discard the selected leaves close to the marks and use the preceding upper bound and F(21). The conversion gives the factor $g_A(u)g_A(v)/\|g_A\|_\pi^2$, uniformly bounded. An endpoint outside the positive component makes full coverage impossible.

If $A$ is empty or a suitable singleton and the endpoints survive, we have
$$
 W_A(u,v,t)=(1+\Lambda^{-\omega(1)})\pi_v e^{-r_A t}F(t)
 \frac{g_A(u)g_A(v)}{\|g_A\|_\pi^2}.
 \tag{25}
$$
First require the selected leaves at $\delta$-distance at least $3h$ from the marks and endpoints. This gives the stated main term by the two-sided endpoint estimate above. Bound each further omission by killing also at its label $i$ and discarding at most one additional selected leaf near $i$. As in F(27) its relative cost is at most
$$
 \Lambda^{O(1)} e^{-(r_{A\cup\{i\}}-r_A)t}.
$$
If an endpoint becomes isolated from the high graph the event is impossible since many required leaves remain in the positive component.

For high vertices apply (19), with total cost at most $\Lambda^{O(1)}n e^{-cd t_-}=e^{-\Omega(\Lambda^2)}$. The bounded number of omitted selected leaves and at most $K$ lows within $3h$ of the singleton cost $\Lambda^{O(1)}e^{-c t_-/K^2}=e^{-\Omega(d)}$ by (22) and the empty-set bound. For the remaining low labels, (21) gives exponent at least $3\Lambda$ for $l<K/32$. For $l\ge K/32$ replacing $t_-$ by $T$ and ignoring the factor $1-C'/(ld)$ in (21) costs $O(\log\Lambda+1)=o(d)$ in the exponent, by (3). Now $\mu_l e^{-T/l}\le1$ and
$$
 T/(l-1/2)-T/l\ge T/(2K^2)\ge d/40
$$
eventually. In class I use the saving in (9), and in class II use $d/40>3\beta d$. Both total costs after summing the $K$ lengths are $e^{-\Omega(d)}$. This proves (25).

The same calculation without any endpoint or selected-set requirements gives the following useful bound directly from (11) and F(21). In the transformed chain for any $|A|\le2$, the probability that some surviving high or some low label outside $D$ at $\delta$-distance at least $3h$ from $A$ is missed by $t_-$ is $e^{-\Omega(d)}$, uniformly on the positive component. Indeed surviving high labels use (19) and the distant low labels use (21). The cost for each omission is at most a polynomial in $\Lambda$ times its rate exponential, by summing the enlarged killed kernel. When $A$ is empty this also shows
$$
 \Pr_u(\text{some vertex outside }D\text{ unseen at }t_-)=o(1).
 \tag{26}
$$

For $t<t_-$ we have $W_A=O(\Lambda^{O(1)}e^{-\Lambda^{40}})$ by extending the transformed chain to $t_-$ with only the selected-set requirement outside the marks and start, then using (23). Beyond $t_{\max}$, (24) follows directly by (11).

### What the high columns tell us

Use $P=P_H$, $Z=LP$. By path reversal F(29), $Z$ is symmetric with nonnegative off-diagonal entries and vanishes on rows and columns belonging to cuts. Write $B$ for noncuts, $C$ for cuts. For $y\in B$, $c_y=-Z(y,y)>0$ and the row $R_y$ on $B$ is $Z(y,\cdot)/c_y$ off the diagonal, zero on the diagonal. It sums to one. Put $I_A=\int_{t_-}^\infty e^{-r_A t}F(t)\,dt$ for any nonempty singleton or pair. By (23) and $1/(2K)\le r_A\le40\Lambda$,
$$
 I_A\ge F(t_+)e^{-r_A t_+}/r_A\ge e^{-O(K\Lambda^2)},\qquad
 I_A\le e^{-r_A t_-}/r_A .
$$
Use monotonicity for the lower rate bound. The relative upper tail above $t_{\max}$ is $e^{-\Omega(\Lambda)}$ and the early error is negligible even after multiplication by polynomial factors in $n$ and division by this lower bound.

For a suitable $y$, the last-jump identities F(31), (24) and (25) now give for $x\ne y$
$$
\begin{gathered}
 P_{xy}=(1+\Lambda^{-\omega(1)})g_y(x)r_y I_y,\qquad
 c_y=(1+\Lambda^{-\omega(1)})r_y^2 I_y,\\
 Z(y,x)\le C' d_y d_x I_{\{y,x\}},\qquad
 \max_x R_y(x)\le \Lambda^{-\omega(1)} .
\end{gathered}
 \tag{27}
$$
The last estimate follows by comparing the pair integral to $I_y$ with the exponential of minus the increment times $t_-$, then using (19), (22). The upper bound for $Z$ alone works for all distinct labels.

## 8. One distant leaf for an arbitrary noncut

For the maximum principle we need a comparison valid for any noncut $y$. Let $x\ne y$ be high and take $j\in D_{k_*}$ at $\delta$-distance at least $3h$ from $x,y$. There are many choices by (6). Then
$$
 Z(y,j)>0,\qquad
 Z(y,x)/Z(y,j)\le e^{-\Omega(\Lambda^2)}.
 \tag{28}
$$

Take $A=\{y,j\}$. All survivors belong to the positive component, since $y$ is noncut and the distinct leaf $j$ keeps its parent, a cut. In the transformed chain we force all surviving low vertices at $\delta$-distance less than $3h$ from $A$ first. They number at most $2K$. From any surviving start, a walk of length
$$
 r=O(K(\Lambda/\log d+K))=O(K\Lambda)
$$
in $H-A$ visits all of them. Indeed every surviving low component has at most $K$ members and attaches to a surviving high vertex. The remaining high graph has diameter $O(\Lambda/\log d)$ by Section 2. Concatenate paths to each prescribed low vertex.

Take time $t_f=(r+1)/V=o(1)$ for this walk. The probability in the original chain to take exactly these $r$ ordered jumps and no others is at least $e^{-r-1}(10\Lambda)^{-r}$ by the Poisson formula and $r!\le(r+1)^r$. The path avoids the marks, so F(21) and (17) bound its probability in the transformed chain below by
$$
 \exp[-O((r+1)\log\Lambda)]=e^{-o(\Lambda^2)} .
 \tag{29}
$$
This is where $K\log\Lambda=o(\Lambda)$ is used.

For $t_+\le t\le t_++1$, after this initial part require all remaining vertices other than the marks by $t-s_0$. High and distant nonselected labels are seen with probability $1-o(1)$ by the omission bound after (25), since $t-s_0-t_f\ge t_-$. For selected leaves still required, the single-omission bound and (20), (18) give total miss probability at most
$$
 O(\Lambda^4)\sum_{i\in D} e^{-r_i(t_+-s_0-t_f)}=o(1).
$$
Indeed F(21) for an enlarged killed set gives the factor at most $O(\Lambda^4)$ by (17) and (11), and the sum is $O(\Lambda^{-80})$ by (23). Mix during the last $s_0$ to prescribe any surviving endpoint. Convert back by F(21), yielding for all surviving $u,v$
$$
 W_A(u,v,t)\ge\pi_v e^{-r_A t-o(\Lambda^2)} .
$$
Using the pair formula F(31) and one available neighbor of each mark gives $Z(y,j)\ge e^{-r_A(t_++1)-o(\Lambda^2)}$. The neighbors exist since $j$ and $y$ cannot be adjacent. Moreover $r_A=r_y+r_j+O(e^{-cd})=r_y+O(1/K)$ by (18) and (20).

For the numerator (24) and the upper bound for $Z$ give $Z(y,x)\le \Lambda^{O(1)}e^{-(r_y+cd)t_-}$ by (19). The exponent gain is $cd t_-=\Omega(\Lambda^2)$. The time shift costs at most $O(\Lambda K\log\Lambda)=o(\Lambda^2)$ since $r_y\le20\Lambda$, and $(t_++1)/K=O(\Lambda)$. This proves (28).

## 9. Enlarging the forest for the algebraic argument

Put $U_1=U\cup N_H(U)$. Starting with $U_1$, add to it one vertex at a time if that vertex has fewer than $\alpha d/2$ neighbors outside the current set. Let $U_2$ be the final set and $Y=V(H)\setminus U_2$. Each added vertex has at least $\alpha d/2$ neighbors in the set at its addition, since it originally had at least $\alpha d$ high neighbors. The following properties hold with high conditional probability.

1. The set $Y$ has size $n-o(n)$, induces a graph of minimum degree at least $\alpha d/2$, and consists entirely of suitable high noncuts.
2. Each component of $H[U_2]$ is a tree with at most $K$ original lows, at most $K$ vertices added after $U_1$, diameter $O(K)$ and size $O(K\Lambda)$. It contains at most $2K$ cuts.
3. There is no cycle meeting $U_2$ with at most four vertices of $Y$. The edges with at least one endpoint in $U_2$ form a forest $\mathcal F_2$ after discarding isolated vertices. Each of its trees has size $\Lambda^{O(1)}$ and has a terminal in $Y$.

These claims include an acyclicity assertion about paths much longer than the radius in Section 2. We give the details.

### Reducing a witness

In $U_1$ assign every vertex outside $U$ to one adjacent original low. The assigned edges form disjoint stars centered at the lows. Each current component contains entire stars and entire original low components. Suppose it has $j$ original lows and $r$ vertices added after $U_1$. Contract the stars. The resulting connected multigraph has $j+r$ nodes. To exhibit connectedness one may retain a spanning tree in this multigraph and lift just its edges, their endpoints and the necessary star edges, keeping all $j$ lows. This uses at most $3(j+r)$ vertices. If the original component has a cycle, there is an extra edge in the multigraph, possibly a loop or a parallel edge, since the contracted edges are a forest. Retaining it too gives a connected cyclic witness on at most $3(j+r)+2$ vertices. All original lows in the component meet the external test of (5) even after this reduction. Any neighbor outside the witness must be high since all original low components were retained in full.

In particular (5) excludes with probability $1-e^{-\Omega(d)}$ every such connected witness with $K<j\le\Lambda^4$ and at most $100j$ vertices. It also excludes every cyclic witness with $1\le j\le\Lambda^4$ and at most $100j$ vertices. Indeed for the connected witnesses sum
$$
 \sum_{j>K}^{\lfloor\Lambda^4\rfloor}100j\, n(10d)^{100j} e^{-(1-\beta)jd}
 \le e^{-\Omega(\Lambda)}.
$$
For the cyclic ones remove $n$ by the extra factor $(100j)^2p$ and sum from one, using $\log\Lambda=o(d)$. We henceforth exclude these witnesses.

At the initial stage each component has $1\le j\le K$, since lows in a component of $U_1$ are connected by steps through at most two high vertices. With $r=0$ the reduction proves acyclicity. At any stage a tree component satisfies $r\le j-1$. Indeed the initial part of the component had at most $j$ connected pieces and each added vertex joined at least two pieces if no cycle arose. At a first failure of acyclicity or of $j\le K$, the new component joins at most $10\Lambda$ old ones. Thus $1\le j\le 10\Lambda K$ and $r\le j+1$. The reduced witness contradicts one of the exclusions. This proves the bounds throughout the construction. The diameter is $O(K)$ since a path in the contracted tree lifts to at most three edges per step, with at most two further end edges. The size bound follows from the maximum degree. In particular $|U_2|\le(2+10\Lambda)|U|=o(n)$, and the asserted minimum degree on $Y$ follows by construction. A vertex there has no low neighbor, so is suitable and noncut.

The cuts all lie in $U_1$. In any component with $j$ original lows there are at most $j$ high cuts, each with a distinct adjacent low vertex in a hanging tree, and at most $j$ low cuts. This proves property 2.

### Cycles and terminal contacts

Any cycle meeting $U_2$ and having at most four outside vertices uses at most four components of $H[U_2]$ unless wholly contained in one. Take the union of all those components, the outside vertices of the cycle and its edges. It is connected and cyclic. The same star contraction, now leaving up to four outside vertices unchanged, produces a cyclic witness of size at most $3(2j+4)+2\le100j$ with $1\le j\le4K$ original lows. This is excluded.

For $\mathcal F_2$, contract the components of $H[U_2]$ to nodes and consider their incidences with terminals in $Y$. In any connected part there are at most $K$ original lows. Otherwise select a connected collection of component nodes joined through terminals with total low count $K<j\le2K$, adding one component at a time. Connectivity needs at most $j-1$ joining terminals. Include the whole selected components. The same reduction gives a connected witness of size at most $3(2j+j)$, excluded above. If an incidence cycle exists, including a parallel pair, take its component nodes, all vertices in those components and the joining terminals of the cycle. There are at most $j$ terminals and $1\le j\le K$ lows. The reduced cyclic witness has size at most $3(2j+j)+2$, again excluded. Thus $\mathcal F_2$ is a forest. Each tree has $O(K\Lambda)$ vertices of $U_2$ and at most $O(K\Lambda^2)$ terminals by the degree bound. It has at least one terminal by connectivity. This proves property 3.

## 10. Identifying all rows in $Y$

Let $G$ be any connected simple graph with $P_G=P$. The [cut reconstruction](cuts.md) gives identical cut incidences. To see that the invertibility used in F, Section 8 holds here, each pair of noncuts in different components of $H-c$ for a fixed cut $c$ has positive $Z$ entry. Indeed after removing one noncut in either component, all other vertices there still connect to $c$ within that component and $c$, since a path to $c$ can be stopped on first reaching it. Removing both therefore leaves a connected graph, and both removed vertices have surviving neighbors. A covering interior walk gives positivity by F(29). Every component of $H-c$ contains a noncut by a spanning-tree leaf. The support on $B$ is therefore connected, and the kernel of $Z[B,B]$ consists of constants by the maximum principle. Cuts exist by (6). As in F, $P[V(H),B]=U_*Q$ with $Q=P[B,B]$ and $U_*$ the first-hit matrix on $B$. Thus $Qf=0$ implies $Z[B,B]f=0$, so $f$ is constant and then zero. The algebra of cut recovery in F, Section 8 consequently applies in full.

Write $K_H,K_G$ for the trace Laplacians on $B$ of F(35)–(36). Their weights $w_H,w_G$ differ by integers since the indirect terms are fixed. The trace edges correspond to paths with only cuts in their interiors. Each such path can be taken with at most $2K$ interior vertices by Section 9. Every positive conductance of $H$ is at least $(10\Lambda)^{-2K}$ by following that path. Total trace conductances are at most $10\Lambda$ in $H$.

Fix $x\in Y$, let $N$ be its trace neighbors in $H$, let $O$ be its ordinary neighbors in $B$, and let $E=Y\setminus(N\cup\{x\})$. Every vertex $z\in Y\setminus\{x\}$ has at least $\alpha d/2-4$ ordinary neighbors in $E$. It loses possibly $x$, at most two common neighbors with $x$, and at most one further neighbor due to indirect trace edges from $x$. Indeed if distinct $v,w\in Y$ are both indirectly joined to $x$ and adjacent to $z$, their paths through cuts to $x$ contain a simple path from $v$ to $w$ avoiding $z$, with at least one cut and no internal vertex in $Y$ except possibly $x$. Together with $v,z,w$ we obtain a cycle through $U_2$ with at most four vertices of $Y$, excluded in Section 9. The set $E$ is nonempty since $N$ has size at most a polynomial in $\Lambda$ by the size bound on cut components and the maximum degree. Hence $E$ has ordinary diameter $O(\Lambda/\log d)$.

### Reaching $E$ outside the trace neighborhood

Every member of $B\setminus(N\cup\{x\})$ has a trace path of length $O(K)$ to $E$ avoiding $N\cup\{x\}$. To prove this, delete $N\cup\{x\}$ and the cut components that touch $x$. These cut components have no neighbors outside the deleted set. If a remaining component lies entirely in $U_2$, its exits must go through $N$. Two distinct exits there give a cycle consisting of a path through this component and a path joining the exits via $x$ and the deleted cuts. The second path exists by the trace definition and may use only a portion of the two paths to $x$. This cycle meets $U_2$ and contains at most three vertices of $Y$. One exit alone would make that member of $N$ a cut. Both alternatives are impossible. Thus every remaining component reaches $E$, in $O(K)$ steps from any remaining vertex of $U_2$ by the tree diameter bound. Compressing through cuts gives the assertion.

### Potential comparison

Use F(41) for $x$. For clarity solve $K_Hu=K_G e_x$ and normalize by shifting and scaling to
$$
 u_x=1,\qquad \max_{i\ne x}u_i=0,\qquad K_Hu=b_xK_G e_x,\quad b_x>0.
$$
This is possible since the right side has sum zero and the maximum is unique at $x$. Any other maximum would propagate throughout $B\setminus\{x\}$ by $(K_Hu)_i=-w_G(i,x)\le0$ before normalization and trace connectivity after removal of $x$. Some inequality is strict. Put $f_i=-u_i\ge0$ for $i\ne x$. Symmetry gives $Z[B,B]u=b_x Z_G[B,B] e_x$ as in F. At a maximizing $y\ne x$ with $u_y=0$,
$$
 \sum_{i\ne x}Z(y,i)f_i\le Z(y,x).
$$
Choose $j$ as in Section 8. It lies outside $N$. Its cut neighbors along the selected path belong to a cut component containing just the internal low vertices and the high root. Indeed that root cannot have any other adjacent low or adjacent high cut since every high cut has a low neighbor and $j$ is separated from other groups. Thus any trace neighbor of $j$ has $\delta$-distance at most two from $j$, whereas $\delta(x,j)\ge3h$. Inequality (28) now gives $f_j\le e^{-\Omega(\Lambda^2)}$.

At $i\ne x$ the exact equation is
$$
 \sum_{z\ne i,x}w_H(i,z)f_z
 =\deg_{K_H}(i)f_i+w_H(i,x)-b_xw_G(i,x).
 \tag{30}
$$
Outside $N\cup\{x\}$ the final two terms together are nonpositive. Thus small bounds propagate from such a vertex at loss at most $(10\Lambda)^{2K+1}$ per trace edge, or $10\Lambda$ per ordinary edge. First propagate from $j$ to $E$ by the preceding path assertion, then throughout $E$ by ordinary edges, then in reverse along the paths from other vertices outside $N\cup\{x\}$ to $E$. Also propagate one ordinary step to each vertex of $Y\cap N$. The logarithm of the total loss is at most
$$
 O\left(K^2\log\Lambda+\frac{\Lambda\log\Lambda}{\log d}\right)=o(\Lambda^2)
$$
by (1). All these vertices have $f_i\le e^{-\Omega(\Lambda^2)}$.

Choose an ordinary neighbor $v\in Y$ of $x$. It has no indirect edge to $x$, since the extra path through cuts would close a forbidden cycle. It also has no trace neighbor in $N\cap U_2$. Otherwise the paths through cuts or direct edges from that neighbor to $v$ and $x$ give a second path from $v$ to $x$ meeting $U_2$. Together with $vx$ this is again a forbidden cycle, even if the two paths share some cuts. Thus every trace neighbor of $v$ other than $x$ already has the small bound. Equation (30) at $v$ yields $b_x\mathbf1_{\{vx\in E(G)\}}=1+O(e^{-c\Lambda^2})$, giving $b_x=1+O(e^{-c\Lambda^2})$.

At each $i\notin O\cup\{x\}$ the final terms of (30) now sum to at most $e^{-\Omega(\Lambda^2)}$ since $w_G(i,x)\ge w_H(i,x)$ there. To propagate to all such vertices, delete $O\cup\{x\}$ in $H$. A remaining all-$U_2$ component cannot have two distinct exits through these vertices by the same cycle argument, now using their direct edges to $x$. Nor is a single exit possible since the deleted vertices are noncuts. Hence it reaches a surviving member of $Y$ within $O(K)$ steps. Compressing and propagating backwards gives the small bound everywhere outside $O\cup\{x\}$. Finally a member of $O\cap U_2$ has a trace neighbor different from $x$, since the trace without $x$ is connected. Such a neighbor cannot belong to $O$, as this would close a forbidden cycle through that member of $U_2$. Propagate one more step. The additional loss on the initial bounds and the additive errors has log $O(K^2\log\Lambda)=o(\Lambda^2)$. Thus all $f_i$ off $x$ are at most $e^{-\Omega(\Lambda^2)}$. Equation (30) forces the integer differences of trace weights to vanish. This fixes the rows at every vertex of $Y$.

## 11. Integer potentials and the remaining edges

Let $A'=L_G-L$, so $A'$ is symmetric, has zero sums, and is supported on pairs of noncut vertices in $U_2$, including the diagonal. Since $A'P=Z_G-Z$ is symmetric and zero on the rows in $Y$, it also has zero columns there. We use the Green matrix of F, Section 10,
$$
 T^0_{ij}=\frac1{2d_j}\sum_{l\ge0}(M^l(i,j)-\pi_j).
$$
It is symmetric, $T^0L=I-\mathbf1\pi^{\mathsf T}$ and $LT^0=I-\pi\mathbf1^{\mathsf T}$. Its Euclidean operator norm is $O(\Lambda^4)$, since conjugating $M$ by $D_H^{1/2}$ gives a symmetric lazy matrix with gap at least $c\Lambda^{-4}/2$. The centered series between two factors $D_H^{-1/2}$ therefore has this norm bound. Its tail past $l_0$ is $O(n^{-50})$ in operator norm.

For a suitable $y\in Y$ form the vector
$$
 q_i(y)=\frac{\sum_j\pi_jP_{jy}-P_{iy}}{c_y}
 =T^0_{iy}-\sum_z R_y(z)T^0_{iz}
 =T^0_{iy}+\Lambda^{-\omega(1)} .
 \tag{31}
$$
The identity follows by applying $T^0$ to $LP_{\cdot y}$. The error uses the operator norm and $\|R_y\|_2\le\sqrt{\max_z R_y(z)}$ from (27). In particular $A'q(y)=0$.

For each $i\in U_2$ some $y\in Y$ satisfies $T^0_{iy}\ge\Lambda^{-O(1)}$. To see this take the component of $i$ in $H[U_2]$ with $s=O(K\Lambda)$ vertices. Expected lazy times to hit $Y$ solve the grounded Laplacian system on it with right side $(2d_j)_j$. The inverse grounded Laplacian has diagonal entries at most $s$. Indeed the reciprocal of such an entry is the minimum energy for value one at that point and zero on $Y$, by minimizing the positive definite quadratic form. A path to $Y$ of length at most $s$ already costs at least $1/s$ in energy by Cauchy–Schwarz. All inverse entries have absolute value at most $s$ by positive definiteness. Thus the expected time is at most $20s^2\Lambda$. With probability at least $1/2$ some high terminal is reached by $40s^2\Lambda<l_0$ steps. There are at most $10s\Lambda$ possible first terminals. For one of them the expected occupation by $l_0$ is at least $1/(20s\Lambda)$, proving the claim after division by $2d_y$, subtraction of $O(l_0/V)$ and the tail estimate.

We now bound the size of the corresponding row of $A'$ without any degree assumption on $G$. By the norm bound, for this $y$ at most $\Lambda^{O(1)}$ entries $T^0_{zy}$ have absolute value at least $T^0_{iy}/2$. All other differences $q_i(y)-q_z(y)$ are at least $\Lambda^{-O(1)}$ by (31). Since $A'q(y)=0$,
$$
 \sum_{z\sim_G i}(q_i(y)-q_z(y))
 =\sum_{z\sim_H i}(q_i(y)-q_z(y)).
$$
The right side has polynomial absolute size, as does the total contribution from exceptional terms on the left. Consequently the absolute row sum of $A'$ is $\Lambda^{O(1)}$. This holds uniformly.

Let $b$ be the transpose of a row of $A'$ and $v=T^0 b$. Then $Lv=b$, and (31) gives $|v_y|\le\Lambda^{-\omega(1)}$ throughout $Y$. For any integer function $f$ on a single tree of $\mathcal F_2$, extended by zero, harmonic in $H$ at $U_2$ and bounded by the size of the tree, the vector $Lf$ is supported in $Y$ and has polynomial absolute sum. Thus
$$
 b^{\mathsf T}f=v^{\mathsf T}Lf=\Lambda^{-\omega(1)}.
$$
The left side is an integer, so vanishes. This is F(44) with $Y$ as terminal set.

All remaining steps of F, Section 10 are exact and apply to $\mathcal F_2$. Here are the hypotheses and consequences. The graph on $Y$ remains connected after deleting any one vertex by its minimum degree and Section 2. Thus the terminal spanning subtrees, pendant trees and cuts have the same structural description as in F. Tree indicators rule out added edges between different trees. Integer functions obtained by projecting onto a path between terminals, with value the index along that path, are harmonic at every vertex of $U_2$ and bounded by the tree size. Summing the equal Laplacian currents across each integer level forces a single crossing edge of voltage drop one, after cancelling all shared edges internal to $Y$. Thus the spanning subtrees are fixed, and the only possible additions join leaves at the same projection point. The excursion comparison in F excludes distinct parents in that class. The sibling comparison there uses a single leaf without a sibling, available here by (6) at length one. Hence no edges can change. This completes Theorem 1. $\square$

## 12. The last discoveries

For $1\le j\le K$ set
$$
 \lambda_j=1/j-1/(j^2d),\qquad
 \Psi(t)=\sum_{j=1}^K \mu_j e^{-\lambda_j t}.
$$
Let $B_n$ be the unique solution of $\Psi(B_n)=1$ and put $w_j=\mu_j e^{-\lambda_j B_n}$. Define
$$
 \epsilon_n=(\log\Lambda/\Lambda)^{1/4},\qquad
 J_n=\{1\le j\le K:\ |j/k_0-1|\le\epsilon_n+2/k_0\}.
$$
The $2/k_0$ term keeps the nearest integers even when $k_0$ grows slowly. Let $\mathcal T$ be the number of jumps to visit all labels.

**Theorem 2.** Under (1), with high probability over the connected graph,
$$
 \sup_{x\in V(H),\,u\in\mathbb R}
 \left|\Pr_x\left(\frac{\mathcal T/V-B_n}{k_0}\le u\right)-\exp(-e^{-u})\right|=o(1).
 \tag{32}
$$
The final vertex belongs to $\bigcup_{j\in J_n}D_j$ with probability $1-o(1)$. Uniformly in starts and $j\in J_n$, it belongs to $D_j$ with probability $(1+o(1))w_j$. For every $i\in D_j$, $j\in J_n$, and $x\ne i$,
$$
 P_{xi}=(1+o(1))\min\{1,\operatorname{dist}_H(x,i)/j\}
 \exp\left[-B_n\left(\frac1j-\frac1{j^2 d_{b(i)}}\right)\right].
 \tag{33}
$$
The distance in (33) counts ordinary edges.

*Proof.* The function $\Psi$ is strictly decreasing from a value greater than one to zero. At $T$ its value is at least one by the maximizing term, and at $T+10K\log\Lambda$ it is $o(1)$ by the estimates of (23) with the displayed $\lambda_j$. Thus
$$
 T\le B_n\le T+10K\log\Lambda .
$$
Completing the square gives $j(\Lambda-ja)=\Lambda^2/(4a)-a(j-k_0)^2$. For $j\notin J_n$,
$$
 T-j(\Lambda-ja)\ge a((j-k_0)^2-1/4)\ge a k_0^2\epsilon_n^2.
$$
After division by $j\le K$ this is $\Omega(\Lambda\epsilon_n^2)\gg\log\Lambda$. Thus for $j\ge K/32$ outside $J_n$,
$$
 \mu_j e^{-T/j}\le\exp[-\Omega(\Lambda\epsilon_n^2)].
$$
On $[t_-,t_+]$ the remaining factors in (16) and the time shift are polynomial in $\Lambda$ in this range. By (6) all these terms in either $\Psi(t)$ or $\sum_{i\in D} e^{-r_i t}$ total $o(1)$. Lengths $j<K/32$ are negligible as in (23).

For each $j\in J_n$, $\Lambda-ja\sim\Lambda/2$ uniformly. All but $o(\mu_j)$ roots counted with their paths have degrees within relative error $2(\log\Lambda/d)^{1/4}$ of $d$, simultaneously with high conditional probability. As in F, Section 11, after prescribing a path under connectivity the remaining graph has the connected law on $n-j$ vertices. The fixed-root lower tail is bounded by the ordinary binomial tail. For the upper tail expand $(1+z)^{d_b'}$ for the degree in that remaining graph and apply (4) to prescribed stars. With $q'=(1-p)^{n-j-1}$ the conditional moment is at most
$$
 (1-2q')^{-1}(1+pz/(1-2q'))^{n-j-1}.
$$
Set $z=(\log\Lambda/d)^{1/4}/2$ and apply exponential Markov at relative deviation $2z$. The resulting bound is
$$
 \exp[-\Omega(\sqrt{d\log\Lambda})]=\Lambda^{-\omega(1)}.
$$
Adding the path edge costs one. Multiply the bound by the path expectation, use Markov's inequality for the atypical count and sum over at most $K$ lengths.

For $j\in J_n$ we have $t/(j^2d)=O(1)$ on the whole interval. Equations (6), (16) and the root estimate therefore give
$$
 \sum_{i\in D_j}e^{-r_i t}=(1+o(1))\mu_j e^{-\lambda_j t}.
$$
The atypical roots cost only a bounded factor each. Since the largest summand is $e^{-\Omega(\Lambda)}$ and (23) bounds their sum by a polynomial, we get
$$
 \log F(t)=-(1+o(1))\Psi(t)+o(1)
 \qquad(t_-\le t\le t_+).
 \tag{34}
$$
At $B_n$, the weights of $J_n$ sum to $1-o(1)$, and $\lambda_j k_0=1+o(1)$ uniformly there. For fixed $u$, $\Psi(B_n+k_0u)\to e^{-u}$ by the same negligible-tail estimates. Taking $A$ empty in (25) proves the continuous-time limit by summing over endpoints. The Poisson counts, independent of the jump chain, at times $B_n+k_0u\pm n^{-1/4}$ bracket the desired number of jumps with probability $1-o(1)$ by the variance bound. These two times have the same limiting law, proving the discrete-time assertion. Monotonicity on a finite grid of the continuous limiting distribution gives the uniformity in (32).

For $i\in D_j$, $j\in J_n$, change variables $t=B_n+k_0u$ in $r_i I_i$. After division by $e^{-r_i B_n}$, the resulting integrand converges to $e^{-u}\exp(-e^{-u})$ uniformly on compact intervals by (16) and (34). For $u\ge0$ use the bound $2e^{-u/2}$. For negative $u$ within the integration range, the terms of $J_n$ give $\Psi(B_n+k_0u)\ge e^{|u|/2}/2$. Hence (34) gives the integrable bound $4e^{2|u|}\exp(-e^{|u|/2}/4)$. This proves $r_i I_i\sim e^{-r_i B_n}$ uniformly. The eigenfunction $g_i(x)$ is $1+o(1)$ outside the path by (13) and the minimum principle. Along the path its value is given up to relative $o(1)$ by linear interpolation between zero at $i$ and one at its root, by the slope estimate in (16). Substituting in (27) proves (33). Summing (33) at each length gives $(1+o(1))w_j$ by the root bound and (6), since only one path can contain the starting point as a nonroot vertex. The weights of these lengths sum to $1-o(1)$, as required. $\square$

## 13. Local checks

The [finite checks](verify_pruned_recovery.py) use the Python standard library and the scripts accompanying [the explicit recovery rule](terminal-recovery.md). Run `python3 -ESB verify_pruned_recovery.py` in the directory containing the scripts. The [recorded output](pruned-recovery.txt) includes 6,930 pairs of deletion thresholds on the connected labelled graphs of orders three through five. In 4,433 cases some edges between initially deleted vertices were omitted. Repeating the deletion and enlargement at an equal or higher threshold gave the same terminal set in each case.

A planted graph on 1,038 vertices tests the second deletion and the trace connectivity arguments at all 1,024 terminals. The script also checks the weighted radial inequalities and compares exact currents on forks with two grounded marks. Those examples illustrate why the unrestricted second-mark cost need not be of order $K^{-2}$. None of the finite checks is used in the asymptotic arguments.
