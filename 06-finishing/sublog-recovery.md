# Last discoveries with growing pendant lengths

**Research draft for independent review.** Write $P_H(x,y)$ for the probability that simple random walk from $x$ on a finite connected simple graph $H$ discovers $y$ last, counting $x$ as visited at time zero. Call $H$ *determined* if every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$.

**Theorem 1.** Let $H$ have the law of $G(n,p)$ conditioned on connectivity. Suppose
$$
 d=np=o(\log n),\qquad \frac{d^2}{\log n\log\log n}\longrightarrow\infty.
 \tag{1}
$$
Then $H$ is determined with probability tending to one. The rule of [Section 8 of the forest argument](forest-recovery.md#8-from-two-inverses-to-the-graph) recovers $H$ with probability tending to one.

**Corollary.** Under just $d^2/(\log n\log\log n)\to\infty$, the conditional probability of determination is $1-p^{\binom n2}+o(1)$. The [combined rule](forest-recovery.md#12-combining-the-ranges) takes only the exact matrix and returns $H$ with conditional probability tending to one. It uses at most two inverses and $O(n^3)$ further arithmetic operations and comparisons.

Indeed, on subsequences where $d/\log n$ stays bounded below by a positive constant use the corollary of [the forest argument](forest-recovery.md), hereafter **F**. If $d/\log n\to0$ use Theorem 1, observing that $p^{\binom n2}=o(1)$ and (6) below puts the combined rule in its forest branch. A subsequence argument proves the corollary. All competitors are unrestricted apart from connectivity, simplicity and the fixed labels.

The [question of Philip Weiss](https://mathoverflow.net/questions/519774) concerns recognition from last discoveries. For cover times, [Cooper and Frieze](https://doi.org/10.1002/rsa.20201) studied the giant component in the ordinary independent-edge model, including diverging pendant lengths. Here we condition on connectivity and control the effects of prescribed rare labels. Theorem 2 below gives a limit law and identifies the lengths that can produce the final discovery.

## 1. Scales and conventions

We use F for several deterministic identities and arguments. We cite its equations as F(3), F(4) and so on. The fixed-parameter estimates of F require new proofs when pendant lengths grow. This note supplies those estimates and details all applications of the remaining arguments.

Use the parameters
$$
 \Lambda=\log n,\quad a=d-\log d,\quad K=\lceil 2\Lambda/d\rceil,\quad
 k_0=\Lambda/(2a),\quad
 T=\max_{k\in\mathbb Z_{\ge1}} k(\Lambda-ka).
 \tag{2}
$$
Let $k_*$ be any maximizing integer. In particular,
$$
 K\to\infty,\quad K\log d=o(d),\quad
 k_*\sim k_0\sim K/4,\quad
 T\sim K\Lambda/8\sim K^2d/16 .
 \tag{3}
$$
The $\log d$ in $a$ includes the multiplicity of the possible paths. Losing that term can move the center by more than the width of the final discovery interval. Write $d^{-\omega(1)}$ for a quantity smaller in absolute value than every fixed inverse power of $d$ eventually. Since $\Lambda\le d^2$ eventually, polynomial factors in $K,d,\Lambda$ are $d^{O(1)}$. A bound $e^{-\Omega(d/K)}$ is $d^{-\omega(1)}$. All constants below are absolute, chosen independently of $n$.

## 2. Conditional geometry

Use $\beta=10^{-5}$, $\nu=10^{-7}$, a fixed $0<\alpha<1/10$ with $\alpha(1-\log\alpha)<\beta/4$, and
$$
 h=\lfloor\nu d/\log d\rfloor,\qquad m=\lceil n/d^{3/4}\rceil .
$$
In particular $h/K\to\infty$. As in F, $U$ is the set of low vertices of degrees below $\alpha d$, the others are high, $V$ is the degree sum, $B$ is the set of noncuts and $C$ is the cut set.

Under connectivity, with probability $1-e^{-\Omega(d)}$ we have the following.

1. The maximum degree is at most $10\Lambda$, $V\asymp nd$, and the maximum codegree of two distinct vertices is at most two.
2. We have $|U|\le n e^{-(1-2\beta)d}$. Every group of low vertices connected by steps of graph distance at most $20h$ has at most $K$ members. Every induced ball of radius $5h$ about a low vertex is a tree.
3. A set of $j\le m$ vertices spans at most $\sqrt d\,j$ edges. For $m\le j\le n/2$ a set of size $j$ has at least $dj/4$ edges leaving and volume at most $20dj$. Two disjoint sets of size $m$ have a joining edge.

F(3) applies unchanged. For clarity, for prescribed edges $E$ on vertex set $D'$ and a decreasing test $\mathcal A$ on the other bits we use
$$
 \Pr(E\text{ present},\mathcal A\mid\mathcal C)
 \le p^{|E|}(1-2q)^{-|D'|}\Pr(\mathcal A\mid E\text{ present}),
 \quad q=(1-p)^{n-1}\sim e^{-d},
 \tag{4}
$$
where $\mathcal C$ denotes connectivity. Its proof in F uses only $d\to\infty$, $np^2=o(1)$ and positive association. The event that all prescribed endpoints already belong to the component larger than half the graph has probability at least $(1-2q)^{|D'|}$ and is positively associated with connectivity after forcing the edges.

For the maximum degree, count $\lceil10\Lambda\rceil$-stars using (4). The bound is at most $(1+o(1))n(ed/(10\Lambda))^{10\Lambda}$. The expected number of pairs with three common neighbors is $O(n^5p^6)$. Both are $e^{-\Omega(\Lambda)}$. The binomial lower tail on $n-O(\Lambda)$ fresh edges for a low test is at most $e^{-(1-\beta)d}$, giving the low count by Markov's inequality.

A group of at least $j=K+1$ vertices yields a tree on $l+1$ vertices with $j$ marks and $l\le20(j-1)h$ edges. Count rooted plane tree shapes and test low degrees on external edges as in F, Section 2. The probability is at most
$$
 (1+o(1))\sum_{l\le20(j-1)h} n(4d)^l(l+1)^j e^{-(1-\beta)jd}
 \le \exp(\Lambda-(1-\beta-21\nu+o(1))jd)=e^{-\Omega(\Lambda)} .
$$
Here $l=O(\Lambda)$ and $\log(l+1)=O(\log d)$. Counting a path to a cycle at a low vertex gives $O(h^2)d^{15h+1}e^{-(1-\beta)d}=e^{-\Omega(d)}$ for a failure of the tree-ball condition.

In the small-set bound of F, each term is at most $\exp[-c\sqrt d\,j\log(n/j)]$, with $j\ge\sqrt d$ for feasible terms. They sum to $e^{-\Omega(d)}$. The two decreasing failures for larger sets have the unconditional union bounds in F, also $e^{-\Omega(d)}$. To exceed volume $20dj$ requires at least $\lceil10dj\rceil$ distinct incident edges from at most $nj$ possibilities. By (4) the union bound summed over $m\le j\le n/2$ is at most
$$
 e^{4qn}\sum_{j\ge m}(en/j)^j(e/10)^{10dj}=e^{-\Omega(dm)}.
$$
The same argument at $j=n$ gives $V=O(nd)$ and the low count gives the other volume bound. This proves the properties.

### The forest and cuts

Each ball of radius $10h$ contains at most $K$ low vertices. Each high vertex has at most $K=o(d)$ low neighbors, and the induced high graph stays connected after deletion of any $O(K)$ vertices. Indeed every nonempty induced subgraph of high vertices of minimum internal degree at least $\alpha d/2$ has diameter $O(\Lambda/\log d)$ by the same growth proof as in F, Section 3.

As there, the edges incident to low vertices form a forest $\mathcal F$ after discarding isolated high vertices. Each tree has at most $K$ low vertices, diameter at most $2K$ and at least one terminal, meaning a high vertex. The spanning subtree of its terminals and the attached pendant trees have the cut description of F, Section 3. In particular the cuts are the attachment points and the internal vertices of the pendant trees. Each high cut has a pendant tree with a low leaf at distance at most $K$, and different high cuts give different leaves. Thus every ball of radius $5h$ meets at most $K$ high cuts and $K$ low cuts. Each component induced by cuts has at most $2K$ vertices, since a larger one gives $2K+1$ within radius $2K$.

## 3. Path counts and competing shapes

Let $M_j$ count the oriented paths of length $j$ starting at a leaf, with degree two at every internal vertex, with no condition on the root. For $1\le j\le K$ let $D_j$ be the set of leaves on such paths with high root whose entire low group consists of the $j$ nonroot path vertices. Set $D=\bigcup_{j=1}^K D_j$ and
$$
 \mu_j=n d^j e^{-jd}=e^{\Lambda-ja}.
$$
With high conditional probability, simultaneously for $1\le j\le K$,
$$
 |D_j|\le d^2\mu_j,\qquad
 |D_j|=(1+o(1))\mu_j\quad\text{if }\Lambda-ja\ge\Lambda/8 .
 \tag{5}
$$
In particular $M_1\sim |D_1|\sim\mu_1$ and
$$
 |D_1|\le |C|\le K M_1,\qquad \log(n/|C|)=d+O(\log d).
 \tag{6}
$$

To see this, for $0\le j\le2K$ the ratio of the connectivity probability on $n-j$ vertices at the same $p$ to that on $n$ vertices is $1+O(e^{-c d})$ for a fixed $c>0$. For the upper bound connect the $j$ extra vertices directly to the remainder with probability $(1-(1-p)^{n-j})^j$. For the lower bound, under connectivity a fixed list of $j$ vertices misses the closed neighborhood of $U$ with probability $1-e^{-\Omega(d)}$ by exchangeability and Section 2. Its deletion then leaves the high graph connected, with all low vertices still attached. These are exactly the two directions in F(5).

The two moment calculations of F, Section 3 now give
$$
 \mathbb E(M_j\mid\mathcal C)=(1+O(e^{-cd}))\mu_j,\qquad
 \mathbb E(M_j(M_j-1)\mid\mathcal C)\le(1+O(e^{-cd}))\mu_j^2
$$
after decreasing $c$ if necessary. The errors in the log of the path factors are $O(K^2/n+K^2p+Knp^2)$, and $2K+1<n$. The second moment gives the relative lower and upper estimates where $\Lambda-ja\ge\Lambda/8$, uniformly by a union bound, for instance with relative tolerance $d^{-1}$. Markov's inequality gives $M_j\le d^2\mu_j$ simultaneously since $K=o(d)$.

If a counted path does not give a member of $D_j$, its root is low or one can continue from the root for at most $20h$ steps to an additional low vertex on a simple path outside the first $j$ vertices. In fact all external contacts of the first $j$ vertices go via the root. Using (4) for the forced edges and absences, and testing the additional low vertex on fresh external edges, gives
$$
 \mathbb E(M_j-|D_j|\mid\mathcal C)
 \le(1+o(1))\mu_j e^{-(1-\beta)d}\sum_{l=0}^{20h}d^l
 \le \mu_j e^{-0.9d}.
 \tag{7}
$$
This proves (5) and (6), since the parents in $D_1$ are distinct and F(4) holds.

### Counting a whole low component

For $i\in U$ let $l$ be its distance to the high graph, and let $j$ be the size of its connected component in $H[U]$. Then $1\le l\le j\le K$. If $j=l$, a shortest path to a high vertex uses all the low members of this component. The tree property forces the first $l-1$ of them to have no other exits, and the last may have one or more high neighbors.

For $i\notin D$ we use two classes, each indexed by the distance $l$.

* Class I consists of $j>l$ and also $j=l$ with just one final high exit.
* Class II consists of $j=l$ with at least two final high exits.

Let $N_l^{\rm I},N_l^{\rm II}$ be their counts. With high conditional probability for all $l\le K$,
$$
 N_l^{\rm I}\le n e^{-ld-d/2},\qquad
 N_l^{\rm II}\le n e^{-ld+3\beta d}.
 \tag{8}
$$
For each $j,l$ count the full connected set of $j$ lows by a spanning tree and record the $l-1$ low vertices of a shortest path preceding the last low vertex. Require **all edges to the outside to be absent** at these $l-1$ vertices. At every other low vertex test just the outside degree. All tests are decreasing and use disjoint bits outside the prescribed tree. By (4) the expected number of witnesses, including choices of the starting point and marked list, is at most
$$
 n\exp\{O(K\log d)-d[(l-1)+(1-\beta)(j-l+1)]\}.
 \tag{9}
$$
Indeed choosing the labels and requiring a tree costs at most $n^j j^{O(j)}p^{j-1}$, and the marks cost at most $j^{O(j)}$. The omitted internal trials change the log of the forced-absence probability by $O(K^2p)=o(1)$. The error $K\log d=o(d)$ is important here. For $j>l$ (9) saves at least $(1-2\beta-o(1))d$ in the exponent beyond $ld$. For $j=l$ it loses at most $(\beta+o(1))d$. Class I at $j=l$ is covered by (7), since a single exit gives a counted path. Markov's inequality and a union bound prove (8).

## 4. Uniform walk estimates

Use the jump chain $W$, stationary measure $\pi_i=d_i/V$, lazy chain $M=(I+W)/2$ and continuous-time total jump rate $V$ as in F. Allow any killed set $A$ consisting of a subset of $D$ and at most three further vertices. Write $K_A,r_A,g_A$ for the killed kernel, smallest eigenvalue of $V(I-W[A^c,A^c])$ and its nonnegative eigenfunction with $\pi$-mean one, extended by zero.

### Two spectral gaps

The induced high graph has normalized spectral gap bounded below by a fixed constant. For a set of $j\le n/2$ high vertices with $j\le m$, the internal edge count and minimum degree $\alpha d-K$ give boundary at least half its induced volume eventually. For $m\le j\le n/2$, Section 2 gives high boundary at least $dj/4-Kj\ge dj/5$ and volume at most $20dj$. This bounds the boundary below by a constant times the smaller volume for every cut. The level-set proof in F, Section 4 gives the gap.

In the full graph the normalized spectral gap is at least $c/K^2$. To verify this, choose the side with fewer high vertices, say $j$ of them, and boundary size $b$. Its high volume is $O(b)$ by the preceding bounds since high vertices lose at most $K=o(d)$ neighbors on restriction. It has $Kj=O(b)$ possible internal high-low incidences since $b\gtrsim dj$. Each component induced by the low vertices on this side has at most $K$ members and an edge to the rest of the graph. As in F the low volume is at most $(2K+1)(b+Kj)=O(Kb)$. Applying the level-set argument gives the asserted gap.

We also consider the walk obtained by recording the successive **distinct** high vertices reached, suppressing immediate repetitions. Its conductances between different high vertices are the direct edge indicator plus
$$
 \sum_{z\sim x,\ z\in U}\Pr_z(\text{first high hit is }y)
$$
for the pair $x,y$. This follows by repeating attempts at $x$ until a different high label is reached. Symmetry follows by reversing the interior paths after multiplying their probability by $d_x$. At most one low neighbor of $x$ can lead to $y$ in this sum, since two paths with low interiors would give a cycle in $\mathcal F$. Thus each edge weight is at most two, and the total weight $d_x^*$ lies in $[d_x-K,d_x]$. This weighted graph has a constant normalized spectral gap, since it includes all high edges and its volumes are within a factor $1+o(1)$ of those in the high graph.

### Spectral errors and hitting a few marks

Take $s_0=B_0 K^2\Lambda/V$ and $l_0=\lceil8B_0 K^2\Lambda\rceil$ with a sufficiently large fixed $B_0$. By the full spectral gap, F(10) now holds in the following form for some $c>0$,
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
 \tag{10}
$$
Indeed $\pi(A)\le e^{-\Omega(d)}$ by Section 2. The extra spectral loss $O(K^2)$ in the variance bound and the factor $K^2\Lambda$ in $r_A s_0$ are polynomial in $d$. The remainder after extracting the principal exponential is bounded by $V\exp[-(c' V/K^2-r_A)s_0]\le n^{-50}$ by increasing $B_0$. The eigenfunction comparison uses unrestricted mixing at $s_0$ exactly as in F. Also $l_0$ lazy steps suffice up to $s_0$ except with probability $O(n^{-100})$ by uniformization at rate $2V$.

From a high vertex, the chance of visiting any other prescribed high vertex by $s_0$ is $o(1)$. Indeed this requires a visit within $l_0$ steps of the distinct high chain, apart from the above error. Couple this chain with its lazy version run for $3l_0$ steps. The probability of fewer than $l_0$ genuine steps is $e^{-\Omega(l_0)}$. Write $W_*, M_*,\pi^*$ for the transition matrix, lazy matrix and stationary law of that distinct high chain, before and after lazification as appropriate. The symmetric conjugate of $W_*$ has row norms $O(1/\sqrt d)$ since all weights are at most two and $d_x^*\ge\alpha d-K$. The constant gap just proved and commutation with $M_*$ give
$$
 |(M_*^l W_*)(z,y)-\pi_y^*|
 \le C\sqrt{d_y^*/d_z^*}\,d^{-1/2}(1-c)^l.
$$
The expected number of actual moves into $y$ is bounded by half the sum of the entries over $l<3l_0$. This is $O(l_0\Lambda/(nd)+\sqrt{K/d})=o(1)$, since $d_y^*/d_z^*=O(\Lambda/d)=O(K)$.

### Tree excursions with other low vertices present

In the ball of radius $h$ about a low vertex $i$, let $b(z)$ count the high vertices along the path from $i$ to $z$, including $z$ when high. With $\theta=(\alpha d-K-1)^{-1}$ the function $\theta^{b(z)}$ is superharmonic away from the center and boundary. At a low vertex no move increases it. At a high vertex of degree $r$ with $m'$ low children, its mean multiplier on a genuine move is
$$
 (\theta^{-1}+m'+(r-1-m')\theta)/r\le1,
$$
since $r-1-m'\ge\theta^{-1}$. At most $K$ vertices of this ball are low.

For a start at distance at least $h$ from $i$, the probability of coming within distance $K$ of it in $l_0$ lazy steps is at most
$$
 l_0\theta^{h-1-2K}=e^{-(\nu+o(1))d}.
 \tag{11}
$$
Indeed at each inward crossing from the boundary, $b(z)\ge h-1-K$, while at depth $K$ it is at most $K$. Stop the supermartingale there or on return to the boundary. This same estimate applies to any subset of $D$ together, since their balls are disjoint and the total number of crossings is still at most $l_0$. From a high start already in the ball the additional chance to hit its center before exit is at most $\theta$. Therefore one high start has probability $O(1/d)$ of hitting any fixed low mark, or the union of any subset of $D$, by $s_0$. Together with the preceding high-hit estimate and (10), this gives
$$
 g_A(z)=1+o(1)\qquad(z\notin A\text{ high}).
 \tag{12}
$$

Reversing as in F(12)–(13) now yields
$$
\begin{aligned}
 \Pr_z(\tau_{\{y\}}\le s_0)&\le e^{-\Omega(d)}
 &&(i\in U,\ \operatorname{dist}(z,i)\le K,\ \operatorname{dist}(y,i)\ge3h),\\
 \sum_{z\in D\setminus\{i\}}\Pr_z(\tau_{\{i\}}\le s_0)&\le e^{-\Omega(d)}
 &&(i\in D).
\end{aligned}
 \tag{13}
$$
In the first bound use (11) from $y$ to the ball at $i$, losing at most $10\Lambda(l_0+1)$ by summing occupation probabilities and applying detailed balance. In the second, reverse from $i$ to the union of the other selected leaves, again allowing that factor. The common Poisson errors cost at most $O(n^{-99})$ after summation.

## 5. Costs of killing and of omissions

The positive component of $H-A$ is the component containing the surviving high vertices. The eigenfunction is positive there by (12) and the eigenvalue equation, and zero outside by simplicity. We need polynomial bounds in $K$ near an arbitrary deletion. A product of inverse degrees along a long path would be too small.

### Comparing along a path

A surviving low component has at most four edges to killed vertices. At most three go to the three extra marks, with at most one to each by acyclicity of $\mathcal F$. At most one goes to a member of $D$, since their groups are separated and each is a leaf. On a low path in the component from $v_0$ to a surviving high vertex $v_m$, $m\le K$, compare $g_A$ with the voltage on the path with right endpoint $1/2$ and at most four additional edges to ground. For each off-path branch containing a killed boundary edge, ground its first edge at the path. Include any directly incident killed edge in the same way. The number of grounded edges is no greater than the number of killed boundary edges, since the low component is a tree. The remaining branches can be ignored for a lower bound. Formally, extend the comparison voltage constantly along every ignored branch of surviving low vertices, and by zero on each grounded branch. At surviving high boundary points the comparison value is at most $1/2$ by construction, below (12). Equivalently use $1/2$ there, which can only increase neighboring averages. The comparison function is subharmonic on surviving low vertices. The actual eigenfunction is superharmonic there by F(14). The minimum principle gives the bound.

With $e_j$ grounded edges at $v_j$ and a free left endpoint, the comparison values satisfy
$$
 w_l=w_0+\sum_{0\le j<l}(l-j)e_j w_j,\qquad w_m=1/2 .
$$
Expanding recursively gives $w_m\le w_0(1+K)^{\sum e_j}$, by bounding each length by $K$ and summing over strictly increasing groups of grounded edges. Thus $g_A\ge1/(2(K+1)^4)$ everywhere on the positive component.

For $A$ empty, a noncut singleton $\{y\}$, or a pair $\{y,j\}$ with $y$ noncut and $j\in D$, every survivor lies in the positive component. In these cases each low component has at most one edge to the marks. In the pair case the low path containing $j$ has no external contact except its high root, which is a cut, so cannot touch $y$. Hence $g_A(i)\ge1/(2(K+1))$. After killing a further low $i=v_0$ on the above path, use the same comparison on $v_1,\ldots,v_m$ with left boundary zero at $v_0$. Only one additional grounded edge can affect it, since the original tree has no other route back to $i$. The comparison starts with slope $w_1$, with
$$
 w_l=l w_1+\sum_{1\le j<l}(l-j)e_j w_j .
$$
Since $\sum e_j\le1$, this gives $w_1\ge1/(2(K+1)^2)$. For $m=1$ the high value alone suffices.

Apply the exact identity F(15), with inner product $1+O(e^{-cd})$ by (10). For the three cases of $A$ just considered and $i\notin A$,
$$
 r_{A\cup\{i\}}-r_A\ge
 \begin{cases}
 c d_i,&i\text{ high},\\
 c/K^3,&i\text{ low}.
 \end{cases}
 \tag{14}
$$
For high $i$, use (12) and the $d_i-K-3$ surviving high neighbors. For low $i$, use the two path estimates. The constant $c$ is positive and independent of $K$.

### More accurate rates on low components far from the marks

Suppose $i\in U$ is at distance at least $3h$ from a set $A$ of at most two marks. Every vertex in its low component and every adjacent high vertex is within distance $K$ of $i$. Hence by (10), (11) and (13),
$$
 g_A(i)=1+O(e^{-cd}),\qquad
 g_{A\cup\{i\}}(z)\ge1-C/d
$$
at all adjacent high vertices $z$. This uses only the $O(1/d)$ bound for hitting $i$ itself from a high start. Compare on the low component with the function zero at $i$ and one on all adjacent high vertices, harmonic elsewhere. As in F, Section 5, the sum of those comparison values at the neighbors of $i$ is the effective conductance from $i$ to the high graph within this tree. It is at least $1/l$ by retaining a single path of length $l$. For class II the last low vertex has two exits, so we may use $1/(l-1/2)$. F(15) now gives
$$
 r_{A\cup\{i\}}-r_A\ge
 \begin{cases}
 (1-C'/d)/(l-1/2),&i\text{ in class II},\\
 (1-C'/d)/l,&\text{otherwise}.
 \end{cases}
 \tag{15}
$$
In particular $r_i\ge1/(2K)$ for every label, using also (14) with empty $A$.

For $i\in D_k$ and its high root $b(i)$ we have
$$
 r_i=1/k-1/(k^2d_{b(i)})+O(1/(k^2d^2)).
 \tag{16}
$$
Repeat the first-excursion calculation of F(18). From the root, the chance to hit $i$ on the first excursion is $1/(k d_{b(i)})$. After the first departure the chance of returning to the root before hitting $i$ or reaching depth $h$ is at most $1/d_{b(i)}+O(1/d)$ by the radial estimate outside the path. Thus later excursions change this probability by $O(1/(k d^2))$. After the boundary, (11) costs $e^{-\Omega(d)}$. On the first excursion into the path the mean number of jumps to absorption at either end is at most $K^2$, by solving the elementary second-difference equation, whose solution from distance $j$ is $j(k-j)$. Markov's inequality in successive blocks of $2K^2$ jumps makes the chance of nonabsorption by $s_0$ negligible, using also the Poisson lower tail and $B_0$ large. Equation (10) gives $g_i(b(i))=1-1/(k d_{b(i)})+O(1/(k d^2))$. Along the path F(14) changes successive slopes by $O(1/V)$ since $r_i\le2$. Hence the first slope $r_i$ differs from the endpoint value divided by $k$ by $O(K/V)$, proving (16).

Finally, whenever $i\in D$ is at distance at least $3h$ from any allowed $A$, (10), (11) and (13) give
$$
 g_A(i)=1+O(e^{-cd}),\qquad
 \sum_{z\sim i}g_{A\cup\{i\}}(z)=r_i+O(e^{-cd})
 \tag{17}
$$
as in F(17). In this application the possible many selected marks are handled together in (11).

## 6. From path counts to prescribed last jumps

Use
$$
\begin{gathered}
 t_-=T-100K\log d,\quad t_+=T+100K\log d,\quad t_{\max}=10K\Lambda,\\
 F_S(t)=\prod_{i\in S}(1-e^{-r_i t}),\qquad F=F_D.
\end{gathered}
$$
We claim
$$
\begin{gathered}
 F_{D\setminus E}(t_-)\le e^{-d^{40}}\quad(|E|=O(1)),\qquad
 F(t_+)=1-O(d^{-80}),\\
 \sum_{i\in D} e^{-r_i t}\le d^{O(1)}\qquad(t\ge t_--1).
\end{gathered}
 \tag{18}
$$
For $k\ge K/32$, (16) gives a bounded multiplicative correction to $e^{-t/k}$ when $t\asymp T$. In this range $\mu_k e^{-T/k}\le1$ with equality for $k_*$, so (5) proves all three estimates there, using $K/32\le k_*\le K$ and $\Lambda-k_*a\sim\Lambda/2$. In particular lowering $t$ from $T$ to $t_-$ at the maximizing length increases the expected unseen count by at least $d^{100}$ up to constant factors. For $k<K/32$, (16) gives $r_i\ge(1-O(1/d))/k$ at $i\in D_k$, so $r_i(t_--1)\ge3\Lambda$ by (3). All these terms together cost $o(1/n)$.

### Relative errors

For clarity we detail why F, Section 6 remains valid with strong error bounds. For $|A|\le3$ use the transformed kernel F(21) on its positive component. Its path density up to $s_0$ is bounded by $d^{O(1)}$ by (10) and the path comparison. Its time-$t$ kernel divided by its stationary mass is $1+O(n^{-49})$ for $t\ge s_0$, since dividing the relative spectral remainder by the two positive eigenfunction factors costs $d^{O(1)}$.

Observe first visits to $S\subseteq D$ at distance at least $3h$ from $A$ and from the start. In F(23) the larger killed set consists of $A$ and the unseen leaves. The starting point of a gap stays in its positive component since these added leaves are far from the marks and the gap start. For gap times at least $s_0$, (10) and (17) give each conditional discovery rate equal to $r_i+O(e^{-cd})$ for a fixed $c>0$. After extracting the principal exponential in F(23) the denominator is at least $d^{-O(1)}$. For the initial short parts, the chance of any new label during a gap up to $s_0$ is $e^{-\Omega(d)}$ by (11) and the bounded density. As in F, the integral of an individual rate there costs at most twice the chance to hit that label during the short part. Summing over the initial start and all other possible gap starts costs $e^{-\Omega(d)}$ by (11) and (13), even after allowing polynomial factors. Comparing with the constant rates on those parts costs $O((|D|+1)s_0)=e^{-\Omega(d)}$.

Therefore the independent threshold construction of F, Section 6 compares all cumulative rates with $r_i t$ up through each discovery, with uniform error $e^{-\Omega(d)}$ over $t\le t_{\max}$. Since the sum in (18) is polynomial in $d$, the logarithmic product error in F(22) is $e^{-\Omega(d)}$ on $t_--1\le t\le t_{\max}$.

With a specified endpoint, the reversed final interval in F(25) hits $j$ or more new labels with probability at most $\eta^j$ for $\eta=e^{-\Omega(d)}$ by (11), the path density, and the strong Markov property. Dropping at most two factors close to the endpoints costs relative $O(e^{-\Omega(\Lambda)})$ since $r_i t\gtrsim\Lambda$ for $i\in D$. Shifting $t$ by $s_0$ costs relative $O(|D|s_0)=e^{-\Omega(d)}$. The same induction on $|S|$, on intervals starting at $t_--1+|S|s_0$, closes with constant eight and gives relative upper error $e^{-\Omega(d)}$ in F(25). The lower bound there, when $S$ is far from the start, has the same error by mixing on the final interval.

### The vertices outside the selected paths

For $|A|\le2$ let $W_A$ include the requirement of full coverage outside $A$ in $K_A$. The preceding endpoint bound and F(21) give, for $t_-\le t\le t_{\max}$,
$$
 W_A(u,v,t)\le C\pi_v e^{-r_A t}F(t)
 \tag{19}
$$
by dropping the at most two selected leaves close to $A$. The constant stays bounded since the conversion gives the factor $g_A(u)g_A(v)/\|g_A\|_\pi^2$. Outside the positive component the full coverage event is impossible. For $A$ empty, a noncut singleton, or a noncut paired with a selected leaf we claim
$$
 W_A(u,v,t)=(1+d^{-\omega(1)})\pi_v e^{-r_A t}F(t)
 \frac{g_A(u)g_A(v)}{\|g_A\|_\pi^2}
 \tag{20}
$$
at all surviving endpoints.

As in F(27), first require the selected leaves at distance at least $3h$ from the marks and endpoints. The preceding two-sided endpoint estimate gives the stated main term. If an additional required label $i$ is missed, kill also at $i$ and discard at most one further selected leaf close to it. This bounds the relative cost by
$$
 d^{O(1)} e^{-(r_{A\cup\{i\}}-r_A)t} .
$$
An endpoint outside the enlarged positive component cannot occur with the many remaining required selected leaves. Sum first over the high vertices, using (14) to obtain $d^{O(1)}n e^{-c d t_-}=d^{-\omega(1)}$. For the $O(K)$ low vertices close to a mark and the omitted selected leaves, (14) costs at most
$$
 d^{O(1)}e^{-c t_-/K^3}=d^{O(1)}e^{-\Omega(d/K)}=d^{-\omega(1)} .
$$

For the remaining low vertices with $l<K/32$, (15) and (3) give exponent at least $3\Lambda$, so summing over all of them suffices. For $l\ge K/32$ the loss from replacing $t_-$ by $T$ and ignoring the factor $1-C'/d$ in (15), on the scale of the exponent, is $O(K+\log d)=o(d)$. In class I use $T/l\ge \Lambda-la\ge\Lambda-ld$ with (8), saving $d/2-o(d)$ in the exponent. In class II we also have
$$
 T/(l-1/2)-T/l\ge T/(2K^2)\ge d/40
$$
eventually by (3). This exceeds the loss $3\beta d+o(d)$ in (8). Summation over $l$ and the polynomial factors still give $e^{-\Omega(d)}$. This proves (20). The same omission calculation with empty $A$ and single-mark survival from (10) gives
$$
 \Pr_u(\text{some vertex outside }D\text{ unseen at }t_-)=d^{-\omega(1)}
 \tag{21}
$$
uniformly over starts.

For $t<t_-$, the early argument of F after (28) gives $W_A=O(d^{O(1)}e^{-d^{40}})$ by (18), after dropping at most three selected leaves near the start and the marks. For $t>t_{\max}$ equation (19) follows from (10) directly.

### Last jumps

Use $P=P_H$, $Z=L_HP$, $c_y=-Z(y,y)$ for $y\in B$ and $R_y(x)=Z(y,x)/c_y$ off the diagonal as in F, Section 7. The reduced $R$ on $B$ has zero diagonal and reversible weights $c$. Put $I_A=\int_{t_-}^\infty e^{-r_A t}F(t)\,dt$ for singletons and pairs. F(30) gives
$$
 I_A\ge F(t_+)e^{-r_A t_+}/r_A\ge e^{-O(K\Lambda^2)},\qquad
 I_A\le e^{-r_A t_-}/r_A .
 \tag{22}
$$
Use $1/(2K)\le r_A\le40\Lambda$ by the singleton lower bound, monotonicity and (10). The relative upper tail above $t_{\max}$ is $e^{-\Omega(\Lambda)}$. Multiplying early errors by polynomial factors in $n$ and dividing by the lower bound in (22) is negligible.

Consequently the exact last-jump formulas F(31), with (19)–(20), give for $y\in B$, $x\ne y$
$$
\begin{gathered}
 P_{xy}=(1+d^{-\omega(1)})g_y(x)r_y I_y,\qquad
 c_y=(1+d^{-\omega(1)})r_y^2 I_y,\\
 Z(x,y)\le C d_xd_y I_{\{x,y\}},\qquad
 Z(x,y)\ge d^{-O(1)}d_xd_y I_{\{x,y\}}\quad(x\in D).
\end{gathered}
 \tag{23}
$$
In the last inequality use the path lower bound for the two eigenfunction factors. Every surviving endpoint belongs to the positive component for those pairs, and $x,y$ cannot be adjacent.

By (14) and (22)–(23),
$$
\begin{gathered}
 \max_{x,y}R_y(x)\le d^{-\omega(1)},\qquad
 \max_{y\in B} c_y\le e^{-\Omega(\Lambda)},\\
 R_y(B\setminus U)\le e^{-\Omega(d T)}=e^{-\Omega(\Lambda^2)} .
\end{gathered}
 \tag{24}
$$
Indeed each off-diagonal $R_y(x)$ costs at most a polynomial in $d$ times the exponential of minus the increment from (14) times $t_-$. For the high mass we may sum over $n$ labels.

For the overlap in F(34), restrict the pair integral to $[t_-,T']$ for $T'=t_++K\log d$. The singleton integral loses $o(1)$ in relative size by (22). For $j\in D_{k_*}$ far from $y$, (17) and F(15) give $r_{\{y,j\}}-r_y=r_j+O(e^{-cd})$. Thus
$$
 R_y(j)\ge d^{-O(1)}e^{-T'/k_*}.
$$
Here (16) contributes only a bounded factor by (3). At most two labels are disallowed by distance for any pair of rows. Since $|D_{k_*}|\sim\mu_{k_*}=e^{T/k_*}$, the overlap $\zeta$ is at least $d^{-O(1)}$.

## 7. Inversion and identification of high rows

The cut reconstruction and Schur complement formulas of F, Section 8 are exact once the noncut block $Q=P[B,B]$ is invertible. The overlap just proved gives this invertibility exactly as there. In the notation of F(35), $k_{xy}\le2K$ because there are at most $2K$ adjacent cuts. The total trace conductance at a vertex is at most $10\Lambda$ and every positive trace conductance is at least $(10\Lambda)^{-2K}$ since each cut component has size at most $2K$.

For the inverse estimate F(37) take $L_0=\lceil\Lambda^6/\zeta\rceil=d^{O(1)}$ in the series in F. The discarded tail is negligible even after multiplication by $\max c_x/c_j\le e^{O(K\Lambda^2)}$ from (22)–(23). The row $\bar p$ of column means of $Q$ satisfies $\bar p_j\le O(K)c_j$ by (23). Consequently F's detailed-balance argument bounds
$$
 \frac{c_x}{c_j}|v_j-\mathbf1_{\{x=j\}}|
 \le L_0\max_{i,j}R_i(j)+O(K)(L_0+1)c_x+d^{-\omega(1)}
 =d^{-\omega(1)}.
$$
Here $v$ is the zero-sum solution with right side $e_x^{\mathsf T}-\bar p$ as in F. The column sums of absolute trace Laplacian entries are $O(\Lambda)$. Hence F(37) holds with error $d^{-\omega(1)}$.

Write $p_x=\max_i P_{ix}$ for $x\in B$. Since $\max g_x$ lies between one and $1+e^{-cd}$ by its mean and (10), we have
$$
 c_x=(1+d^{-\omega(1)})r_x p_x,\qquad
 -\log p_x=r_x(T+O(K\log d))+O(1).
$$
Compute the dyadic quantities in F(39) without changing the rule. The estimate (6) gives $b=(d+O(\log d))/\log2$, so all positive candidate values in its maximum have $k=O(K)$ and
$$
 T_2=T/\log2+O(K^2\log d).
$$
The cap on the individual integer logarithms is inactive by (22)–(23). Since $r_x T\gtrsim\Lambda$, it follows from (3) that $\widehat c_x/c_x=1+O(\log d/d)$. The loss in multiplying this relative error by $1+k_{xy}$ is $O(K\log d/d)=o(1)$. This proves the correctness of the rule F(40).

### An arbitrary competitor

Apply the potential argument F(41)–(43) at a high noncut $x$. We give the quantitative changes since some conductances may now be small. Use $O$ for the ordinary neighbors of $x$ in $B$, $N$ for its trace neighbors and $E$ for the high noncuts outside $N\cup\{x\}$. Every high noncut distinct from $x$ has at least $\alpha d-O(K)$ ordinary neighbors in $E$. Indeed the excluded low vertices and cuts cost $O(K)$, as do the common-neighbor bounds with $x$ and the at most $2K$ cuts within distance $2K$ of $x$. Any indirect neighbor of $x$ is adjacent to one of these cuts. In particular the ordinary high graph on $E$ has diameter $O(\Lambda/\log d)$ and is nonempty.

In F(42) the right side is now at most $e^{-\Omega(\Lambda^2)}$ by (24). Take the ball of radius $10K+10$ around $x$. It contains at most $K$ lows eventually, since $K=o(h)$, so its total row mass is at most $K d^{-\omega(1)}+e^{-\Omega(\Lambda^2)}=o(1)$. Thus at some point outside the ball we have $f_i\le e^{-\Omega(\Lambda^2)}$. As in F a trace path of length at most $K+1$ leads from there to $E$ without approaching the trace neighborhood of $x$.

Where $i\notin N\cup\{x\}$, equation F(43) propagates a bound at cost at most $(10\Lambda)^{2K+1}$ per trace edge. The initial path has at most $K+1$ edges. Within $E$ use only ordinary edges at cost $10\Lambda$ per step, and one ordinary step to all remaining high noncuts other than $x$. The total loss has log at most
$$
 O(K^2\log d+\Lambda)=o(\Lambda^2).
$$
Therefore all these high noncuts still have $f_i\le e^{-\Omega(\Lambda^2)}$. Calibration at an ordinary high noncut neighbor with no low or cut neighbor works as in F, because only $O(K)=o(d)$ choices are excluded by the common-neighbor bounds. It gives $b_x=1+O(e^{-c\Lambda^2})$ for some $c>0$.

For $i\notin O\cup\{x\}$ the last two terms of F(43) are now bounded above by $e^{-\Omega(\Lambda^2)}$, using the known indirect conductance and $k_{ix}\le2K$. The remaining paths in F, Section 9 have at most $K+2$ trace steps. To check existence, a high cut has many ordinary high noncut neighbors outside $O\cup\{x\}$ by the common-neighbor bound. Any all-low component after deleting $O\cup\{x\}$ would have size at most $K$, and two exits give a cycle of length at most $K+3$ through a low vertex. A single exit makes a deleted vertex a cut. Finally a low member of $O$ has a trace neighbor outside $O\cup\{x\}$ since the trace without $x$ is connected and a trace path to another member of $O$ would close a cycle of length at most $2K+3$ through a low. The tree balls exclude both short cycles.

The additional factors, including propagation of the additive errors in F(43), have log $O(K^2\log d)=o(\Lambda^2)$. Hence all $f_i$ off the root are $e^{-\Omega(\Lambda^2)}$, and F(43) gives agreement of the integer direct-edge terms at every high row. Cuts were already recovered.

## 8. Integer tests when paths grow

The rest of F uses a symmetric Green matrix
$$
 T^0_{ij}=\frac1{2d_j}\sum_{l\ge0}(M^l(i,j)-\pi_j).
$$
We need two refinements of F(45). The geometric remainder after $l_0$ steps is $O(n^{-50})$ by the full normalized gap $c/K^2$, and $\max|T^0_{ij}|=O(K^2)$. For $i\in U$ and $\operatorname{dist}(i,j)\ge h$, use symmetry and (11) for the first $l_0$ steps with low target $i$, getting
$$
 |T^0_{ij}|\le O(l_0)e^{-\Omega(d)}+O(l_0/V)+O(n^{-50})=d^{-\omega(1)} .
 \tag{25}
$$
No such estimate is needed for two distant high vertices.

For each low $i$ there is some high noncut $y$ with
$$
 T^0_{iy}\ge d^{-O(1)} .
 \tag{26}
$$
To prove this, let $U_i$ denote the low component containing $i$ and put $D_{\max}=10\Lambda$. The inverse of the grounded Laplacian $L_H[U_i,U_i]$ has diagonal entries at most $K$. Indeed the reciprocal diagonal entry is the minimum energy of a function equal to one at that label, zero on the high boundary. This follows by minimizing the positive definite quadratic form or using its inverse column. A path of length at most $K$ to the high graph already costs energy $1/K$ by Cauchy–Schwarz. All inverse entries are consequently at most $K$ in absolute value by positive definiteness. Expected lazy hitting times of the high graph solve the grounded system with right side $(2d_j:j\in U_i)$. Thus they are at most $2K^2D_{\max}$. With probability at least $1/2$ a high vertex is reached by $4K^2D_{\max}$ steps. Among the at most $KD_{\max}$ possible first high labels, one is reached by then with probability at least $1/(2KD_{\max})$. If it is a cut, take one prescribed further step to an adjacent high noncut, at cost at most $2D_{\max}$ in the probability ratio. With $B_0$ large these times are at most $l_0$. The first $l_0$ terms therefore give
$$
 T^0_{iy}\ge1/(8K D_{\max}^3)-O(l_0/V)-O(n^{-50})
$$
for the resulting $y$. This proves (26).

Now use F(46) for any high noncut $y$. For the error sum there, the high terms cost $O(K^2)e^{-\Omega(\Lambda^2)}$ by (24), at most $K$ low terms are near, each bounded by $O(K^2)d^{-\omega(1)}$, and all other low terms use (25). Thus $q_i(y)=T^0_{iy}+d^{-\omega(1)}$ uniformly. The row-size argument of F, Section 10 uses (26) to choose $y$ for each low noncut $i$. Terms at distance at least $h$ from $y$ are bounded below by $d^{-O(1)}$ in the difference $q_i(y)-q_j(y)$, since $j$ is low. The at most $K$ near terms and the original low incidences have polynomial total absolute size. Hence every row of $L_G-L_H$ has absolute sum at most $d^{O(1)}$.

For the transpose $a'$ of any such row, $v=T^0a'$ is $d^{-\omega(1)}$ at all high noncuts. At every high cut choose a high noncut neighbor with no other low or cut neighbor, possible since only $O(K)$ are excluded. Using $L_Hv=a'$ at that neighbor gives the same bound at the high cut. The integer functions of F, Section 10 are supported on a single tree with at most $K+KD_{\max}$ vertices, bounded by $2K$, and harmonic at all lows. Their Laplacians have polynomial absolute sum. Thus $(a')^{\mathsf T}f=v^{\mathsf T}L_H f$ is an integer of size $d^{-\omega(1)}$, hence zero. This proves F(44) for all the required functions.

The remaining arguments of F, Section 10 are exact. The tree indicators exclude connections across trees. Integer currents on paths between terminals fix the spanning subtrees and restrict additions to leaves in one projection class. Comparing excursions at a parent off the spanning subtree excludes different parents, and an unchanged selected leaf in $D_1$ excludes any sibling additions. Such leaves exist by (5). This proves uniqueness and Theorem 1. $\square$

## 9. The final two possible lengths

The covering law in this regime can involve two consecutive lengths with comparable probabilities. Define the set of one or two integers
$$
 J=\{\lfloor k_0\rfloor,\lceil k_0\rceil\},\qquad
 \lambda_j=1/j-1/(j^2d),\qquad
 \Psi(t)=\sum_{j\in J}\mu_j e^{-\lambda_j t}.
$$
Take $B_n$ to solve $\Psi(B_n)=1$ and let $w_j=\mu_j e^{-\lambda_j B_n}$. The solution exists uniquely for large $n$ since $\Psi$ is decreasing from a value greater than one to zero. Let $\mathcal T$ be the number of jumps needed to visit all vertices.

**Theorem 2.** Under (1), with high probability over the connected graph,
$$
 \sup_{x\in V(H),\,u\in\mathbb R}
 \left|\Pr_x\left(\frac{\mathcal T/V-B_n}{k_0}\le u\right)-\exp(-e^{-u})\right|=o(1).
 \tag{27}
$$
Uniformly over starts, the final vertex belongs to $D_j$ with probability $(1+o(1))w_j$ for $j\in J$, and to their union with probability $1-o(1)$. Individually for every $i\in D_j$, $j\in J$, and $x\ne i$,
$$
 P_{xi}=(1+o(1))\min\{1,\operatorname{dist}(x,i)/j\}
 \exp\left[-B_n\left(\frac1j-\frac1{j^2 d_{b(i)}}\right)\right].
 \tag{28}
$$

*Proof.* At $T$ the maximizing term in $\Psi$ is bounded above and below by positive constants by (3), and both terms are bounded above. Since $\lambda_j\sim1/k_0$ there, $B_n=T+O(K)$. Put $f(j)=j(\Lambda-ja)$. For $j\notin J$, $f(k_*)-f(j)\ge a$, since completing the square gives $f(j)=\Lambda^2/(4a)-a(j-k_0)^2$ and the squared distance to an integer outside $J$ exceeds the minimum squared distance by at least one. It follows that
$$
 \mu_j e^{-T/j}\le e^{-a/j}\le e^{-a/K}\qquad(j\le K,\ j\notin J).
$$
For $K/32\le j\le K$ outside $J$, (5), (16) and the preceding bound show that the contribution of $D_j$ to $\sum_{i\in D}e^{-r_i t}$ is $d^{-\omega(1)}$ on $[t_-,t_+]$, since the remaining factors are polynomial in $d$. For $j<K/32$ use the earlier short-length estimate in (18).

In each of the one or two relevant lengths, the roots, except for $o(\mu_j)$ of them, have $|d_{b(i)}/d-1|\le2d^{-1/4}$ with high conditional probability. As in F, Section 11, after prescribing a path under connectivity the remaining $n-j$ vertices have the conditional connected law at the same $p$. The fixed-root binomial lower-tail estimate and the upper exponential moment from (4) still apply since $j=O(K)$ and $jp=o(1)$. Multiply by the path expectation and use Markov's inequality.

For $j\in J$ we have $t/(j^2 d)=O(1)$ on the whole interval. The root concentration and (16) show that the corresponding sum of $e^{-r_i t}$ is $(1+o(1))\mu_j e^{-\lambda_j t}$. Atypical roots cost only a bounded factor individually and the remainder in (16) contributes $O(1/d)$ in the exponent. Since the largest $e^{-r_i t}$ is $e^{-\Omega(\Lambda)}$ there and their sum is polynomial in $d$, we obtain
$$
 \log F(t)=-(1+o(1))\Psi(t)+o(1)
 \qquad(t_-\le t\le t_+).
 \tag{29}
$$
For fixed $u$, $\Psi(B_n+k_0u)=\sum_{j\in J}w_j e^{-\lambda_j k_0u}\to e^{-u}$ since the weights sum to one. Taking $A$ empty in (20) gives the limit in continuous time by summing over endpoints. The jumps occur with independent Poisson count of mean $Vt$. Times differing by $n^{-1/4}$ on either side of $B_n+k_0u$ give the same limit and bracket the desired jump count with probability $1-o(1)$ by the variance bound. This yields the discrete-time limit uniformly in starts for each $u$. A finite grid in the limiting continuous distribution and monotonicity give (27).

For $i\in D_j$, $j\in J$, change variable $t=B_n+k_0u$ in $r_i I_i$. After dividing by $e^{-r_i B_n}$, the resulting integrand tends to $e^{-u}\exp(-e^{-u})$. The convergence on compact intervals is uniform by (16), (29) and $k_0 r_i=1+o(1)$. For $u\ge0$ use the bound $2e^{-u/2}$. For $u<0$ above the lower limit use $4e^{2|u|}\exp(-e^{|u|/2}/4)$, by keeping a term of weight at least $1/2$ in (29). Thus $r_i I_i\sim e^{-r_i B_n}$ uniformly. The eigenfunction $g_i(x)$ is $1+o(1)$ outside the pendant path by (12) and the minimum principle. Along it, the linear interpolation used in (16) gives $g_i(x)=(1+o(1))\operatorname{dist}(x,i)/j$ even at the first neighbor since $K^3/V=o(1)$. Equation (23) proves (28).

Summing (28) at either length gives $(1+o(1))w_j$ by the root concentration and (5), since at most one path contains the start as a nonroot vertex. The weights sum to one, proving the remaining statement. $\square$

## 10. Local checks

Run `python3 -ESB verify_sublog_recovery.py` with the [checker](verify_sublog_recovery.py) and [earlier rational linear solver](verify_conditional_recovery.py) together to reproduce the [transcript](sublog-recovery.txt). The Python standard library suffices.

The checks cover 435,896 path recurrences with a free left endpoint, 528 with a fixed left endpoint, and 756 direct comparisons with harmonic functions on paths with grounded branches. They also test the radial supermartingale multipliers, the first two terms of the finite radial conductance, and 616,569 integer optimization gaps including midpoint cases. These test local identities and finite examples. The proof of each asymptotic result is independent of computation.
