# Last discoveries in connected random graphs of logarithmic mean degree

**Research draft for independent review.** For a finite connected simple graph $H$ on $n\ge3$ labels set
$$
 P_H(x,y)=\Pr_x(\text{simple random walk discovers }y\text{ last}),
$$
counting $x$ as visited at time zero. The graph is *determined* if every connected simple graph $G$ on these labels satisfying $P_G=P_H$ equals $H$.

**Theorem 1.** Fix $0<\rho_0<\rho_1<1$. Suppose
$$
 d=np=\rho\log n,\qquad \rho_0\le\rho\le\rho_1.
 \tag{1}
$$
Under the law of $G(n,p)$ conditioned on connectivity, the graph is determined with probability tending to one. A rule using only $P_H$, two matrix inversions and $O(n^3)$ further arithmetic operations and comparisons recovers $H$ with probability tending to one.

The competitors may have arbitrary degrees. Relabelling simultaneously permutes rows and columns, giving the corresponding unlabelled conclusion. The rule takes the probabilities as exact input. The cost of computing them is a separate question.

**Corollary.** For fixed $\rho_0>0$ and all $np\ge\rho_0\log n$, the probability of determination conditional on connectivity equals $1-p^{\binom n2}+o(1)$. A single rule with the same complexity bound recovers the random graph with conditional probability tending to one throughout this range.

The corollary uses [the earlier result above half the threshold](conditional-recovery.md). We prove Theorem 1 independently below. Except where a base is indicated, all logarithms are natural. All estimates are uniform over the indicated vertices and sets, and constants may depend on $\rho_0,\rho_1$.

## 1. Background and method

[Philip Weiss](https://mathoverflow.net/questions/519774) asks which graphs share their finishing matrix. The uniform off-diagonal case consists of complete graphs and cycles by [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505). Previous work in these notes treats the [connectivity window](window-recovery.md), [sparse expanders](sparse-recovery.md) and [almost complete graphs](dense-recovery.md). We will use the elementary [cut reconstruction](cuts.md) and an [excursion comparison for leaves](extension.md), with proofs included.

The relevant time scale in units of the degree sum is
$$
 T=\max_{k\in\mathbb Z_{\ge1}} k(\log n-kd).
 \tag{2}
$$
For the giant component in the ordinary independent-edge model, [Cooper and Frieze](https://doi.org/10.1002/rsa.20201) obtained the corresponding optimization over pendant lengths in their cover-time theorem. See in particular [case (b) and the definition of special vertices](https://nms.kcl.ac.uk/colin.cooper/papers/Giant.pdf#page=11). Here the graph is conditioned to be connected. We need relative probabilities with specified marks and endpoints, including labels with final probabilities as small as $\exp(-O(\log^2 n))$. Section 11 also gives a limit law for the last discoveries.

Three features of the argument will be useful.

* The conditioning can be very rare. Wiring together the endpoints of required edges and using positive association gives local upper bounds directly under connectivity. A separate deletion estimate supplies the lower bounds for pendant path counts.
* Vertices of small degree need not be separated. They form bounded groups. Among groups of a given size the smallest escape rate comes from a single pendant path. Its leaf has almost independent discovery times relative to other such leaves, even after conditioning away from a few marks.
* A maximum principle identifies the rows at the vertices of large degree in any competitor. To identify the remaining edges we test integer potentials on small trees. Approximate relations obtained from the long-range walk then become exact by integrality.

## 2. Local events conditional on connectivity

Write $\mathcal C$ for connectivity, $q=(1-p)^{n-1}\sim e^{-d}$. For a fixed edge set $E$ with endpoint set $D$, write $\mathcal E$ for its presence. If $\mathcal A$ is decreasing in the remaining edge bits after imposing $\mathcal E$, then
$$
 \Pr(\mathcal E\cap\mathcal A\mid\mathcal C)
 \le p^{|E|}(1-2q)^{-|D|}\Pr(\mathcal A\mid\mathcal E)
 \tag{3}
$$
for all sufficiently large $n$.

For the proof recall positive association of increasing functions of independent bits. Condition on the last bit. The conditional covariance is nonnegative by induction and the two conditional means increase together. Reversing one monotonicity reverses the inequality.

Under the ordinary law a fixed vertex lies in a component of size at most $n/2$ with probability at most $2q$. The isolated case contributes $q$. For a size $2\le j\le n/2$, require a tree in that set and no outgoing edge. The resulting upper bound is
$$
 \binom{n-1}{j-1}j^{j-2}p^{j-1} e^{-pj(n-j)}.
$$
At $j=2$ this is $O(de^{-2d})$. The sum for $j\ge3$ is at most $d^{-1}\sum_{j\ge3}(ed e^{-d/2})^j=o(q)$.

Let $\mathcal C^E$ denote connectivity after adding all the edges of $E$. It is increasing and independent of their states. When all vertices of $D$ already lie in a component of size greater than $n/2$, adding $E$ cannot connect distinct components. Thus by positive association
$$
 \Pr(\mathcal C)\ge \Pr(\mathcal C^E)(1-2q)^{|D|}.
$$
Since $\Pr(\mathcal C\mid\mathcal E)=\Pr(\mathcal C^E)$, this proves (3) first without $\mathcal A$. Positive association with the remaining connectivity condition gives the general case. For a decreasing event alone there is no correction.

### Geometry

Use the fixed constants
$$
 K=\lceil 2/\rho_0\rceil,\qquad
 \Delta=1/(4K^2),\qquad
 0<\tau<\min\{\rho_0,\Delta(1-\rho_1)\}/100.
$$
Choose $0<\nu<\tau/(1000K)$ and $0<\alpha<1/10$ so small that $\alpha(1-\log\alpha)<\tau/(10K)$. Let $h=\lfloor\nu\log n/\log d\rfloor$. Call the vertices of degree $d_i<\alpha d$ *low*, writing $U$ for their set. Call the others *high*. Group the low vertices by taking connected components of the auxiliary graph on $U$ in which distances at most $20h$ in $H$ give edges. Put $m=\lceil n/d^{3/4}\rceil$.

With probability tending to one conditional on $\mathcal C$ the following hold.

1. The maximum degree is at most $D_0 d$ for a fixed $D_0$, and $V=\sum_i d_i\asymp nd$. Any two vertices have at most two common neighbors.
2. Each group has at most $K$ members. For $1\le k\le K$ at most $n^{1-k\rho+\tau}$ low vertices belong to groups of size at least $k$. The induced ball of radius $5h$ at every low vertex is a tree.
3. Every set of $j\le m$ vertices spans at most $\sqrt d\,j$ edges. Each set of $m\le j\le n/2$ vertices has at least $dj/4$ outgoing edges, and two disjoint sets of size $m$ have at least one joining edge.

To bound the maximum degree count $\lceil D_0 d\rceil$-stars using (3), with $\rho_0D_0\log(D_0/e)>2$. The resulting bound is $(1+o(1))n(e/D_0)^{D_0d}=o(1)$. Counting three common neighbors gives $O(n^5p^6)=o(1)$. Whenever we prescribe $O(\log n)$ vertices the correction in (3) is $1+o(1)$.

For each fixed $k\le K+1$, any designated member of a group of size at least $k$ belongs to a connected witness with $k$ distinct marked low vertices and at most $20(k-1)h$ edges. Join them by $k-1$ short paths and take a spanning tree, keeping the marked vertices. For a tree on $l+1$ vertices there are at most $4^l$ rooted plane tree shapes, by encoding a traversal with its opening and closing steps. For a specified labelled tree and its $k$ marks, test the low degrees using only edges to vertices outside the tree. These tests are independent before conditioning and decreasing. The binomial lower tail for each is at most
$$
 \exp[-d(1-\alpha+\alpha\log\alpha)+o(1)]
 \le n^{-\rho+\tau/(8K)},
$$
since $lp=o(1)$. By (3) the expected number of witnesses, including the designated member, is at most
$$
 (1+o(1))\sum_{0\le l\le20(k-1)h}
 n(4d)^l(l+1)^{k+1}n^{-k\rho+k\tau/(8K)}
 \le n^{1-k\rho+\tau/2}.
$$
At $k=K+1$ this tends to zero. Markov's inequality gives the group bounds, and in particular the volume estimate since $|U|=o(n)$. A cycle in a low-centered ball gives by breadth-first search a path from that center to a cycle, meeting it only at the end, of total length at most $15h+1$ including the cycle. The path may be empty. There are as many vertices as edges in this witness, so the expected number under (3) is $O(h^2)d^{15h+1}n^{-\rho+\tau/(8K)}=o(1)$.

For $j\le m$ put $r=\lceil \sqrt d\,j\rceil$. Counting $r$ required edges by (3) gives the bound
$$
 \binom nj\binom{\binom j2}r p^r e^{4qj}
 \le(en/j)^j(ej\sqrt d/(2n))^r e^{4qj}.
$$
The log of the base raised to $r$ is at most $-\tfrac14\log(n/j)$ eventually since $n/j\ge(1-o(1))d^{3/4}$. These bounds sum to $o(1)$. The other two failures in property 3 are decreasing, with unconditional probabilities bounded respectively by
$$
 \sum_{m\le j\le n/2}(en/j)^j e^{-dj/16},
 \qquad (en/m)^{2m}e^{-pm^2},
$$
both $o(1)$. This proves the three properties.

## 3. The high graph, the forest and pendant paths

Every ball of radius $10h$ contains at most $K$ low vertices. In particular each high vertex has at most $K$ low neighbors. Any nonempty induced subgraph of high vertices of minimum internal degree at least $\alpha d/2$ is connected with diameter $O(\log n/\log d)$. Indeed, if a ball of size $j$ grows in one step to a ball of size $l\le m$, the larger ball spans at least $\alpha dj/4$ edges. Thus $l\ge(\alpha\sqrt d/4)j\ge d^{1/3}j$ eventually. Balls exceed size $m$ within $O(\log n/\log d)$ steps, after which two such balls meet or have a joining edge. The high graph in particular stays connected after deleting any fixed number of vertices.

Keep the edges with at least one low endpoint, and discard isolated high vertices. The result is a forest $\mathcal F$. In any of its components, all low vertices belong to one group since successive low vertices on a path are at distance at most two. Thus there are at most $K$ low vertices, all paths have length at most $2K$, and the tree-ball property excludes cycles. Each component has at least one high vertex by connectivity. Its high vertices will be called terminals.

In each tree take the minimal subtree spanning its terminals, a single vertex if there is only one terminal. Call this the spanning subtree. Everything outside it forms pendant trees, each attached at one point of the spanning subtree. The union of the high graph and all spanning subtrees stays connected after any one vertex deletion, on its surviving vertices. Indeed each branch of a spanning subtree after deletion contains a surviving terminal. Consequently the cuts of $H$ are precisely the attachment points of nonempty pendant trees and their internal vertices. Each cut lies within $K$ steps of a low leaf. Every leaf has at most $K$ ancestors up to its attachment point, so if $C$ is the set of cuts and $m_1$ the number of leaves,
$$
 |C|\le K m_1.
 \tag{4}
$$
Every ball of radius $5h$ meets at most $K^2$ cuts, and every component of the graph induced by $C$ has at most $K^2$ vertices. For the latter, a larger connected component would already have $K^2+1$ vertices within distance $K^2$ of a member.

### Counting paths after conditioning

For any fixed $j$, with $p$ unchanged let $c_{n-j}$ be the connectivity probability of $G(n-j,p)$. Then
$$
 c_{n-j}/c_n=1+o(1).
 \tag{5}
$$
The upper bound follows by connecting each deleted vertex to the connected remainder, at cost $(1-(1-p)^{n-j})^j=1-o(1)$ in probability. For the lower bound, under connectivity the above properties hold and the closed neighborhood of $U$ has size $o(n)$. By symmetry a fixed list of $j$ vertices misses it with conditional probability $1-o(1)$. Their deletion leaves all low vertices attached to the surviving connected high graph. This event implies connectivity of the induced graph on the other $n-j$ labels, proving the lower bound.

A path of length $k$ is counted with its orientation from a leaf to its root, requiring degree one at the leaf and degree two at the $k-1$ internal vertices, with no condition on the root. Write $M_k$ for the count. For $1\le k\le K$ we have
$$
 \mathbb E(M_k\mid\mathcal C)=(1+o(1))\mu_k,
 \qquad \mu_k=n d^k e^{-kd}.
 \tag{6}
$$
Indeed for a specified ordered list of $k+1$ vertices require the $k$ path edges and absence of all other edges touching the first $k$ vertices. The number of absent edges is $kn-O_K(1)$. Connectivity is then equivalent to connectivity on the other $n-k$ labels. Apply (5) and sum over the lists.

If $\mu_k\to\infty$ this count is $(1+o(1))\mu_k$ with high conditional probability. Two distinct counted paths must have disjoint sets of nonroot vertices, and neither root lies among the nonroot vertices of the other. Otherwise two chains forced from distinct leaves join without any branch or external exit and exhaust a connected graph of at most $2k+1$ vertices, impossible for large $n$. Paths from the same leaf coincide. The roots may agree. Thus an upper bound for the conditional second factorial moment is
$$
 n^{2k+2}p^{2k}(1-p)^{2kn-O_K(1)}c_{n-2k}/c_n
 =(1+o(1))\mu_k^2 .
$$
This proves the claim by the variance bound.

Call a leaf *selected for coverage* if its entire group consists of the $k$ nonroot vertices of a counted path of length $k$ and the root is high. Let $D_k$ be the set of these leaves and $D=\bigcup_{k=1}^K D_k$. Each such leaf belongs to only one $D_k$, and any two of them are at distance greater than $20h$. A counted path not giving a member of $D_k$ has its leaf in a group of size at least $k+1$. Therefore, with high conditional probability,
$$
\begin{aligned}
 |D_k|&\le d^2\mu_k &&(1\le k\le K),\\
 |D_k|&=(1+o(1))\mu_k &&(1-k\rho\ge(1-\rho_1)/(2K)).
\end{aligned}
 \tag{7}
$$
Use Markov's inequality for the first bound and the group count for the negligible losses in the second. This also gives $m_1\sim |D_1|\sim \mu_1$ and $|C|\ge |D_1|$ since their parents are distinct. In particular
$$
 \log(n/|C|)=d+O(\log d).
 \tag{8}
$$

From now on we work deterministically with graphs having these typical properties. All estimates with $o(1)$ in the hypotheses can be imposed with deterministic error bounds tending to zero by the probability estimates just proved.

## 4. Killed walks and escape from a tree

Let $L$ be the combinatorial Laplacian of $H$, $D_H$ the degree matrix, $W=D_H^{-1}A_H$ the transition matrix and $\pi_i=d_i/V$. The walk has a fixed spectral gap in $\ell^2(\pi)$,
$$
 I-W\ge\kappa I\quad\text{on the mean-zero space},\qquad \kappa>0 .
 \tag{9}
$$
For a set of $j\le n/2$ high vertices, at least $\alpha dj/2$ high edges leave it for large $n$. For $j\le m$ use the lower bound on high degrees and the upper bound on spanned edges. For $j>m$ remove at most $Kj$ low incidences from the full boundary.

For any cut take the side with fewer high vertices, say $j$ of them. Let $v$ be its low volume and $b$ its total boundary size. The low vertices on this side induce components of size at most $K$. Each has an edge to the rest of the graph by connectivity, so the number of components is at most $b+Kj$. Internal low edges contribute at most $2K(b+Kj)$ to the volume and all other incidences at most $b+Kj$. Thus $v\le(2K+1)(b+Kj)$. Since $b\ge \alpha dj/2$, the side volume is $O(b)$, so $b$ is at least a fixed positive multiple $\phi$ of the smaller volume. Integrating over level sets of $f^2$ for a nonnegative $f$ supported on volume at most $V/2$, we obtain
$$
 \phi\sum_i d_i f_i^2\le\sum_{ij\in E(H)}|f_i^2-f_j^2|
 \le\left(2\sum_i d_i f_i^2\cdot f^{\mathsf T}L f\right)^{1/2}.
$$
Subtract a weighted median from a vector of mean zero and apply this to the positive and negative parts. Their energies sum to at most the original energy and their squared weighted norms sum to at least the original squared norm. This proves (9) with $\kappa=\phi^2/2$.

### Killed kernels

Give the continuous-time walk total jump rate $V$, and write
$$
 K_A(i,j,t)=\Pr_i(X_t=j,\ \tau_A>t)
$$
with $\tau_A$ the hitting time including time zero. Allow $A$ to consist of any subset of $D$ and up to three more vertices. Write $r_A$ for the smallest eigenvalue of $V(I-W[A^c,A^c])$, and $g_A$ for a nonnegative eigenfunction extended by zero on $A$ and normalized to have $\pi$-mean one. Use $r_\varnothing=0$, $g_\varnothing=\mathbf1$ and singleton subscripts $i$. For positive constants determined by (1), let $\delta_0=\rho_0/4$ and choose $B_0>200/\kappa$,
$$
 s_0=B_0\log n/V,\qquad l_0=\lceil 8B_0\log n\rceil .
$$
We use the estimates
$$
\begin{gathered}
 r_A\le2\sum_{i\in A}d_i,\qquad
 r_A/V+\|g_A-\mathbf1\|_\pi^2=O(n^{-2\delta_0}),\\
 K_A(i,j,t)=e^{-r_A t}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-50})\right)
 \qquad(t\ge s_0),\\
 \max_i g_A(i)\le1+O(n^{-\delta_0}),\qquad
 g_A(i)=\Pr_i(\tau_A>s_0)+O(n^{-\delta_0}).
\end{gathered}
 \tag{10}
$$
The constant test on the complement gives the first bound since $\pi(A)=O(n^{-\rho_0+\tau})$. Taking absolute values cannot increase the energy. Interlacing after conjugation to a symmetric matrix gives second eigenvalue at least $\kappa V$, hence simplicity of the first. The variance bound follows by applying (9) to the extended eigenfunction and absorbing $r_A\|g_A-\mathbf1\|_\pi^2/(\kappa V)$. In the spectral expansion the error inside parentheses is at most $V\exp[-(\kappa V-r_A)t]$. Finally
$$
 g_A(i)=e^{r_A s_0}\mathbb E_i[\mathbf1_{\{\tau_A>s_0\}}g_A(X_{s_0})].
$$
Dropping the indicator and using unrestricted mixing gives the maximum bound. Replacing $g_A$ in the expectation by one costs at most $(1+o(1))\|g_A-\mathbf1\|_\pi$.

### Short excursions

Realize the walk by steps of $M=(I+W)/2$ at Poisson rate $2V$. More than $l_0$ steps by time $s_0$ has probability $O(n^{-100})$. Denote the lazy chain by $Y_l$. For any $S\subseteq D$ and any start at distance at least $h$ from $S$,
$$
 \Pr(\operatorname{dist}(Y_l,S)\le K\text{ for some }l\le l_0)
 \le n^{-\nu+o(1)}.
 \tag{11}
$$
The balls of radius $h$ are disjoint trees and only the first $K$ levels can contain low vertices. Between depths $K$ and $h$, the function $\theta^j$ of depth $j$, with $\theta=(\alpha d-1)^{-1}$, is superharmonic. Indeed for a nonholding step the expected multiplier is at most
$$
 (\alpha d)^{-1}\theta^{-1}+(1-(\alpha d)^{-1})\theta=1 .
$$
At most $l_0$ inward crossings from depth $h$ to $h-1$ occur in total. Each has conditional chance at most $\theta^{h-1-K}$ of reaching depth $K$ before returning to the boundary by stopping the supermartingale. This proves (11).

The same argument from any high start bounds the chance of hitting $D$ by $s_0$ by $O(1/d)$. For the initial ball at $i\in D_k$, the depths $k,\ldots,h-1$ are high. Start at depth at least $k$ and stop at $k-1$ or $h$. This adds at most $\theta$.

By reversibility, for $i\in D$, $z=i$ or a neighbor of $i$, and $y$ at distance at least $3h$ from $i$,
$$
 \Pr_z(\tau_{\{y\}}\le s_0)
 \le O(n^{-100})+(d_y/d_z)\sum_{l=0}^{l_0}M^l(y,z)
 \le n^{-\nu+o(1)} .
 \tag{12}
$$
We used (11) for the target $i$. Applying (11) to all other selected leaves together gives
$$
 \sum_{z\in D\setminus\{i\}}\Pr_z(\tau_{\{i\}}\le s_0)
 \le O(n^{-99})+d_i\sum_{l=0}^{l_0}\Pr_i(Y_l\in D\setminus\{i\})
 \le n^{-\nu+o(1)} .
 \tag{13}
$$

Every high start $z$ outside $A$ satisfies $g_A(z)=1+o(1)$. To handle a single extra mark $y\ne z$ of any degree use $N=D_H^{-1/2}A_H D_H^{-1/2}$. The squared norm of a high row is $O(1/d)$ as there are at most $K$ low neighbors. The conjugate of $M$ is positive semidefinite and has norm at most $1-\kappa/2$ on the orthogonal complement of $\sqrt\pi$. Since $W$ and $M$ commute,
$$
 |(M^l W)(z,y)-\pi_y|\le
 \sqrt{d_y/d_z}\,O(d^{-1/2})(1-\kappa/2)^l .
$$
The expected number of actual moves into $y$ within $l_0$ lazy steps is $\tfrac12\sum_{l<l_0}(M^l W)(z,y)=o(1)$. Use the preceding initial-ball bound for $D$ and then (10).

After deletion of $A$, there is one component containing all surviving high vertices. Every other component consists of at most $K$ low vertices. On the high component $g_A$ is bounded below by a fixed positive constant, and elsewhere it is zero. Indeed a low vertex adjacent to any surviving high vertex has a fixed positive fraction of such neighbors because at most $K$ neighbors are low and at most three high neighbors are deleted. At each surviving vertex the eigenvalue equation
$$
 (1-r_A/V)d_z g_A(z)=\sum_{v\sim z}g_A(v)
 \tag{14}
$$
gives the lower bound there. Any other low vertex in the component reaches such a vertex along at most $K$ edges through vertices of degree at most $K+3$. Apply (14) successively. Simplicity of the first eigenvalue forces zero on the other components. We refer to the high component as the positive component.

## 5. Killing rates and the exceptional labels

If $i\notin A$ with both sets allowed, self-adjointness gives
$$
 (r_{A\cup\{i\}}-r_A)\langle g_A,g_{A\cup\{i\}}\rangle_\pi
 = g_A(i)\sum_{z\sim i}g_{A\cup\{i\}}(z).
 \tag{15}
$$
Apply the full operator $V(I-W)$ to each extended function. Its value at a killed vertex $i$ is $-(V/d_i)\sum_{z\sim i}g(z)$ and $\pi_i$ cancels $V/d_i$ in the pairing. Common killed vertices contribute zero. The inner product is $1+O(n^{-2\delta_0})$ by (10). Thus $r_i=\sum_{z\sim i}g_i(z)$.

Whenever $i$ lies in the positive component after deleting $A$, there is a fixed $\gamma>0$ such that
$$
 r_{A\cup\{i\}}-r_A\ge\gamma d_i .
 \tag{16}
$$
At large degrees at least half the neighbors are high outside $A$. At degrees at most $2(K+3)$ use a neighbor on a simple path from $i$ to the high graph, which still lies in the positive component after removing $i$. These facts and (15) give (16). In particular $\gamma d_i\le r_i\le 2d_i$. A noncut singleton $A=\{y\}$, or a pair $A=\{y,j\}$ where $y$ is noncut and $j\in D$, leaves all survivors in the positive component. In the pair case first delete $y$, then the leaf $j$ whose parent was a cut and so survives.

For any $i\in D$ at distance at least $3h$ from $A$,
$$
 g_A(i)=1+O(n^{-\nu/2}),\qquad
 \sum_{z\sim i}g_{A\cup\{i\}}(z)=r_i+O(n^{-\nu/2}).
 \tag{17}
$$
In fact the errors are at most $n^{-\nu+o(1)}$. Compare survival from the indicated starts with killing only at $i$ in the second assertion and no killing in the first. The hit probability of the other marks is bounded by (11) for members of $D$ and by (12) for the remaining three possible marks. Use (10).

### Selected leaves

For $i\in D_k$ write $b(i)$ for the high root of its path. We will need
$$
 r_i=\frac1k-\frac1{k^2 d_{b(i)}}+O(d^{-2}).
 \tag{18}
$$
Here is a direct verification. Start at $b=b(i)$ and consider hitting $i$ before time $s_0$. For the first $k$ levels the ball at $i$ is a path. The other $d_b-1$ edges at $b$ go to depth $k+1$. Before first reaching depth $h$, the probability of hitting $i$ on the first excursion from $b$ is $1/(k d_b)$ by the linear hitting probability on a path. Any return to $b$ before reaching depth $h$ has probability at most $1/d_b+\theta$ from the first departure, by the radial bound starting at depth $k+1$. Thus all successful excursions before depth $h$ have total hitting probability $1/(k d_b)+O(d^{-2})$. After reaching depth $h$, (11) gives an additional $n^{-\nu+o(1)}$ up to $s_0$. The first-excursion lower bound holds up to $s_0$ with error $o(d^{-2})$, since the number of jumps has mean $B_0\log n$ and the absorption time on a path of at most $K$ edges has a geometric tail in blocks of $K$ steps. Hence $g_i(b)=1-1/(k d_b)+O(d^{-2})$ by (10). Along the path from $i$ to $b$, (14) gives linear interpolation up to $O_K(1/V)$ because $r_i\le2$. For instance the successive slopes differ by $O(1/V)$ and there are $k$ of them. The value at the first neighbor of $i$ is $r_i$, proving (18).

### A gap for every other low label

Let $i\in U\setminus D$ belong to a group of size $k$, and let $A$ consist of at most two marks at distance at least $3h$ from $i$. Then for large $n$
$$
 r_{A\cup\{i\}}-r_A\ge 1/k+\Delta .
 \tag{19}
$$
First $g_A(i)\ge1-o(1)$. On the low component of $i$, no vertex or adjacent high vertex is killed. Apply the minimum principle to (14), which makes $g_A$ superharmonic there, with high boundary values $1+o(1)$.

Take a shortest path from $i$ to a high vertex. Its length $l$ is at most $k$, all prior vertices being low. For $g_{A\cup\{i\}}$ compare with the harmonic function on the low component having value zero at $i$ and value one on all adjacent high vertices. The actual values dominate this function times $1-o(1)$ by superharmonicity. The sum of the comparison values at the neighbors of $i$ is the effective conductance between $i$ and this high boundary, with unit edge weights. Indeed summing the harmonic currents gives this value as the energy of the comparison function, which minimizes the energy with those boundary data by expansion of the quadratic form. Removing edges cannot increase this minimum. The path alone gives $1/l$ by linear interpolation.

If $l<k$ then $1/l\ge1/k+1/K^2$. If $l=k$, the path already uses all $k$ low vertices of the group. There are no chords by the tree property, and any further edge must go from the last low vertex to another high vertex, since an earlier exit would shorten the path. There is such a further edge, as otherwise $i$ belongs to $D_k$. Retaining it gives conductance $1/(k-1+1/2)$ by minimizing along the path with the final two parallel exits. This exceeds $1/k$ by at least $1/(2K^2)$. Equation (15) proves (19).

## 6. Relative probabilities for a specified endpoint

Any maximizer $k_*$ in (2) satisfies $k_*\le K$, $1-k_*\rho\ge(1-\rho_1)/K$, and
$$
 (1-\rho_1)\log n\le T\le K\log n .
$$
Put
$$
 t_-=T-20K\log d,\qquad t_+=T+20K^2\log d,\qquad t_{\max}=10K\log n.
$$
For $S\subseteq D$ put $F_S(t)=\prod_{i\in S}(1-e^{-r_i t})$ and $F=F_D$. By (7) and (18),
$$
\begin{gathered}
 F_{D\setminus E}(t_-)\le e^{-d^{10}}\quad(|E|=O(1)),
 \qquad F(t_+)=1-o(1),\\
 \sum_{i\in D} e^{-r_i t}\le d^{O(1)}\qquad(t\ge t_--1).
\end{gathered}
 \tag{20}
$$
Indeed $r_i=1/k+O(1/d)$ on $D_k$, and $\mu_k e^{-T/k}\le d^k$ with equality for $k=k_*$. The lower bound for $|D_{k_*}|$ gives the first estimate even after bounded omissions. The upper bounds on $|D_k|$ and the finite number of lengths give the others.

### Observed discoveries

In this section $A$ has at most three vertices. Use the transformed chain on its positive component with transition kernel
$$
 K^A(i,j,t)=e^{r_A t}\frac{g_A(j)}{g_A(i)}K_A(i,j,t).
 \tag{21}
$$
The eigenfunction equation makes it stochastic. It is reversible for $\pi^A_j=\pi_jg_A(j)^2/\|g_A\|_\pi^2$, comparable to $\pi_j$ there. The same endpoint factor in (21) applies to any path event, by cancellation at intermediate points. Equation (10) gives $K^A(i,j,t)=(1+O(n^{-49}))\pi^A_j$ for $t\ge s_0$.

If $S\subseteq D$ is at distance at least $3h$ from $A$ and the starting vertex $u$ in the positive component, then for $t_--1\le t\le t_{\max}$,
$$
 \Pr_u^A(S\text{ seen by }t)=(1+o(1))F_S(t).
 \tag{22}
$$
Observe just the times and labels of first visits to $S$. At the start of a gap let $z=u$ initially, and subsequently let $z$ be the last new label. Write $E$ for the still unseen labels in $S$, $A'=A\cup E$. Given this history and no new label for elapsed gap length $b$, the instantaneous rate of discovering $i\in E$ is
$$
 \lambda_i(b)=
 \frac{g_A(i)\sum_{v\sim i}(V/d_v)K_{A'}(z,v,b)}
      {\sum_v K_{A'}(z,v,b)g_A(v)} .
 \tag{23}
$$
Indeed the unnormalized mass at $v$ is $e^{r_A b}K_{A'}(z,v,b)g_A(v)/g_A(z)$, and the jump rate to $i$ is $(V/d_v)g_A(i)/g_A(v)$. The newly forbidden vertices are leaves far from $z$ and $A$. Their deletion preserves the positive component on its remaining vertices, so $g_{A'}(z)$ has a uniform positive lower bound. No location outside the component has positive probability.

For $b\ge s_0$ the spectral estimate (10) gives
$$
 \lambda_i(b)=
 \frac{g_A(i)\sum_{v\sim i}g_{A'}(v)}{\langle g_{A'},g_A\rangle_\pi}
 +O(n^{-40})=r_i+O(n^{-\nu/2}).
 \tag{24}
$$
After cancelling the principal exponential the denominator is bounded away from zero. Use $(V/d_v)\pi_v=1$, (10) and (17) with $A'\setminus\{i\}$, which is far from $i$ by separation.

During the initial $s_0$ of any gap, the probability of a new label is at most $n^{-\nu+o(1)}$ by (11) and the bounded density in (21) at time $s_0$. Gap survival therefore has probability at least $1/2$ there. The integral of $\lambda_i$ over this initial part is at most twice the probability under (21) of hitting $i$ by $s_0$ from $z$. Each gap start occurs at most once. Sum this bound over starts while $i$ is unseen, using (11) for $u$ and (13) for all the other starts together. The total is at most $n^{-\nu+o(1)}$ even on a prescribed discovery history.

The constant-rate comparison incurs an additional $O((|D|+1)s_0)$ on those short parts, since $r_i\le2$ for a selected leaf. This is $O(n^{-\rho_0+\tau}\log n)$. Integrating (24) on all other parts, the cumulative conditional rate of $i$ by any time $t\le t_{\max}$ differs from $r_i t$ by at most $\varepsilon=n^{-\nu/3}$ while $i$ is unseen, up through its discovery instant.

Give each label its own independent exponential threshold of mean one for its cumulative rate. Use (23) until the next threshold crossing, reveal that discovery and repeat. This realizes the observed law since the rates in a gap are deterministic given the history. Joint survival is the exponential of minus the summed integrals. Each next-label density is that survival times its own rate, and the other residual thresholds remain independent exponentials by memorylessness. Thus all thresholds being at most $r_i t-\varepsilon$ suffices for coverage by $t$, and coverage implies all are at most $r_i t+\varepsilon$. The log ratios of the two bounding products to $F_S(t)$ are bounded in absolute value by $O(\varepsilon\sum_{i\in S}e^{-r_i t})=o(1)$ by (20). This proves (22).

### Reversing the last interval

Let $S\subseteq D$ be at distance at least $3h$ from $A$. For $u,v$ in the positive component and $t_-\le t\le t_{\max}$,
$$
 \Pr_u^A(S\text{ seen by }t,\ X_t=v)
 \le(1+o(1))\pi^A_v F_S(t).
 \tag{25}
$$
If $S$ is also at distance at least $3h$ from $u$, the matching lower bound holds.

First prove the upper bound with constant eight on $t_--1+|S|s_0\le t\le t_{\max}$ by induction on $|S|$. These intervals contain the claimed range since $|D|s_0=o(1)$. The empty case follows by mixing. Otherwise discard from $S$ the labels closer than $3h$ to $u$ or $v$, leaving $S'$. At most two factors are dropped and $F_{S'}(t)=(1+o(1))F_S(t)$.

The part where $S'$ was seen by $t-s_0$ contributes at most $(1+o(1))\pi_v^A F_{S'}(t)$ by (22) and mixing. In every other successful trajectory the final interval visits a nonempty subset of $S'$. Reverse that interval with kernel (21), starting at $v$, and let $J'$ be its subset of $S'$ visited and $z$ its endpoint. By reversibility and the Markov property the remaining contribution is bounded above by
$$
 \pi_v^A\mathbb E_v^A\left[
 \mathbf1_{\{J'\ne\varnothing\}}
 \frac{\Pr_u^A(S'\setminus J'\text{ seen by }t-s_0,\ X_{t-s_0}=z)}
 {\pi_z^A}\right].
$$
The reversed segment contributes the ratio $\pi_v^A/\pi_z^A$ when expressed forward. Requiring only the labels outside $J'$ before this interval can count some paths from the first part twice.

When $J'\ne\varnothing$ at least one label is removed. The induction bound applies at $t-s_0$, bounding the fraction by
$$
 8F_{S'\setminus J'}(t-s_0)\le 8\cdot2^{|J'|} F_{S'}(t).
$$
The chance of any new label from $v$ in time $s_0$ is at most $\eta=n^{-\nu+o(1)}$ by (11) and (21). After each new label the same bound applies to all others together by separation, so the strong Markov property gives $\Pr_v^A(|J'|\ge j)\le\eta^j$. The second part divided by $\pi^A_v F_{S'}(t)$ is at most $16\eta/(1-2\eta)$. This closes the induction with constant eight and gives the $1+o(1)$ factor at the same step.

For the lower bound require coverage by $t-s_0$ and mix in the last interval. Equation (22) applies and $F_S(t-s_0)/F_S(t)=1-o(1)$ since $|D|s_0=o(1)$ and the rates for these leaves are bounded.

### Every vertex outside the marks

Write $W_A(u,v,t)$ for $K_A(u,v,t)$ with the additional requirement of visiting every vertex outside $A$ by $t$. For $|A|\le2$, $u,v\notin A$ and $t_-\le t\le t_{\max}$,
$$
 W_A(u,v,t)\le C_1\pi_v e^{-r_A t}F(t).
 \tag{26}
$$
If $A$ is empty, a noncut singleton, or a pair comprising a noncut and a selected leaf, then
$$
 W_A(u,v,t)=(1+o(1))\pi_v e^{-r_A t}F(t)
 \frac{g_A(u)g_A(v)}{\|g_A\|_\pi^2}.
 \tag{27}
$$
For (26) discard the selected leaves close to $A$ and apply (25) and (21). If an endpoint is outside the positive component, full coverage is impossible. In the cases of (27) all survivors are in the positive component. Require first only $S\subseteq D$ consisting of the leaves at distance at least $3h$ from $A,u,v$, and the given endpoint. At most four factors are discarded. Equation (25) with its lower bound and (21) give the main term up to relative $o(1)$.

For each further required vertex $i$, bound the cost of missing it by killing also at $i$ and dropping from $S$ at most one additional nearby leaf. The upper bound in (25) with the new set of marks, followed by (21), gives cost at most $C_2\pi_v e^{-r_{A\cup\{i\}}t}F(t)$. If an endpoint is killed or outside the new positive component this event is impossible since many required leaves remain there. For high $i$ use (16), with total relative cost $O(n e^{-\gamma\alpha d t_-})=o(1)$. For the bounded number of omitted selected leaves and low vertices within $3h$ of $A$, (16) costs $O(e^{-\gamma t_-})=o(1)$. For all remaining low vertices, (19) and the group counts of Section 2 bound the total relative cost by
$$
 O\left(\sum_{k=1}^K n^{1-k\rho+\tau} e^{-(1/k+\Delta)t_-}\right)
 \le n^{\tau-\Delta(1-\rho_1)+o(1)}=o(1)
 \tag{28}
$$
by (2). This proves (27), including when $u=v$.

For $0\le t<t_-$, $W_A(u,v,t)=O(e^{-d^{10}})$. Discard the selected leaves close to $A,u$, extend the transformed walk to $t_-$ for the coverage requirement and use (20), (22) and the bounded conversion in (21) at time $t$. For $t\ge t_{\max}$, (26) follows directly by (10) and $F(t)=1-o(1)$.

## 7. Last jumps and a reversible matrix

For any connected simple graph $X$, let $Z_X=L_XP_X$. For $x\ne y$ we have
$$
 Z_X(x,y)=d_X(x)\Pr_x(y\text{ is the final new vertex and is reached before returning to }x).
 \tag{29}
$$
Condition on the first step. Crediting $x$ as already seen, compared with a fresh walk at that neighbor, adds precisely the event in (29) to finishes at $y$. Multiplying by the initial degree leaves the product of reciprocal degrees at interior visits. Neither endpoint occurs in the interior, so reversing paths proves $Z_X=Z_X^{\mathsf T}$. This symmetry was also recorded by [Brendan McKay](https://mathoverflow.net/questions/519774#comment1357447_519774).

A vertex $y$ can be last exactly when $X-y$ is connected. One must traverse this deletion, and a covering traversal from any other start can be followed by a final step into $y$. Thus the zero columns identify $C$, and the other columns, indexed by $B$, are positive off the diagonal. $Z_X$ vanishes on the rows and columns of cuts. Now write $P=P_H$, $Z=Z_H$ and, for $y\in B$,
$$
 c_y=-Z(y,y)=\sum_{v\sim y}P_{vy}>0,\qquad
 R_y(x)=Z(y,x)/c_y\ (x\ne y),\qquad R_y(y)=0.
$$
On $B$ the matrix $R$ is stochastic with reversible weights $c_y$, by symmetry and the zero row sums of $Z$. Extend rows by zeros on $C$ when useful.

For a nonempty singleton or pair let
$$
 I_A=\int_{t_-}^\infty e^{-r_A t}F(t)\,dt .
$$
Since $F(t_+)=1-o(1)$ we have
$$
 F(t_+)e^{-r_A t_+}/r_A\le I_A\le e^{-r_A t_-}/r_A .
 \tag{30}
$$
In particular $I_A\ge e^{-O(d\log n)}$. Its relative tail above $t_{\max}$ tends to zero since $r_A\ge\gamma$ by (16) for singletons and monotonicity of principal eigenvalues.

For $x\ne y$ the last jump, and also the first step in (29), give
$$
\begin{aligned}
 P_{xy}&=\sum_{v\sim y}\frac V{d_v}\int_0^\infty W_{\{y\}}(x,v,t)\,dt,\\
 Z(x,y)&=\sum_{\substack{u\sim x\\u\ne y}}
 \sum_{\substack{v\sim y\\v\ne x}}\frac V{d_v}
 \int_0^\infty W_{\{x,y\}}(u,v,t)\,dt .
\end{aligned}
 \tag{31}
$$
Indeed the first step of a path in (29) cannot reach $y$ for $n\ge3$, and its probability cancels $d_x$. Each possible final jump from $v$ to $y$ has rate $V/d_v$. Since $(V/d_v)\pi_v=1$, equations (26)–(27) and the tail estimates give for $y\in B$ and $x\ne y$
$$
\begin{gathered}
 P_{xy}=(1+o(1))g_y(x)r_y I_y,\qquad
 c_y=(1+o(1))r_y^2 I_y,\\
 Z(x,y)\le C_3d_xd_y I_{\{x,y\}},\qquad
 Z(x,y)\ge c_3 d_xd_y I_{\{x,y\}}\quad(x\in D).
\end{gathered}
 \tag{32}
$$
Here we used $r_y=\sum_{v\sim y}g_y(v)$ and $\|g_y\|_\pi^2=1+o(1)$. In the lower bound the selected leaf and the noncut $y$ cannot be neighbors, and every survivor has $g_{\{x,y\}}$ bounded below. All early errors are negligible even after multiplication by polynomial factors and division by $e^{-O(d\log n)}$.

By (16), (30) and (32), for some fixed $\xi>0$,
$$
\begin{gathered}
 R_y(x)\le C_4(d_x/d_y)e^{-\gamma d_x t_-}\quad(x\ne y),\qquad
 \max_{x,y}R_y(x)+\max_{y\in B}c_y\le n^{-\xi},\\
 R_y(B\setminus U)=n^{-\omega(1)}\qquad(y\in B).
\end{gathered}
 \tag{33}
$$
Here $n^{-\omega(1)}$ denotes a quantity smaller in absolute value than every fixed inverse power eventually, and we used $t_-\asymp\log n$.

### Row overlap

For any $y\in B$, the part of $I_y$ above $T'=t_++\log d$ is $o(I_y)$ by (30). Take $j\in D_{k_*}$ at distance at least $3h$ from $y$. Equations (15) and (17) give $r_{\{y,j\}}-r_y=r_j+O(n^{-\nu/2})=1/k_*+O(1/d)$. Restrict the pair integral in (32) to $[t_-,T']$. Using (32) also for $c_y$ gives
$$
 R_y(j)\ge c_4 d_y^{-1}e^{-T'/k_*}.
$$
For any two rows at most two of these labels are excluded by distance. Since $|D_{k_*}|e^{-T/k_*}\sim d^{k_*}$ by (7), it follows that
$$
 \zeta:=\min_{x,y\in B}\sum_{j\in B}\min(R_x(j),R_y(j))\ge d^{-O(1)}.
 \tag{34}
$$

## 8. From two inverses to the graph

For any competitor $X$ with the same matrix, let $U_X(i,b)$ be the probability from $i$ of first hitting $B$ at $b$, including time zero. Every walk visiting all noncuts has visited every cut, since distinct components left by a cut each contain a noncut. The last new vertex belongs to $B$ and no member of $B$ has been seen before this first hit. Thus with $Q=P[B,B]$,
$$
 P[V(H),B]=U_X Q.
$$
If $Qf=0$ then $Z[B,B]f=0$, hence $Rf=f$. By (34) the range of a real vector contracts by a factor at most $1-\zeta$ under $R$, since the common mass of two rows cancels in their difference. Thus $f$ is constant and $Q\mathbf1=\mathbf1$ forces it to vanish. We obtain the common first-hit matrix $U_*=P[V(H),B]Q^{-1}$.

### Recover all cut incidences

For $v,c\in C$ form
$$
 T_{vc}^{\rm hit}=\min_{b\in B:\,U_*(c,b)>0}\frac{U_*(v,b)}{U_*(c,b)}.
$$
This is the probability from $v$ of reaching $c$ before $B$. Indeed split at the first hit of $c$ or $B$ for the lower bound. If $v\ne c$, choose a component of $X-c$ not containing $v$. It contains a noncut vertex, as seen from a leaf of a spanning tree rooted at $c$ in that branch. From $c$ follow a path into this component until first reaching $B$. The resulting $b$ cannot be reached from $v$ before $c$, giving equality. At $v=c$ the value is one.

Let $M_X=L_X[C,C]^{-1}$, which exists by positivity of the energy for nonzero vectors supported on $C$. Harmonicity and the boundary values at $c$ and $B$ give $T^{\rm hit}=M_X\operatorname{diag}(M_X(c,c))^{-1}$. Also $L_X[C,C]U_*[C,B]=A_X[C,B]$. Hence negative off-diagonal entries of $(T^{\rm hit})^{-1}$ give cut-cut edges and positive entries of $(T^{\rm hit})^{-1}U_*[C,B]$ give cut-noncut edges. This proves the claimed reconstruction, in particular fixing these edges in every competitor.

Elimination of the cuts yields a Laplacian $K_X$ on $B$ with conductances
$$
 w_X(i,j)=\mathbf1_{\{ij\in E(X)\}}+k_{ij},\qquad
 k_{ij}=\sum_{c\in C:\,c\sim_H i}U_*(c,j)\qquad(i\ne j).
 \tag{35}
$$
This follows directly by computing $L_X U_*$, zero on cut rows and equal to $K_X$ on noncut rows. Equivalently $K_X$ is the symmetric Schur complement of $L_X[C,C]$. The indirect terms are known, symmetric, and bounded by $K^2$ since a vertex has at most $K^2$ cut neighbors. In $H$ the total conductance at $i$ is at most $d_i$. A positive conductance corresponds to a path whose interior consists only of cuts. Such a path can be taken of length at most $K^2+1$ by Section 3, giving $w_H(i,j)\ge (D_0d)^{-K^2}$ whenever positive. Call the graph of these conductances the trace. It is connected by compressing paths. With $\Gamma=\operatorname{diag}(c_i:i\in B)$,
$$
 K_XQ=Q^{\mathsf T}K_X=Z_X[B,B],\qquad
 R-I=\Gamma^{-1}K_H Q .
 \tag{36}
$$

### All inverse rows

Put $m_B=|B|$, $S=Q^{-1}-J/m_B$ with $J$ all ones, and $\bar p=\mathbf1^{\mathsf T}Q/m_B$. For each $x\in B$ let $v$ be the zero-sum row solving $v(I-R)=e_x^{\mathsf T}-\bar p$. Multiplication by $R$ contracts zero-sum rows in $\ell^1$ by at most $1-\zeta$ by writing the two parts as mixtures of rows and applying (34). This proves existence, uniqueness and the expansion
$$
 v=\sum_{l=0}^{L_0}(e_x^{\mathsf T}-\bar p)R^l+\varepsilon_x,
 \quad L_0=\lceil (\log n)^3/\zeta\rceil=d^{O(1)},
 \quad \|\varepsilon_x\|_1\le 2\zeta^{-1}e^{-(\log n)^3}.
$$
Every $c_x/c_j$ is at most $e^{O(d\log n)}$ by (30) and (32). Also $\bar p_j\le C_5c_j$ by (32), so $(\bar p R^l)_j\le C_5c_j$ by stationarity. Reversibility gives
$$
 \frac{c_x}{c_j}|v_j-\mathbf1_{\{j=x\}}|
 \le \sum_{l=1}^{L_0}R^l(j,x)+C_5(L_0+1)c_x+n^{-\omega(1)}
 \le n^{-\xi/2}
$$
by (33), since the rows of every positive power are mixtures of rows of $R$. Equation (36) gives $-S_{x,\cdot}=v\Gamma^{-1}K_H$. The absolute column sums of $K_H$ are at most $2D_0d$. Therefore
$$
 c_x S_{xy}=\mathbf1_{\{xy\in E(H)\}}+k_{xy}+o(1)\qquad(x\ne y\text{ in }B).
 \tag{37}
$$

### Estimating the scale using only the input

Let $p_x=\max_i P_{ix}$ for $x\in B$. The high starts outside $x$ have $g_x=1+o(1)$, and (10) bounds the maximum. Hence by (30)–(32),
$$
 p_x=(1+o(1))r_x I_x,\qquad
 c_x=(1+o(1))r_x p_x,\qquad
 -\log p_x=r_x(T+O(\log d))+o(1).
 \tag{38}
$$
No knowledge of $p$ is required to estimate $T$. Compute
$$
\begin{gathered}
 l=\lfloor\log_2 n\rfloor,\qquad b=\lfloor\log_2(n/|C|)\rfloor,\qquad
 T_2=\max_{1\le k\le l}k(l-kb),\\
 a_x=\min\{n,\lfloor\log_2(1/p_x)\rfloor\},\qquad
 \widehat c_x=a_x p_x/T_2 .
\end{gathered}
 \tag{39}
$$
By (8), $b=d/\log2+O(\log d)$, so the optimizing $k$ stays bounded and $T_2=T/\log2+O(\log d)$. The cap on $a_x$ is inactive by (38), and $r_x T\gtrsim\log n$. Thus $\widehat c_x/c_x=1+o(1)$ uniformly.

**Rule.** Find $C$ from the zero columns and $B$ from the others. Compute $Q^{-1}$, $U_*$, $T^{\rm hit}$ and its inverse, hence the edges incident with $C$ and the terms $k_{xy}$ in (35). Compute $S$ and (39). Within $B$ use the test
$$
 xy\in E(H)\quad\Longleftrightarrow\quad
 \widehat c_x S_{xy}-k_{xy}>1/2\qquad(x<y).
 \tag{40}
$$
On undefined operations, including $C=\varnothing$ or $T_2\le0$, return the complete graph. All integer logarithms can be computed by repeated doubling, with at most $n$ steps per entry in (39). The two inverses, ratio minima, matrix products and comparisons give the stated complexity. Equations (35), (37) and (38)–(39) prove the rule correct since $k_{xy}=O(1)$.

This proves recovery in the random model. A competitor need not satisfy any of our asymptotic estimates. The next two sections prove uniqueness against such competitors.

## 9. Fixing every high row in an arbitrary competitor

Let $G$ be any connected simple graph with $P_G=P$. Its cut incidences are known by Section 8. For a high $x\in B$, let $O$ be its ordinary neighbors in $B$ in $H$, and $N$ its trace neighbors. Let $E$ be the high vertices of $B$ outside $N\cup\{x\}$.

Every high vertex in $B\setminus\{x\}$ has at least $\alpha d-O(1)$ ordinary neighbors in $E$. It loses $O(1)$ low and cut neighbors, possibly $x$, and at most two common neighbors with $x$. Any remaining loss to $N$ is to a neighbor of a cut within distance $K^2$ of $x$ by (35). There are at most $K^2$ such cuts, each giving at most two common neighbors. The set $E$ is nonempty since the excluded sets have size $o(n)$. Thus $E$ has diameter $O(\log n/\log d)$ by Section 3.

Solve $K_Hu=K_G e_x$ on $B$, possible by connectivity of the trace and the zero sum of the right side. The maximum occurs only at $x$. Indeed at any $i\ne x$ we have $(K_Hu)_i=-w_G(i,x)\le0$. A maximum there propagates to every neighbor and hence throughout $B\setminus\{x\}$, because paths in the connected graph $H-x$ compress through cuts. At least one of these inequalities is strict by connectivity of the trace for $G$. Shift and scale to obtain
$$
 u_x=1,\qquad \max_{i\ne x}u_i=0,\qquad K_Hu=b_x K_G e_x,\quad b_x>0.
 \tag{41}
$$
Write $f_i=-u_i\ge0$ for $i\ne x$. By (36), $Z[B,B]u=b_x Z_G[B,B]e_x$. At a maximizer $y\ne x$ with $u_y=0$, the right side is nonnegative. Divide by $c_y$ to get
$$
 \sum_{i\ne x}R_y(i) f_i\le R_y(x)=n^{-\omega(1)}
 \tag{42}
$$
since $x$ is high. A ball of any fixed radius about $x$ has at most $d^{O(1)}$ vertices, so by (33) its row mass is $o(1)$. Some vertex outside the ball of radius $10(K+1)^2$ therefore has $f_i\le n^{-\omega(1)}$.

At $i\ne x$ the exact equation is
$$
 \sum_{j\ne i,x}w_H(i,j) f_j
 =\deg_{K_H}(i) f_i+w_H(i,x)-b_x w_G(i,x),
 \tag{43}
$$
where $\deg_{K_H}$ denotes the sum of the incident conductances. Outside $N\cup\{x\}$ the last two terms together are nonpositive. Thus a small bound propagates from there to any trace neighbor with a loss factor at most $(D_0d)^{K^2+1}$ by (35). From the far vertex just found there is a trace path of length at most $K+1$ to $E$, staying outside $N\cup\{x\}$. Indeed reach any high vertex from a low one by a shortest path in at most $K$ steps, and if necessary move from a high cut to one of its many high noncut neighbors. The distance from $x$ keeps this path outside its trace neighborhood, after compression. Propagate through $E$ and one more step to every high vertex of $B\setminus\{x\}$. The accumulated factor is $d^{O(\log n/\log d)}=n^{O(1)}$. Consequently $f_i\le n^{-\omega(1)}$ throughout these high vertices.

Choose an ordinary high noncut neighbor $v$ of $x$ with no low or cut neighbors. This excludes only $O(1)$ choices since the low vertices and cuts within distance two of $x$ number $O(1)$ and each has at most two common neighbors with $x$. Every trace neighbor of $v$ is high and no indirect conductance touches it. Equation (43) gives $b_x\mathbf1_{\{xv\in E(G)\}}=1+O(n^{-\omega(1)})$, whence
$$
 b_x=1+O(n^{-\omega(1)}).
$$

For every $i\notin O\cup\{x\}$ we have $w_G(i,x)\ge k_{ix}=w_H(i,x)$. Thus the last two terms of (43) have sum at most $n^{-\omega(1)}$, even at an indirect trace neighbor of $x$. We can now propagate the same small bound through all such vertices.

Here are the needed paths. In $H-(O\cup\{x\})$, a component containing any high vertex contains a high noncut vertex, reachable from a high cut in one step by the common-neighbor bound with $x$. A component consisting only of lows would have size at most $K$. It cannot touch two distinct deleted vertices, as those vertices are joined through $x$ or by one edge, giving a cycle of length at most $K+3$ through a low vertex. Its sole exit would then be a cut, although every deleted vertex is noncut. Hence all remaining low vertices have a path of length at most $K+1$ to a remaining high noncut. Compressing and propagating backwards proves the bound there. Finally any low $i\in O$ has a trace neighbor different from $x$ by connectivity of the trace after deleting $x$. That neighbor cannot lie in $O$, since otherwise a trace path of length at most $K^2+1$ through cuts, together with the two ordinary edges to $x$, gives a short cycle through $i$. Propagate one further step to $i$.

Now $f_i\le n^{-\omega(1)}$ for all $i\ne x$. Equation (43) gives $w_H(i,x)=w_G(i,x)+O(n^{-\omega(1)})$. Their difference is an integer by (35), so every high row agrees.

## 10. Integer potentials on the low forest

Write $A=L_G-L$. This symmetric matrix has zero sums and is supported on pairs of low noncut vertices, including their diagonal entries. The matrix $AP=Z_G-Z$ is symmetric, so it has zero columns at every high vertex. We first show that for any bounded integer-valued function $f$ supported on a single tree of $\mathcal F$ and harmonic in $H$ at all low vertices,
$$
 Af=0 .
 \tag{44}
$$
Here and below the bound for $f$ is a fixed constant, and the assertion holds uniformly for such $f$.

### From high columns to exact equalities

Use the symmetric Green matrix
$$
 T^0_{ij}=\frac1{2d_j}\sum_{l\ge0}(M^l(i,j)-\pi_j).
$$
Symmetry follows by detailed balance, and telescoping using $L=2D_H(I-M)$ gives $T^0L=I-\mathbf1\pi^{\mathsf T}$, $LT^0=I-\pi\mathbf1^{\mathsf T}$. By (9) and laziness the centered term after division by $d_j$ is bounded in absolute value by $(1-\kappa/2)^l/\sqrt{d_i d_j}$. Write $d^{-\omega(1)}$ for an error smaller than $d^{-a}$ for every fixed $a$. Then
$$
\begin{gathered}
 \max_{i,j}|T^0_{ij}|=O(1),\qquad
 |T^0_{ij}|\le d^{-\omega(1)}\quad(\operatorname{dist}(i,j)\ge h),\\
 T^0_{ij}\ge c_6 d^{-(K+2)}
 \quad(\operatorname{dist}(i,j)\le K+1).
\end{gathered}
 \tag{45}
$$
For distant vertices the first $h$ terms contribute only the subtractions $O(h/V)$ and the remaining sum is $O((1-\kappa/2)^h)=d^{-\omega(1)}$. For nearby vertices keep one path in the term of length equal to their distance up through $l_0$, with probability at least $(2D_0d)^{-(K+1)}$. The subtractions cost $O(l_0/V)$ and the tail is $O(n^{-50})$.

For any high $y\in B$ define the column
$$
 q_i(y)=\frac{\sum_j\pi_jP_{jy}-P_{iy}}{c_y}
 =T^0_{iy}-\sum_z R_y(z)T^0_{iz}
 =T^0_{iy}+d^{-\omega(1)} .
 \tag{46}
$$
Apply $T^0$ to $LP_{\cdot y}=c_y(R_y^{\mathsf T}-e_y)$ for the identity. The approximation uses (33) for the high mass and for each of the at most $K$ nearby low vertices, then (45) for all other low vertices. The vectors $q(y)$ are killed by $A$.

We need a size bound on a row of $A$ even though the competitor is arbitrary. Fix a low noncut $i$, and choose a high noncut $y$ at distance at most $K+1$ as in Section 9. Since the high and cut incidences agree, $Aq(y)=0$ gives
$$
 \sum_{j\in U:\,j\sim_G i}(q_i(y)-q_j(y))
 =\sum_{j\in U:\,j\sim_H i}(q_i(y)-q_j(y)).
$$
The right side is bounded because $i$ has at most $K$ low neighbors in $H$. At most $K$ terms on the left have $j$ within distance $h$ of $y$, each bounded. Every remaining term is at least $c_6 d^{-(K+2)}/2$ by (45)–(46). Therefore each row of $A$ has absolute sum at most $d^{O(1)}$.

Let $a$ be the transpose of such a row, and $v=T^0a$. Since $\mathbf1^{\mathsf T}a=0$ we have $Lv=a$, and (46) and the row bound imply $|v_y|\le d^{-\omega(1)}$ at every high noncut. This holds also at each high cut $c$. Indeed choose a high noncut neighbor $y$ of $c$ having no other cut or low neighbor. There are many choices by the common-neighbor bound as in Section 9. At $y$ we have $Lv(y)=0$, so the small values at $y$ and all neighbors except $c$ force $|v_c|\le d^{-\omega(1)}$.

For the function $f$ in (44), $Lf$ is supported on high vertices and has absolute sum $d^{O(1)}$, since the supporting tree has at most $K$ low and $KD_0d$ high vertices. Thus
$$
 a^{\mathsf T}f=v^{\mathsf T}Lf=d^{-\omega(1)} .
$$
The left side is an integer. It vanishes for large $n$, proving (44).

### What the potentials force

The indicator of any tree of $\mathcal F$ satisfies (44). Hence no new low edge can join different trees, by applying the equation at an endpoint in one tree. In a fixed tree let $S$ be its spanning subtree and let $p(z)$ be the nearest point of $S$ to $z$, unique in a tree. For any two distinct terminals $a,b$, put $f(z)$ equal to the distance along their path from $a$ to the nearest point of the path to $z$, and put $f=0$ off the tree. This is integer-valued, bounded by $2K$, and harmonic at every low vertex. At an internal low vertex of the path its two changes of size one cancel, while on branches it is constant up to the attachment point.

For each $1\le j\le\operatorname{dist}_{\mathcal F}(a,b)$ sum (44) over the vertices with $f\ge j$. The identical high-high edge terms in the two Laplacians cancel. Among edges having a low endpoint, the total current in $H$ across this cut, with voltage $f$, is exactly one. There is just the one corresponding path edge. Thus in $G$ the same sum is one, and every crossing edge with a low endpoint contributes a positive integer. There is exactly one, with voltage drop one.

Any two distinct points of $S$ lie on a path between two terminals, since every edge of $S$ separates terminals on its two sides. For an edge of $G$ with a low endpoint in the tree, apply the preceding conclusion to a path containing the two projections of its ends whenever these projections differ. They must then be adjacent in $S$. For every original edge $uv$ of $S$, a terminal path through it requires an edge in $G$ whose projections are exactly $u,v$. Indeed projections on opposite sides of that level of the path, at distance one in $S$, can only be those two points.

If $u,v$ are low noncuts in $S$, neither has an attached pendant tree, so their projection classes are singletons. Thus $uv$ itself must remain. All other edges of $S$ are already fixed by the cut and high rows. Edges in the attached trees are incident to cuts. Consequently no ordinary edge of $H$ has been lost, and every extra edge must have both ends in a single projection class, since any further edge between classes would give current greater than one on a terminal path. The same conclusion about projection classes holds for a tree with just one terminal, where there is only one class. In a nonsingleton projection class the attachment point and internal vertices are cuts, leaving only the leaves available for new edges.

### Distinct parents

Let $F_+$ be the added graph, including isolated vertices, so $A=L_{F_+}$. For any union $E$ of its components, $A\mathbf1_E=0$ and symmetry of $AP$ gives $AP\mathbf1_E=0$. Thus
$$
 p_z(E)=\sum_{y\in E}P_{zy}
$$
is constant on each component of $F_+$ by the Laplacian energy.

Suppose an added edge joins leaves $a,b$ with different parents. They belong to the same projection class. Choose $a$ so its parent $c$ lies off the spanning subtree, possible since the class has only one attachment point. In $H-c$ each component is joined to $c$ by a single edge. This holds also for the component toward the high graph since $c$ is in a pendant tree. Since $c$ is still a cut in $G$, choose a component $E$ of $G-c$ disjoint from $a,b$. This is a union both of components of $F_+$ and of components of $H-c$. In $H-c$ denote the component containing $b$ by $D'$ and the union of all remaining components outside $E,D',\{a\}$ by $R'$.

Use independent rate-one Poisson clocks on the outgoing edges at $c$ in $H$. Each ring triggers an independent excursion along its edge until returning to $c$, freezing the clocks meanwhile. This realizes the jump chain because each next edge is uniform. In this artificial clock time let $F_E,F_{D'},F_{R'}$ be the respective distribution functions of times to cover those sets from $c$, using one for an empty set. They come from independent clocks and excursions. Let $F_{D'}^b$ include an additional initial walk from $b$ to $c$. Then
$$
 p_a(E)=\int_0^\infty F_{R'}(t)F_{D'}(t)\,dF_E(t),\qquad
 p_b(E)=\int_0^\infty F_{R'}(t)(1-e^{-t})F_{D'}^b(t)\,dF_E(t).
$$
The completion time of $E$ is positive and finite with continuous law. There are no simultaneous rings.

For $t>0$ write $N\sim\mathrm{Poisson}(t)$. In $D'$ let $q_j$ be the probability that $j$ excursions along its single edge cover $D'$. These probabilities increase weakly to one and $q_1<1$ since the first neighbor can return immediately without visiting $b$. The initial walk from $b$ must hit that neighbor before $c$, so its suffix supplies a full independent excursion. Hence $F_{D'}^b(t)\ge\mathbb E q_{1+N}$. The law of $1+N$ strictly stochastically dominates $N$ conditioned positive, since their mass ratio at $j\ge1$ is $j(1-e^{-t})/t$, strictly increasing from below one to above one. Consequently
$$
 F_{D'}(t)=(1-e^{-t})\mathbb E(q_N\mid N>0)
 <(1-e^{-t})F_{D'}^b(t).
$$
As $F_{R'}(t)>0$ for $t>0$, this yields $p_b(E)>p_a(E)$, a contradiction.

### Siblings

Only additions between leaves with a common parent remain. There are many leaves in $D_1$ with no sibling. Choose one, $z$. Couple the walk in $G$ to that in $H$ by expanding each visit to a leaf into an excursion among its siblings up to the first return to the parent. Each such expansion returns almost surely, and collapsing all the expansions gives the original walk because only the leaf transitions changed.

If $z$ is last in $H$, it is last in $G$, since it cannot be visited during any other leaf expansion. If a sibling edge $ab$ has been added, start at their parent and cover $H-\{a,z\}$, then visit $z$ before $a$. Such a walk has positive probability since deleting two leaves preserves connectivity. At the earlier visit to $b$, the expanded walk can visit $a$ and return to the parent, while all other preceding expansions return immediately. This gives strictly more probability of finishing at $z$ in $G$, contradicting equality of $P$. This proves uniqueness and completes Theorem 1. $\square$

## 11. A limit law for the last discoveries

The proof also gives a cover law under the rare conditioning and a formula distinguishing the individual leaves that are likely to finish. Let $\mathcal T$ be the number of jumps to visit all vertices and let
$$
 \Psi(t)=\sum_{k=1}^K\mu_k\exp\left(-t/k+t/(k^2d)\right),
 \qquad \mu_k=nd^k e^{-kd}.
 \tag{47}
$$

**Theorem 2.** Under (1), with probability tending to one over the connected random graph,
$$
 \sup_{x\in V(H),\,t\ge0}\left|\Pr_x(\mathcal T/V\le t)-e^{-\Psi(t)}\right|=o(1).
 \tag{48}
$$
Uniformly over the starting vertex, the last vertex is in $D$ with probability $1-o(1)$.

In particular let $d=\rho\log n$ with $0<\rho<1$ fixed. Take $k$ to be the **largest** positive integer maximizing $k(1-k\rho)$ and set
$$
 B_k=\frac{k\log\mu_k}{1-1/(kd)} .
 \tag{49}
$$
Then $(\mathcal T/V-B_k)/k$ tends in law to the standard Gumbel distribution, uniformly over starts, and the final vertex is in $D_k$ with probability $1-o(1)$. For every $i\in D_k$ and $x\ne i$,
$$
 P_{xi}=(1+o(1))\,
 \frac{\min\{1,\operatorname{dist}(x,i)/k\}}{\mu_k}
 \exp\left[\frac T{k^2}\left(\frac1{d_{b(i)}}-\frac1d\right)\right]
 \tag{50}
$$
uniformly. The correction involves the actual degree at the high root, which need not be close to the mean for every path.

*Proof.* We first show that in each $D_j$ with $1-j\rho\ge(1-\rho_1)/(2K)$, all but $o(\mu_j)$ roots counted with their paths satisfy $|d_b/d-1|\le 2d^{-1/4}$. Conditional on a prescribed counted path and connectivity, the remaining $n-j$ vertices have exactly the connected independent-edge law with the same $p$. For a fixed root in this graph write $D'$ for its degree and $q'=(1-p)^{n-j-1}$. The lower tail for $D'$ is bounded by the ordinary binomial lower tail by positive association. For the upper tail expand $(1+z)^{D'}$ for $z\ge0$ and apply (3) to the corresponding stars, giving
$$
 \mathbb E[(1+z)^{D'}\mid\mathcal C_{n-j}]
 \le(1-2q')^{-1}(1+pz/(1-2q'))^{n-j-1}.
$$
Taking $z=d^{-1/4}/2$ gives upper tail $o(1)$ at $D'\ge d+d^{3/4}$ by exponential Markov and $\log(1+z)\ge z-z^2/2$. Adding the path edge changes the degree by one. Multiply the resulting failure probability by the expectation in (6) and use Markov's inequality. This proves the assertion.

Uniformly for $t_-\le t\le t_+$, the terms of (47) with $1-j\rho<(1-\rho_1)/(2K)$ are $n^{-(1-\rho_1)/(2K)+o(1)}$ or smaller. Their actual contributions to $\sum_{i\in D}e^{-r_i t}$ are also $o(1)$ by (7) and (18). In the other groups the root bound just proved and (18) give
$$
 \sum_{i\in D}e^{-r_i t}=(1+o(1))\Psi(t)+o(1).
$$
The atypical roots cost only a bounded factor individually since $d_b\ge\alpha d$ and $t=O(d)$. Each summand is at most $n^{-\xi_1}$ for some fixed $\xi_1>0$ and their sum is polynomial in $d$ by (20). Hence
$$
 \log F(t)=-(1+o(1))\Psi(t)+o(1)
 \tag{51}
$$
uniformly on that interval.

Taking $A=\varnothing$ in (27) and summing over endpoints gives the cover law in continuous time with multiplicative error $1+o(1)$ relative to $F$. Equation (51) replaces this by $e^{-\Psi(t)}$ in absolute error $o(1)$, even when $\Psi$ grows. Monotonicity extends the result outside the interval since both ends are saturated by (20) and (47). The jumps have independent Poisson count of mean $Vt$. On the displayed interval, comparing times $t\pm n^{-1/4}$ puts their counts on the corresponding sides of $Vt$ with probability $1-o(1)$ by the variance bound. The derivative of $e^{-\Psi(t)}$ is at most $\Psi(t)e^{-\Psi(t)}\le1$. This proves (48) after the same monotonicity extension. Moreover, by summing (10) for singletons and using (16), (19) with empty $A$ and (28), the probability of any vertex outside $D$ being unseen by $t_-$ is $o(1)$. Yet the probability of full coverage by then is $o(1)$. This proves the statement about $D$, since the jump order is unchanged.

For fixed $\rho$, equation (49) gives
$$
 B_k=T+k^2\log d+(1-k\rho)/\rho+o(1).
$$
In (47) at $t=B_k+ku$ for fixed real $u$, the term for $k$ tends to $e^{-u}$. A length $j$ with strictly smaller leading scale contributes $n^{-\Omega(1)}$. Any other maximizing length is smaller than $k$, so its corresponding center lies below $B_k$ by $(k^2-j^2)\log d+O(1)\to\infty$. This yields the Gumbel limit, including at ties.

For $i\in D_k$, change variable $t=B_k+ku$ in $r_i I_i$. The resulting integral after division by $e^{-r_i B_k}$ tends to
$$
 \int_{-\infty}^{\infty}e^{-u} e^{-e^{-u}}\,du=1.
$$
Indeed $kr_i=1+o(1)$ uniformly. On the positive half-line the integrand is bounded by $2e^{-u/2}$. For negative $u$ above the lower integration limit, (51) gives $F(B_k+ku)\le 2\exp(-e^{|u|/2}/2)$ for large $n$, by keeping the $k$ term. This dominates the growing exponential factor after multiplication by $2e^{2|u|}$ and gives an integrable bound. Equations (18) and (49) now give
$$
 e^{-r_i B_k}=(1+o(1))\mu_k^{-1}
 \exp\left[\frac T{k^2}\left(\frac1{d_{b(i)}}-\frac1d\right)\right].
$$
The eigenfunction $g_i(x)$ is $1+o(1)$ outside the path by the high estimate and minimum principle on all other low components. Along the path it is given by linear interpolation up to $o(1)$ as in (18). Thus (32) proves (50). Summing (50) gives $1-o(1)$ uniformly, since only one path can contain the starting point as a nonroot member and all but $o(\mu_k)$ roots are typical. $\square$

## 12. Combining the ranges

To prove the corollary, one may decrease $\rho_0$ to be below $1/2$. Use Theorem 1 up to $np\le(19/20)\log n$, where $p^{\binom n2}=o(1)$. For $np\ge(3/4)\log n$ use [the earlier conditional theorem](conditional-recovery.md). These ranges overlap.

For a single rule, when $|C|^8\ge n$ use Section 8 here and otherwise use [the earlier one-inverse rule](conditional-recovery.md#1-rule-and-scope). Below $(3/4)\log n$, (8) puts the input in the first branch with high probability. In the overlap both methods succeed with high probability. Above $(19/20)\log n$ the number of cuts is less than $n^{1/8}$ with high conditional probability. Indeed along any subsequence where $(np-\log n)_+=o(\log n)$ this follows from Sections 2–3 of the earlier note, where $|C|\le |U|\le e^{(\log n-np)_+} n^\tau$ with $\tau<1/100$. Along a subsequence bounded above the threshold by a fixed factor there are no cuts with high probability by Section 10 there. Extracting a subsequence on which $np/\log n$ has a limit in $[19/20,\infty]$ covers all cases. This proves the corollary. $\square$

## 13. Exact finite checks

The [reconstruction code](reconstruct_forest.py) takes a JSON square array, with rational entries given as integers or strings. Its smaller-cut branch imports [the earlier rule](reconstruct_conditioned.py). The [checker](verify_forest_recovery.py) imports the [earlier exact walk routines](verify_conditional_recovery.py). With these files together, run `python3 -ESB verify_forest_recovery.py` to reproduce the [transcript](forest-recovery.txt) using the Python standard library.

The checks of (3) use the exact probability that a fixed label belongs to the component larger than half the graph. They enumerate every disjoint pair of forced and forbidden edge sets on three through five labels at $p=1/5,1/2$. The first two factorial moments of the path counts are also compared with direct enumeration through six vertices.

For all 1,441 labelled trees of orders two through six, every nonempty independent terminal set is tested. The 29,652 resulting trees with terminals give 117,076 exact conductances for the comparison in (19). The checker tests 318,258 choices of changes on low noncut pairs against the integer potentials of Section 10. Exactly the additions between pendant leaves in the same projection class survive those tests. Further checks cover radial escape, the conditional rates and endpoint reversals, the cut incidences and the final strict leaf comparisons.

The combined rule succeeds on 4 of 4, 17 of 38 and 376 of 728 connected labelled graphs on three, four and five vertices respectively. The branch from Section 8 succeeds on all 252 inputs where it is used at these orders. It already fails on $K_4$ with one new leaf at each of three distinct vertices, while succeeding on the corresponding $K_5$ example. The conclusions of the theorems are asymptotic. None of the proofs rely on a numerical test.
