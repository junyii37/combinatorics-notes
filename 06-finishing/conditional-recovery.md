# Last discoveries below the connectivity threshold

**Research draft for independent review.** For a finite connected simple graph $H$ on $n\ge3$ labelled vertices, let $P_H(x,y)$ be the probability that a simple random walk from $x$ discovers $y$ last, counting $x$ as visited at time zero. Say $H$ is *determined* if every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$.

**Theorem 1.** Fix $\sigma>0$. Let $H$ have the law of $G(n,p)$ **conditioned on connectivity**, where
$$
 np\ge(1/2+\sigma)\log n .
 \tag{1}
$$
Then
$$
 \Pr(H\text{ is determined})=1-p^{\binom n2}+o(1).
 \tag{2}
$$
In particular, for any fixed $1/2<c<1$, the conditional probability tends to one at $p=c(\log n)/n$.

**Theorem 2.** For the same conditional law, the rule below returns $H$ with probability tending to one. It uses one inverse, $O(n^3)$ further arithmetic operations and comparisons, and no input of $p$ or $\sigma$.

[Philip Weiss](https://mathoverflow.net/questions/519774/does-the-lov%C3%A1sz-winkler-random-walk-finishing-matrix-distinguish-graphs) asks whether the finishing matrix distinguishes nonisomorphic graphs beyond the complete-graph and cycle exception. [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) characterized the uniform matrix. For $n\ge4$, the complete graph is therefore an exception to determination. The rule chooses the complete graph on that input. Simultaneous permutation of the rows and columns corresponds to relabelling, so the uniqueness result also holds up to isomorphism.

## 1. Rule and scope

Let $P$ denote the supplied exact matrix. Let $C$ index its zero columns and $B$ the other columns. Set
$$
 Q=P[B,B],\qquad S=Q^{-1}-J/|B|,
 \tag{3}
$$
where $J$ is the all-ones matrix of the required size. For each $x\in B$ and $y\in B\setminus\{x\}$ let
$$
 D_x(y)=\mathbf1\left\{ S_{xy}>\tfrac12\max_{j\in B\setminus\{x\}} S_{xj}\right\}.
 \tag{4}
$$

1. If $C$ is empty, try $D$ as an adjacency matrix, setting the diagonal to zero. Accept if it is symmetric, its graph is connected and its combinatorial Laplacian $\widehat L$ has $\widehat L P$ symmetric with nonnegative off-diagonal entries. In that case return this graph.
2. Otherwise, including a failed first attempt, use no edges within $C$. For $c\in C$ take the support of $P[c,B]Q^{-1}$ as its neighbor set.
3. In this second attempt, select $x\in B$ when $\max_i P_{ix}\le1/n$. For a pair within $B$ with a selected endpoint $x$, use $D_x(y)$, breaking ties between selected endpoints by the smaller label. Include no edge between two unselected vertices in $B$.

For definiteness a failed inversion returns the complete graph. On the uniform off-diagonal input $(J-I)/(n-1)$ the inverse is $J-(n-1)I$ and the first attempt returns the complete graph. We measure complexity given the probabilities, with no bound on the cost of computing them. The conclusions are asymptotic and do not supply a numerical cutoff.

The proof develops the separated-set method of [the connectivity-window argument](window-recovery.md). Our main range is
$$
 d=np,\qquad (1/2+\sigma)\log n\le d,\qquad
 (d-\log n)_+=o(\log n).
 \tag{5}
$$
We write $(u)_+=\max(u,0)$. We can decrease $\sigma$ to assume $0<\sigma<1/2$. In Sections 2–9 we prove both conclusions in (5), including the comparison with arbitrary competitors. Section 10 uses the earlier results for $np$ bounded above the threshold by a fixed factor.

Two features matter below the threshold. Connectivity itself can be exponentially unlikely in a power of $n$, and there can be polynomially many leaves. We estimate probabilities of local configurations under the conditioning. For the walk, disjoint tree neighborhoods bound the chance of hitting any one of many exceptional vertices. Reversal bounds the total error across all possible previous discoveries without multiplying that error by the number of leaves.

All bounds in the graph and walk arguments are uniform in the indicated vertices and sets. The notation $n^{-\omega(1)}$ means a quantity whose absolute value is smaller than every fixed inverse power of $n$ eventually. Constants may depend on $\sigma$.

## 2. Transfer under rare conditioning

Work first with the ordinary independent-edge law. Write $\mathcal C$ for connectivity, $\mathcal I$ for absence of isolates, and put
$$
 s=(\log n-d)_+,\qquad a=(d-\log n)_+,\qquad
 q=(1-p)^{n-1}=(1+o(1))e^{-d}.
$$
We use positive association of increasing events under independent Bernoulli trials. For completeness, for two increasing functions condition on the last bit. The conditional covariance is nonnegative by induction, and the conditional means have nonnegative covariance because both increase in that bit. Reversing one monotonicity reverses the covariance inequality.

For an edge set $E$ with endpoint set $T$ let $\mathcal E$ be the event that all its edges are present. For any event $\mathcal D$ decreasing in the other edges after fixing these edges present,
$$
 \Pr(\mathcal E\cap\mathcal D\mid\mathcal I)
 \le p^{|E|}(1-q)^{-|T|}\Pr(\mathcal D\mid\mathcal E).
 \tag{6}
$$
Indeed $\mathcal I$ given $\mathcal E$ only asks for all vertices outside $T$ to be nonisolated, an event independent of the prescribed edges. Its probability times $(1-q)^{|T|}$ is at most $\Pr(\mathcal I)$ by positive association. After fixing the prescribed edges, conditioning further on $\mathcal I$ can only decrease the probability of $\mathcal D$.

We claim
$$
 \Pr(\mathcal C\mid\mathcal I)=1-o(1),\qquad
 \Pr(\mathcal C)\ge\exp(-3e^s).
 \tag{7}
$$
If the graph without isolates is disconnected, it has a component of order $2\le k\le n/2$. Require a prescribed tree within that set and no outgoing edge. By (6) and the tree count, the exceptional conditional probability is at most
$$
 \sum_{k=2}^{\lfloor n/2\rfloor}
  \binom nk k^{k-2}p^{k-1} e^{-pk(n-k)+2kq}.
$$
The terms for $k=2,3$ are $O(nd e^{-2d}+nd^2 e^{-3d})$. The sum from four onwards is at most $(n/d)\sum_{k\ge4}(e^{1+2q}d e^{-d/2})^k=O(nd^3 e^{-2d})$. Both estimates tend to zero by (5). Also $\Pr(\mathcal I)\ge(1-q)^n$ by positive association. This proves (7).

In particular the right side of (6), multiplied by $1+o(1)$ independent of $E,\mathcal D$, bounds the same probability conditional on $\mathcal C$. For a decreasing event alone its unconditional probability already suffices by positive association with connectivity.

### Degree counts

Write $m_j$ for the number of vertices of degree $j$ and $\mu_j$ for its unconditioned expectation. We will use
$$
 \Pr(m_j<\mu_j/2)\le \exp(-\mu_j/16).
 \tag{8}
$$
This is a special case of the [read-$k$ bound of Gavinsky, Lovett, Saks and Srinivasan](https://arxiv.org/abs/1205.1478). To see it directly, write $Y_i=\mathbf1_{\{d_i=j\}}$. For nonnegative functions $f_i$ of the incident edge bits we have $\mathbb E\prod_i f_i\le\prod_i(\mathbb E f_i^2)^{1/2}$. Integrate one bit at a time, applying Cauchy–Schwarz to the two factors using that bit. Their replacements are the square roots of the corresponding conditional second moments, so the same procedure applies to the remaining bits. Use $f_i=e^{-Y_i/2}$. Exponential Markov gives a bound $\exp(\mu_j/4-(1-e^{-1})\mu_j/2)$, implying (8).

Introduce two times $t_0,t_1$ and an integer $k_*$ as follows.
$$
\begin{array}{c|c|c|c}
 &t_0&t_1&k_*\\ \hline
 d\le\log n & \max\{(\log d)/4,\ s-12\log d\}& s+3\log d &1\\
 d>\log n & \frac12\log(d/(8b))&8t_0&\lceil4b\rceil
\end{array}
 \qquad b=a+(\log d)^2 .
 \tag{9}
$$
For large $n$ we have $t_0\to\infty$, $t_0\le t_1\le61t_0$, $t_1=O(\log n)$ and $k_*=o(d)$.

With probability tending to one conditional on $\mathcal C$ we have the following lower bounds.

* For $d\le\log n$, $m_1\ge e^s d/3$ and $m_{20}\ge e^s d^{20}/(3\cdot20!)$.
* For $d>\log n$, $m_{k_*} e^{-2k_* t_0}\ge d^{10}$.

In the first case $\mu_j\sim e^s d^j/j!$ for each fixed positive $j$, so the failure bounds (8) remain negligible after division by (7). In the second, for $j=\lceil4b\rceil$ the binomial mass and Stirling's formula give
$$
 \log(\mu_j e^{-2j t_0})
 =-a+j(1+\log(8b/j))+O(\log j)\ge3b
$$
eventually. The error in replacing the falling factorial by the corresponding power, on a log scale, is $O(j^2/n)=o(1)$, and $np^2+jp=o(1)$. Again use (8) and (7).

We will also use a typical upper bound. Define $w=s+2\log d$ if $d\le\log n$, and $w=4t_0$ otherwise. Then, with probability tending to one conditional on connectivity,
$$
 \sum_i e^{-w d_i}=o(1).
 \tag{10}
$$
For the proof use the decreasing function with $d_i$ replaced by $\max(1,d_i)$, equal to the desired one on connected graphs. Its summed conditional expectation is at most the unconditioned value
$$
 nq\left[e^{-w}+\left(1+\frac{p e^{-w}}{1-p}\right)^{n-1}-1\right].
$$
For $d\le\log n$ this is $O(1/d)$. For $d>\log n$, $nq=(1+o(1))e^{-a}$ and $d e^{-w}=64b^2/d$. If $a\le(\log d)^2$ this last term tends to zero. Otherwise it is $o(a)$ with $a\to\infty$. In either case the expectation tends to zero, proving (10).

## 3. Local structure and expansion

Set
$$
 \nu=\sigma/100,\qquad \tau=\nu/100,\qquad
 h=\left\lfloor\frac{\nu\log n}{\log d}\right\rfloor,\qquad
 m=\lceil n/d^{3/4}\rceil.
$$
Choose a fixed $0<\alpha<1/10$ so small that $\alpha(1-\log\alpha)<\tau/4$. Let $U=\{i:d_i<\alpha d\}$ be the low vertices. The others are high.

With probability tending to one under $\mathcal C$, all the following hold in addition to the conclusions of Section 2.

1. The maximum degree is at most $5d$, the volume $V=\sum_i d_i$ is of order $nd$, and $|U|\le e^s n^\tau$.
2. Distinct low vertices have distance greater than $20h$. Every induced ball of radius $h$ centered at a low vertex is a tree. Any two vertices have at most two common neighbors.
3. A set of $k\le m$ vertices spans at most $\sqrt d\, k$ edges. A set of $m\le k\le n/2$ vertices has at least $dk/4$ edges leaving it. Any two disjoint sets of size $m$ have an edge between them.

For the degree maximum count stars of size $\lceil5d\rceil$ with (6) and (7). The bound is at most $(1+o(1))n(e/5)^{5d}=o(1)$. For $X$ binomial on $n-O(1)$ trials of parameter $p$, the lower tail gives
$$
 \Pr(X\le\alpha d)\le\exp[-d(1-\alpha+\alpha\log\alpha)+o(1)]
 \le n^{-1+\tau/2} e^s.
$$
This decreasing event and Markov's inequality give the low count. The volume estimate follows since all but $o(n)$ vertices are high.

For a prescribed simple path of length $l\le20h$, count endpoint degrees ignoring the prescribed edges and the edge between the endpoints. The remaining trials for the two ends are independent. By (6)–(7), the expected number of such paths with low ends under $\mathcal C$ is at most
$$
 (1+o(1))\sum_{l=1}^{20h}
 n d^l(n^{-1+\tau/2}e^s)^2
 \le n^{-2\sigma+20\nu+\tau+o(1)}=o(1).
$$
A cycle in a low-centered ball gives a path from its center to a simple cycle with total length at most $3h+1$. Use a breadth-first tree and an additional edge. The path may have length zero and otherwise meets the cycle only at its end. For total length $l$ there are $l$ prescribed edges on $l$ vertices, and the degree test at the center uses $n-O(1)$ other edges. Thus the expected number of these witnesses is at most $O(h^2)d^{3h+1} n^{-1+\tau/2}e^s=o(1)$. The expected count of pairs with three distinct common neighbors, including the choices of those neighbors, is $O(n^5p^6)=o(1)$. All prescribed configurations here have $O(\log n)$ vertices, so the correction $(1-q)^{-|T|}$ in (6) is $1+o(1)$.

For a set of $k\le m$ vertices put $r=\lceil\sqrt d\, k\rceil$. With impossible choices omitted, (6)–(7) bound the probability of finding $r$ edges in such a set by
$$
 (1+o(1))\binom nk\binom{\binom k2}{r} p^r e^{2qk}
 \le (1+o(1))(en/k)^k(e k\sqrt d/(2n))^r e^{2qk}.
$$
Since $n/k\ge(1-o(1))d^{3/4}$, the log of the base raised to $r$ is at most $-\frac14\log(n/k)$ eventually. The sum over $k$ is $o(1)$. The last two failures in property 3 are decreasing. Unconditionally their probabilities are bounded by
$$
 \sum_{m\le k\le n/2}(en/k)^k e^{-dk/16}
 \quad\text{and}\quad
 (en/m)^{2m}e^{-pm^2}
$$
respectively, both $o(1)$. This proves the three properties.

### Consequences for paths and cuts

From now on through Section 9 we work deterministically with connected graphs satisfying these properties and the typical bounds from Section 2.

Any nonempty induced subgraph of high vertices with minimum internal degree at least $\alpha d/2$ is connected with diameter $O(\log n/\log d)$. Indeed if a ball of size $k$ in that subgraph grows to a ball of size $l\le m$ in one step, the latter spans at least $\alpha dk/4$ edges. Thus $l\ge(\alpha\sqrt d/4)k\ge d^{1/3}k$ eventually. Every ball exceeds size $m$ in $O(\log n/\log d)$ steps and two such balls meet or have a joining edge.

Each high vertex has at most one low neighbor. The high graph therefore stays connected after deleting any two vertices. Low vertices attach only to high vertices. In particular the cut vertices are exactly the neighbors of leaves. They are pairwise at distance greater than $20h-2$, each has a single leaf neighbor, and all its other neighbors are high noncut vertices. After deleting up to two high vertices and any collection of low vertices, every surviving vertex with a remaining neighbor lies in the high component.

### A spectral gap

Let $D$ denote the degree matrix, $L$ the combinatorial Laplacian, $W=D^{-1}A_H$ the walk transition matrix, and $\pi_i=d_i/V$. We have a constant $\kappa>0$ such that
$$
 I-W\ge \kappa I \quad\text{on vectors of }\pi\text{-mean zero in }\ell^2(\pi).
 \tag{11}
$$
For any set of $k\le n/2$ high vertices, the number of high edges leaving it is at least $\alpha dk/2$ eventually. Up to size $m$ this follows from their internal high degrees and the upper bound on spanned edges. Above size $m$ remove at most $k$ low incidences from the full boundary.

For a cut, choose the side with fewer high vertices, say $k$ of them, and let $v$ be the volume of its low vertices. There are at least $v-k$ additional edges from these low vertices to the other side. Thus the boundary is at least $(\alpha d/2-1)k+v\ge(\alpha/20)(5dk+v)$ eventually, which bounds it below by $\alpha/20$ times the smaller side volume. For any nonnegative $f$ supported on volume at most $V/2$, integrate this bound over level sets of $f^2$ and apply Cauchy–Schwarz to get
$$
 \frac\alpha{20}\sum_i d_i f_i^2
 \le\sum_{ij\in E(H)}|f_i^2-f_j^2|
 \le\left(2\sum_i d_i f_i^2\cdot f^{\mathsf T}L f\right)^{1/2}.
$$
Subtract a weighted median from a mean-zero vector and apply this to its positive and negative parts. Their energies sum to at most the original energy, and their squared weighted norms to at least the original squared norm. This proves (11) with $\kappa=(\alpha/20)^2/2$.

## 4. Killed walks and short excursions

Give the continuous-time walk constant total jump rate $V$, keeping jump matrix $W$. Let
$$
 K_A(i,j,t)=\Pr_i(X_t=j,\ \tau_A>t)
$$
where $\tau_A$ includes time zero. We allow any $A$ with at most two high vertices, and extend the kernel by zeros on $A$. On the complement, the negative generator is $V(I-W[A^c,A^c])$. Write $r_A$ for its lowest eigenvalue, and $g_A$ for a nonnegative corresponding eigenfunction extended by zero on $A$, normalized by $\sum_i\pi_i g_A(i)=1$. For the empty set use $r_A=0$, $g_A=\mathbf1$. For singletons use subscripts $i$.

The constant test on the complement gives $0\le r_A\le2\sum_{i\in A}d_i$ since $\pi(A)=o(1)$. Thus
$$
 r_A/V=O(n^{-1/2-\sigma+\tau}).
$$
Taking absolute values in the energy gives a nonnegative first eigenfunction. The second eigenvalue is at least $\kappa V$ by interlacing after conjugating to a symmetric matrix, giving simplicity eventually. By (11),
$$
 \|g_A-\mathbf1\|_\pi^2
 \le\frac{r_A}{\kappa V}\|g_A\|_\pi^2
 =O(n^{-1/2-\sigma+\tau})
$$
by absorbing the variance. Here the norm and inner product use $\pi$.

Choose a fixed $K>200/\kappa$ and put $s_0=K\log n/V$. For $t\ge s_0$ the spectral expansion gives
$$
 K_A(i,j,t)=e^{-r_A t}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-50})\right).
 \tag{12}
$$
The error in parentheses is bounded by $V\exp[-(\kappa V-r_A)t]$ since $\pi_i,\pi_j\ge1/V$. At time $s_0$, the eigenfunction equation and the unrestricted estimate give
$$
 \max g_A\le 1+O(n^{-1/2}),\qquad
 g_A(i)=\Pr_i(\tau_A>s_0)+O(n^{-1/4}).
 \tag{13}
$$
Indeed $g_A(i)=e^{r_As_0}\mathbb E_i[\mathbf1_{\{\tau_A>s_0\}}g_A(X_{s_0})]$. Drop the indicator for the first bound, using $\sum\pi_jg_A(j)=1$. For the second, replacing $g_A$ inside by one costs at most $(1+o(1))\|g_A-\mathbf1\|_\pi$ by Cauchy–Schwarz and unrestricted mixing.

### A bound independent of the number of target balls

Run the continuous-time walk by taking steps of $M=(I+W)/2$ at Poisson rate $2V$. Up to $s_0$ more than $l_0=\lceil8K\log n\rceil$ such steps occur with probability $O(n^{-100})$. Write $Y_l$ for this lazy chain. For any $T\subseteq U$ and $z$ at distance at least $h$ from $T$,
$$
 \Pr_z(Y_l\text{ comes within distance one of }T
              \text{ for some }0\le l\le l_0)
 \le n^{-\nu+o(1)}.
 \tag{14}
$$

To prove this, put $\theta=(\alpha d-1)^{-1}<1$. At depth $j=1,\ldots,h-1$ in any of the low-centered tree balls, there is one edge toward the center and all other edges point outward. The degree is at least $\alpha d$. Hence $\theta^j$ is a supermartingale until depth zero or $h$, since for a nonholding step the expected multiplicative factor is at most
$$
 (\alpha d)^{-1}\theta^{-1}+(1-(\alpha d)^{-1})\theta=1.
$$
The chance to hit depth $b$ before $h$ from depth $j\ge b$, for $b=0,1$, is at most $\theta^{j-b}$ by stopping. The balls are disjoint. A path starting outside their interiors makes at most $l_0$ crossings from depth $h$ to depth $h-1$ into any of these interiors in total. At each such crossing the conditional chance of reaching depth one before returning to the boundary is at most $\theta^{h-2}$. Thus the bound is $l_0\theta^{h-2}=n^{-\nu+o(1)}$. A high start already inside one ball has an additional probability at most $\theta$ of reaching its center before the first exit.

We will need two consequences of reversibility. If $i\in U$, $z$ is $i$ or one of its neighbors, and $y$ is at distance at least $3h$ from $i$, then
$$
 \Pr_z(\tau_{\{y\}}\le s_0)
 \le O(n^{-100})+\frac{d_y}{d_z}\sum_{l=0}^{l_0}M^l(y,z)
 \le n^{-\nu+o(1)} .
 \tag{15}
$$
Use (14) for the last bound, allowing factors $5d$ and $l_0+1$. Also for fixed $i\in U$,
$$
 \sum_{z\in U\setminus\{i\}}\Pr_z(\tau_{\{i\}}\le s_0)
 \le O(n^{-99})+d_i\sum_{l=0}^{l_0}
     \Pr_i(Y_l\in U\setminus\{i\})
 \le n^{-\nu+o(1)} .
 \tag{16}
$$
The last step uses (14) for the union of all other balls. This summed bound will be needed for short gaps between discoveries.

### Eigenfunctions near the forbidden set

For a high start $z$ and any distinct high mark $y$, the probability of hitting $y$ by $s_0$ is $o(1)$. For the proof put $N=D^{-1/2}A_H D^{-1/2}$. Each high row has squared Euclidean norm at most $2/(\alpha d)$ since at most one neighbor is low. The conjugate of $M$ is positive semidefinite with norm at most $1-\kappa/2$ on the orthogonal complement of $\sqrt\pi=(\sqrt{\pi_i})_i$. Since $W$ commutes with $M$, it follows that
$$
 |(M^l W)(z,y)-\pi_y|
 \le\sqrt{d_y/d_z}\sqrt{2/(\alpha d)}\,(1-\kappa/2)^l .
$$
The expected number of nonholding transitions to $y$ in $l_0$ lazy steps is $\tfrac12\sum_{l<l_0}(M^l W)(z,y)=o(1)$, as claimed.

For a high vertex outside $A$, the chance of hitting any low vertex by time $s_0$ is $O(1/d)$ by (14) and the possible initial excursion. There are at most two high marks. Thus (13) gives
$$
 g_A(z)=1+o(1)\quad(z\notin A\text{ high}).
 \tag{17}
$$
For $z\in U\setminus A$, the eigenvalue equation reads
$$
 (1-r_A/V)d_z g_A(z)=\sum_{y\sim_H z}g_A(y).
$$
Every neighbor is high, and at most two are deleted. Unless all are lost, at least one third survive and $g_A(z)\ge1/4$ eventually. At an isolated survivor $g_A(z)=0$. Its positive set is therefore precisely the high component of $H-A$.

### Killing increments

For $i\notin A$ with both sets allowed, self-adjointness gives
$$
 (r_{A\cup\{i\}}-r_A)\langle g_A,g_{A\cup\{i\}}\rangle_\pi
 =g_A(i)\sum_{z\sim_H i}g_{A\cup\{i\}}(z).
 \tag{18}
$$
Indeed apply the full $V(I-W)$ to the extended functions. At a killed vertex $i$ its value is $-(V/d_i)\sum_{z\sim_H i}g(z)$, and the weight $\pi_i$ cancels $V/d_i$. All common killed vertices give zero in the pairing. The inner product is $1+O(n^{-1/2})$ by the variance bounds. In particular
$$
 r_i=\sum_{z\sim_H i}g_i(z)=(1+o(1))d_i,\qquad
 (1-O(1/d))d_i\le r_i\le(1+O(n^{-1/2}))d_i\quad(i\in U).
 \tag{19}
$$
For the stronger lower bound on $U$ use (13) from a neighbor of the low center, where the short hit probability is $O(1/d)$.

Consider a noncut singleton $A=\{y\}$ or a pair $A=\{y,j\}$ with $y$ noncut and $j$ low. No surviving low vertex is isolated. A leaf cannot lose its neighbor $y$, since that would make $y$ a cut. A low nonleaf loses at most one neighbor. For each $i\notin A$, at least half of its neighbors are high and outside $A$. Hence by (17)–(18)
$$
 r_{A\cup\{i\}}-r_A\ge\gamma d_i,\qquad \gamma=1/40.
 \tag{20}
$$
Here all sets in (18) are allowed since $A$ has at most one high mark.

For $i$ low at distance at least $3h$ from any allowed $A$,
$$
 g_A(i)=1+O(n^{-\nu/2}),\qquad
 \sum_{z\sim_H i}g_{A\cup\{i\}}(z)=r_i+O(n^{-\nu/2}).
 \tag{21}
$$
In fact the errors are at most $n^{-\nu+o(1)}$. The first follows from (13)–(15). For the second compare survival from a neighbor $z$ with killing only at $i$. The probability of hitting any other low mark is at most $n^{-\nu+o(1)}$ by (14), and (15) handles the two possible high marks. Summing over $d_i\le5d$ neighbors retains this bound.

## 5. Relative coverage probabilities

For $S\subseteq U$ set
$$
 F_S(t)=\prod_{i\in S}(1-e^{-r_i t}),\qquad F(t)=F_U(t).
$$
The two times from (9) satisfy
$$
 F_{U\setminus E}(t_0)\le e^{-d^9}\quad(|E|=O(1)),
 \qquad F(t_1)=1-o(1).
 \tag{22}
$$
For $d\le\log n$ and $t_0=(\log d)/4$, the vertices of degree 20 give $\sum_{i\in U\setminus E}e^{-r_i t_0}\gg d^9$ by $r_i\le2d_i$ and the lower bound on $m_{20}$. When $t_0=s-12\log d$ use the leaves, $m_1\ge e^s d/3$, and $r_i\le1+O(n^{-1/2})$ there. Above $\log n$, the bound for $m_{k_*}$ gives the result directly, since $k_*=o(d)$. For the second assertion, (19) gives $r_i t_1\ge w d_i$ for every low $i$ eventually. In the first regime $t_1=O(d)$ and $t_1-w=\log d$, and in the other regime $t_1=2w$. Use (10) and the product bound.

Throughout $t\ge t_0-1$ we also have
$$
 \sum_{i\in U}e^{-r_i t}\le n^{\tau+o(1)} .
 \tag{23}
$$
Indeed $r_i\ge 1-O(1/d)$ on $U$, and $|U|\le e^s n^\tau$. When $s>0$ use $t_0\ge s-12\log d$.

### Transforming the killed walk

For this section let $A$ have at most three vertices, of which at most two are high. On the positive component use the transition kernel
$$
 K^A(i,j,t)=e^{r_A t}\frac{g_A(j)}{g_A(i)}K_A(i,j,t).
 \tag{24}
$$
This is stochastic by the eigenfunction equation and reversible for $\pi^A_j=\pi_j g_A(j)^2/\|g_A\|_\pi^2$. The same endpoint factor in (24) applies to every path event on the indicated interval by cancellation of intermediate factors. On the component $\pi^A_j\asymp\pi_j$ uniformly and $K^A(i,j,t)=(1+O(n^{-49}))\pi^A_j$ for $t\ge s_0$ by (12).

Suppose $S\subseteq U$ has distance at least $3h$ from $A$ and from the starting vertex $u$ of this transformed chain. Then, uniformly for $t_0-1\le t\le100\log n$,
$$
 \Pr_u^A(S\text{ seen by }t)=(1+o(1))F_S(t).
 \tag{25}
$$

Only observe the times and labels of first visits to $S$. Initially the starting label of a gap is $z=u$, and subsequently it is the most recent new label of $S$. Given this history and no new discovery for an elapsed gap of length $b$, let $E$ be the remaining unseen labels and $A'=A\cup E$. For $i\in E$ the conditional discovery rate is
$$
 \lambda_i(b)=
 \frac{g_A(i)\displaystyle\sum_{v\sim_H i}(V/d_v)K_{A'}(z,v,b)}
      {\displaystyle\sum_v K_{A'}(z,v,b)g_A(v)} .
 \tag{26}
$$
Indeed the jump rate to $i$ from $v$ is $(V/d_v)g_A(i)/g_A(v)$. Before normalizing the conditional location law at $v$, its mass is $e^{r_A b}K_{A'}(z,v,b)g_A(v)/g_A(z)$. The start $z$ stays in the positive component of $A'$ since only low vertices far from it have been added. In particular $g_{A'}(z)\ge1/4$.

For $b\ge s_0$, (12) gives
$$
 \lambda_i(b)
 =\frac{g_A(i)\sum_{v\sim_H i}g_{A'}(v)}
             {\langle g_{A'},g_A\rangle_\pi}+O(n^{-40})
 =r_i+O(n^{-\nu/2}).
 \tag{27}
$$
After cancelling the principal exponential, the denominator is bounded below, and $(V/d_v)\pi_v=1$. For the second equality use the $n^{-\nu+o(1)}$ errors of (21), also for $A'\setminus\{i\}$, since the low labels are separated.

On the initial part $b\le s_0$ of any gap, the chance of any discovery is at most $n^{-\nu+o(1)}$ by (14) and the bounded path density (24) at $s_0$. The gap survival probability is thus at least $1/2$ there. The integral of $\lambda_i$ over the initial part costs at most twice the probability under (24) of hitting $i$ by $s_0$ from $z$. These bounds hold for every possible set of remaining labels. Each possible gap start occurs at most once. For the initial $u$ use (14), and for all discoveries $z\ne i$ together use (16), with the bounded change of measure. Hence the **total** of these short initial contributions while $i$ is unseen is at most $n^{-\nu+o(1)}$.

The deterministic constant-rate comparison on those same parts costs at most $O((|U|+1)d s_0)$. This is $O(n^{-1/2-\sigma+\tau}\log n)$. Integrating (27) over the remaining time, on any discovery history the cumulative conditional rate of $i$ up to any $t\le100\log n$ differs from $r_i t$ by at most $\varepsilon=n^{-\nu/3}$ while $i$ is unseen, including its discovery instant.

Give each label of $S$ an independent exponential threshold of mean one for its cumulative rate. Announce a discovery at the first threshold crossing, recompute (26), and continue. This realizes the observed law. Within a gap all rates are deterministic given the history, with joint survival the exponential of minus the summed integrals. Each next-label density is this survival times its own rate. Conditional on that event the residual thresholds of the other labels are independent exponentials by memorylessness.

Full coverage by $t$ is thus implied by all thresholds being at most $r_i t-\varepsilon$ and implies all are at most $r_i t+\varepsilon$. Since $r_i t\to\infty$ uniformly for $t\ge t_0-1$, the resulting probability products have log ratios to $F_S(t)$ bounded in absolute value by
$$
 O\left(\varepsilon\sum_{i\in S}e^{-r_i t}\right)
 \le n^{-\nu/3+\tau+o(1)}=o(1)
$$
by (23). This proves (25), including when $F_S(t)$ is very small.

## 6. Prescribed endpoints and full coverage

Continue with the allowed sets of Section 5. If $S\subseteq U$ is at distance at least $3h$ from $A$, and $u,v$ are anywhere in the positive component, then for $t_0\le t\le100\log n$,
$$
 \Pr_u^A(S\text{ seen by }t,\ X_t=v)
 \le(1+o(1))\pi_v^A F_S(t).
 \tag{28}
$$
If $S$ is also far from $u$ in the same sense, the matching lower bound holds.

We first prove the upper bound with constant eight by induction on $|S|$ on the intervals $t_0-1+|S|s_0\le t\le100\log n$. They contain the claimed range since $|U|s_0=o(1)$. The empty case follows by mixing. Otherwise discard from $S$ the labels at distance less than $3h$ from $u$ or $v$, leaving $S'$. At most two factors are dropped and $F_{S'}(t)=(1+o(1))F_S(t)$.

The contribution where $S'$ was seen by $t-s_0$ is at most $(1+o(1))\pi_v^A F_{S'}(t)$ by (25) and mixing. In every other successful trajectory the last interval visits a nonempty subset of $S'$. Reverse just this interval, starting from $v$ with kernel (24). Write $J'$ for the labels of $S'$ seen on it and $z$ for its endpoint. Reversibility and the Markov property bound the remaining contribution by
$$
 \pi_v^A\mathbb E_v^A\left[
  \mathbf1_{\{J'\ne\varnothing\}}
  \frac{\Pr_u^A(S'\setminus J'\text{ seen by }t-s_0,\ X_{t-s_0}=z)}
       {\pi_z^A}
 \right].
$$
Indeed the reversed segment contributes the factor $\pi_v^A/\pi_z^A$ when written in forward time. Requiring only the missing labels before this segment can count some paths from the first part twice, which is harmless for this upper bound.

When $J'\ne\varnothing$ the induction bound applies inside the expectation, since at least one label has been removed. It bounds the fraction by
$$
 8 F_{S'\setminus J'}(t-s_0)\le 8\cdot 2^{|J'|}F_{S'}(t).
$$
From $v$, the chance of hitting any label of $S'$ by $s_0$ is at most $\eta_n=n^{-\nu+o(1)}$ by (14) and (24). After each new label, the same bound applies to all other labels together by separation. The strong Markov property gives $\Pr_v^A(|J'|\ge j)\le\eta_n^j$ for $j\ge1$. Thus the second part divided by $\pi_v^A F_{S'}(t)$ is at most $16\eta_n/(1-2\eta_n)$. These estimates close the induction with constant eight and in the same step give the factor $1+o(1)$ in (28).

For the lower bound when $S$ is far from $u$, require coverage by $t-s_0$ and mix during the last interval. Equation (25) applies, and $F_S(t-s_0)/F_S(t)=1-o(1)$ since $|S|d s_0=o(1)$ and each factor stays bounded away from zero.

### Covering the entire complement

Let $W_A(u,v,t)$ be $K_A(u,v,t)$ with the added requirement of visiting every vertex outside $A$ by time $t$. For every singleton and pair, $u,v\notin A$ and $t_0\le t\le100\log n$,
$$
 W_A(u,v,t)\le C_1\pi_v e^{-r_A t}F(t).
 \tag{29}
$$
For a noncut singleton or a pair consisting of a low vertex and another noncut vertex,
$$
 W_A(u,v,t)=(1+o(1))\pi_v e^{-r_A t}F(t)
                  \frac{g_A(u)g_A(v)}{\|g_A\|_\pi^2}.
 \tag{30}
$$

For (29), discard at most two low labels close to $A$ and use (28) and the change of measure (24). If a required endpoint is isolated, full coverage is impossible. For (30), under the given deletion every survivor belongs to the positive component. Require first all low labels $S$ at distance at least $3h$ from $A,u,v$, and the given endpoint. There are at most four omitted low labels. The upper and lower bounds of (28) and (24) give exactly the right side of (30) up to relative $o(1)$ since the omitted factors are $1-o(1)$.

For each additional label $i$ whose omission we must exclude, use $A\cup\{i\}$ and discard from $S$ at most one further low label close to $i$. This enlarged set of forbidden labels has at most three members, at most two high. Apply (28) with this set and return to the killed walk. If an endpoint becomes isolated the event is impossible because many required low labels remain in the high component by the degree counts. Thus the cost of the omission is at most $C_2\pi_v e^{-r_{A\cup\{i\}}t}F(t)$. By (20) all these costs relative to the claimed main term sum to at most
$$
 C_3\left(n e^{-\gamma\alpha d t_0}+4e^{-\gamma t_0}\right)=o(1).
$$
This proves (30) even for $u=v$.

For $0\le t<t_0$ the full-coverage kernel $W_A(u,v,t)$ is $O(e^{-d^9})$. Discard the low labels close to $A,u$ and extend the transformed walk to $t_0$ for the coverage requirement. Equations (22), (25) and the bounded conversion factor in (24) at time $t$ give the bound. For $t\ge100\log n$, (29) holds by (12) and $F(t)=1-o(1)$.

## 7. Last discoveries and a reversible matrix

For any connected simple graph $X$ write $Z_X=L_X P_X$. For distinct $x,y$,
$$
 Z_X(x,y)=d_X(x)\Pr_x(y\text{ is last discovered before the first return to }x).
 \tag{31}
$$
Here $y$ must be the final new vertex of the whole graph. After the first step compare a walk with $x$ already marked to a fresh walk from that neighbor. The extra trajectories ending their discoveries at $y$ are precisely those which do so before returning to $x$. Multiplying by the initial degree leaves the product of reciprocal degrees at internal visits. Neither endpoint appears in the interior, so reversing paths proves $Z_X=Z_X^{\mathsf T}$, an identity also recorded by Brendan McKay in the [discussion of Weiss's question](https://mathoverflow.net/questions/519774#comment1357447_519774).

A vertex $y$ can be last exactly when $X-y$ is connected, since the walk must traverse that graph, and when it is connected a covering traversal can be followed by a final step into $y$. Thus $C$ from the rule is exactly the cut set, $P_X$ is positive off the diagonal of every other column, and $Z_X$ vanishes on the rows and columns in $C$. Now use $P=P_H$, $Z=Z_H$ and for $y\in B$ set
$$
 c_y=-Z(y,y)=\sum_{v\sim_H y}P_{vy}>0,\qquad
 R_y(x)=Z(y,x)/c_y\quad(x\ne y),\qquad R_y(y)=0.
$$
On $B$ these rows form a stochastic matrix $R$ reversible for the weights $c_y$, since $Z$ is symmetric and has zero row sums. We may extend the rows by zeros on $C$.

Put $I_A=\int_{t_0}^\infty e^{-r_A t}F(t)\,dt$, with the singleton convention as before. For all singletons and pairs these integrals are at least $e^{-O(d\log n)}$ by integrating on $[10\log n,10\log n+1]$ where $F=1-o(1)$. They have negligible relative tail above $100\log n$ by $r_A\ge1/2$ and the same comparison. The latter rate bound follows from (19) and monotonicity by the minimum principle for principal minors.

For $x\ne y$ the rate of the last jump gives
$$
\begin{aligned}
 P_{xy}&=\sum_{v\sim_H y}\frac{V}{d_v}
             \int_0^\infty W_{\{y\}}(x,v,t)\,dt,\\
 Z(x,y)&=\sum_{\substack{u\sim_H x\\u\ne y}}
        \sum_{\substack{v\sim_H y\\v\ne x}}\frac{V}{d_v}
             \int_0^\infty W_{\{x,y\}}(u,v,t)\,dt .
\end{aligned}
 \tag{32}
$$
The second identity conditions also on the first step in (31), cancelling $d_x$. That step cannot be to $y$ since $n\ge3$. As $(V/d_v)\pi_v=1$, equations (29)–(30) and the tail bounds give for $y\in B$ and $x\ne y$
$$
 P_{xy}=(1+o(1))g_y(x)r_y I_y,\qquad
 c_y=(1+o(1))r_y^2 I_y.
 \tag{33}
$$
Here we used $\sum_{v\sim_H y}g_y(v)=r_y$ and $\|g_y\|_\pi^2=1+o(1)$. Likewise
$$
 Z(x,y)\le C_4 d_xd_y I_{\{x,y\}},\qquad
 Z(x,y)\ge c_4 d_xd_y I_{\{x,y\}}\quad\text{if }x\in U .
 \tag{34}
$$
For the lower bound the available neighbors are at least half the degree at each endpoint, since neither can be the sole neighbor of the other, and (30) applies. The early errors in all these estimates are negligible even after multiplying by polynomial factors and dividing by $e^{-O(d\log n)}$.

By (20), (33) and (34), for $x\ne y$, $y\in B$,
$$
 R_y(x)\le C_5(d_x/d_y)e^{-\gamma d_x t_0},\qquad
 \max_x R_y(x)=o(1)/d_y,\qquad
 R_y(V(H)\setminus U)=n^{-\omega(1)} .
 \tag{35}
$$
Indeed $\sup_{k\ge1} k e^{-\gamma k t_0}\to0$ and $d t_0/\log n\to\infty$.

### Overlap of rows

Let $T=t_1+\min(t_1,\log d)$. For every $y\in B$,
$$
 I_y\ge F(t_1)e^{-r_y t_1}/r_y,\qquad
 \int_{t_0}^T e^{-r_y t}F(t)\,dt=(1-o(1))I_y .
 \tag{36}
$$
The second assertion follows from the first since $T-t_1\to\infty$. For a vertex $j$ of degree $k_*$ distinct from $y$, (18) and (13) give $r_{\{y,j\}}-r_y\le(1+O(n^{-1/2}))k_*$. Such $j$ is low and noncut. Restrict the pair integral in (34) to $[t_0,T]$. Equations (33) and (36) yield
$$
 R_y(j)\ge c_6\frac{k_*}{d_y}
                    \exp[-(1+O(n^{-1/2}))k_* T].
$$
For $d\le\log n$, $k_*=1$ and $T=s+4\log d$, while there are at least $e^s d/3$ such labels. For $d>\log n$, $k_* T=O(b\log(d/b))=o(\log n)$ and there are at least $d^{10}$ such labels. Excluding the two possible starting points, summation of the common lower bounds in either case gives
$$
 \zeta_n:=\min_{x,y\in B}\sum_{j\in B}\min(R_x(j),R_y(j))
      \ge n^{-o(1)} .
 \tag{37}
$$
This argument uses the pair lower bound only with a low mark.

## 8. Inversion and the selected rows

For any connected graph $X$ sharing $P$, let $U_X(i,j)$ be the probability from $i$ of first entering $B$ at $j$, including time zero. Before this entrance no member of $B$ has been seen, and the last new vertex belongs to $B$. The strong Markov property gives
$$
 P[V(H),B]=U_X Q .
$$
If $Qf=0$ then $Z[B,B]f=0$, hence $Rf=f$. By (37) the range of a real vector contracts by a factor at most $1-\zeta_n$ under $R$, since the common part of two rows cancels in the difference. Thus $f$ is constant, and $Q\mathbf1=\mathbf1$ forces it to vanish. This proves invertibility, and $U_X=P[V(H),B]Q^{-1}$ is known.

In $H$ the cut vertices are independent and their neighborhoods are disjoint, so the row at each cut is uniform on its neighbors, with support disjoint from the other cut rows. In any competitor an edge between two cuts would make their supports identical by first walking along that edge in either direction. Hence each competitor also has independent cuts and exactly the same cut incidences. This is the special case of [cut-edge recovery](cuts.md) needed here.

For $X$ equal to $H$ or any competitor, eliminating the cut vertices gives a Laplacian $K_X$ on $B$ with conductances
$$
 w_X(i,j)=\mathbf1_{\{ij\in E(X)\}}+
    \sum_{c\in C:\ i,j\in N_H(c)}\frac1{d_c}\qquad(i\ne j).
 \tag{38}
$$
At most one term occurs in the sum. Indeed $(L_XU_X)[C,B]=0$ by harmonicity and $(L_XU_X)[B,B]=K_X$ by the uniform first-hit laws. Thus, with $\Gamma=\operatorname{diag}(c_i:i\in B)$,
$$
 K_XQ=Q^{\mathsf T}K_X=Z_X[B,B],\qquad
 R-I=\Gamma^{-1}K_H Q .
 \tag{39}
$$
The graph of these positive conductances is called the trace graph. Paths between noncut vertices compress through cuts to paths in this graph. The total conductance at $i$ for $H$ is at most $d_i$.

For $x\in B$ selected by the rule, (33) and (36) give
$$
 1/n\ge P_{ix}\ge c_7 e^{-r_x t_1}\qquad(i\ne x).
$$
As $t_1\le61t_0$ and $r_x\le2d_x$, this implies $d_x t_0\ge(\log n-O(1))/122$. A leaf cannot be selected. In fact for a leaf $r_x=1+O(1/d)$, while $t_1\le(1/2-\sigma)\log n+O(\log d)$ in the first regime of (9) and $t_1=O(\log d)$ in the second. Conversely every high noncut vertex is selected, since $I_x\le e^{-r_x t_0}/r_x$ and $r_x\ge\alpha d/2$ there. By (35) we have for selected $x$
$$
 \max_{i\in B}R_i(x)\le n^{-\xi},\qquad
 c_x\le5d/n
 \tag{40}
$$
for some fixed $\xi>0$.

Write $\bar p=|B|^{-1}\mathbf1^{\mathsf T}Q$. For $x\in B$ let $v$ be the zero-sum row solving $v(I-R)=e_x^{\mathsf T}-\bar p$. Multiplication by $R$ contracts zero-sum rows in $\ell^1$ by at most $1-\zeta_n$ by comparing the positive and negative parts as mixtures of rows. This gives existence, uniqueness and the series
$$
 v=\sum_{l=0}^{L_0}(e_x^{\mathsf T}-\bar p)R^l+\varepsilon,\qquad
 L_0=\lceil(\log n)^3/\zeta_n\rceil=n^{o(1)},\qquad
 \|\varepsilon\|_1\le 2\zeta_n^{-1}e^{-(\log n)^3}.
$$
The remainder stays superpolynomially small after multiplying by any $c_x/c_j$, since those ratios are at most $\exp(O(d\log n))$ by (33). Also $\bar p_j\le C_8 c_j/d_j$ by (33). Thus $(\bar p R^l)_j\le C_8 c_j$ for every $l$, by stationarity of the weights $c$.

Reverse the terms from $e_x$ using detailed balance. For each selected $x$, uniformly over $j\in B$,
$$
\begin{aligned}
 \frac{c_x}{c_j}|v_j-\mathbf1_{\{x=j\}}|
 &\le \sum_{l=1}^{L_0}R^l(j,x)+C_8(L_0+1)c_x+n^{-\omega(1)}\\
 &\le n^{-\xi'}
\end{aligned}
 \tag{41}
$$
for some fixed $\xi'>0$ by (40), since each row of $R^l$ for $l\ge1$ is a mixture of rows of $R$. Equation (39) gives $-S_{x,\cdot}=v\Gamma^{-1}K_H$. The absolute column sums of $K_H$ are at most $10d$, so for selected $x$ and distinct $y\in B$,
$$
 c_x S_{xy}=-K_H(x,y)+o(1)=\mathbf1_{\{xy\in E(H)\}}+o(1).
 \tag{42}
$$
The last equality uses (38), whose indirect term is at most $1/(\alpha d)$. Every selected vertex has an ordinary neighbor in $B$. High vertices have many, and a low nonleaf has only high noncut neighbors by separation from leaves. Thus (4) identifies every selected row. Unselected vertices in $B$ are low and pairwise nonadjacent. This proves correctness of the second attempt in (5).

## 9. Arbitrary competitors and the first attempt

The estimates of Section 8 apply to a target satisfying the typical properties. For uniqueness we must compare with a graph which may have arbitrary degrees. We show that every competitor has the same high rows, then exclude every possible added edge within the low set.

### The geometry around a high noncut vertex

Fix a high $x\in B$. Let $N$ be the set of its trace neighbors for $H$, and $E=B\setminus(N\cup\{x\})$. If $x$ has a cut neighbor $c$, it has only one, and $N$ consists of its ordinary neighbors in $B$ together with the other neighbors of $c$. Without $c$ there is just the first set. Thus $N$ contains at most one low vertex by separation.

The trace graph induced on $E$ is connected of diameter $O(\log n/\log d)$. Every member of $N$ has a trace neighbor in $E$ except possibly the leaf $\ell$ at $c$ if $c$ exists. Here are details.

* Each high vertex distinct from $x$ in $B$ has at least $\alpha d-9$ ordinary high neighbors in $E$. It loses at most one low neighbor and one cut neighbor, the vertices $x,c$ themselves if present, and at most two common neighbors with each of $x,c$. The high subgraph on $E$ is nonempty since the excluded sets have total size $o(n)$. Section 3 gives its diameter bound.
* A leaf in $E$ is attached to a cut different from $c$. That cut has high neighbors in $E$ by the same common-neighbor count and the separation of cuts. Thus the leaf reaches a high vertex in $E$ by a trace edge.
* A low nonleaf in $E$ has at least two high noncut neighbors, none equal to $x$ or $c$. If all were removed, any two would be connected by a path of length at most three through $x,c$, giving a cycle of length at most five through the low vertex. This contradicts its tree ball. A low nonleaf in $N$ is an ordinary neighbor of $x$ and in this case there is no $c$ by separation. Its other neighbors lie in $E$, since a triangle through it is impossible.

### A maximum principle

For a competitor $G$, solve $K_Hu=K_G e_x$ on $B$. This is possible since the right side sums to zero and the trace for $H$ is connected. The maximum of $u$ occurs only at $x$. Indeed at $i\ne x$ we have $(K_Hu)_i=-w_G(i,x)\le0$. A maximum there propagates to every neighbor and hence throughout $B\setminus\{x\}$ because paths in the connected graph $H-x$ compress through the cuts. At least one point has strict inequality, by connectivity of the trace for $G$. Shift and scale to obtain
$$
 u_x=1,\qquad \max_{i\ne x}u_i=0,\qquad K_Hu=b_x K_G e_x,\quad b_x>0.
 \tag{43}
$$
By (39) this implies $Z[B,B]u=b_x Z_G[B,B]e_x$. At a maximizer $y\ne x$ with $u_y=0$ the right side is nonnegative. Divide by $c_y$ to get
$$
 \sum_{z\ne x} R_y(z)(-u_z)\le R_y(x)=n^{-\omega(1)}
$$
by (35) since $x$ is high. The row mass on $E$ is $1-o(1)$ because at most one low vertex lies in $N$. Thus $-u_i\le n^{-\omega(1)}$ at some point of $E$.

For $i\in E$ all its trace neighbors $j$ differ from $x$ and $-u_j\ge0$. At such $i$, (43) implies
$$
 w_H(i,j)(-u_j)\le\sum_{k\ne i}w_H(i,k)(-u_k)\le d_i(-u_i).
$$
The loss per edge is at most $25d^2$ by (38). Across $E$ and one additional step, the total loss is at most $(25d^2)^{O(\log n/\log d)}=n^{O(1)}$. Hence
$$
 |u_i|\le n^{-\omega(1)}
 \quad(i\ne x,\ \text{except possibly }\ell).
 \tag{44}
$$

Choose a high ordinary neighbor $v$ of $x$ in $B$ outside the neighborhood of $c$ if $c$ exists. The maximum codegree bound gives many choices. This $v$ has no trace edge to the possible exception and has no indirect conductance to $x$. Equation (43) there gives
$$
 b_x\mathbf1_{\{xv\in E(G)\}}=1+O(n^{-\omega(1)}).
$$
Thus $b_x=1+O(n^{-\omega(1)})$. If the exceptional leaf exists, choose a high neighbor $w\ne x$ of $c$ not adjacent to $x$ in $H$, again possible by the codegree bound. Now $w_H(x,w)=w_H(\ell,w)=1/d_c$, and $w_G(x,w)\ge1/d_c$. At $w$, (43) gives
$$
 b_x w_G(x,w)=(1+u_\ell)/d_c+O(n^{-\omega(1)}).
$$
Consequently $1+u_\ell\ge b_x-O(d_c n^{-\omega(1)})$. As $u_\ell\le0$, (44) extends to the leaf. Applying (43) at each $i\ne x$ now gives $w_G(x,i)=w_H(x,i)+O(n^{-\omega(1)})$. The differences are integers by (38). This proves agreement at every high vertex, including the cuts already recovered.

### Distinguishing low vertices

Only additions of edges within $U$ remain possible. No leaf $\ell$ can acquire an edge since deleting its cut neighbor leaves just the isolated $\ell$ and a connected remainder in $H$. An added edge at $\ell$ would make that deletion connected in $G$. Write $L_+$ for the Laplacian of all added edges. Then $L_+P=Z_G-Z$ is symmetric and zero on high rows, hence zero on high columns. Each such column of $P$ is constant on every connected component of the added edges.

For distinct low nonleaves $x,z$, choose an ordinary neighbor $y$ of $x$. It is high and noncut by separation. Define the symmetric matrix
$$
 T_{ij}=\frac1{2d_j}\sum_{l\ge0}(M^l(i,j)-\pi_j).
$$
The series converges by (11) and laziness. Symmetry follows from detailed balance, and $TL=I-\mathbf1\pi^{\mathsf T}$ by telescoping since $L=2D(I-M)$. For some fixed $\delta>0$ we have
$$
\begin{gathered}
 0\le T_{ii}\le1/(\kappa d_i),\qquad
 \max_{i,j}|T_{ij}|=O(1),\\
 |T_{ij}|\le n^{-\delta}
 \quad(i\in U,\ \operatorname{dist}_H(i,j)\ge h),\qquad
 T_{xy}\ge (1-o(1))/(d_x d_y)-O(\log n/V).
\end{gathered}
 \tag{45}
$$
For the first line use the positive semidefinite conjugate of $M$ and the geometric bound $(1-\kappa/2)^l/\sqrt{d_i d_j}$ on each centered term after division by $d_j$. The tail after $l_0$ terms is smaller than $n^{-50}$. In the second line use symmetry and (14) for the first $l_0$ terms at a distant low target, allowing the subtracted terms $O(l_0/V)$. For the adjacent bound keep just the coefficient of $W$ in the binomial expansion of $M^l$, with $\tfrac12\sum_{l=1}^{l_0}l2^{-l}=1-o(1)$.

Apply $T$ to $LP_{\cdot y}=c_y(R_y^{\mathsf T}-e_y)$. We obtain
$$
 \frac{P_{zy}-P_{xy}}{c_y}
 = T_{xy}-T_{zy}+\sum_i R_y(i)(T_{zi}-T_{xi}).
$$
High $i$ contribute $n^{-\omega(1)}$ by (35). The other low vertices are far from both $x,z$, which in turn are far from each other, and $z$ is far from $y$. The sole negative diagonal term has magnitude at most $R_y(x)/(\kappa d_x)=o(1/(d_xd_y))$. The far terms total $O(n^{-\delta})$ by the unit row mass. Hence the displayed difference is positive by (45). No edge between $x$ and $z$ is possible, proving uniqueness.

If the first attempt of Section 1 is tried in this range, $C$ is empty. For any accepted candidate take $K_G=\widehat L$ in (43). The transfer gives $Z u=b_x P^{\mathsf T}\widehat L e_x$, nonnegative off $x$ by the acceptance test. The same high-row argument applies with no cut terms. Then $(\widehat L-L)P$ is symmetric and zero on high rows, so the low-vertex argument also applies. There are no leaves in this case. Thus every accepted candidate is correct. This completes both conclusions in (5).

## 10. The rest of the range

For $np\ge(1+\epsilon)\log n$ with fixed $\epsilon>0$, [the almost-complete graph theorem](dense-recovery.md) gives the unconditioned probability of connectivity and determination as $1-p^{\binom n2}+o(1)$. Since the complete graph is connected and fails determination for $n\ge4$, connectivity has probability tending to one here. This proves (2) in this range.

To verify the first attempt of the rule, pass to any subsequence on which $\log(np)/\log n$ converges. If the limit is zero, the degree and cut bounds of [the sparse random graph argument, Section 10](sparse-recovery.md#10-random-graphs) hold with high probability throughout this range $np=n^{o(1)}$. Its Theorem 3 gives (4), since the row of column averages $\bar p$ satisfies $\bar p P^{-1}=\mathbf1^{\mathsf T}/n$. The matrix has positive off-diagonal entries by the same result, so there are no cuts.

If the limit is positive, with high probability the degrees have relative spread $O(\sqrt{\log n/(np)})=o(1/\log n)$ and each cut contains at least $(np)/4$ times its smaller side in edges. These follow from the binomial union bounds of [the dense inverse note](recovery.md), and imply the required Laplacian gap. Equations (3)–(4) of [the mixing note](mixing.md) give $P_{ij}=(1+o(1))/n$ off diagonal and the corresponding estimates on $Z$, even if $p\to1$. Thus $C$ is empty. Put $B_0=(I-J/n)P^{-1}$. Equation (6) of [the dense inverse note](recovery.md#2-an-explicit-recovery-rule) gives entrywise
$$
 \frac n{n-1} B_0=\operatorname{diag}(c_i)^{-1}(-L)+o(1).
$$
The absolute column sums of $B_0$ are $O(n)$ since $c_i=(1+o(1))d_i/n$ and all degrees are comparable. Each row of $B_0-S$ equals
$$
 -(\mathbf1^{\mathsf T}/n-\bar p)P^{-1}
 =-(\mathbf1^{\mathsf T}/n-\bar p)B_0.
$$
Its entries are $o(1)$ by the column bound. Thus the off-diagonal entries of row $i$ of $S$ are within $o(1)$ of zero on nonedges and of $(n-1)/(nc_i)\ge1-o(1)$ on edges. Rule (4) recovers all rows. The true graph passes the acceptance tests by (31), proving Theorem 2 in this range.

Finally, from every subsequence satisfying (1) take a further subsequence on which $np/\log n$ converges in $[1/2+\sigma,\infty]$. A limit at most one falls under (5), where $p^{\binom n2}=o(1)$. A larger limit falls under the preceding argument. This proves Theorems 1 and 2. $\square$

## 11. Finite checks and scope

The [exact implementation](reconstruct_conditioned.py) accepts an array of rational entries in JSON, with fractions given as strings. The [finite checker](verify_conditional_recovery.py) uses the Python standard library. Run `python3 -ESB verify_conditional_recovery.py` for the [recorded output](conditional-recovery.txt).

For $3\le n\le5$ and $p\in\{1/5,1/2\}$ the checker enumerates every disjoint pair of forced and forbidden edge sets for (6). It tests two exponential moments of each degree count in the bound behind (8). On three disjoint tree balls it checks the excursion and reversal inequalities of Section 4 with exact lazy-walk probabilities. A separate example with a nonconstant positive eigenfunction on the surviving component tests 256 conditional rate formulas and 1,920 endpoint reversals at fixed jump counts. The upper bound from splitting off the last interval overcounts strictly in 498 cases.

The checker solves the visited-set equations for all 770 connected labelled graphs on three through five vertices. It verifies the cut supports for independent cuts, the trace identities, detailed balance, and the equation before (42). The rule itself succeeds on 4 of 4, 5 of 38 and 136 of 728 graphs at those orders. It also recovers the graph formed by attaching a fresh vertex to each of two disjoint pairs partitioning $K_4$, then attaching one new leaf to each of those two vertices. It fails on $K_4$ with a single leaf and, by construction, gives the complete graph on the matrix of a cycle. None of the proofs use numerical tests.

The condition $\sigma>0$ matters to this proof. At $np=(\log n)/2$ even the unconditioned expected number of isolated edges grows like $(\log n)/4$. The transfer through absence of isolates and the separation estimate for pairs of low vertices would both need further arguments there.
