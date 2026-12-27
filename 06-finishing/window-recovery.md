# Last discoveries at the connectivity threshold

**Research draft for independent review.** On a finite connected simple graph $H$ let $P_H(i,j)$ be the probability that a simple random walk starting at $i$ visits $j$ last among the new vertices, counting its starting point at time zero. Call $H$ *determined* if $P_G=P_H$ implies $G=H$ for every connected simple graph $G$ on the same labels. This is the question of [Philip Weiss](https://mathoverflow.net/questions/519774). Permutation of the labels amounts to simultaneous permutation of the rows and columns.

## 1. The whole independent-edge range

**Theorem 1.** For every sequence $0\le p=p_n\le1$,
$$
 \Pr\big(G(n,p)\text{ is connected but neither complete nor determined}\big)=o(1).
 \tag{1}
$$
Equivalently, for $n\to\infty$,
$$
 \Pr\big(G(n,p)\text{ is connected and determined}\big)
 =\Pr\big(G(n,p)\text{ is connected}\big)-p^{\binom n2}+o(1).
 \tag{2}
$$
In particular, if $np=\log n+c+o(1)$ for fixed real $c$, the probability on the left tends to $\exp(-e^{-c})$. Conditional on connectivity in this window, determination has probability tending to one.

**Theorem 2.** There is a single reconstruction algorithm using only the labelled matrix, with no input of $p$. For every sequence of probabilities, the chance that $G(n,p)$ is connected and the algorithm returns a graph different from it is $o(1)$. The algorithm of Section 10 uses a constant number of linear-system solves and, if necessary, one linear program with $O(n^2)$ variables and constraints.

**Theorem 3** in Section 11 gives the same guarantee with one matrix inversion and $O(n^3)$ further arithmetic operations and comparisons.

Both rules return a complete graph on the uniform input for $n\ge4$. This convention permits recovery in the random model even when the input could have come from a cycle. The complexity here is in the supplied exact matrix, with no claim that computing its entries is efficient.

The exceptional complete graph has the same finishing matrix as the cycle. See [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505). The error in (2) is additive. When connectivity itself has probability tending to zero, conditional results require extra work. See the [one-inverse proof below the threshold](conditional-recovery.md) and its [extension to any fixed positive fraction of the threshold](forest-recovery.md).

The [almost complete graph result](dense-recovery.md) together with the [sparse graph result](sparse-recovery.md) proves (1) for $np\ge(1+\epsilon)\log n$ for each fixed $\epsilon>0$. Below the connectivity threshold an isolated vertex suffices. It remains to study
$$
 d=np=\log n+a,\qquad -C\le a=o(\log n)
 \tag{3}
$$
for any fixed $C$. We use a subsequence argument in Section 9 to make this reduction precise. In (3) even connected graphs may have leaves. The last vertex is heavily biased toward low degrees, and a cut vertex can never be last.

The proof treats the low-degree vertices as a separated set. A comparison with independent exponential clocks for this set is needed with **relative** error control even when early coverage is very unlikely. It shows that certain entries of a matrix of two last discoveries are smaller than every inverse power of $n$. A maximum principle then identifies every edge incident to a high-degree vertex, for an arbitrary competing graph. A final comparison of two starting points excludes changes within the low-degree set.

## 2. Typical properties near the threshold

Use $d$ as in (3). Write $d_i$ for degrees, $D$ for the degree matrix, $A_H$ for the adjacency matrix and $L_H=D-A_H$. Put
$$
 \alpha=10^{-7},\qquad \beta=10^{-4},\qquad
 h=\left\lfloor\frac{\log n}{100\log d}\right\rfloor .
$$
Call vertices in $U=\{i:d_i<\alpha d\}$ low and all others high. Define
$$
 b=\max(a,0)+(\log d)^2,\qquad j_0=\lceil4b\rceil,\qquad
 t_-=\frac12\log\!\left(\frac{d}{8b}\right).
 \tag{4}
$$
Thus $b=o(d)$, $j_0=o(d)$ and $t_-\to\infty$.

We work throughout on the following properties, in addition to connectivity.

1. The maximum degree is at most $5d$, the volume $V=\sum_i d_i$ is $(1+o(1))nd$, and $|U|\le n^\beta$.
2. Distinct low vertices have distance greater than $20h$. No low vertex lies on a cycle of length at most five. Any two distinct vertices have at most two common neighbors.
3. With $J$ the matrix of ones, $\|A_H-pJ\|_{2\to2}\le d^{3/5}$.
4. Writing $m_j=|\{i:d_i=j\}|$, we have $m_{j_0}\exp(-2j_0t_-)\ge d^{10}$.

These four properties hold with probability tending to one, without conditioning on connectivity. For the first two, binomial concentration gives the maximum degree and volume bounds. For $X\sim\operatorname{Bin}(n-O(1),p)$ the bound
$$
 \Pr(X\le\alpha d)\le n^{-1+\alpha(1-\log\alpha)+o(1)}
$$
gives the low set bound by Markov's inequality. For a fixed path of length $l\le20h$, after requiring the path edges, count the degrees of the endpoints ignoring their prescribed edges and the possible edge between them. The remaining edge sets used at the two ends are disjoint. Thus the expected number of such paths with low ends is at most
$$
 \sum_{l=1}^{20h} n d^l\, n^{-2+2\alpha(1-\log\alpha)+o(1)}=o(1).
$$
For cycles of length at most five containing a low vertex the expected count is $O(d^5)n^{-1+\alpha(1-\log\alpha)+o(1)}=o(1)$ by the same argument. The expected number of pairs with three specified common neighbors, summed over all choices, is $O(n^5p^6)=o(1)$.

For the norm bound let $A'$ be an independent copy of $A_H$. By convexity and [Bandeira and van Handel, Corollary 3.12](https://arxiv.org/pdf/1408.6185#page=20),
$$
 \mathbb E\|A_H-\mathbb E A_H\|\le \mathbb E\|A_H-A'\|
     =O(\sqrt d+\sqrt{\log n}).
$$
Indeed the entries above the diagonal of the difference are independent and symmetrically distributed, bounded by one, with row sums of variances at most $2d$. Integrating the cited tail bound gives the displayed expectation. The mean differs from $pJ$ by $-pI$. Markov's inequality proves property 3.

For property 4 we need a little slack in the exponent. For $j=j_0$, the binomial mass gives
$$
 \log\mathbb E m_j=-a+j\log(d/j)+j+O(\log j)+o(1).
$$
This follows by expanding the binomial coefficient for $j=O(d)$ and using Stirling's formula. Since $2t_-=\log(d/(8b))$, the logarithm of the expectation after multiplication by $\exp(-2jt_-)$ is
$$
 -a+j(1+\log(8b/j))+O(\log j)\ge 3b
$$
eventually. For a pair of exact-degree indicators the only common random variable is their edge. The ratio of the conditional degree probabilities given that edge present and absent is
$$
 \frac{\Pr(\operatorname{Bin}(n-2,p)=j-1)}
      {\Pr(\operatorname{Bin}(n-2,p)=j)}
 =\frac{j(1-p)}{(n-1-j)p}=o(1).
$$
Thus their covariance is $O(p)$ times the square of the marginal probability. The variance bound and $b\ge(\log d)^2$ give property 4.

## 3. Mixing, cuts and killed walks

All subsequent estimates through Section 8 are deterministic under the four properties and connectivity. In inequalities the notation $n^{-\omega(1)}$ means a quantity smaller than $n^{-K}$ eventually for every fixed $K>0$. The estimates are uniform over all indicated choices of labels and sets.

Write $W=D^{-1}A_H$ for the jump matrix and $\pi_i=d_i/V$ for its stationary probabilities. On the subspace of $\pi$-mean zero,
$$
 \|W\|_{\ell^2(\pi)\to\ell^2(\pi)}\le d^{-1/4}=:\rho .
 \tag{5}
$$
Indeed $D^{-1/2}A_H D^{-1/2}$ on the high vertices is within $d^{3/5}/(\alpha d)$ in norm of a positive rank-one matrix by property 3. The low-low block is zero. The low-high block has disjoint row supports, each row of squared norm at most $1/(\alpha d)$. The full matrix is therefore within $\rho$ of a positive semidefinite rank-one matrix with zero rows at the low vertices for large $n$. Its eigenvalue one corresponds to the constants for $W$, proving (5). In particular
$$
 |W^l(i,j)-\pi_j|\le \sqrt{d_j/d_i}\,\rho^l.
 \tag{6}
$$
The same rank-one argument gives (5) with the appropriate degrees for any induced subgraph on high vertices with minimum internal degree at least $\alpha d/2$. Such a graph is connected and has diameter $O(\log n/\log d)$ by (6), since for some $l=O(\log n/\log d)$ all entries of its $l$-step transition matrix are positive.

The graph induced on the high vertices remains connected after deleting any two vertices, as each vertex has at most one low neighbor. Each low vertex attaches only to high vertices. Thus the cut vertices $C_H$ are exactly the neighbors of leaves. They are high, pairwise nonadjacent, each adjacent to just one leaf. Deleting any two vertices leaves the remaining high vertices and every low vertex still having a neighbor in one connected component. Any other remaining vertices are isolated.

### Killed kernels

Give the walk constant jump rate $V$, so one unit of time corresponds to an expected $V$ steps. Write $K_A(i,j,t)=\Pr_i(X_t=j,\ \tau_A>t)$ for the kernel killed on a set $A$, extended by zero on $A$. We will always have
$$
 A\subseteq U\cup A_0,\qquad |A_0|\le 2.
$$
The generator on the complement is $V(W[A^c,A^c]-I)$. Let $r_A$ be the least eigenvalue of its negative, and $g_A\ge0$ a corresponding eigenfunction extended by zero on $A$ and normalized by $\sum_i\pi_i g_A(i)=1$. For $A=\varnothing$ use $r_A=0$, $g_A=\mathbf1$. For singletons use subscripts $i$ in place of $\{i\}$.

The constant test on the complement gives $0\le r_A\le 2\sum_{i\in A}d_i$. Interlacing and (5) bound every other eigenvalue of the negative generator below by $V(1-\rho)$, giving simplicity of the first one. The gap in (5) applied to the extended eigenfunction gives
$$
 \|g_A-\mathbf1\|_\pi^2\le \frac{r_A}{V(1-\rho)}\|g_A\|_\pi^2
   =O(n^{-1+\beta}).
$$
Here $\|\cdot\|_\pi$ denotes the $\ell^2(\pi)$ norm and the last estimate follows by absorbing the variance. Uniformly for $s\ge s_0:=100\log n/V$,
$$
 K_A(i,j,s)
 =e^{-r_A s}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-40})\right).
 \tag{7}
$$
This is the spectral expansion, using $\pi_i,\pi_j\ge1/V$ to bound the remainder.

### Short-time estimates

At time $s_0$ the unkilled kernel divided by $\pi_j$ is $1+O(n^{-40})$. Since $r_A s_0=O(n^{-1+\beta}\log n)$, applying the eigenvector equation over this interval gives $\max g_A\le1+O(n^{-9/10})$. More precisely
$$
 g_A(i)=\Pr_i(\tau_A>s_0)+O(n^{-2/5}).
 \tag{8}
$$
Indeed in $e^{r_A s_0}\mathbb E_i[\mathbf1_{\{\tau_A>s_0\}}g_A(X_{s_0})]$ the error from replacing $g_A$ by one is bounded by Cauchy--Schwarz, the variance estimate and unkilled mixing.

For labels $i,j$ at distance at least $h$, the chance of hitting $j$ from $i$ by $s_0$ is at most $n^{-1/500}$ for large $n$. To see this, the number of jumps exceeds $400\log n$ with probability $O(n^{-20})$ by a Poisson tail. For at most that many steps use zero probability before distance $h$, then sum (6), using $\rho^h=n^{-1/400+o(1)}$. A union bound multiplies this estimate by the size of a set of such labels.

If $i\notin A$ is high, it is within distance less than $h$ of at most three members of $A$ by separation. For each such label $j$ the one-step probability is at most $1/(\alpha d)$ and the sum from steps two through $400\log n$ is $o(1)$ by (6), since $d_j/d_i=O(1)$. The other members have total hitting probability $o(1)$ by the distance bound. Consequently
$$
 g_A(i)=1+o(1)\quad\text{on high vertices outside }A .
 \tag{9}
$$
For $i\in U\setminus A$ the eigenvalue equation gives
$$
 (1-r_A/V)d_i g_A(i)=\sum_{j\sim_H i}g_A(j).
$$
Only high vertices occur on the right, at most two of which are deleted. Thus at each low vertex with at least one surviving neighbor $g_A(i)\ge1/4$ eventually. At an isolated vertex it vanishes. The positive set is precisely the component containing the remaining high vertices.

### Increments under killing

Self-adjointness in $\ell^2(\pi)$, applied to the extended eigenfunctions, gives for $i\notin A$
$$
 (r_{A\cup\{i\}}-r_A)\langle g_A,g_{A\cup\{i\}}\rangle_\pi
 =g_A(i)\sum_{v\sim_H i} g_{A\cup\{i\}}(v).
 \tag{10}
$$
Indeed at a killed label $z$ the full negative generator applied to the extended function is $-(V/d_z)\sum_{v\sim_H z}g(v)$. Only the additional killed label contributes in the difference. Formula (10) is used when both sets are allowed. In particular $r_i=\sum_{v\sim_H i}g_i(v)=(1+o(1))d_i$ uniformly, by (9) and the bound of one low neighbor for a high vertex.

For a single noncut $y$ and any $i\ne y$, at least a fixed fraction of the neighbors of $i$ survive deletion of $y$ and are high. For high $i$ at most one neighbor is low. For low $i$ the only obstruction would be a leaf adjacent to $y$. Thus for some absolute $\gamma>0$,
$$
 r_{\{y,i\}}-r_y\ge\gamma d_i.
 \tag{11}
$$

We also need absolute accuracy for distant labels. If a low $i$ is at distance at least $3h$ from $A$, then by (8) and the short-time hitting bounds,
$$
 g_A(i)=1+O(n^{-3/2000}),\quad
 \sum_{v\sim_H i}g_{A\cup\{i\}}(v)=r_i+O(n^{-1/1000}).
 \tag{12}
$$
The first error is bounded using $n^{-2/5}+(n^\beta+2)n^{-1/500}=O(n^{-3/2000})$. For the second bound compare with killing only at $i$. From any neighbor of $i$ the short-time survival probabilities differ by at most $(n^\beta+2)n^{-1/500}$, and $d_i\le 5d$.

## 4. Covering a separated set under a conditioning

Fix a set $A$ of one or two forbidden vertices. On the positive set of $g_A$, use the Markov chain with transition kernel
$$
 K^A(i,j,s)=e^{r_A s}\frac{g_A(j)}{g_A(i)} K_A(i,j,s).
 \tag{13}
$$
It is stochastic by the eigenfunction equation, and reversible for
$\pi^A_i=\pi_i g_A(i)^2/\|g_A\|_\pi^2$. The same change of measure applies to path events up to any fixed time, by cancellation of intermediate factors. On this component $\pi^A_i\asymp\pi_i$ and $K^A(i,j,s)=(1+O(n^{-39}))\pi^A_j$ for $s\ge s_0$.

Let $S\subseteq U$ be a set of low labels at distance at least $3h$ from $A$ and from the starting vertex $u$ of this chain. For $t_-/2\le t\le100\log n$, we claim
$$
 \Pr_u^A(\text{all of }S\text{ seen by }t)
 =(1+o(1))\,F_S(t),\qquad
 F_S(t)=\prod_{i\in S}(1-e^{-r_i t}).
 \tag{14}
$$
The error is relative, even for a very small product.

### Conditional discovery rates

Observe the times and labels of first visits to $S$. After a discovery at $z$, or initially at $z=u$, let $E$ be the remaining unseen labels. Write $B=A\cup E$. Given no new discovery in a gap of length $s$, the conditional rate of next discovering $i\in E$ is
$$
 \lambda_i(s)=
 \frac{g_A(i)\displaystyle\sum_{v\sim_H i} (V/d_v)K_B(z,v,s)}
      {\displaystyle\sum_w K_B(z,w,s)g_A(w)} .
 \tag{15}
$$
This follows from (13), since the transformed jump rate from $v$ to $i$ is $(V/d_v)g_A(i)/g_A(v)$. For $s\ge s_0$, (7) gives
$$
 \lambda_i(s)=
 \frac{g_A(i)\sum_{v\sim_H i}g_B(v)}{\langle g_B,g_A\rangle_\pi}
 +O(n^{-30})
 =r_i+O(n^{-1/1000}).
 \tag{16}
$$
Here $g_B(z)\ge1/4$ eventually. The start remains in the high component since no member of $E$ is close to it, and a previously discovered low $z$ has no neighbors in $B$. The inner product differs from one by $O(n^{-1+\beta})$. For (12) with $B\setminus\{i\}$ use the pairwise separation of the low labels.

In a gap the probability of hitting $i$ by time $s_0$ under (13) is $O(n^{-1/500})$ by the bounded change of measure at $s_0$ and the distance from $z$. Thus the probability of any discovery by then is $o(1)$. The integral of $\lambda_i$ over the first $s_0$ of this gap is $O(n^{-1/500})$, since the density of a first discovery at $i$ equals this rate times the gap survival probability, at least half the rate on this interval. There are at most $|U|+1$ gaps. Their initial portions also cost $O((|U|+1)s_0d)$ in the comparison with constant rates. Integrating (16) gives, along every discovery history, absolute error at most $n^{-1/1500}$ from $r_i s$ in the cumulative rate up to each time $s\le100\log n$ for which $i$ is still unseen, including its discovery instant.

### Independent thresholds

Give each label $i\in S$ an independent exponential threshold of mean one for its cumulative conditional rate. Announce the first label to reach its threshold, update (15), and repeat. This realizes the observed law since in a gap the rates are deterministic given the history, the density of the next label is its rate times the joint survival, and the remaining exponential thresholds are memoryless. In particular full coverage at $t$ is bounded below and above by the events that all thresholds are at most $r_i t-n^{-1/1500}$ and $r_i t+n^{-1/1500}$ respectively. All $r_i t$ tend uniformly to infinity on the stated range. The two products differ from $F_S(t)$ by relative $o(1)$, since $|U|\le n^\beta$. This proves (14).

At $t_-$ from (4), if $S$ omits at most a fixed number of low vertices, then $F_S(t_-)\le e^{-d^9}$ by property 4 and $r_i\le2d_i$. Here $j_0<\alpha d$ eventually by $b=o(d)$, so the vertices in property 4 are low. The same proof of (14) gives
$$
 \Pr_u^A(\text{all of }S\text{ seen by }t_-)\le 2e^{-d^9}.
 \tag{17}
$$
At most one low vertex need be dropped for each prescribed location to enforce the distance requirement.

## 5. Endpoints and full coverage

Put $F(t)=F_U(t)$. We first give a bound with a specified endpoint. Suppose $S\subseteq U$ is at distance at least $3h$ from $A$, with no restriction relative to $u,v$ in the positive component. Uniformly for $t_-\le t\le 100\log n$,
$$
 \Pr_u^A(\text{all of }S\text{ seen by }t,\ X_t=v)
 \le 8\pi^A_v F_S(t).
 \tag{18}
$$
An additive error of the size of a short-time hitting probability would be too large here.

We prove (18) by induction on $|S|$ on the slightly larger intervals
$$
 t_-/2+|S|s_0\le t\le 100\log n .
$$
These include the claimed range. For the empty set use (13). Otherwise temporarily drop the labels within distance less than $3h$ of $u$ or $v$, obtaining $S'\subseteq S$ with at most two labels dropped. Their factors in $F_S(t)$ are $1-o(1)$. It suffices to bound the event of seeing $S'$. The part where $S'$ has been seen by $t-s_0$ is at most $(1+o(1))\pi^A_v F_{S'}(t)$ by (14) and mixing over the last interval.

For the other part, reverse just the final interval of length $s_0$ from $v$. Let $J'$ be the set of labels of $S'$ visited during this reversed interval, and $w$ its endpoint. The contribution with $J'\ne\varnothing$ is at most
$$
 \pi^A_v\,\mathbb E_v^A\left[
 \mathbf1_{\{J'\ne\varnothing\}}
 \frac{\Pr_u^A(S'\setminus J'\text{ seen by }t-s_0,\ X_{t-s_0}=w)}{\pi^A_w}
 \right].
$$
This is reversibility of the path segment, summing over its initial vertex in forward time. The induction bound is available inside the expectation since at least one label has been removed. Its numerator divided by $\pi^A_w$ is bounded by
$$
 8 F_{S'\setminus J'}(t-s_0)\le 8F_{S'}(t)\,2^{|J'|}.
$$
By separation, the chance of hitting a first label by $s_0$ from $v$ is at most $\eta_n=O(n^{\beta-1/500})$ by the same argument as in Section 4. After each new label, the chance of another distinct one within that interval is bounded by the same $\eta_n$ by the strong Markov property. Hence $\Pr_v^A(|J'|\ge j)\le\eta_n^j$ for $j\ge1$. The expectation of $2^{|J'|}$ restricted to $J'\ne\varnothing$ is $o(1)$. Combining the bounds and restoring the two possible factors gives a bound in units of $\pi^A_v F_S(t)$ of
$$
 (1+o(1))\left(1+o(1)+\frac{16\eta_n}{1-2\eta_n}\right).
$$
This closes the induction with constant eight, and at the same time improves its conclusion to an upper bound with factor $1+o(1)$.

For $S$ also far from $u$, a matching lower estimate with factor $1-o(1)$ follows by covering $S$ by $t-s_0$ and mixing. Indeed
$$
 F_S(t-s_0)/F_S(t)=1-o(1),
$$
since $|S|d s_0=o(1)$ and each factor stays bounded away from zero.

### Kernels with all other labels seen

Write $W_A(u,v,t)$ for $K_A(u,v,t)$ with the extra requirement that all vertices outside $A$ have been seen by time $t$, counting $u$. For $t_-\le t\le100\log n$,
$$
\begin{aligned}
 W_A(u,v,t)&\le C_1\pi_v e^{-r_A t}F(t) &&(|A|=1,2),\\
 W_{\{y\}}(u,v,t)&\ge c_1\pi_v e^{-r_y t}F(t)
      &&(y\text{ noncut},\ u,v\ne y)
\end{aligned}
\tag{19}
$$
for fixed positive $c_1,C_1$. For the upper bound discard at most two labels close to $A$ and use (18) and the change of measure (13). If a required endpoint lies outside the positive component, full coverage is impossible.

For the lower bound take $A=\{y\}$ and start with the event of seeing the low labels $S$ far from $y,u,v$ and ending at $v$. The preceding lower estimate and (13) give at least a fixed multiple of $\pi_v e^{-r_y t}F(t)$. The cost to subtract for missing any one additional vertex $i$ is at most
$$
 C_2\pi_v e^{-r_{\{y,i\}}t}F(t).
$$
Indeed require the same labels $S$ except for those near $i$, losing at most one more factor. Apply (18) with the two marks. If an endpoint is isolated by the deletion, the event is impossible since the remaining required low labels include many vertices in the positive component, by property 4. By (11) the sum of these subtractions relative to the lower estimate is at most a constant times
$$
 n e^{-\gamma\alpha d t_-}+3e^{-\gamma t_-}=o(1),
$$
counting all high vertices and at most three omitted low vertices. This proves (19). In fact retaining the factors of (13) and the improved bound in (18) gives
$$
 W_{\{y\}}(u,v,t)=(1+o(1))\pi_v e^{-r_y t} F(t)
             \frac{g_y(u)g_y(v)}{\|g_y\|_\pi^2}
 \tag{19a}
$$
for every noncut $y$ and $u,v\ne y$ in the same time range.

## 6. Two last discoveries

Set $P=P_H$ and $Z_H=L_H P$. For $x\ne y$,
$$
 Z_H(x,y)=d_x\Pr_x(y\text{ is last and is reached before the first return to }x).
 \tag{20}
$$
Conditioning on the first step gives this identity by comparing whether $x$ is marked at the start. Reversal of the successful paths gives symmetry of $Z_H$ since each path has weight equal to the product of reciprocal degrees over its interior visits. Thus its rows and columns sum to zero, and its off-diagonal entries are nonnegative. These facts apply to every connected simple graph. As in [the cut-vertex argument](cuts.md), the zero columns of $P$ are the cut vertices, and $Z_H$ has zero rows and columns there. Write $B=V(H)\setminus C_H$ and for $y\in B$ put
$$
 c_y=-Z_H(y,y)=\sum_{v\sim_H y}P_{vy}>0,\qquad
 R_y(x)=Z_H(y,x)/c_y\ (x\ne y),\quad R_y(y)=0.
$$
The row $R_y$ is a probability distribution on $B$. We claim
$$
 \begin{aligned}
 R_y(x)&\le C_3\frac{d_x}{d_y} e^{-\gamma d_x t_-}\quad (x\ne y),\\
 \max_x R_y(x)&=o(1)/d_y,\qquad
 R_y(\{\text{high vertices}\})=n^{-\omega(1)}.
 \end{aligned}
 \tag{21}
$$
The last line follows from the first since $t_-\to\infty$ and $d\sim\log n$.

For the first line, integrate the rate of the final jump to $y$. For $x\ne y$,
$$
 \begin{aligned}
 P_{xy}&=\sum_{v\sim_H y}\frac V{d_v}
                  \int_0^\infty W_{\{y\}}(x,v,t)\,dt,\\
 Z_H(x,y)&=\sum_{\substack{u\sim_H x\\u\ne y}}
           \sum_{\substack{v\sim_H y\\v\ne x}}\frac V{d_v}
                  \int_0^\infty W_{\{x,y\}}(u,v,t)\,dt .
 \end{aligned}
 \tag{22}
$$
In the second line the first step in (20) cancels the degree. For the upper estimate on the early interval $t<t_-$, (17) and (13) bound the kernels by $O(e^{-d^9})$. Indeed discard low labels near $A$ and the start, and extend the transformed trajectory to $t_-$ for the coverage requirement. The factor $e^{-r_A t}g_A(u)/g_A(v)$ is bounded when the event is possible. For $t\ge100\log n$, (7) gives the upper estimate in (19) as well, since $F(t)=1-o(1)$ there by $r_i\ge1/2$.

Let $I_y=\int_{t_-}^{\infty}e^{-r_y t}F(t)\,dt$. We have $I_y\ge e^{-O(d\log n)}$ by integrating over $[10\log n,10\log n+1]$, where $F(t)=1-o(1)$. The portion above $100\log n$ is negligible relative to $I_y$, by direct comparison using $r_y\ge1/2$ and the same interval. Since $(V/d_v)\pi_v=1$, (19), (22) and (11) give
$$
 c_y\ge c_4 d_y^2 I_y,\qquad
 Z_H(x,y)\le C_4 d_x d_y e^{-\gamma d_x t_-} I_y .
$$
All polynomial factors multiplying the early error are harmless even after division by the displayed exponential factors. This proves (21). We will also use a relative estimate for individual entries. Summing (19a) with the same tail bounds and using $\sum_{v\sim_H y}g_y(v)=r_y$ gives
$$
 P_{xy}=(1+o(1))g_y(x)r_y I_y,\qquad
 c_y=(1+o(1))r_y^2 I_y
 \tag{22a}
$$
for $x\ne y$ with $y$ noncut. In particular $P_{xy}=O(c_y/d_y)$. Retaining the exact $r_i$ in $F$ and $I_y$ avoids exponentiating a relative error in the rates.

## 7. Every high row is forced

Let $G$ be an arbitrary connected simple graph with $P_G=P_H$. The [cut reconstruction theorem](cuts.md) gives the same cut set $C_H$ and the same edges at these cut vertices in both graphs. We use the Schur complements of their Laplacians onto $B$, denoted by $K_H,K_G$. Since the cut vertices are pairwise nonadjacent, the conductances in these two Laplacians are, for $i,j\in B$ distinct and $X=H,G$,
$$
 w_X(i,j)=\mathbf1_{\{ij\in E(X)\}}+
      \sum_{c\in C_H:\ i,j\in N_H(c)}\frac1{d_c}.
 \tag{23}
$$
At most one term occurs in the sum, since the cut vertices are neighbors of distinct separated leaves. Each nonzero $w_H(i,j)$ is at least $1/(5d)$ and the total weight at $i$ is at most $d_i$. Write $Q=P[B,B]$. Harmonicity of $P$ at the cut vertices, or elimination in $L_X P=Z_X$, gives
$$
 K_X Q=Q^{\mathsf T}K_X=Z_X[B,B].
 \tag{24}
$$
We refer to the weighted graph with conductances $w_H$ as the trace graph. Paths between vertices of $B$ compress through deleted cut vertices to paths in this graph.

### Geometry of the trace graph

Fix a high $x\in B$. Let $N$ be its set of trace neighbors, and $D_0=B\setminus(N\cup\{x\})$. We need the following facts.

* The subgraph induced on $D_0$ is connected and has diameter $O(\log n/\log d)$.
* Every vertex in $N$ has a trace neighbor in $D_0$, with one possible exception. If $x$ is adjacent in $H$ to a cut vertex $c$, the leaf $\ell$ at $c$ may be an exception.
* At most one low vertex lies in $N$.

To see this, the trace neighbors of $x$ are the ordinary neighbors in $B$, together with the other neighbors of $c$ if such a cut vertex is present. There is at most one such $c$. This also proves the last assertion by separation. The high vertices in $D_0$ induce a graph of minimum degree at least $\alpha d-9$ in $H$. In fact a high vertex there loses at most one low neighbor and at most one cut neighbor, at most two neighbors common with each of $x,c$, and at most two more for $x,c$ themselves. The same bound on losses applies to high vertices in $N$ when counting their neighbors in $D_0$. There are many high vertices in $D_0$ since $|U|+|C_H|+|N|=o(n)$. Section 3 now gives the diameter bound for this high subgraph.

A leaf in $D_0$ is joined through its cut neighbor to high vertices in $D_0$. Indeed its cut neighbor is different from $c$ and has at most two common neighbors with each of $x,c$, out of at least $\alpha d$ neighbors. A low nonleaf in $D_0$ has at least two high neighbors, none of them cut vertices by separation. If they were all removed they would all be adjacent to $x$ or $c$, since the low vertex is outside $N$. Two such neighbors could be joined by a path of length at most three through $x,c$, giving a cycle of length at most five through the low vertex. A low nonleaf in $N$ must be an ordinary neighbor of $x$, and then there is no $c$. Any second neighbor of that low vertex lies outside $N\cup\{x\}$ by exclusion of triangles. This proves all three facts.

### A maximum away from the root

Choose a column $u$ on $B$ solving $K_H u=K_G e_x$ initially, where $e_x$ is the coordinate vector. This is possible since the right side sums to zero and the trace graph is connected. The maximum of $u$ occurs only at $x$. Indeed at every other point $(K_Hu)_i=-w_G(i,x)\le0$. A maximum away from $x$ would propagate to all of $B\setminus\{x\}$, since $H-x$ is connected and paths compress. But at least one point has strict inequality. Shift and scale so that
$$
 u_x=1,\qquad \max_{i\ne x}u_i=0,\qquad
 K_Hu=b_x K_G e_x\quad(b_x>0).
 \tag{25}
$$
By (24), $Z_H[B,B]u=b_x Z_G[B,B]e_x$. Choose $y\ne x$ with $u_y=0$. The right hand side at $y$ is nonnegative. Dividing by $c_y$ gives
$$
 \sum_{z\ne x}R_y(z)(-u_z)\le R_y(x)=n^{-\omega(1)}.
 \tag{26}
$$
The last equality uses that $x$ is high. By (21) and the third geometric fact, $R_y(D_0)=1-o(1)$. Thus $-u_i\le n^{-\omega(1)}$ somewhere on $D_0$.

For every $i\in D_0$, all its trace neighbors $j$ have $-u_j\ge0$, so (25) implies
$$
 w_H(i,j)(-u_j)\le \sum_{k\ne i}w_H(i,k)(-u_k)
 \le d_i(-u_i).
$$
The loss factor in one step is at most $25d^2$. Over $O(\log n/\log d)$ steps this is at most a fixed power of $n$. We conclude
$$
 |u_i|\le n^{-\omega(1)}
 \quad(i\ne x,\ \text{except possibly the leaf }\ell).
 \tag{27}
$$

### Fixing the scale and the possible exception

Choose a high ordinary neighbor $v$ of $x$ in $B$ outside $N_H(c)$ if $c$ exists. There are many choices by the maximum codegree bound. This vertex has no trace edge to the possible exceptional leaf, and the sum in (23) is empty for $x,v$. Equation (25) at $v$ now gives
$$
 b_x\mathbf1_{\{xv\in E(G)\}}=1+O(n^{-\omega(1)}).
$$
Thus $b_x=1+O(n^{-\omega(1)})$. If there is an exceptional leaf, choose a high $w\in N_H(c)\setminus\{x\}$ not adjacent to $x$ in $H$. Again the codegree bound permits this. We have $w_H(x,w)=w_H(\ell,w)=1/d_c$, and $w_G(x,w)\ge1/d_c$. At $w$, (25) gives
$$
 b_x w_G(x,w)=(1+u_\ell)/d_c+O(n^{-\omega(1)}).
$$
Thus $1+u_\ell\ge b_x-O(d_c n^{-\omega(1)})$. Since $b_x=1+O(n^{-\omega(1)})$ and $u_\ell\le0$, this extends (27) to the leaf as well.

Consequently $w_G(x,i)=w_H(x,i)+O(n^{-\omega(1)})$ for all $i\ne x$ in $B$ by (25). The differences are integers by (23). Hence every edge at every high vertex is the same in $G$ and $H$, including the already known cut edges.

## 8. Low vertices cannot acquire edges

All differences are now additions of edges between low vertices. There are no such edges at a leaf $\ell$. Its cut neighbor $c$ has no other leaf, and $H-c$ consists of a connected component and the isolated $\ell$. Any addition at $\ell$ would make $G-c$ connected.

Let $L_+$ be the Laplacian of the added edges. The matrix $L_+P=Z_G-Z_H$ is symmetric and has zero rows on high vertices. Thus for every high target $y$ the column $P_{\cdot y}$ is constant on each connected component of the added edges. We show that any two distinct low nonleaves $x,z$ can be distinguished by such a column.

Choose a neighbor $y$ of $x$. It is high and noncut by separation. Form the symmetric matrix
$$
 T_{ij}=\frac1{d_j}\sum_{l\ge0}(W^l(i,j)-\pi_j).
$$
This converges by (6) and $T L_H=I-\mathbf1\pi^{\mathsf T}$ by telescoping. For some constant $\delta>0$ we have
$$
 \begin{gathered}
 0\le T_{ii}\le 2/d_i,\qquad \max_{i,j}|T_{ij}|=O(1),\\
 |T_{ij}|\le n^{-\delta}\quad(\operatorname{dist}_H(i,j)\ge h),\qquad
 T_{xy}\ge 1/(d_x d_y)-O(\log n/V).
 \end{gathered}
 \tag{28}
$$
For the diagonal use (6) and the initial term, or positivity of the inverse on the nonconstant eigenspaces. For the distance bound sum the geometric tail in (6), allowing the initial $h$ terms $-1/V$. For the last bound keep the direct step in the first $400\log n$ terms and use (6) beyond.

Apply $T$ to $L_HP_{\cdot y}=c_y(R_y^{\mathsf T}-e_y)$, extending $R_y$ by zero on cut vertices. It follows that
$$
 \frac{P_{zy}-P_{xy}}{c_y}
 = T_{xy}-T_{zy}+\sum_i R_y(i)(T_{zi}-T_{xi}).
$$
High $i$ contribute $n^{-\omega(1)}$ in absolute value by (21). All low vertices other than $x,z$ are far from both, and $z$ is far from $y$. The only diagonal term with negative sign is $-R_y(x)T_{xx}$, which is $o(1/(d_xd_y))$ by (21). The right side is therefore positive for large $n$. No edge $xz$ can be added, proving determination under the properties of Section 2.

## 9. Completing the probability statement

For completeness we verify the connectivity probabilities needed for the deduction. In (3), whenever the properties of Section 2 hold and there is no isolated vertex, the high induced graph is connected by the rank-one estimate of Section 3 applied just to that graph. Every other vertex attaches to it. Thus in this range connectivity agrees with absence of isolated vertices up to an event of probability $o(1)$. For $a\to c\in\mathbb R$ and each fixed $k$, the expected number of ordered $k$-tuples of distinct isolated vertices is
$$
 (n)_k (1-p)^{k(n-k)+\binom k2}\longrightarrow e^{-ck},
$$
where $(n)_k=n(n-1)\cdots(n-k+1)$. The two Bonferroni bounds for no isolates, followed by increasing their truncation orders, give the limit $\exp(-e^{-c})$. If $a\to+\infty$ in (3), the expected number of isolates tends to zero.

For $np-\log n\to-\infty$, the mean number of isolates $n(1-p)^{n-1}$ diverges. The pair probability divided by the squared single probability is $1/(1-p)=1+o(1)$, so a second moment bound gives disconnection with probability tending to one.

Finally, from any subsequence, first take a further subsequence on which $np-\log n$ converges in the extended real line. A negative infinite limit or finite limit was treated above. For a positive infinite limit, pass again to a subsequence where $np/\log n$ converges in $[1,\infty]$. Limit one is covered by (3). Any larger limit is covered by [the earlier theorem away from the lower window](dense-recovery.md). This proves (1) on every sequence. For $n\ge4$ completeness precludes determination, so (2) follows. $\square$

## 10. An algorithm that does not use the edge probability

Here and below a failed prerequisite, such as a missing inverse, allows a branch to report failure. Count any final failure as a wrong output. The theorem concerns the probability of a wrong output on connected inputs.

### First branch

If $P$ has no zero column, form
$$
 S=P^{-1}-J/n,\qquad
 \widehat A_{xy}=\mathbf1\{S_{xy}>\tfrac12\max_{j\ne x} S_{xj}\}
 \quad(x\ne y),\qquad \widehat A_{xx}=0 .
 \tag{29}
$$
Use this branch only if $\widehat A$ is symmetric, its graph is connected, and $\widehat L P$ is symmetric with $(\widehat L P)_{xy}\ge0$ for every $x\ne y$. Return that graph if all these tests pass. On the uniform input $(J-I)/(n-1)$ the rule gives the complete graph.

### Second branch

Take $C_H$ from the zero columns and recover all edges at cut vertices by [the cut reconstruction rule](cuts.md). If that rule recovers the whole graph because at most three vertices are noncut, return its answer. Otherwise we need this branch only when cuts are independent. In that case the hitting distribution from each cut vertex $c$ on $B$ is simply $P[c,B]Q^{-1}$ and its support is $N_H(c)$. Indeed the first step hits $B$ and $P$ is harmonic at $c$. The inverse of $Q=P[B,B]$ exists by the same cut result. If the full cut rule detects adjacent cuts, we may report failure here.

For each cut vertex, look at the column sums of $P$ on its neighbors. If there is a unique largest sum, mark its vertex as a leaf. Only use the mark for the following linear program. If it is infeasible report failure.

On $B$ allow symmetric variables $a_{ij}\in[0,1]$, for $i\ne j$. Set $a_{ij}=0$ if either endpoint is marked as a leaf. Form the weighted Laplacian $K(a)$ with conductances
$$
 w(i,j)=a_{ij}+\sum_{c\in C_H:\ i,j\in N_H(c)}1/d_c .
$$
Require $K(a)Q$ to be symmetric with
$$
 [K(a)Q]_{ij}\ge0\qquad(i\ne j).
 \tag{30}
$$
Maximize $\sum_{i<j,\ i,j\in B}a_{ij}$ subject to the bounds and (30). Choose any optimizer, and take a tentative edge precisely when $a_{ij}>1/2$. Also retain the recovered edges at cuts. This is a single linear program with $O(n^2)$ variables and constraints and exact coefficients computable from the input.

The symmetry requirement follows from (24) for the true input. The asymptotic argument below only needs the inequalities, but the equalities can help on small examples.

### Why the second branch works near the threshold

Under the hypotheses of Sections 2–8 the marked vertices are exactly the leaves. Each cut vertex has a single leaf neighbor $\ell$ and its other neighbors are high noncut vertices. For the leaf, $r_\ell=1+o(1)$ and $I_\ell\ge n^{-12}$ by the bound from $[10\log n,10\log n+1]$ in Section 6. Every off-diagonal entry of column $\ell$ is thus at least $n^{-13}$ eventually by (22a). For each high noncut vertex $y$, we have $r_y\ge\alpha d/2$ and $I_y\le e^{-r_y t_-}/r_y=n^{-\omega(1)}$. This gives the strict comparison.

Consequently the true adjacency entries on $B$ give a feasible point by (24), so the bounded linear program has an optimum. For **every** feasible point we claim there is one scalar $s\in[0,1]$ such that on every pair in $B$ with at least one high endpoint,
$$
 a_{ij}=s\,\mathbf1_{\{ij\in E(H)\}}+O(n^{-\omega(1)}).
 \tag{31}
$$
All errors are uniform in the point. If there is a cut then $s$ can be taken equal to one.

To prove (31), first fix a high $x\in B$ with a nonzero row of $K(a)$. Replace $K_G$ in (25) by $K(a)$. The maximum argument uses only the signs of the off-diagonal entries of this Laplacian and a strictly negative entry in its row. The right side of the transferred equation is now $b_x Q^{\mathsf T} K(a)e_x$, which is nonnegative off $x$ by (30) and symmetry of $K(a)$. Thus (26) and (27) remain valid. At the calibrating vertex $v$,
$$
 b_x a_{xv}=1+O(n^{-\omega(1)}),
$$
so $b_x\ge1-O(n^{-\omega(1)})$. If the exceptional leaf exists, the equation at $w$ still gives $1+u_\ell\ge b_x-O(d_c n^{-\omega(1)})$, since the fixed indirect conductance is present. Therefore $b_x=1+O(n^{-\omega(1)})$ and (27) holds everywhere off $x$ in this case. If there is no neighboring cut, there is no indirect conductance in the row. In either case (25) now gives (31) on this row, with its own scalar $\min(1,1/b_x)$. A zero row has scalar zero.

High vertices in $B$ induce a connected graph by (5) applied to their induced subgraph. They lose at most one low and one cut neighbor. Along each ordinary edge between them the row scalars agree up to $n^{-\omega(1)}$ by symmetry of the variables. Even $n$ such errors retain that bound. This gives a single scalar. If there is a cut then it has an ordinary high neighbor in $B$, so the exceptional-leaf case fixes the common scalar at one.

Now take any low nonleaf $x$ and a high neighbor $y$ as in Section 8. The row at $x$ has no cut contributions. For every other low vertex $z$, **including a leaf**, that section gives
$$
 P_{zy}-P_{xy}\ge c_y/(2d_x d_y).
$$
In fact the proof of (28) and the following comparison use only the separation from $x$ and its neighbor $y$. By (31) the contribution of all high neighbors and high nonneighbors to $(K(a)Q)_{xy}$ is
$$
 s Z_H(x,y)+O(n^{-\omega(1)}c_y)
$$
using (22a), also allowing $P_{yy}=0$. Thus (30), (21) and symmetry of $Z_H$ give
$$
 \sum_{z\in U\setminus\{x\}}a_{xz}
 \le 2d_xd_y R_y(x)+n^{-\omega(1)}
 \le 2C_3 d_x^2 e^{-\gamma d_x t_-}+n^{-\omega(1)}
 =o(1).
 \tag{32}
$$
At an optimum we also have $s=1-o(1)$. Indeed there are $m=\Omega(nd)$ actual edges within $B$, all with a high endpoint, since the high vertices in $B$ have internal degree at least $\alpha d/2$. By (31) the objective is at most
$$
 s m + |U|^2 + n^{-\omega(1)} .
$$
The true adjacency entries give value $m$ and $|U|^2=o(m)$, proving the claim. Hence thresholding keeps every true edge and has no false positive at a high vertex. By (32) there are no false positives at low nonleaves either. The imposed zeros exclude additions between leaves. This proves correctness in the second branch.

### Why the first branch is safe

If there are no cuts in the setting of (3), any graph passing the first branch gives a feasible binary point of (30). Its high rows must have an edge by connectivity. Equation (31) forces the true neighborhoods in those rows, since the entries are binary. Equation (32) excludes all remaining additions. There are no leaves when there are no cuts and $n\ge3$. Thus any accepted answer is correct in the window.

It remains to justify (29) away from the window. In the range $np\ge(1+\epsilon)\log n$ of the earlier papers, take subsequences with either $np=n^{o(1)}$ or $np$ bounded below by a fixed positive power of $n$. In the former case [the sparse inverse rule](sparse-recovery.md#6-inversion-and-a-recovery-rule) is exactly (29), since the row of column averages satisfies $\bar pP^{-1}=\mathbf1^{\mathsf T}/n$. Its growing-degree assumptions hold with probability tending to one by [Section 10 there](sparse-recovery.md#10-random-graphs). In particular the target has no cut vertices.

In the latter case the estimates behind [the dense inverse rule](recovery.md#2-an-explicit-recovery-rule) hold with probability tending to one, including at $p\to1$. Indeed degrees have relative spread $O(\sqrt{(\log n)/(np)})=o(1/\log n)$ and every cut has at least $(np)/4$ times its smaller side in edges, by the binomial union bounds in that paper, giving the required Laplacian gap. That rule needs no codegree bound for a target already satisfying its mixing assumptions. In particular $P_{ij}=(1+o(1))/n$ off the diagonal. Let $B_0=(I-J/n)P^{-1}$. Equation (6) of that paper gives
$$
 \frac{n}{n-1}B_0=\operatorname{diag}(c_i)^{-1}(-L_H)+o(1)
$$
entrywise. The absolute column sums of $B_0$ are $O(n)$ since $c_i=(1+o(1))d_i/n$ and all degrees are comparable. The difference between $B_0$ and $S$ is a matrix with identical rows, each equal to
$$
 -(\mathbf1^{\mathsf T}/n-\bar p)P^{-1}
 =-(\mathbf1^{\mathsf T}/n-\bar p)B_0 .
$$
Its entries are $o(1)$ by the column bound. Thus the off-diagonal entries in each row of $S$ are within $o(1)$ of zero on nonedges and of $(n-1)/(nc_i)$ on edges. This latter number is at least $1-o(1)$. The half-maximum rule recovers all rows, and the true graph passes every test by (20).

The same subsequence argument as in Section 9 proves Theorem 2. $\square$

## 11. A reconstruction rule with one inverse

**Theorem 3.** The conclusion of Theorem 2 holds with a single matrix inversion and $O(n^3)$ further arithmetic operations and comparisons on exact numbers.

### The rule

Take $C=C_H$ from the zero columns, put $B=V(H)\setminus C$, $Q=P[B,B]$ and form
$$
 S=Q^{-1}-J/|B|.
$$
When $C=\varnothing$, first try (29) with all the tests of Section 10. Return that answer if accepted. This has already been proved safe in the window and correct with high probability in the denser regimes. If there is a cut or the first attempt failed, use the same inverse as follows.

* Use no cut-to-cut edges. Join $c\in C$ to the support of $P[c,B]Q^{-1}$. This is exact when $C$ is independent, the only case required below.
* Select $x\in B$ if $\max_iP_{ix}\le 1/n$. For a pair in $B$ with a selected endpoint $x$, include the edge when
$$
 S_{xy}>\tfrac12\max_{z\in B\setminus\{x\}} S_{xz}.
$$

Use either selected endpoint, for example the smaller label if both qualify. Include no edge between two unselected vertices of $B$. This uses only matrix multiplication and comparisons after the inversion. The inverse exists by the [cut-vertex result](cuts.md). To prove Theorem 3 it remains to justify this second step in (3).

### Two additional estimates in the window

Fix $\gamma=1/40$ in (11). This follows from (10) since $g_A(i)\ge1/4$, at least half the original neighbors of $i$ are surviving high vertices, their new eigenfunction values are at least $1/2$ eventually, and the inner product is at most two. The same reasoning gives
$$
 r_{A\cup\{i\}}-r_A\ge \gamma d_i
$$
when $A$ is a pair of low vertices and $i\notin A$. Removing any low vertices leaves the remaining high graph connected and each remaining low vertex attached. In the extra killing step at most one high vertex is removed. In particular all sets used here are allowed in (7) and (10).

In addition to the typical properties of Section 2, with probability tending to one we have
$$
 M_4=o(1),\qquad M_{\gamma/2}\le n^{o(1)},\qquad
 M_q=\sum_{i:\ d_i\ge1}\exp(-q d_i t_-).
\tag{33}
$$
Indeed for each fixed $q>0$,
$$
 \mathbb E M_q
 =n(1-p)^{n-1}\left[\left(1+\frac{p e^{-q t_-}}{1-p}\right)^{n-1}-1\right]
 \le e^{-a+o(1)}\left[e^{(1+o(1))d e^{-q t_-}}-1\right].
$$
This is at most $n^{o(1)}$ by $a\ge-C$ and $t_-\to\infty$. For $q=4$ we have $d e^{-4t_-}=64 b^2/d$. When $a\le(\log d)^2$ this tends to zero, and when $a>(\log d)^2$ it is $o(a)$ with $a\to\infty$. Thus $\mathbb E M_4=o(1)$. Apply Markov's inequality, for example multiplying $\max(1,\mathbb E M_{\gamma/2})$ by $\log n$ in the second bound. Excluding degree zero is important here.

Let $T=4t_-/\gamma$. For $A$ either a noncut singleton or a pair of low vertices, every vertex outside $A$ has $g_A\ge1/4$. By (7) and the increment bound, for $t\ge T$ the probability of also missing $i\notin A$ conditional on avoiding $A$ and ending at a prescribed vertex outside $A$ is at most $C_0 e^{-\gamma d_i t}$. Sum over $i$ using (33) and connectivity. Thus uniformly for such $A$, $u,v\notin A$ and $t\ge T$,
$$
 W_A(u,v,t)\ge c_0\pi_v e^{-r_A t}.
\tag{34}
$$
Here $c_0>0$ is fixed. The estimate requires no extension of the conditioned coverage bounds of Sections 4 and 5 to larger forbidden sets.

### Contraction of the square

Use $R_{ij}=R_i(j)$ and $\Gamma=\operatorname{diag}(c_i:i\in B)$. Define
$$
 L_*=\sqrt{\log n\cdot\log(d+M_{\gamma/2})},\qquad
 D_*=\{i:d_i t_-\le L_*\}.
$$
Then $L_*=o(\log n)$ and $L_*/\log(d+M_{\gamma/2})\to\infty$. All vertices in $D_*$ are low, hence belong to $B$. By (21),
$$
 \max_y R_y(B\setminus D_*)\le 5C_3 d M_{\gamma/2}e^{-\gamma L_*/2}=o(1).
$$
Also $\max_{y,j}R_y(j)=o(1)$, so $D_*$ has at least two vertices eventually.

For distinct $i,j\in D_*$ put $A=\{i,j\}$. The vertices are nonadjacent and $r_A T\le 4L_* T/t_-=o(\log n)$. Integrate (34) in the second line of (22) for all the $d_i d_j$ endpoint choices. Since $c_i\le d_i$ and $r_A\le 2(d_i+d_j)\le20d$, we obtain
$$
 R_i(j)\ge c_0 d_j e^{-r_A T}/r_A\ge n^{-o(1)}.
$$
For any fixed choice of $j\in D_*$ this gives
$$
 R^2(y,j)\ge R_y(D_*\setminus\{j\})
              \min_{i\in D_*\setminus\{j\}}R_i(j)\ge n^{-o(1)}
 \quad(y\in B).
$$
Consequently right multiplication by $R^2$ contracts zero-sum rows in $\ell^1$ by at most $1-\eta$ for some $\eta\ge n^{-o(1)}$. Indeed each row has a common summand $\eta e_j^{\mathsf T}$, which cancels against a zero-sum vector.

### The selected rows

All high noncut vertices are selected by (22a) and $r_x\ge\alpha d/2$, since $I_x\le e^{-r_x t_-}/r_x$. Conversely for a selected $x$, the first line of (22) integrated with (34) gives for any $i\ne x$
$$
 \frac1n\ge P_{ix}\ge c_0d_x e^{-r_x T}/r_x\ge (c_0/2)e^{-2d_x T}.
$$
Hence $d_x t_-\ge(\gamma/8)(\log n-O(1))$. This excludes leaves and (21) gives
$$
 \max_{j\in B}R_j(x)\le O(d)n^{-\gamma^2/8},\qquad c_x\le5d/n.
\tag{35}
$$
The lower bound on $P_{ix}$ from (34) applies to every noncut target. It also gives $\max_{i,j\in B} c_i/c_j\le e^{O((\log n)^2)}$ since $T=O(\log d)$ and $c_i\le5d$.

Set $p_*=|B|^{-1}\mathbf1^{\mathsf T}Q$. For $x\in B$, let $v$ be the zero-sum row solving $v(I-R)=e_x^{\mathsf T}-p_*$. The contraction gives, for $m=2\lceil(\log n)^3/\eta\rceil=n^{o(1)}$,
$$
 v=\sum_{l=0}^{m}(e_x^{\mathsf T}-p_*)R^l+\varepsilon,\qquad
 \|\varepsilon\|_1\le 4\eta^{-1}e^{-(\log n)^3}.
$$
By (22a), $(p_*)_j\le C c_j/d_j\le Cc_j$. Since $R$ is reversible for $c$, the same bound $Cc_j$ applies to $(p_*R^l)_j$ for every $l$. Reverse the terms from $e_x$ and use (35). For every selected $x$ and all $j\in B$,
$$
 \frac{c_x}{c_j}\left|v_j-\mathbf1_{\{j=x\}}\right|
 \le m\max_i R_i(x)+C(m+1)c_x+n^{-\omega(1)}
 \le n^{-\xi}
$$
for some fixed $\xi>0$, using that each row of $R^l$ is a mixture of rows of $R$ when $l\ge1$. For the last error term the factor $\eta^{-1}\exp(O((\log n)^2))$ is absorbed by $\exp(-(\log n)^3)$.

By (24), $R-I=\Gamma^{-1}K_H Q$. As $p_*Q^{-1}=\mathbf1^{\mathsf T}/|B|$, right multiplication of $v(I-R)=e_x^{\mathsf T}-p_*$ by $Q^{-1}$ gives $-S_{x,\cdot}=v\Gamma^{-1}K_H$. The absolute column sums of $K_H$ are at most $10d$. Consequently for selected $x$ and distinct $y\in B$,
$$
 c_x S_{xy}=-K_H(x,y)+o(1)=\mathbf1_{\{xy\in E(H)\}}+o(1).
$$
The last equality uses (23), where at most one indirect term occurs and it is at most $1/(\alpha d)$. Every selected vertex has an ordinary neighbor in $B$. A high one has many, and a low nonleaf has only high noncut neighbors. Thus the row threshold identifies all edges with a selected endpoint. Unselected vertices in $B$ are low and are pairwise nonadjacent. This proves the fallback rule in the window. The subsequence argument in Section 9 and the first-branch analysis in Section 10 now prove Theorem 3. $\square$

## Checks and limitations

The proof uses no enumeration. The [rational checker](verify_window_recovery.py) can be run with `python3 -ESB verify_window_recovery.py` in this directory. The [transcript](window-recovery.txt) covers the following tests.

* Six killed eigensystems of $K_{4,9}$ have rational principal eigenvectors. For nested surviving sets, the checker tests (10) with the additional marks summed, and compares the conditional rates in (15) with the transformed chain conditional on the jump count.
* On every labelled connected graph of orders three through five it checks the Green identity of Section 8. It uses the algebraic inverse $(I-W+\Pi)^{-1}-\Pi$ with $\Pi=\mathbf1\pi^{\mathsf T}$, which works on bipartite graphs too. Where the cut vertices are independent it also verifies the trace formula (24).
* To isolate the role of the exceptional leaf, take the Petersen graph with outer cycle $0,1,2,3,4$, star on $5,6,7,8,9$ with steps of two and matching $i,i+5$. Attach a leaf at 0 and root at 1. The outside set $D_0$ then induces two disjoint edges. Adding the edge $7,8$ connects it and leaves the leaf as the only neighbor without a link to $D_0$. On this modified graph the checker tests the potential transfer against all 512 choices of direct edges at the root. Nonnegativity at the other vertices is only a necessary condition for equality of the matrices.

The [implementation](reconstruct_random.py) reads a JSON array of exact probabilities, with fractions given as strings and labels numbered from zero. Run `python3 -ESB reconstruct_random.py --demo` for a clique with an attached leaf. It solves the linear program by rational simplex pivots and checks primal feasibility, dual feasibility and equality of the objective values. The pivot count of this particular implementation need not be polynomial.

The [end-to-end check](verify_random_rule.py) includes the optimizer, all labelled connected graphs of orders three through five, and additional inputs exercising both branches. The [transcript](random-rule.txt) records every success count, including failures on small graphs. The rule returns the correct graph on 331 of 728 labelled connected graphs of order five. Failure of the rule on a particular small input does not imply a second graph with the same matrix. For example, its output for the seven-cycle is the complete graph by the convention in Section 10.

The option `--one-inverse` switches to the second rule in Section 11. It recovers 136 of the 728 graphs of order five. The test also verifies recovery of a triangle with three leaves at one vertex, the complete bipartite graph $K_{3,3}$ and the cube. The single inverse gives a simpler complexity bound and can perform worse on small examples.

These examples test identities and geometric hypotheses at small orders. The theorem gives no effective order threshold. The classification of arbitrary connected graphs with coincident finishing matrices is still open here.
