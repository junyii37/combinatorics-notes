# Recognition at every diverging mean degree

**Research draft for independent review.** For a connected simple labelled graph $H$ let $P_H(x,y)$ be the probability that simple random walk starting at $x$ discovers $y$ last, with $x$ counted as visited. Say $H$ is *determined* if every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$.

**Theorem 1.** Suppose $H$ has the law of $G(n,p)$ conditioned on connectivity. If $np\to\infty$, the probability of determination is
$$
 1-p^{\binom n2}+o(1).
 \tag{1}
$$
There are no degree assumptions on the competitors.

By the corollary of [the forest argument](forest-recovery.md), abbreviated **F**, it suffices to prove determination with high conditional probability when
$$
 \Lambda=\log n,\qquad d=np\to\infty,\qquad d=o(\Lambda).
 \tag{2}
$$
Indeed one may pass to further subsequences on which $d/\Lambda$ has a limit in $[0,\infty]$. We use the connectivity and graph estimates of [the decorated path argument](decorated.md), abbreviated **D**, and two deterministic steps from [the pruning argument](pruned-recovery.md), abbreviated **P**. We write D(19), for instance, for a numbered equation of that paper.

The key probability estimate below bounds the chance of a particular penultimate label conditional on a specified last label. We expose bridge endpoints around many intervals of a walk. On an event of full coverage only a small fraction of those intervals is needed to certify that the remaining labels were seen. The other intervals can make the proposed penultimate visit too early. This permits an upper bound without a relative approximation to the probability of an entire cover.

## 1. Setup on the typical graphs

Keep $K=\lceil 2\Lambda/d\rceil$, $\alpha=10^{-10}$ and the high and low decomposition of D, with $U$ the low set and $H_0$ the high graph. In particular $K\le\Lambda$ eventually. Use the results of D, Section 3. The maximum degree $\Delta$ is at most $10\Lambda$, the degree sum $V\asymp nd$, the high graph has minimum degree $\alpha d$ or greater, and the normalized spectral gaps are bounded below by a constant on the high graph and by $c\Lambda^{-4}$ on the full graph. Every low component is a tree of size at most $K$, touching each high vertex at most once. We will use D(10), the external-degree witness bound, for a few more graph properties.

There are at least $n^{0.45}$ leaves at the ends of disjoint pendant paths of length $j=\lfloor K/4\rfloor\in[K/5,K/3]$, with all interior degrees two and distinct high roots. We call them selected leaves and use $D$ for this set here. None has a sibling leaf at its own parent. We give a direct proof to keep the recognition theorem independent of the distributional assertions in D.

Count ordered paths from a leaf to an outside root $b$, forcing the $j$ path edges and all absences touching the $j$ nonroot path vertices. Require $b$ high with no low neighbor in the remaining graph. By D(7) and D(11) the mean before this root test is
$$
 (1+o(1))\,n(d e^{-d}R)^j=n^{1/2+o(1)},\qquad
 R=\frac{\exp[-de^{-d}/(1-e^{-d})]}{1-e^{-d}}.
$$
The logarithmic errors in the label and absence factors are $O(K^2/n+K^2p+Knp^2)$. Conditional on each such prescription the remaining graph has the connected law on $n-j$ vertices. By exchangeability and D, Section 3, the closed low neighborhood in this graph has size at most $(1+\alpha d)|U_{\rm rem}|=o(n)$ with high probability. Hence the root test costs only a relative $o(1)$. Adding the path leaves that high graph unchanged and gives its root exactly one low neighbor. Distinct counted paths therefore have different roots, disjoint nonroot sets and neither root in the other nonroot set. Counting pairs with these restrictions and dropping the root tests, the same calculation with D(7) at $2j$ gives a second factorial moment at most $(1+o(1))$ times the squared mean. Chebyshev's inequality proves the assertion.

Every nonempty induced graph with minimum degree at least $\alpha d/4$ has diameter $O(\Lambda/\log d)$. The small-set edge bound of D implies that a ball of size $j$ growing to size $l\le m_0=\lceil n/d^{3/4}\rceil$ satisfies $\sqrt d\,l\ge\alpha d j/8$. After the balls exceed $m_0$ we use that two disjoint sets of $m_0$ vertices have a joining edge, since the conditional probability of failure is at most $(en/m_0)^{2m_0}e^{-p m_0^2}=o(1)$ by the decreasing-event bound D(9). Also any two labels have at most two common neighbors by counting three with D(9) at cost $O(n^5p^6)=o(1)$.

No cycle meeting the original low set has at most four high vertices. To see this, retain the low components met by the cycle in full. If there are $j$ low vertices in these components then $1\le j\le4K$, apart from a cycle wholly inside one low component which is already excluded. There are at most $j+4$ vertices total, with the $j$ external tests valid. The cyclic bound of D(10) costs at most
$$
 \sum_{j\ge1}5d(j+4)^2(10d)^{j+4}e^{-(1-\beta)jd}=o(1),
 \qquad\beta=10^{-5}.
$$
In particular between two high vertices there is at most one simple path with low interior and at least one low vertex.

Use $B,C$ for the noncuts and cuts, $L$ for the combinatorial Laplacian, $P=P_H$ and $Z=LP$. The path identity F(29) gives symmetry of $Z$, nonnegative entries off the diagonal and zero rows and columns at cuts. For $y\in B$ write
$$
 c_y=-Z(y,y)=\sum_{u\sim y}P_{uy}>0,\qquad
 R_y(x)=Z(y,x)/c_y\quad(x\ne y),\qquad R_y(y)=0.
$$
These rows are probability distributions. We will prove the following two bounds, uniformly on the indicated labels,
$$
\begin{aligned}
 R_y(x)&\le \exp(-\Lambda^{2-o(1)})
     &&(y\in B,\ x\text{ high}),\\
 \max_x R_y(x)&\le \exp(-\Lambda^{1-o(1)})
     &&(y\text{ high with no low neighbor}).
\end{aligned}
 \tag{3}
$$
The inequalities with $o(1)$ in exponents mean the corresponding estimates with each fixed positive loss in the power, eventually. Every high vertex without low neighbors is noncut, since the high graph stays connected after removing it and the low components keep their attachments.

## 2. Survival at a bounded number of marks

Give the walk jump rate $V$. Use $\pi_i=d_i/V$, killed kernel $K_A(t)$, principal rate $r_A$ and eigenfunction $g_A$ of mean one as in D, Section 5. We use the following direct extension of D(18) to $|A|\le n^{1/10}$,
$$
\begin{gathered}
 r_A\le 2\sum_{i\in A}d_i,\qquad
 \|g_A-1\|_\pi^2=O(\Lambda^4 r_A/V),\\
 \max_i g_A(i)\le 1+o(1),\qquad
 g_A(i)=\Pr_i(\tau_A>s_0)+o(1),\\
 K_A(i,j,t)=e^{-r_A t}\pi_j
 \left(\frac{g_A(i)g_A(j)}{\|g_A\|_\pi^2}+O(n^{-50})\right)
 \quad(t\ge s_0),\qquad s_0=\Lambda^{10}/V.
\end{gathered}
 \tag{4}
$$
Indeed $r_A=O(\Lambda n^{1/10})$ by the constant test, so the variance, interlacing and mixing bounds there still apply. The survival formula follows from the row sum at $s_0$ since $r_A s_0=o(1)$. The eigenfunction is zero at the marks. All estimates use continuous time unless stated otherwise.

### A minimum bound at high vertices

For $|A|\le2$,
$$
 \min_{z\notin A\ \mathrm{high}}g_A(z)\ge\Lambda^{-o(1)} .
 \tag{5}
$$
We give the details because the largest degree can greatly exceed $d$. On surviving high vertices first replace the values on the surviving lows by their harmonic extension from the high vertices and the zero marks, leaving those boundary values unchanged. The extension lies below $g_A$ by superharmonicity. The resulting trace on the surviving high vertices has symmetric nonnegative weights $w_{zu}$ off the diagonal and killing conductances $\kappa_z$ to the marks. In particular
$$
 \sum_{u\ne z} w_{zu}(g_A(u)-g_A(z))\le \kappa_z g_A(z).
 \tag{6}
$$
This follows from the Laplacian inequality at $z$, or by replacing each low neighbor by its first-boundary mean. Each ordinary high-high edge contributes one. A given mark can receive at most one indirect contribution from $z$, since two paths to it with low interiors would form a cycle with at most two high vertices. Each contribution is a probability at most one. Including possible direct edges gives $\kappa_z\le4$.

For $0\le t\le1/2$ let $S_t$ consist of surviving high vertices with $g_A\le t$. By (4), $|S_t|\le O(\Lambda^5)$. When nonempty, the ordinary high boundary to surviving high vertices has at least $\alpha d|S_t|/2$ edges by the small-set edge bound and the minimum high degree. Sum (6) over $S_t$. Internal terms cancel and all remaining differences on the left are nonnegative, with total weighted sum at most $4t|S_t|$. This rules out a minimum of zero, since every edge leaving $S_0$ would have a positive difference. For $t>0$ at least $\alpha d|S_t|/4$ of these ordinary edges end at values no more than $t(1+16/(\alpha d))$. Thus either the new threshold exceeds $1/2$ or the enlarged set has grown in size by a factor at least $\alpha\sqrt d/4$, using the small-set edge bound again. Iterating from the positive minimum reaches $1/2$ in $O(1+\log\Lambda/\log d)$ steps whenever needed. This gives a lower bound
$$
 \tfrac12 \exp[-O((1+\log\Lambda/\log d)/d)]=\Lambda^{-o(1)},
$$
as asserted.

A surviving low vertex connected to a surviving high vertex in $H-A$ has $g_A$ at least the bound in (5) divided by $(K+1)^2$. Indeed take a path of length at most $K$ to a surviving high vertex, stopping at the first one. Each marked vertex is met through at most one boundary edge of this surviving low component, by acyclicity. Use the path comparison of P, Section 6, grounding at most two edges on the path or into branches that touch the marks. For clarity, after normalizing the far endpoint to one, the comparison voltage at position $l$ is
$$
 w_l=w_0+\sum_{0\le j<l}(l-j)e_j w_j,
$$
with $e_j$ grounded edges at position $j$. Minimize the comparison by grounding the first edge into each affected side branch and extending constantly on every free branch. This gives a subharmonic comparison below $g_A$ after scaling. Expanding the recurrence gives $1\le w_0(1+K)^{\sum_j e_j}$, with $\sum_j e_j\le2$.

### Increments and a lower bound on the conditioning probability

Fix $y\in B$ and another label $x$. The increment identity P(18) gives
$$
 (r_{\{y,x\}}-r_y)\langle g_y,g_{\{y,x\}}\rangle_\pi
 =g_y(x)\sum_{z\sim x}g_{\{y,x\}}(z).
 \tag{7}
$$
Write $\delta_{yx}=r_{\{y,x\}}-r_y$. The inner product is $1+o(1)$ by (4). We have
$$
\begin{aligned}
 \delta_{yx}&\ge d\Lambda^{-o(1)} &&(x\text{ high}),\\
 \delta_{yx}&\ge K^{-1}\Lambda^{-o(1)}
                &&(y\text{ high with no low neighbor}),\\
 \delta_{yx}&\ge\Lambda^{-5} &&(y\in B,\ x\ne y).
\end{aligned}
 \tag{8}
$$
For the first use (5) at $x$ and at its at least $\alpha d-1$ surviving high neighbors. For the second, if $x$ is low, every low component keeps its high boundary under the single mark $y$. Thus $g_y(x)\ge\Lambda^{-o(1)}$ by superharmonicity. In the pair eigenfunction, compare on this low tree with zero at $x$ and the lower bound (5) at its surviving high boundary. The sum of the neighbor values at $x$ is bounded below by that boundary voltage divided by $K$, by retaining one path of length at most $K$ for the conductance. For the third, since $H-y$ is connected there is a path from $x$ to a surviving high vertex avoiding $y$, with no interior high vertex if $x$ is low. Apply the preceding low minimum bound at $x$ and at the first neighbor on this path after also killing $x$. Two factors $(K+1)^{-2}$ and (5) suffice.

We will compare probabilities to a very small conditioning event. Uniformly in $y\in B$ and $u\ne y$,
$$
 P_{uy}\ge e^{-\Lambda^{12}}.
 \tag{9}
$$
Indeed consider the transformed walk on $H-y$ with kernel
$$
 K^y(u,v,t)= e^{r_y t}K_{\{y\}}(u,v,t)\frac{g_y(v)}{g_y(u)} .
 \tag{10}
$$
It is stochastic by the eigenfunction equation. The same density holds on paths by telescoping. For this walk the chance to miss a specified $x\ne y$ by time $\Lambda^8$ is at most $\Lambda^{O(1)}e^{-\delta_{yx}\Lambda^8}$ by (4), the polynomial lower bound on $g_y$ and the pair kernel. Summing by (8) gives $o(1)$. Converting back by (10), using $r_y\le20\Lambda$, gives (9), since eventual discovery of $y$ after covering its complement makes it last.

## 3. Two coarse coverage bounds

Fix
$$
 t_0=10^{-6}K\Lambda,\qquad t_1=t_0/2,\qquad
 M=\lfloor n^{1-\omega_0}\rfloor,\qquad \omega_0=10^{-10}.
$$
For the original walk uniformly in its start, both of the following probabilities are at most $e^{-\Lambda^{15}}$ for all sufficiently large $n$,
$$
\begin{gathered}
 \Pr(\text{at most two labels remain unseen at }t_0),\\
 \Pr(\text{more than }M\text{ labels remain unseen at }t_1).
\end{gathered}
 \tag{11}
$$
Only coarse separation of these events from (9) will be needed.

### Too many unseen labels

Assign each low component to one high boundary vertex, partitioning all labels into groups, each with one high vertex and at most $K\Delta$ low vertices. Choose $h=\lceil\Lambda^{18}\rceil$ labels in distinct groups, forming a set $A$. We claim $r_A\ge h/(2K)$. Indeed use (4) and D(19). The high mean is $1+o(1)$ by (4). Retain for each low target its path to its assigned high vertex, length at most $K$, and the term of the high energy inequality at that vertex. For a high target use that term directly. All paths are disjoint and the high terms are distinct. The argument of D(20) gives a total lower bound $(1-o(1))h/(K+O(1/d))$, as claimed. Thus the probability to miss this whole set is at most $2 e^{-h t_1/(2K)}$ by (4).

More than $M$ unseen labels imply at least $\lfloor M/(1+K\Delta)\rfloor$ groups with an unseen label. Count their $h$-subsets choosing one such label per group. By expectation the second probability in (11) is at most
$$
 \frac{\binom n h\,2 e^{-h t_1/(2K)}}
      {\binom{\lfloor M/(1+K\Delta)\rfloor}{h}}
 \le 2\exp\big[h((\omega_0+o(1))\Lambda-10^{-6}\Lambda/4)\big],
$$
which suffices.

### Almost complete coverage too soon

Let $a_{ij}=\Pr_i(\tau_j\le s_0)$ in the original walk, allowing time zero. Then $\sum_j a_{ij}\le1+Vs_0$ by the expected number of jumps. Given the start $u$, choose a subset $S$ of the selected leaves of size $\lfloor n^{1/20}\rfloor$ such that
$$
 a_{ui}\le n^{-1/10}\quad(i\in S),\qquad
 a_{ij}\le n^{-1/10}\quad(i,j\in S,\ i\ne j).
 \tag{12}
$$
Exclude first the at most $n^{1/10}(1+Vs_0)$ bad labels for $u$. On the rest put an undirected edge if either directed bound fails. Every induced subgraph has average degree at most $2 n^{1/10}(1+Vs_0)$ by the row bound. Greedy selection of a minimum-degree vertex and deletion of its neighbors therefore gives more than the required number, from at least $n^{0.45}/2$ available vertices.

Observe only the successive discoveries in $S$. At the start of each gap let $z$ be the start $u$ or the label just discovered, and $A$ the remaining labels in $S$. At elapsed gap time $b$ the instantaneous conditional discovery rate at $i\in A$ is
$$
 \frac{\sum_{v\sim i}(V/d_v)K_A(z,v,b)}
      {\sum_v K_A(z,v,b)}.
 \tag{13}
$$
This is F(23) with no initial killing. For $b\ge s_0$ the rate is at most $20/K$. In fact $g_A(z)=1+o(1)$ by (4), (12) and the union bound. After extracting the exponential in (4), the ratio is therefore $g_A(v)+O(n^{-40})$ at the sole neighbor $v$ of $i$, since the mean of $g_A$ is one. Along the marked tree of $i$, $g_A$ equals the harmonic interpolation from zero to the high root up to $O(\Lambda^{O(1)}n^{1/10}/V)$ uniformly. To see this, before reaching the leaf or root the eigenfunction differs from its neighbor average by $O(r_A/V)$ by (4). The expected steps to that boundary are $O(K^2\Delta)$ by the grounded inverse bound of P, Section 11. Indeed every diagonal of the inverse grounded Laplacian is at most $K$ by retaining a path to the boundary in the energy, hence every entry is at most $K$ by positive definiteness. Telescope the discrepancies up to the boundary. The harmonic function is linear on the path and constant on side branches. Since the length is at least $K/5$, the rate bound follows.

For the first $s_0$ of a gap the chance of any discovery is at most $|S|n^{-1/10}=o(1)$ by (12). Thus the integral of (13) for one label there is at most $2n^{-1/10}$, by the gap survival denominator. There are at most $|S|+1$ gaps. Up to time $t_0$ or its own discovery, each label therefore has cumulative rate at most
$$
 20t_0/K+2(|S|+1)n^{-1/10}\le 10^{-4}\Lambda.
$$
Use independent mean-one exponential thresholds for these cumulative rates, as in F, Section 6. This realizes the gap laws because the next time and label have the survival and density obtained by integrating their conditional rates. After each discovery the other residual thresholds remain independent exponentials by memorylessness. If all but two of $S$ were seen by $t_0$ then all but two thresholds were below $10^{-4}\Lambda$. The probability is at most
$$
 |S|^2(1-n^{-10^{-4}})^{|S|-2}\le e^{-\Lambda^{15}}.
$$
This proves (11).

## 4. Resampling the centers of bridges

Here is a conditional comparison for independent random objects. Let $Q$ be an event for $k$ independent objects. Suppose that on $Q$ there is always a set of at most $m<k$ of the objects such that retaining their realized values suffices for $Q$, regardless of changes in all the other objects. For each object specify an event of probability at least $p_*$ depending only on that object. Then
$$
 \Pr(Q,\ \text{none of the specified events})\le
 (1-p_*)^{k-m}\Pr(Q).
 \tag{14}
$$
We use this for finite choices of certificates, with a measurable choice such as the first in a fixed ordering. If a specified event has probability one the result is immediate. Otherwise generate each object independently conditional on the failure of its own event. To obtain the unrestricted product law, independently replace each object by a fresh sample conditioned on its event with its original event probability $p_i$. When $Q$ held before the replacements, it still holds if no certified object was replaced. Hence the probability of $Q$ under the product law is at least its probability conditional on all failures times
$$
 \min_{I:\,|I|\le m}\prod_{i\in I}(1-p_i).
$$
Multiplying by the product of all failure probabilities proves (14).

### A hitting probability for every bridge

Fix $y\in B$, $x\ne y$. In the walk killed at $y$, consider a bridge of length $3s_0$ between any two surviving labels, conditioned on those endpoints and survival throughout. Its law is unchanged under (10). The transformed walk is reversible with stationary distribution
$$
 \pi^y_i=\pi_i g_y(i)^2/\|g_y\|_\pi^2.
$$
By (4) and the polynomial lower bound on $g_y$, its transition probabilities at $s_0$ and $3s_0$ are $(1+O(n^{-40}))\pi^y_i$ at each endpoint $i$. The probability of any path event in the middle $s_0$ of the bridge is consequently at least half its probability in the stationary transformed walk over $s_0$. Indeed prepend and append the mixing intervals and divide by the transition probability at $3s_0$. This comparison is multiplicative even for very small event probabilities.

The stationary transformed probability of avoiding $x$ throughout that middle interval is at most $e^{-\delta_{yx}s_0}$. By (10) it equals
$$
 \frac{e^{r_y s_0}}{\|g_y\|_\pi^2}
 \langle g_y,K_{\{y,x\}}(s_0)g_y\rangle_\pi ,
$$
using the kernel extended by zero. Its operator norm bound gives the claim. Since $\delta_{yx}\le40\Lambda$, the probability of a hit of $x$ in the middle of each bridge is at least
$$
 \tfrac12(1-e^{-\delta_{yx}s_0})\ge \delta_{yx}s_0/4.
 \tag{15}
$$

### Conditioning on the last label

For each $u\sim y$ let $Q_y$ mean that the walk starting at $u$ has final discovery $y$. Write $J_x$ for the event its penultimate discovery is $x$. The identity
$$
 Z(y,x)=\sum_{u\sim y}\Pr_u(Q_y\cap J_x)
 \tag{16}
$$
follows directly from F(29). In the event there, start at $y$, take the first step to $u$ and require that all labels other than $y,x$ be visited before first reaching $x$, without returning to $y$. With a fresh start at $u$ that means $x$ is penultimate and $y$ last, since after $x$ the eventual visit to $y$ is certain. The first-step factor is cancelled by $d_y$.

Partition the start of $[t_1,t_0]$ into $k=\lfloor(t_0-t_1)/(3s_0)\rfloor$ consecutive bridges of length $3s_0$. Then $k=n^{1-o(1)}$ and $M=o(k)$. By (11), except on an event of unconditional probability at most $2 e^{-\Lambda^{15}}$, the following are necessary on $Q_y\cap J_x$.

* By $t_1$ at most $M$ labels remain unseen.
* The first hits of $x$ and $y$ are after $t_0$. Indeed if $x$ has already been seen, at most one label can be left unseen on this event.

Expose the path outside the bridges and all their endpoints. Discard cases with a visit to $y$ before or at $t_0$ outside those bridges or with more than $M$ labels unseen at $t_1$. Require the bridges to avoid $y$. Given the exposed data and this requirement, the bridges are independent with the laws just considered. This follows by the Markov property and conditioning on a separate avoidance event in each interval. One may sample the outside future from the last bridge endpoint to the first subsequent hit of $y$. That future is part of the fixed outside data.

Now $Q_y$ is the requirement that every label other than $y$ be covered before that outside first hit. All but at most $M$ labels have been seen by $t_1$. For a successful trajectory, retain one bridge witnessing a visit to each required label that is not already covered outside the bridges. This certifies $Q_y$ with at most $M$ retained bridges. Apply (14) with a middle hit of $x$ as the specified event. The exceptional events in (11) are charged separately at their unconditional probabilities. There is no further conditioning on their complements in the bridge comparison. The necessity of no such hit and (15) give, after integrating the outside data and avoidance requirement,
$$
 \Pr_u(Q_y\cap J_x)
 \le \exp[-(k-M)\delta_{yx}s_0/4]\,P_{uy}
      +2e^{-\Lambda^{15}}.
 \tag{17}
$$
The integration for the first term only restricts $Q_y$, so it is bounded by the full $P_{uy}$. Nothing in this step prescribes which of the later discoveries must occur in which interval.

Since $(k-M)s_0\gtrsim K\Lambda$, divide by (9) for the additive term and use (8). Summing (17) over $u$ and using (16) proves (3). Here $dK\ge2\Lambda$ gives the stronger first exponent.

## 5. Keeping all terminals away from cut neighbors

We give the needed enlargement in detail. Start with $U_1$ consisting of the vertices at ordinary distance at most two from $U$. Enlarge it one vertex at a time whenever an outside vertex has fewer than $\alpha d/2$ neighbors still outside. Denote the resulting set by $W$ and write $Y=V(H)\setminus W$. With high conditional probability the following hold.

1. $|W|=o(n)$ and $Y$ has internal minimum degree at least $\alpha d/2$. Every member of $Y$ has only high noncut neighbors and is itself a high noncut.
2. Every component of $H[W]$ is a tree of diameter $O(K)$ and size $O(K\Lambda^2)$.
3. No cycle meeting $W$ has at most four vertices in $Y$. The edges meeting $W$ form a forest $\mathcal F$ whose trees have size $O(K\Lambda^3)$ and meet $Y$. Include isolated terminals as one-vertex trees.

For the proof use (10) of D with marks in $U$. Exclude any connected witness with $K<j\le\Lambda^4$ marks and at most $100j$ vertices, and any cyclic witness with $1\le j\le\Lambda^4$ marks and at most $100j$ vertices. Only sizes of order at most $\Lambda^3$ will be needed, so impose also the vertex cap $\Lambda^4$ in these exclusions. Indeed the connected bound sums to at most
$$
 \sum_{j>K}100j\,n (10d)^{100j}e^{-(1-\beta)jd}=o(1)
$$
as $Kd\ge2\Lambda$ and $\log(10d)=o(d)$. For the cyclic witnesses take the sum from one, replacing $n$ by $d(100j)^2$. It is still $o(1)$. Also $|U_1|=o(n)$ with high probability. For each vertex within two steps of a low vertex retain an entire low component and a shortest path of at most two more vertices. With $j$ low vertices the expected count on the original component size event is bounded in total by
$$
 n\sum_{j\ge1}3(j+2)(10d)^{j+2}e^{-(1-\beta)jd}=o(n).
$$
Use Markov's inequality.

Assign the vertices of $U_1$ to the lows by a simultaneous breadth-first forest rooted at $U$, with depth at most two. Contract the assigned trees. Each current component during enlargement, with $j$ original lows and $r$ vertices added after $U_1$, contracts to a connected multigraph on $j+r$ nodes. Retain a spanning tree of its links. If it has a cycle retain one extra link, including a possible loop or parallel edge. Lift each link by keeping its endpoints and their paths to their assigned roots. This uses at most $5(j+r)+4$ vertices, keeping all original lows of the component, and preserves a cycle when required. All these lows satisfy the external degree tests after the reduction since every original low component is retained in full. A cycle of the original graph gives an extra link in the contraction because the contracted edges formed a forest.

At the initial stage, if a component has more than $K$ original lows choose a connected collection of entire original low components with low count $K<j\le2K$. This is possible by adding one such component at a time in the connected quotient, contracting the assigned trees and then each original low component. Retain their assigned trees and the links needed for connectedness. The preceding reduction gives an excluded witness. Thus $j\le K$ initially, and the cyclic exclusion gives acyclicity. Every newly added vertex has at least $\alpha d/2$ neighbors in the old set, by the minimum degree of the original high graph. In any tree component this forces $r\le j-1$, since each addition merges at least two pieces. At a first failure of either acyclicity or $j\le K$, at most $10\Lambda$ old components merge, so $1\le j\le10\Lambda K$ and $r\le j+1$. The reduction contradicts one of the two exclusions. These facts give $|W|\le |U_1|+|U|=o(n)$, sizes $O(K\Lambda^2)$ and diameters $O(K)$ by lifting paths in the contracted trees.

A cycle through $W$ with at most four vertices in $Y$ uses at most four whole components of $H[W]$ after completing each touched component. Include its outside vertices and apply the reduction treating them as extra singletons. This gives at most $5(2j+4)+4\le100j$ vertices with $1\le j\le4K$, a contradiction. For the forest assertion consider the incidence multigraph between whole components of $H[W]$ and the vertices of $Y$. In any connected part at most $K$ original lows occur. Otherwise choose connected component nodes joined through terminals with total low count $K<j\le2K$, using at most $j-1$ joining terminals. The same reduction gives a forbidden connected witness. An incidence cycle, including a parallel pair, uses at most $j$ terminals after including all its component nodes with their $j$ lows. Reduction gives a forbidden cyclic witness. This proves the forest assertion and size bound by the maximum degree, and connectivity supplies a terminal in each tree.

Finally the degree on $Y$ holds by construction. Every vertex of $Y$ and each of its neighbors is high and has no low neighbor, by the two initial layers. These vertices are noncuts as noted in Section 1. This proves all three properties.

## 6. Identifying every terminal row

Let $G$ be an arbitrary connected simple competitor with $P_G=P$. By the cut reconstruction of P, Section 10, all incidences at cuts agree. For clarity, the zero columns identify the cuts. There is a cut since the selected leaves have parents. The support of $Z[B,B]$ is connected, since noncuts in different components of $H-c$ for any cut $c$ have a positive entry by the path identity. Removing those two vertices leaves the rest connected, by stopping paths from their respective components at $c$. Each such component has a noncut by a spanning-tree leaf. As in P this gives invertibility of $Q=P[B,B]$ and the common first-hit matrix $P[\cdot,B]Q^{-1}$. The ratio and inverse calculation of F, Section 8 then fixes the cut incidences.

Use $K_H,K_G$ for the trace Laplacians on $B$ of F(35) and write $w_H,w_G$ for their conductances. The trace has an edge when there is a path with only cuts in the interior. The indirect terms through cuts in both graphs agree. For $x\in Y$ there are no incident cuts in either graph, so $w_H(i,x)$ and $w_G(i,x)$ are ordinary zero-one adjacency entries. In $H$ the trace neighbors $N$ of $x$ are all high noncuts. Put $E=Y\setminus(N\cup\{x\})$. It is nonempty and every $z\in Y\setminus\{x\}$ has at least $\alpha d/2-3$ ordinary neighbors in $E$ by the common-neighbor bound. Thus $E$ has ordinary diameter $O(\Lambda/\log d)$.

Every surviving vertex of $B\setminus(N\cup\{x\})$ reaches $E$ by an ordinary path of length $O(K)$ in $H-(N\cup\{x\})$. Indeed a component there lying wholly in $W$ would have exits only in $N$. Two distinct exits would form a forbidden cycle through $W$ with the two edges to $x$, and a single exit would make that neighbor a cut. Thus each component meets $E$, and a path up to its first contact with $E$ uses at most the diameter of one tree of $H[W]$ plus one.

As in P, Section 10, solve $K_Hu=K_G e_x$ and translate and scale to obtain
$$
 u_x=1,\qquad \max_{i\ne x}u_i=0,\qquad
 K_Hu=b_xK_G e_x,\qquad b_x>0.
$$
The maximum is strict at $x$ before normalization. Otherwise it propagates by the nonpositive right side throughout the trace with $x$ deleted, connected because $x$ is noncut, contradicting a strictly negative entry there. Symmetry in F(36) gives $Z[B,B]u=b_x Z_G[B,B]e_x$. Let $f_i=-u_i\ge0$ off $x$ and take $y\ne x$ with $u_y=0$. Then
$$
 \sum_{i\ne x} R_y(i) f_i\le R_y(x)\le e^{-\Lambda^{2-o(1)}}.
$$
The total $R_y$ mass on all high labels is at most $n e^{-\Lambda^{2-o(1)}}=o(1)$ by (3). Some low noncut $j$ has $R_y(j)\ge1/(2n)$. In particular $j$ is outside $N$, and $f_j\le e^{-\Lambda^{2-o(1)}}$.

The exact equation at $i\ne x$ is
$$
 \sum_{z\ne i,x}w_H(i,z) f_z
 =\deg_{K_H}(i) f_i+w_H(i,x)-b_x w_G(i,x).
 \tag{18}
$$
Outside $N\cup\{x\}$ the final two terms together are nonpositive. Propagate from $j$ to $E$, throughout $E$, then back along the paths to every other vertex outside $N\cup\{x\}$. When an ordinary path of length $l$ is compressed through cuts, the product of losses is at most $\Delta^l$. Indeed a segment of length $a$ with cut interiors gives trace conductance at least $\Delta^{-(a-1)}$ by following that very segment from its first cut. The trace degree in (18) is at most $\Delta$. Multiply over the segments. Thus the total logarithmic loss is
$$
 O((K+\Lambda/\log d)\log\Lambda)\le O(\Lambda\log\Lambda),
$$
negligible against $\Lambda^{2-o(1)}$. This uses actual path lengths, avoiding a quadratic loss in $K$.

One more ordinary step from $E$ handles $N\cap Y$. For $i\in N\cap W$ use a trace edge. The trace without $x$ is connected, so $i$ has some trace neighbor other than $x$. It cannot be in $N$, since a path through cuts or a direct edge between members of $N$ that meets $W$ gives a forbidden cycle with their two ordinary edges to $x$. A simple path supplying this trace edge has length $O(K)$ by the diameter of $H[W]$, since all cuts lie there. Hence (18) propagates the bound to $i$ as well.

We have proved $f_i\le e^{-\Lambda^{2-o(1)}}$ for all $i\ne x$. At every neighbor in $N$, (18) forces $b_x w_G(i,x)=1+o(1)$, so these edges persist and $b_x=1+o(1)$. At every other label off $x$ it gives $b_xw_G(i,x)=o(1)$, excluding additions. This fixes every row at $Y$.

## 7. The integer tests on the remaining forest

The argument of P, Section 11 applies with $W$ as enlarged set and $Y$ as terminals. We record the quantitative inputs. Write $A'=L_G-L$. It is supported away from $Y$ and cuts, and $A'P$ is symmetric by the last-discovery identity. Thus its columns at $Y$ vanish. The symmetric Green matrix
$$
 T^0_{ij}=\frac1{2d_j}\sum_{l\ge0}
 \big(((I+W_H)/2)^l(i,j)-\pi_j\big)
$$
uses $W_H$ for the jump matrix. Its norm is $O(\Lambda^4)$ by the full gap, and the series past $\lceil8\Lambda^{10}\rceil$ has norm $O(n^{-50})$. For $y\in Y$, equation P(31) gives
$$
 q_i(y)=\frac{\sum_z\pi_zP_{zy}-P_{iy}}{c_y}
       =T^0_{iy}-\sum_z R_y(z)T^0_{iz}
       =T^0_{iy}+\Lambda^{-\omega(1)},\qquad A'q(y)=0.
$$
Indeed (3) bounds $\|R_y\|_2$ by the square root of its largest entry, which absorbs every polynomial loss in $\Lambda$.

At every $i\in W$ there is a $y\in Y$ with $T^0_{iy}\ge\Lambda^{-O(1)}$. Use its tree component in $H[W]$ of size $s=O(K\Lambda^2)$. The grounded inverse has entries at most $s$ by the path estimate in Section 3, so the expected lazy first hitting time of $Y$ is at most $20s^2\Lambda=O(\Lambda^7)$. With probability at least half there is a hit by $40s^2\Lambda$ steps, and at most $10s\Lambda$ labels can be the first terminal. Thus some terminal has the required occupation lower bound after division by $2d_y$, subtraction of the stationary part up to the truncation and use of the series tail.

The norm bound leaves only $\Lambda^{O(1)}$ indices $z$ with $|T^0_{zy}|\ge T^0_{iy}/2$. All other differences $q_i(y)-q_z(y)$ are positive and at least $\Lambda^{-O(1)}$. The equality $A'q(y)=0$ bounds the number of these other terms along edges of $G$ at $i$ by a polynomial, since the contributions of the exceptional terms and the sum along the edges of $H$ are polynomially bounded. Thus every row of $A'$ has polynomial absolute sum, with no prior restriction on $G$.

For the transpose $a$ of any row set $v=T^0a$. We have $Lv=a$ by the zero sum, and the approximation above gives $|v_y|\le\Lambda^{-\omega(1)}$ on $Y$. Any integer function $f$ on one tree of $\mathcal F$, extended by zero, bounded by its size and harmonic on $W$, has $Lf$ supported on $Y$ and of polynomial absolute sum. Hence
$$
 a^{\mathsf T} f=v^{\mathsf T}Lf=\Lambda^{-\omega(1)}.
$$
The integer on the left vanishes. These are exactly the integer tests in F, Section 10. The induced graph on $Y$ remains connected after a vertex deletion by its minimum degree and Section 1. Thus the terminal spanning subtrees together with that graph remain connected after one deletion, and all pendant attachments and their internal vertices are cuts. Tree indicators exclude extra edges between trees. Projecting onto each terminal path and summing the Laplacian currents across each level forces the edges of the spanning subtree, leaving only additions between leaves in a common projection class. The distinct-parent excursion comparison of F excludes additions between different parents. Its final sibling comparison uses just one leaf without a sibling, supplied here by any member of $D$. These are exact comparisons, independent of the sizes of the trees. This proves $G=H$ and hence (1). $\square$

## 8. A polynomial reconstruction rule

The comparison above also allows a two-stage linear programming algorithm. The second-stage projection test uses the idea of a companion linear programming argument for the pruned forest. We give the details, including a way to find enough rows without being told the high set.

**Theorem 2.** If $np\to\infty$, a single algorithm given only $P_H$ recovers $H$ with conditional probability tending to one in time polynomial in the length of the exact rational input.

Here the statement concerns exact bit complexity, without a bound in terms of $n$ alone on the cost of preparing that input. The [four-inverse rule](terminal-recovery.md) remains available in the range of [the fixed-multiple result](constant-loglog.md) when counting arithmetic operations instead.

### Algorithm

Compute the set $C$ by zero columns. For $|C|^8<n$ use [the one-inverse rule](conditional-recovery.md). Otherwise perform the two inversions for cut recovery of F, Section 8, obtaining all incidences at cuts and the indirect trace terms $k_{ij}$ for $i\ne j$ in $B$. Set $b=\lceil\log_2 n\rceil$.

Take a symmetric array of variables $a_{ij}=a_{ji}\in[0,1]$ off the diagonal, with $a_{ii}=0$. Use $L_a$ for its weighted Laplacian. Impose
$$
\begin{gathered}
 1\le\sum_j a_{ij}\le20b,\qquad
 L_a P=(L_a P)^{\mathsf T},\qquad
 (L_aP)_{ij}\ge0\quad(i\ne j),\\
 a_{ij}\ \text{fixed at the known incidences on cuts},\qquad
 a_{ij}=0\quad(i,j\in B,\ i\ne j,\ k_{ij}>0).
\end{gathered}
 \tag{19}
$$
These are linear constraints. In the first stage, independently for each pair find the minimum and maximum possible $a_{ij}$ in (19). Fix the edge present at value one if its minimum exceeds $1/(100b)$ and absent at value zero if its maximum is below $1/2$. Impose all those decisions simultaneously in (19). In the second stage find the new maximum separately for each pair. Return the graph of pairs with maximum greater than $3/4$. Inconsistent decisions, singular inversions or infeasibility can be reported as failure.

There are $O(n^2)$ rational linear programs of polynomial size. Equivalently the threshold tests may use rational feasibility of additional weak inequalities, using the margins proved below. Rational linear programming is polynomial in the input length by the ellipsoid theorem, see for example [Aspvall and Stone](https://pages.cs.wisc.edu/~cs787-1/AspvallStone.pdf). The two matrix inversions and the earlier branch also have polynomial bit cost by rational elimination. One may clear denominators and bound the lengths of minors by the determinant expansion. The thresholds and cut formulas use only boundedly many layers of sums, products and quotients of these entries.

### Why the first stage fixes all terminal rows

Work first under (2). The true graph is feasible, since a path with cut interiors and an additional direct edge would close a cycle through $W$ with at most two terminals. In particular all the forced decisions are correct. We assert that for each true terminal $x\in Y$, every one of its edges is forced and every nonedge at it is excluded.

Indeed for a feasible array the trace $K_a$ on $B$ is well-defined by the fixed cut rows. It has the same indirect terms because those depend only on cut incidences. The first-hit calculation gives $K_a Q=(L_aP)[B,B]$, which is symmetric with nonnegative off-diagonal entries. These are the only sign and symmetry conditions used in Section 6. The vector $K_a e_x$ is nonzero since $x$ has no cut neighbors and has weighted degree at least one. No connectivity of the candidate array is required. The same normalization of the potential and propagation through the true graph therefore gives, uniformly over feasible arrays and $i\ne x$ in $B$,
$$
 b_x a_{ix}=\mathbf1_{\{i\sim_H x\}}
              +O\big(\exp(-\Lambda^{2-o(1)})\big).
 \tag{20}
$$
The scale $b_x$ can depend on the array. Any true edge and $a_{ix}\le1$ give $b_x\ge1-o(1)$. Summing over the row and using weighted degree at least one gives $b_x\le\Delta+o(1)$, since even $n$ times the error tends to zero. This proves the first-stage assertion. In particular the rule never has to identify which labels belong to $Y$.

### Why the second stage fixes the remaining edges

For each remaining feasible array take $A'=L_a-L$. It is zero on the true terminal rows and columns, and its absolute row sums are $O(\Lambda)$ by (19). Section 7 therefore gives
$$
 \|A'f\|_\infty\le\Lambda^{-\omega(1)}
 \tag{21}
$$
for every integer tree test there, uniformly over feasible arrays. Here we retain the error before invoking integrality. For the indicator of a tree of $\mathcal F$, any new weight from a vertex of that tree to another tree is at most this error by nonnegativity, after cancelling common edges inside $Y$.

Within one tree take the integer coordinate $f$ on a path between terminals, extended constantly along all branches and by zero off the tree. For each positive integer level along the path sum (21) over the vertices with $f$ at least that level. There are at most polynomially many in $\Lambda$, so the total error is $o(1)$. The fixed edges internal to $Y$ cancel. In $H$ the remaining total current across the level is one. All contributions in $a$ are nonnegative, with total at most $1+o(1)$.

Project vertices onto the minimal subtree spanning the terminals. If the projections are at distance at least two, take a terminal path containing both projections. A candidate edge between the two vertices crosses a level with drop at least two, so its weight is at most $1/2+o(1)$. For adjacent projections use the corresponding level of such a terminal path. If the original edge there touches a cut or a terminal it already contributes one in the array, leaving at most $o(1)$ for any false edge. Otherwise both projection classes are singletons since neither endpoint has a pendant branch. Then the only pair between them is the true edge. Finally two distinct noncuts of $W$ with equal projection in one tree must both be leaves of its pendant part. Their joining path has only cut interiors, so their pair is forbidden by (19). This argument includes a tree with one terminal. Thus every false pair has maximum at most $1/2+o(1)$ and every true pair has maximum one, proving the second-stage rule.

### Combining the ranges

Under (2) the first branch is not needed, since at least $n^{0.45}$ selected leaves have distinct cut parents. For a fixed-ratio range
$$
 \rho_0\Lambda\le d\le(19/20)\Lambda
$$
with any fixed $\rho_0>0$, use the graph bounds of D, Section 3 and Sections 1 and 5 here. Their degree, component, witness, spectral and diameter arguments hold unchanged: $K$ is now bounded with $Kd\ge2\Lambda$, and the maximum degree bound uses $ed/(10\Lambda)\le e/10$. Replace the existence of the selected leaves by the leaves of F, Section 3, ensuring cuts and a leaf without siblings. For (3) use F(33) with the low-degree constant of F chosen smaller than $\alpha$. Each high vertex here has ordinary degree at least $\alpha d$, so the first bound of F(33) gives $e^{-\Omega(\Lambda^2)}$ at each such column since the lower time there is $\Omega(\Lambda)$. The other bound $n^{-\xi}$ in F(33) suffices for the Green estimate. No estimates of Sections 2–4 here are then needed. This proves the linear programming rule throughout the fixed-ratio range.

Below $(3/4)\Lambda$ within this range F(8) puts the graph in the linear programming branch with high probability. Between $(3/4)\Lambda$ and $(19/20)\Lambda$ both branches work, and above $(19/20)\Lambda$ F, Section 12 gives $|C|^8<n$ with high probability and the earlier one-inverse theorem applies. The same subsequence argument as for (1) proves Theorem 2. $\square$

## 9. Implementation and finite checks

The [reference implementation](reconstruct_diverging.py) accepts the same rational JSON format as the [terminal rule](reconstruct_terminal.py). Run `python3 -ESB reconstruct_diverging.py < input.json` with the cut and conditioning scripts available in the same directory. It uses an exact two-phase simplex solver with Bland pivots for small examples. The polynomial bit bound of Theorem 2 uses a polynomial-time rational linear programming solver. No complexity guarantee for this particular simplex implementation is intended.

Run `python3 -ESB verify_diverging.py` for the [checks](verify_diverging.py). The [transcript](all-diverging.txt) includes 2,040 certificate comparisons on three Bernoulli coordinates, 196 rational linear objective checks and 15,040 instances of the oriented identity (16). The latter use the exact joint law of the final two discoveries obtained independently by solving equations on visited sets on every connected labelled graph of orders three through five. Among these graphs the linear programming branch is tried on 252 cases, returning the correct graph on 192 cases and reporting failure on the other 60. The transcript also records examples on cycles with two attached leaves through order nine, including an incorrect output at order six. These tests illustrate individual identities and limitations at finite order.
