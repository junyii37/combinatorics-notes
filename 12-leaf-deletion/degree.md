# Bounded-degree counterexamples under uniform leaf deletion

This continues the [growing-core argument](growing.md). It gives trees of maximum degree three beating the path at every sufficiently large size. The matching lower bound concerns the specified class of cores. The construction itself gives an upper bound for the minimum among all subcubic trees.

## 19. A fixed degree bound

For an integer $d\ge3$ let $q=d-1$ and put
$$
C_d=\frac{q(q^4+4q^3+4q^2+4q+1)}
{(q-1)(q+1)^2(q^2+q+1)}.
\tag{45}
$$
We first take $k=1$, so $D_1(T)$ is the coincidence probability, $R=(3N/(8\log N))^{1/3}$ and $V=3^{1/3}(\log N/N)^{2/3}$.

**Theorem 5.** Every sequence of trees in the setting of (39) with maximum degree at most $d$ satisfies
$$
D_1(T)\ \ge\ (1-o(1))\, C_d^{1/3}V.
\tag{46}
$$
There is a sequence attaining this bound asymptotically, with a tree at every sufficiently large number of edges. In particular $C_3=146/63$. At every sufficiently large size $n$ in edges there are trees of maximum degree three with
$$
D_1(T)\sim (146/21)^{1/3}(\log n/n)^{2/3}
=o\big(D_1(P_{n+1})\big).
\tag{47}
$$
Indeed the path probability is $\binom{2n}{n}/4^n\sim1/\sqrt{\pi n}$. Thus counterexamples to path minimality exist even with the smallest possible maximum degree of a nonpath tree.

### A branching inequality

Suppose a subtree of mass $p$ splits into child subtrees of nonnegative masses $x_i$ summing to $p$. When its root has no mass itself, the probability that the path between two independent samples visits that root is $2p-p^2-\sum x_i^2$. Put
$$
a=\frac{4q}{q-1},\qquad c=\frac{q(q+1)^2}{(q-1)(q^2+q+1)},
\qquad F(p)=a p^2-a p^3+c p^4 .
$$
Here $a>4$, $c>1$ and $a>2c$. We need the following two inequalities, with zeros allowed among the parts.
$$
\begin{aligned}
(2p-p^2-\textstyle\sum_i x_i^2)^2+\sum_i F(x_i)
&\ge F(p) &&\left(\sum_{i=1}^q x_i=p\le1/2\right),\\
(1-\textstyle\sum_i x_i^2)^2+\sum_i F(x_i)
&\ge C_d &&\left(\sum_{i=1}^{q+1}x_i=1,\ \max_i x_i\le1/2\right).
\end{aligned}
\tag{48}
$$
Both have equality at equal splitting. Indeed $F(p)=(2p-(1+1/q)p^2)^2+qF(p/q)$, and the uniform split in the second line gives (45).

For the first inequality, consider $U=(t-\sum x_i^2)^2+\sum F(x_i)$ with $t=2p-p^2\le3/4$. For two unequal entries $x,y$, let $s=x+y$. The difference of the corresponding partial derivatives divided by $x-y$ is
$$
a(2-3s)+4c(x^2+xy+y^2)-4t+4\sum_i x_i^2 .
\tag{49}
$$
It is at least $5-12s+5s^2\ge1/4$ since $s\le1/2$, $x^2+xy+y^2\ge3s^2/4$ and $x^2+y^2\ge s^2/2$. Thus a nonuniform split cannot minimize, by moving mass from the larger entry to the smaller.

For the second inequality put $t=1$ and consider a minimizing split. No entry vanishes. If $y=0<x\le1/2$ then (49) is strictly greater than $4-12x+8x^2\ge0$, so transferring a small mass into $y$ decreases $U$. If one entry is $1/2$, the remaining entries are equal by (49), since for them $s\le1/2$ and the fixed entry contributes one to $4\sum x_i^2$, restoring the first bound.

Otherwise the minimizer is interior. All entries solve the same equation
$$
P(x)=\text{constant},\qquad
P(x)=4cx^3-3ax^2+(2a-4+4\textstyle\sum_i x_i^2)x .
$$
The sum in this polynomial is fixed at the minimizing split. Since $P''(x)=24cx-6a<0$ on $[0,1/2]$, there are at most two distinct entries. If there are two, the larger has $P'(x)<0$ and cannot occur twice. Indeed the second derivative along a transfer between two equal entries $x$ is $2P'(x)$. This leaves only the uniform split and the split $x,(1-x)/q,\ldots,(1-x)/q$, including the boundary above. Direct expansion for the latter gives
$$
U-C_d=
\frac{2q((q+1)x-q)^2((q+1)x-1)^2}
{(q-1)(q+1)^2(q^2+q+1)}\ge0 .
\tag{50}
$$
This proves (48).

### Applying the inequality to the core

It suffices to treat sequences with $D_1(T)=O(V)$. Use (40), so $z\asymp t_*$ and $R\sum_i a_i^2=O(1)$. Every vertex has $\mu$-mass at most $d\max_i a_i=o(1)$. Root $K$ at a weighted median, a vertex with every complementary component of mass at most $1/2$. Such a vertex is obtained by walking into a component of mass greater than $1/2$ whenever one exists. The walk never reverses an edge.

Pass to a subsequence with $x=z/t_*$ converging to a positive limit $x_0$. Label the child slots at the root by $1,\ldots,d$, and elsewhere by $1,\ldots,q$, padding with empty slots and continuing with zeros. At each slot let the entering mass be the total $\mu$-mass of its descendant subtree, including its own vertex. By a diagonal subsequence all these masses converge simultaneously. In the limit the entering subtree mass at the root is one and at every other slot it is at most $1/2$. Each mass $p$ is the sum of its child masses $x_i$, since the individual vertex masses vanish. Write $r_v=2p-p^2-\sum_i x_i^2$ at each slot, with $p=1$ at the root. Empty slots contribute zero.

At each fixed finite collection of slots, (37) holds with $c_v$ tending to $r_v$. This follows from the ordered-pair estimates of Section 18, since the total weight of pairs outside $H_0$ or with repeated labels is $o(1)$. Thus the limit inferior of the core collision probability in units of $\beta^2$ is at least $\sum_v r_v^2$, by taking finite levels first. This sum is finite because $D_1(T)=O(V)$ and $\beta^2\asymp V$. Off the root $r_v\ge2p(1-p)\ge p$. Consequently the sum of $F(p)$ over slots at depth $j$ tends to zero as $j\to\infty$, since $F(p)=O(p^2)$. Summing (48) over all slots above that depth cancels the intermediate $F$ terms. It follows that $\sum_v r_v^2\ge C_d$.

For the positive-depth contribution (29) and Section 18 give, in units of $V$, a lower bound $2\sqrt{x_0}/3$ in the limit by (30). The core contribution has lower bound $C_d/(3x_0)$ by (2). Therefore
$$
\liminf D_1(T)/V\ge \frac{C_d}{3x_0}+\frac{2\sqrt{x_0}}3\ge C_d^{1/3}
$$
along this subsequence, with the minimum at $x_0=C_d^{2/3}$. Starting with a subsequence attaining the original lower limit proves (46).

## 20. A construction at every large size

Let $n$ be the prescribed total number of edges. Choose an integer
$$
r\sim C_d^{-2/3}\left(\frac{3n}{8\log n}\right)^{1/3}.
$$
Partition $r$ arm labels as equally as possible among $d$ groups at a root. For a group containing a single label attach that arm here. For a group of two or more labels create a child vertex and partition the group there as equally as possible among $q$ groups, omitting empty groups. Repeat until every label is placed. This is a tree of maximum degree $d$. Every core vertex has at least two outgoing groups, so $b\le r-1$. The diameter is $O_d(\log r)$, since group sizes after $j$ splits are at most $\lceil r/(d q^{j-1})\rceil$ for $j\ge1$. The core satisfies (39). Give the arms balanced lengths totaling $N=n-b+1$, so $N\sim n$ and $r\sim C_d^{-2/3}R$.

By the balanced Poisson estimate, $z\sim N/r$, $a_i\sim1/r$ and $u_i\to1$ uniformly. Indeed with $c_0=\lfloor N/r\rfloor$, (20) brackets $z$ between the thresholds for lengths $c_0,c_0+1$, both $c_0+(1+o(1))\sqrt{2c_0\log r}$ as in Section 13. The adjacent tails have ratio tending to one there. Consequently $x=z/t_*\to C_d^{2/3}$ and $D_1(T^0)=O(V)$.

The estimates of Section 18 now give retained core masses
$$
(1+o(1))\beta\left(c_v-\sum_{i:v_i=v}a_i^2\right)
$$
uniformly, by summing the relative bounds on the ordered pairs. In the sum of their squares in units of $\beta^2$ the subtractions cost $O(\sum_i a_i^2)=o(1)$. We claim $\sum_v c_v^2\to C_d$. At each fixed depth all entering masses converge to the equal splits in (48). At depth $j\ge1$, if $p_v$ is the entering mass, we have $c_v\le2p_v$, $\sum_v p_v\le1$ at that level and $\max_v p_v=O_d(q^{-j}+1/r)$ by the group sizes. Hence the total square sum at depths at least $J$ is $O_d(q^{-J}+(\log r)/r)$. The limiting equal splits give equality in (48) at every level and the boundary sum of $F$ tends to zero. This proves the claim.

It follows that the core contributes $(C_d+o(1))\beta^2$, up to an exceptional probability $o(V)$. The open arms contribute $(1+o(1))\beta/r$ by (29) and Section 18. Substituting the limiting value of $x$ gives (46) with asymptotic equality and proves (47).

### Short distances with maximum degree three

For any integer sequence $1\le k=o(\sqrt n)$ the same construction with $d=3$ and $r\sim R$ evaluated at $n,k$ gives $D_k(T)=O(V)$, and even $D_k(T)\sim V$ if $k\to\infty$. Indeed $D_k(T^0)\sim V$ by balance. For an edge of the core with mass $p$ on one side, it belongs to the middle segment of the four samples exactly when two samples lie on each side. Thus
$$
\mathbb E J_4=6\sum_{e\in E(K)}p_e^2(1-p_e)^2
\tag{51}
$$
where $p_e$ is the mass on either side. The depth estimates just proved give $\mathbb E J_4=O(1)$ using descendant masses for $p_e$. Hence $\mathbb E\Psi_k(J_4)\le(2A/3)\mathbb E J_4=O(k)$, so (40) gives both assertions. By (2) and Section 9 the resulting probability is $o(D_k(P_{n+1}))$. Here the tree can depend on the threshold.

The lower bound (46) assumes (39). The [subsequent all-tree argument](degree-distance.md) gives the matching lower bound for every tree with the stated degree bound and treats each short-distance threshold.

## 21. One subcubic tree for a growing range of thresholds

In fact the single construction tuned at the largest threshold suffices throughout the range. Let $m\to\infty$ with $m=o(\sqrt n)$ and evaluate $R,L,V$ at $n,m$. Construct the maximum-degree-three tree $T$ of Section 20 with $r\sim R$. Then
$$
\max_{1\le k\le m}\frac{D_k(T)}{D_k(P_{n+1})}
\sim 3^{1/3}\sqrt\pi\,\frac{(\log L)^{2/3}}{L^{1/6}}.
\tag{52}
$$
This attains the lower bound from $k=m$ alone for trees satisfying (39) at $m$, even when that comparison class has no degree restriction. Indeed (40), (44) and the spider minimum give $D_m\ge(1-o(1))V$ in this class. The right side of (52) tends to zero, so the same tree beats the path simultaneously for all the indicated thresholds.

Write $A_k=2k-1$, $B_k=2k^2-2k+1$ and $c=\lfloor N/r\rfloor$. Use $z,\beta$ at threshold $m$. Thus $z\sim c$, $a_i\sim1/r$, $u_i\to1$ uniformly and $m\beta=O(1/R)$. We show uniformly for $1\le k\le m$ that
$$
D_k(T)\le (1+o(1))\big(A_k\beta/r+\beta^2(B_k+C k)\big)
\tag{53}
$$
for an absolute constant $C$. We give the details because the discarded probability $o(V)$ in Sections 15–18 could exceed the entire target for small $k$.

Take $w=C_0\log n$ with $C_0$ large enough that the chance of any core path sum exceeding $w$ is $O(n^{-6})$, using the logarithmic diameter and the exponential moment in Section 17. We have $\beta w=o(1)$ since $mR\gtrsim(n/\log n)^{1/3}$. The bounded-window estimates of Section 15 apply unchanged with this $w$. Every label belongs to $H$. It remains to restore the early times, which we estimate on the scale of individual masses.

For arm $i$, $\Pr(M_i<s_-)\le\exp(-c_1R^{1/24})$ for a constant $c_1>0$ by the hazard argument preceding (23), omitting just one label. On $c/2\le M_i<s_-$ all Poisson masses at $M_i'\ge M_i$ are $O(1/\sqrt c)=O(\beta)$ by Stirling. On $M_i<c/2$ the probability itself is exponentially small in $c$ by looking at one other arm. Thus the omitted contribution to each residual-length mass is $o(\beta/r)$, uniformly in that length. The upper bound and the local limit of (28) therefore give the full positive-depth masses
$$
\Pr(X=(i,j))=\frac{2\beta}{r}(e^{-2\beta j}+o(1))
\quad(1\le j\le M/\beta),\qquad
\sup_{i,j\ge1}\Pr(X=(i,j))=O(\beta/r)
$$
for every fixed $M$, where $(i,j)$ denotes depth $j$ on arm $i$. For the upper bound, the thinning weights at fixed positive depth sum to two. The sum of the displayed masses up to $M/\beta$ tends to $1-e^{-2M}$. Hence the same-arm positive contribution is $(1+o(1))A_k\beta/r$ uniformly in $k\le m$, by the Riemann sum and tail argument of [equation (12) in the balanced calculation](asymptotic.md#3-survivor-profile-and-distances).

For a core vertex use the integral (38) for each ordered pair, retaining the path restriction and $d\le w$. For $s<s_-$ every remaining distribution factor is at most $1-Q_{l_h}(s_-+w)$. The product is bounded by $\exp(-c_2 R^{1/24})$ for some $c_2>0$, again omitting only two labels. One density in (38) is bounded globally by $O(1/\sqrt c)$, the other integrates to at most one in $s$, and $e^{-d}$ integrates to one. The resulting error per ordered pair is $o(\beta/r^2)$. The remaining discarded events require a core path sum above $w$ and cost $O(n^{-6})$ in total. Thus the relative ordered-pair estimates of Section 18 apply to all labels, including early times. Their factors are uniformly $1+o(1)$.

The upper four-ray count now gives at most $(1+o(1))\beta^2(B_k+\mathbb E\Psi_k(J_4))$ apart from $O(n^{-6})$. By (51) the penalty is $O(k)$ uniformly, proving (53). Divide by the path probability, uniformly asymptotic to $A_k/\sqrt{\pi n}$. Since $B_k/A_k$ increases and $k/A_k\le1$, the maximum ratio is bounded above by
$$
(1+o(1))\sqrt{\pi n}\left(\beta/r+(B_m/A_m+C)\beta^2\right).
$$
As $m\to\infty$ the $C$ term is negligible. The other two terms give the right side of (52) by (2) and Section 9. The result at $m$ in Section 20 proves the matching lower bound.
