# The entire distance profile from optimality at a single threshold

At each step delete one uniformly chosen leaf of a finite tree, stopping when one vertex remains. Write $X,Y$ for the survivors of independent runs on the same tree $T$. We study the whole distribution of their distance, assuming asymptotic optimality at just one threshold. We also characterize optimality by two quantities, the height and the expected length of the common path to a median.

This paper continues [Sharp survivor distances under uniform leaf deletion](trees.pdf). We keep its numbering for Sections 1–18, Theorems 1–4 and equations (1)–(63). Its appendices supply the estimates marked H, C and U. Below we restate the notation and results needed to formulate the new conclusions.

## 19. A consequence of near equality

Let $T$ have $n$ edges and let $P_{n+1}$ be the path of that size. Allow all such trees, or impose a fixed maximum degree $d\ge3$. For integers $j\ge1$ put
$$
 D_j(T)=\Pr(d_T(X,Y)<j),\qquad
 A_j=2j-1,\qquad B_j=2j^2-2j+1.
$$
For the threshold $1\le k=o(\sqrt n)$ at which we optimize, define $A=A_k$, $B=B_k$ and
$$
 L=\frac{nA^2}{B^2},\qquad
 R=\left(\frac{3L}{8\log L}\right)^{1/3},\qquad
 V=(3A^2B)^{1/3}\left(\frac{\log L}{n}\right)^{2/3}.
$$
All logarithms are natural. Choose any median $o$ of the survivor law, so each component of $T-o$ has mass at most $1/2$. Let $|v|=d_T(o,v)$, $h=\max_v|v|$ and
$$
 h_*=\frac nR,\qquad r_*=\frac nh,\qquad
 \beta=\sqrt{\frac{2\log R}{h}}.
$$
Use the constants
$$
 C_j=\begin{cases}
 B_j&\text{without a degree bound},\\
 C_{d,j}&\text{with a bound},
 \end{cases}
 \qquad
 \sigma=\begin{cases}
 0&\text{without a degree bound},\\
 \dfrac{d-1}{d(d-2)}&\text{with a bound}.
 \end{cases}
$$
The explicit formula for $C_{d,j}$ is given below. Set $C=C_k$. By Theorems 1 and 2, a sequence is asymptotically optimal at $k$ precisely when
$$
 D_k(T)\sim V(C/B)^{1/3}.
 \tag{46}
$$

**Theorem 5.** Suppose $T$ satisfies (46). Then for every integer sequence $j\ge1$ with $j=o(1/\beta)$,
$$
 D_j(T)=(1+o(1))\left(A_j\beta/r_*+ C_j\beta^2\right).
 \tag{64}
$$
The approximation is uniform through any such upper endpoint. For $j/k\to\infty$, with no upper restriction on $j$,
$$
 D_j(T)\sim 1-(1+2\beta j)e^{-2\beta j}.
 \tag{65}
$$
In particular the optimum at $k$ forces the entire simultaneous comparison profile. Uniformly for $1\le j\le k$,
$$
 \frac{D_j(T)/D_j(P_{n+1})}{D_k(T)/D_k(P_{n+1})}
 =\frac23+\frac13\frac{A_k C_j}{A_j C_k}+o(1).
 \tag{66}
$$
When $k\to\infty$ the right hand side is $2/3+j/(3k)+o(1)$ uniformly, and $D_1(T)\sim\beta/r_*$.

Consequently **every** tree sequence asymptotically optimal at the largest threshold minimizes $\max_{1\le j\le k} D_j(T)/D_j(P_{n+1})$ to leading order, as in (29) or (33). Conversely any sequence attaining that simultaneous optimum is asymptotically optimal at the largest threshold, by the lower bound there.

### Constants with a degree bound

For $q=d-1$ define
$$
 S=\frac{q(q^4+q^3+3q^2+q+1)}{(q-1)(q+1)^3(q^2+q+1)},\qquad
 T_0=\frac{q^2+1}{2(q+1)^2(q^2+q+1)} .
$$
Take $(w_0,w_1)=(1,1)$ for $j=1$ and $(w_0,\ldots,w_j)=(2,\underbrace{4,\ldots,4}_{j-2},3,1)$ otherwise. From (31),
$$
 C_{d,j}=B_j+2S\sum_{i=0}^j w_i q^{-i}
               +2T_0\sum_{i=1}^j i w_i q^{1-i}.
$$
In particular $C_{3,1}=146/63$. For fixed $d$ the difference $C_{d,j}-B_j$ stays bounded as $j$ grows.

### Ingredients from the main paper

With a sufficiently large constant $C_H$, put
$$
 H=C_H\sqrt{h\log R},\qquad
 D=\left\lfloor\frac{1}{\beta(\log R)^2}\right\rfloor .
$$
The proof needs probability estimates sharper than total variation on ordinary events. Two facts are useful. A single depth has mass $O(\beta)$, even in the original tree. Near the root, the point probabilities on each level admit an approximation using the path between two independent cut labels. The absolute errors on one level sum to $o(\beta)$. We prove these facts for the more general class $D_k(T)=O(V)$, where Sections 2–8 give
$$
 h\asymp k^2R^2\log R,\quad
 \beta\asymp1/(kR),\quad
 H\asymp kR\log R,\quad
 r_*\asymp R .
 \tag{67}
$$
As in Sections 2–4, give every vertex $v$ an independent mean-one exponential clock $E_v$, started when it becomes a leaf. At $v$ the incoming time from a branch is the largest sum of clocks on a path from a leaf in that branch to $v$, excluding $v$. The vertex survives exactly when the gap between the two largest incoming times is less than $E_v$, using zero for the second time at a leaf. The survivor lies on the path to the winning leaf at the root.

Prune to the union $T'$ of the paths from $o$ to leaves at depths at least $h-100H$. Under the clock coupling, the survivor $X'$ on $T'$ agrees with $X$ and has depth at most $10H$ on the event $G$ of Section 3, with $\Pr(G^c)=O(R^{-20})$. Write $p_v$ for point probabilities and $s_v$ for masses of descendant subtrees including $v$. We use the pruned law unless otherwise indicated. Each level of $T'$ through $10H$ has size at most $n/(h-110H)$ by (9). The old cut consists of the labels at depth $D$.

For use in Section 23, let $J_4$ be the length of the middle segment joining the two junctions of four sampled paths, equivalently the number of edges separating the four samples into two pairs. The extra cost in (34) is
$$
 \Psi_j(u)=\frac{2A_j u-B_j+B_{(j-u)_+}}{3},\qquad B_0=0.
$$

Under (46), Theorem 4 gives $(1+o(1))r_*$ disjoint paths in $T'$ from a common depth $a=o(1/\beta)$ to a common depth $b\sim h$. Their internal vertices have degree two in $T'$, and the paths contain $n-o(n)$ edges. The survivor law differs by $o(1)$ in total variation from choosing a path uniformly and independently choosing a depth $j$ on it with weights proportional to $e^{-2\beta j}$. Theorem 6 in Section 24 characterizes (46), and the [common path estimates](common-tail.md) in Section 25 determine the law of the rare pairs that follow one path for a long distance.

## 20. A pointwise upper bound and the mass of one level

For both $T$ and $T'$, temporarily using $p_v,s_v$ for the corresponding law, we claim
$$
 p_v\le K_1\beta(s_v+R^{-10}),\qquad
 \sup_{a\ge0}\Pr(|X|=a)\le K_2\beta .
 \tag{68}
$$
In the second estimate use $X'$ on $T'$. All constants can depend on the bound in $D_k(T)=O(V)$.

For the maximum $U$ of any forest of at most $n$ vertices with paths of length at most $h$, write $Q_U,f_U$ for its tail and density. For any fixed $b>0$ we have
$$
 f_U(z)\le K_b\beta\bigl(Q_U(z)+R^{-b}\bigr)
 \qquad(z\ge h/2).
 \tag{69}
$$
Indeed the argument before (H8) bounds the left side by
$$
 K_3\left(h^{-1/2}Q_U(z)+h^{-1}\mathbb E[\mathcal Z\mathbf1_{\{U>z\}}]\right).
$$
Here $\mathcal Z$ is the largest absolute centered root sum in the forest. Splitting at a sufficiently large multiple of $\sqrt{h\log R}$ and summing (H6) at $u=b\log R+i$ for $i=0,1,\ldots$ gives (69).

Fix $v\ne o$, and use the independent variables $U,W$ for the largest downward time and the incoming time from the parent side. There is a path of length at least $h-5H$ in the parent side through a competing root direction. Thus $\Pr(W<2h/3)\le e^{-c h}$ by gamma concentration. For a leaf $U=0$, giving $p_v\le e^{-c' h}$. In all other cases condition on $W=z\ge2h/3$ and $E_v=a\le h/6$. If $v$ survives, then either $|U-z|\le a$, or two downward times at least $z$ are the largest two and differ by at most $a$.

For the first possibility, integration of (69) with $b=10$ over $[z-a,z+a]$ bounds the probability by
$$
 2K_{10}\beta a e^{K_{10}\beta a}(Q_U(z)+R^{-10}).
$$
For the second, put each downward direction independently into one of two groups with equal probabilities. Conditional on all times, the two largest downward directions are separated with probability $1/2$. Given the grouping, the two maxima are independent and each has density bounded by $O(\beta)$ on $[z,\infty)$ by (69). The probability that both exceed $z$ and their difference is at most $a$ is at most $O(a\beta)Q_U(z)$, by integrating one density over the interval of length $2a$ around the other value. Empty groups give no contribution. This bounds the second possibility up to an absolute factor.

Averaging over $E_v,W$ proves the first estimate in (68), since $\Pr(U>W)\le s_v$ and $e^{-c'h}=o(\beta R^{-10})$. At the root two directions have heights at least $h-5H$, so the top two times both exceed $h/2$ except with probability $O(e^{-c h})$. The same random grouping argument gives $p_o=O(\beta)$.

At any fixed positive level, at most $4n/h$ vertices have a descending path of length at least $h/4$, by disjointness. For every other nonroot vertex, the probability of $U\ge h/2$ is at most $n e^{-c h}$ by a union bound over downward paths. Together with the tail for $W$ and $E_v$ this makes its survival probability exponentially small in $h$. Summing the first estimate in (68) over the long subtrees and using $\sum s_v\le1$ proves the second claim. In particular every ball of radius $j-1$ has mass $O(j\beta)$ in either law.


### The effect of pruning on a single level

In fact, with a sufficiently large constant in $H$,
$$
 \sup_{0\le a\le10H}
 \sum_{|v|=a}|\Pr(X=v)-\Pr(X'=v)|
 =O(\beta R^{-19}).
 \tag{68a}
$$
Here the second probability is zero outside $T'$. Fix $v$ through depth $10H$. In each direction from $v$, consider the centered clock sums from the neighbor to every vertex in that direction, excluding $v$. Let $B_v$ denote the event that some such sum has absolute value greater than $H$. Applying (H6) at height $h'=\lceil h+10H\rceil\sim h$ gives $\Pr(B_v)=O(R^{-20})$ uniformly in $v$.

Outside $B_v$ and for $E_v\le H$, a deepest leaf of depth $h$ supplies an incoming time at least $h-11H$ and all discarded leaves supply times at most $h-89H$. Survival at $v$ in either tree thus requires its two largest incoming times to be supplied by retained leaves, determining the same outcome on both trees. If $v$ itself is absent from $T'$, all the retained leaves are in a single direction, making survival impossible under these conditions.

For either tree, the largest incoming time exceeds $5h/6$ except with probability $O(e^{-c h})$ by the same deepest leaf. On survival with $E_v\le H$ the largest two times must then both exceed $h'/2$. Randomly divide the original directions into two groups as in the proof of (68). With probability $1/2$ these two times are separated. On $B_v$ at least one group contains an exceptional centered sum. For each choice of that group, condition on its clocks and $E_v$. The opposite group maximum in the tree being tested has density $O(\beta)$ above $h'/2$ by (69) at height $h'$, and must lie within $E_v$ of the given group's maximum. An empty group cannot contribute. Independence and $\mathbb E E_v=1$ bound the probability of survival together with $B_v$ by $O(\beta R^{-20}+e^{-H}+e^{-c h})$. Thus at each vertex with descendant height at least $h/4$ the change in point probability is $O(\beta R^{-20})$. There are $O(R)$ such vertices per level, and vertices with smaller descendant height contribute exponentially little by the proof of (68). This proves (68a).

## 21. A sharp upper bound summed over disjoint forests

Here is a refinement of (H8). Take a collection of at most $K_4 R$ nonempty rooted forests, with at most $n$ vertices in total and with all path lengths at most $h$. Denote their maxima by $T_i$ and their densities and upper tails by $f_i,Q_i$. Under (67) there are nonnegative $\epsilon_i$ with $\sum_i\epsilon_i=o(1)$ such that
$$
 f_i(z)\le\beta\bigl((1+o(1))Q_i(z)+\epsilon_i\bigr)
 \qquad(z\ge h-H).
 \tag{70}
$$
The $o(1)$ is uniform in $z$ and in all forests. As usual lengths count the variables on a path.

Join the roots of each forest to its own dummy root. Write $\mathcal Z_i$ for the maximum absolute centered root sum over its vertices, and $b_0=h\beta=\sqrt{2h\log R}$. We first show for some $\delta_n\to0$ that
$$
 \sum_i\mathbb E\!\left[\mathcal Z_i
       \mathbf1_{\{\mathcal Z_i>(1+\delta_n)b_0\}}\right]=o(b_0).
 \tag{71}
$$
We give details because $R$ may grow much more slowly than $n$.

Put $\delta=(\log R)^{-1/4}$ and $u_a=h(\log R)^{-2}2^{-a}$, $a=0,1,\ldots,J$, stopping at the first $u_J<1$. Use the separated sets and parent links from (H6) in each forest, starting at mesh $u_0$. Include each dummy root in its set. The total number of points at scale $a$ is $O(R(\log R)^2 2^a)$ by the disjoint ball bound and the number of forests. For a centered root sum $Z$ at an initial point,
$$
 \mathbb E e^{\pm\beta Z}
 \le \exp\big((1+O(\beta))h\beta^2/2\big).
$$
It follows by integration of the exponential tail that
$$
 \mathbb E(|Z|-(1+\delta)b_0)_+
 \le (2/\beta)R^{-1-2\delta+O(\beta)}.
$$
Summing over all initial points gives $o(\delta^2 b_0)$.

At scale $a\ge1$ take thresholds
$$
 b_a=K_5\big(\sqrt{u_a s_a}+s_a\big),\qquad
 s_a=K_6(\log R+a).
$$
For each link increment $Z'$ the expectation $\mathbb E(|Z'|-b_a)_+$ is at most $K_7(\sqrt{u_a}+1)e^{-s_a}$, by integrating the bound in the proof of (H6), or summing it at $s_a+i$, $i=0,1,\ldots$. Taking $K_6$ sufficiently large, the sum over all links is $o(\delta^2 b_0)$. Moreover,
$$
 \sum_{a=1}^J b_a=
 O\big(\sqrt{u_0\log R}+(\log n)^2\big)=o(\delta b_0).
$$
Here (6) absorbs the second term even for slowly growing $R$. Every centered root sum is the sum of its initial value and its parent increments. In each forest the positive part of the maximum absolute value beyond the sum of the thresholds is bounded by the sum of the corresponding positive parts for the initial points and links. Thus
$$
 \sum_i\mathbb E(\mathcal Z_i-(1+2\delta)b_0)_+=o(\delta^2 b_0).
$$
On $\{\mathcal Z_i>(1+3\delta)b_0\}$ the positive part bounds a fixed multiple of $\delta\mathcal Z_i$ from below. This proves (71) with $\delta_n=3\delta$.

For a leaf of path length $d$ write $g_d,Q_d^\circ$ for the density and upper tail of $\Gamma(d,1)$. If $z\ge h-H$ and $z-d\le (1+\delta_n)b_0$, then
$$
 g_d(z)/Q_d^\circ(z)\le (1+o(1))\beta.
$$
Indeed $z,d\sim h$ in this range. In the downward product formula after (H3), the first $\lfloor M/\beta\rfloor$ factors are at least $1-(1+o(1))\beta$ for each fixed $M$, since $1/(h\beta^2)=1/(2\log R)$. The first $\lfloor M/\beta\rfloor$ terms of the series consequently sum to at least $(1-e^{-M}-o(1))/\beta$. Let $M\to\infty$.

For the winning leaf in forest $i$ let $d_i$ be its path length. The monotonicity argument preceding (H8) gives
$$
 f_i(z)\le
 \mathbb E\left[\mathbf1_{\{T_i>z\}}\,
                 g_{d_i}(z)/Q_{d_i}^\circ(z)\right].
$$
On the event $T_i>z$ we have $z-d_i\le\mathcal Z_i$. For the exceptional lengths with $z-d_i>(1+\delta_n)b_0$, use the general gamma bound $O(h^{-1/2}+(z-d_i)_+/h)$ from (H8). Their total contribution to the upper bound for $f_i(z)$ is at most
$$
 \frac{K_8}{h}\,
 \mathbb E\!\left[\mathcal Z_i
             \mathbf1_{\{\mathcal Z_i>(1+\delta_n)b_0\}}\right].
$$
This bound is independent of $z$ and sums to $o(\beta)$ by (71), proving (70).

## 22. A local law on each level

We continue under $D_k(T)=O(V)$ and now work on $T'$. Fix $M>0$ and take a new cut at depth
$$
 b=\lceil(M+1)/\beta\rceil .
$$
Call the vertices there labels. In this section $T_i$ and $F_i,Q_i,f_i$ refer to this new cut, with the same path convention as in Section 4. For $r_i=-\log F_i$ take $z_0$ such that $\sum_i r_i(z_0)=1$ and put $m_i=r_i(z_0)$. Thus $m$ is a probability measure on the new labels. For $|v|<b$ let $m_v$ be its mass below $v$ and put
$$
 c_v(m)=\Pr(v\in[i_1,i_2])
       =1-\sum_{S\text{ component of }T'-v}m(S)^2
$$
using independent samples from $m$. We claim
$$
 \sup_{0\le a\le M/\beta}\,
 \sum_{|v|=a}\left|\frac{p_v}{\beta}
                   -e^{-2\beta a}c_v(m)\right|\longrightarrow0 .
 \tag{72}
$$
The supremum here and in subsequent level expressions is over integer depths. By (68a) the same conclusion holds for the original survivor law, setting $c_v(m)=0$ off the pruned tree.

### The independent maxima on the new cut

The number of new labels is $O(R)$ by (9). A path of length $h-b+1$ to a deepest leaf gives $z_0\ge h-H/2$ eventually by gamma concentration, since $b=o(H)$ and $H/\sqrt h\to\infty$. By concentration of path sums and a union bound, with probability $1-O(n^{-30})$ all paths of at most $2b$ vertices have sums differing from their vertex counts by $o(1/\beta)$ with a deterministic uniform error. For example the bound $K_9(\sqrt{b\log n}+\log n)$ suffices since $\beta\log n=o(1)$.

For an old label $u$ at depth $D$, let $I(u)$ be the new labels below it. We have
$$
 \begin{gathered}
 \max_{|u|=D}\sum_{i\in I(u)}m_i\le R^{-1/4+o(1)},\qquad
 \max_{u\ {\rm regular}}\sum_{i\in I(u)}m_i\le R^{-1+o(1)},\\
 \sum_{u\ {\rm not\ regular}}\ \sum_{i\in I(u)}m_i=o(1).
 \end{gathered}
 \tag{73}
$$
Here regular old labels are the ones retained at the end of Section 4. To prove these bounds use the root competition. The shifts of every $T_i$ from the new cut equal $b-1+o(1/\beta)$ on the path event. For a set $S$ of new labels the disjoint events
$$
 T_i>z_0+\varepsilon_n/\beta,\qquad
 T_l\le z_0\quad(l\ne i),\qquad i\in S,
$$
force a win in $S$ on that event for suitable $\varepsilon_n\to0$. Integration of (13), or (69), gives $Q_i(z_0+\varepsilon_n/\beta)\ge(1-o(1))Q_i(z_0)-O(R^{-10})$. The product over all other distribution factors at $z_0$ is at least $e^{-1}$. Hence
$$
 \sum_{i\in S}Q_i(z_0)
 \le K_{15}\Pr(\text{winning leaf below a label in }S)+O(R^{-9}).
$$
Using (12) on each old group first shows $\max_iQ_i(z_0)=o(1)$, so $m_i\sim Q_i(z_0)$ uniformly. Applying the estimate to old groups and to the union of the omitted ones proves (73).

Define
$$
 g_i(x)=r_i(z_0+x/\beta),\qquad
 h_i(x)=\frac{f_i(z_0+x/\beta)}{\beta F_i(z_0+x/\beta)}
       =-g_i'(x).
$$
For every fixed $K$,
$$
 \sum_i\sup_{|x|\le K}
 \left(\left|g_i(x)-m_i e^{-x}\right|
       +\left|h_i(x)-m_i e^{-x}\right|\right)=o(1).
 \tag{74}
$$
Indeed (69) gives $Q_i(z_0+x/\beta)\lesssim_K m_i+R^{-10}$ there, so the maximum tends to zero, and the sum on nonregular old groups is $o(1)$. The sharper bound (70) applies throughout this interval since $K/\beta=o(H)$. Consequently $h_i\le(1+o(1))g_i+O(\epsilon_i)$ with $\sum\epsilon_i=o(1)$. For the regular groups (H2) and (73) give $h_i\ge(1-o(1))g_i-O(R^{-10})$, using the trivial lower bound zero when $Q_i<R^{-10}$. These inequalities imply $\sum_i\sup_{|x|\le K}|h_i-g_i|=o(1)$. Integration of $(e^x g_i)'=e^x(g_i-h_i)$ now proves (74).

In particular the point process of centered, scaled times $\beta(T_i-z_0)$ converges to a Poisson process on the real line with intensity $e^{-x}\,dx$. For each finite collection of disjoint bounded intervals, (74) gives the limiting sums of the individual probabilities and their maximum tends to zero. Multiplying the independent probability generating functions proves joint convergence of the counts. The same conclusion holds for times measured to the root after subtracting $b-1$ as well, since the shifts have uniformly vanishing scaled error.

### Conditioning at a vertex

Fix $v$ at depth $a\le M/\beta$. Condition on the clocks strictly above the new cut, apart from $E_v$. Let $\xi_i(v)$ be the sum strictly between $v$ and label $i$. Except with probability $O(n^{-30})$, for this conditioning all shifts satisfy
$$
 \tau_i:=\beta\xi_i(v)=\ell_i+o(1),\qquad
 \ell_i=\beta\bigl(d(v,i)-1\bigr).
$$
This follows from the preceding path concentration, since the sums exclude $E_v$. The shifts belong to $[0,2M+4]$ in scaled units for large $n$. The error probability summed over a level and divided by $\beta$ is negligible. Restrict the gap of the two largest directions to $u\le 40\log n$, losing at most $n^{-40}$ per vertex because survival requires $E_v>u$.

For two ordered labels $i,l$ in distinct directions at $v$, let $S_i$ be the set of labels in the direction of $i$. Require that the two largest directions are those of $i,l$, in that order, with these two labels the maximizers. As in (U9), putting $s=z_0+x/\beta$ for the second time and dividing the survival probability by $\beta$, the conditional integral has integrand
$$
 e^{-u}\,h_i(x+\beta u-\tau_i)\,
 h_l(x-\tau_l)\,
 \exp\left\{-\sum_w g_w(x+\beta u\mathbf1_{\{w\in S_i\}}-\tau_w)\right\}
 \tag{75}
$$
against $dx\,du$ wherever the distribution factors are positive. Equivalently, before introducing the logarithms, the density against $ds\,du$ for the unscaled probability is
$$
 e^{-u} f_i(s+u-\xi_i(v))f_l(s-\xi_l(v))
 \prod_{w\ne i,l}F_w(s+u\mathbf1_{\{w\in S_i\}}-\xi_w(v)).
$$

Set $a_i(v)=m_i e^{\ell_i}$ and $A(v)=\sum_i a_i(v)$. On each fixed interval $|x|\le K$, (74) approximates (75) by
$$
 e^{-u}e^{-2x}\,a_i(v)a_l(v)\exp(-A(v)e^{-x}).
 \tag{76}
$$
The absolute errors integrated over this interval and summed over all ordered pairs and vertices at level $a$ are $o(1)$ uniformly in $a$. Here is the summation argument. Each shifted factor $h_i$ or $g_i$ differs from $a_i(v)e^{-x}$ by at most $\rho_i$, with $\sum_i\rho_i=o(1)$ independent of $v,u$ on the good events. This follows from (74) on a larger fixed interval and the uniform bounds on $\tau_i-\ell_i$ and $\beta u$. The error in the exponential factor is at most $\sum_i\rho_i$. The error from the other factors is bounded by
$$
 K_{M,K}e^{-u}\big(\rho_i m_l+\rho_l m_i+\rho_i\rho_l\big).
$$
An ordered pair $i,l$ can occur at at most two vertices on any level, since these vertices lie on the path $[i,l]$. Thus both error bounds are summable with total $o(1)$.

### Uniform bounds outside the window

For $x>K$ the arguments of all the factors are at least $K-2M-4$. Taking $K>2M+5$, (69) and monotonicity bound $h_i$ by $K_{11}(g_i(K-2M-4)+R^{-10})$ there, since the distribution factors are bounded below. The integral of the second factor $h_l$ over $x>K$ is at most $g_l(K-2M-4)$. Thus the upper limit of the total positive tail is $O_M(e^{-2K})$ by (74), again using the two occurrences per level.

For $-30\log\log R\le x<-K$ all shifted arguments correspond to clock times above $h/2$. By integrating (69), all the upper tails are at most
$$
 K_M e^{K_{12}|x|}(m_i+R^{-10})\le R^{-1/4+o(1)}
$$
using (73). On labels with $m_i\ge R^{-8}$, integration of (H2) to the left from $z_0$ gives lower bounds $c_M m_i e^{|x|/3}$ for the shifted tails. The positive shift $\beta u=o(1)$ only affects the constant. These labels have total $m$-mass $1-o(1)$ even after deleting any two labels. The product of their distribution factors is therefore at most $\exp(-c'_M e^{|x|/3})$. With (69) for the two densities, the sum of (75) over the pairs and the level is bounded by
$$
 K'_M e^{-u} e^{2K_{12}|x|}
               \exp(-c'_M e^{|x|/3}).
$$
The upper limit of its integral as $n\to\infty$ tends to zero with $K\to\infty$.

For $x<-30\log\log R$ use the expression before logarithms. The product excluding $i,l$ is at most $\exp(-c'_M(\log R)^{10})$ by monotonicity from the boundary just considered. Each $f_i$ is globally $O(\beta)$. Above $h/2$ this is (69). Below $h/2$, write $T_i=E_i+U_i$ with $U_i$ containing a descending path of length at least $h-100H-b$. The convolution gives $f_i(s)\le\Pr(U_i\le s)\le e^{-c h}$ there. Thus one density is bounded by $O(\beta)$, the other integrates to one in $s$, and $\int_0^\infty e^{-u}du=1$. Summing over $O(R^2)$ pairs gives $o(\beta)$ before division by $\beta$. This last factor matters when $\beta$ can be smaller than any fixed power of $1/R$.

### Simplification of the resulting path probabilities

The tails of (76) satisfy the same limiting integrability since $1\le A(v)\le e^{2M+4}$. Integrating (76) over $x\in\mathbb R$, $u>0$ gives $a_i(v)a_l(v)/A(v)^2$. Summing over the distinct directions and then removing the conditioning, we have approximated $p_v/\beta$ on every level with total absolute error $o(1)$.

Let $g(v,i)$ now denote the depth of the last common ancestor of $v,i$. Cancel the common factor $e^{\beta(b+a-1)}$ in all the $a_i(v)$ and in $A(v)$. The weights become $m_i e^{-2\beta g(v,i)}$. Their sum is $1-o(1)$ uniformly in $v$. Indeed the factors are $1-o(1)$ for $g(v,i)<D$ and the other labels belong to a single old group of $m$-mass $o(1)$ by (73).

For each distinct-direction pair, at least one label descends from $v$, and its factor is exactly $e^{-2\beta a}$. The other factor is $1-o(1)$ unless both labels share an old group at depth $D$. The total product mass $m_i m_l$ of the exceptional pairs is at most the largest old group mass, and each pair still occurs at most twice at the given level. This proves (72).

For $D\le a\le M/\beta$, note that
$$
 c_v(m)=2m_v-m_v^2-\sum_{w\ {\rm child\ of}\ v}m_w^2.
$$
The last two terms summed over each level are $o(1)$ by (73). Therefore
$$
 \sup_{D\le a\le M/\beta}
 \sum_{|v|=a}\left|\frac{p_v}{\beta}-2e^{-2\beta a}m_v\right|=o(1).
 \tag{77}
$$
In particular $\beta|X'|$ converges to an exponential of rate two on **every** sequence with $D_k(T)=O(V)$. To see this, sum (77) and use (10) below $D$. The same weak convergence holds on the original tree by the pruning coupling.

One more implication will be useful. For each union $S$ of descendant subtrees specified at a common depth $a\le D$, write $m(S)$ for the mass of the new labels below them. By the prefix estimate, the winner at the root maximizes $T_i+b-1+o(1/\beta)$, uniformly in the labels with high probability. The unshifted winning probability of any subset $I$ of the new labels is
$$
 \int_{-\beta z_0}^\infty\sum_{i\in I}h_i(x)
               \exp\left(-\sum_l g_l(x)\right)\,dx
$$
where the lower endpoint corresponds to clock time zero. On a bounded interval use (74), and bound both omitted tails by the corresponding tails of the maximum. Its centered, scaled distribution converges to $\exp(-e^{-x})$ by (74). The integral thus differs from $\sum_{i\in I}m_i$ by $o(1)$ uniformly in $I$. The probability that the largest and second largest scaled times differ by $o(1)$ tends to zero. Indeed on a fixed compact interval the sum of the scaled densities is bounded by (74), so a union bound over independent pairs costs $O_K(\varepsilon)$ for gaps at most $\varepsilon$, and the location of the maximum is tight. Hence the prefix shifts preserve the winning label with probability $1-o(1)$. By (10) and the winning path property, we conclude for fixed $M$ that
$$
 \sup_{0\le a\le D}\,
 \sup_{S\text{ a union of subtrees from level }a}
       |\Pr(X'\in S)-m(S)|=o(1).
 \tag{78}
$$
Here the $o(1)$ in (78) is uniform in $a,S$ for each fixed choice of the new cut parameter $M$.

## 23. Proof of Theorem 5

Now assume (46). By (48),
$$
 \beta r_*\sim A_k/(2C_k)\asymp1/k,\qquad
 A_j\beta/r_*+C_j\beta^2\asymp j(k+j)\beta^2 .
 \tag{79}
$$
Throughout the proof of (64) take any $j=o(1/\beta)$. All local applications of Section 22 can use $M=1$.

### Small losses and the contribution from the long paths

For any two measures on the tree, the difference of their pair probabilities for distances less than $j$ is at most the $\ell^1$ distance of the measures times the largest sum of their masses in a ball of radius $j-1$. This follows by expanding the difference of the product measures. It applies also to subprobabilities. By (68) the replacement of the original law by the pruned law therefore costs $O(j\beta R^{-20})=o(j\beta/r_*)$.

On $T'$ use the weights
$$
 p_v^\circ=(p_v-K_1\beta R^{-10})_+
                  \mathbf1_{\{|v|\le\lfloor10H\rfloor\}} .
$$
By (68) they satisfy $p_v^\circ\le K_1\beta s_v$. The mass removed is
$$
 O(R^{-20}+\beta R^{-10}H r_*)=o(1/r_*)
$$
by (9), (67) and the definition of $G$ in Section 3. Again the change in $D_j$ is $o(j\beta/r_*)$. The level estimate (72) holds with $p_v^\circ$ on its stated range because the additional error per level in units of $\beta$ is $O(r_*R^{-10})$.

Use the family of paths from Theorem 4, with common first and last depths $a,b$ as in Section 15, chosen with $a\ge2D+1$. Write $\mathcal P$ for their vertices of depths $a+1,\ldots,\lfloor10H\rfloor$. Every descendant in this depth range of a vertex of $\mathcal P$ remains on the same path. Put
$$
 q_v=(2\beta/r_*)e^{-2\beta |v|}\qquad(v\in\mathcal P).
$$
We will use the estimates
$$
 \sum_{\mathcal P}(p_v^\circ-q_v)^2=o(\beta/r_*),
 \qquad
 \sum_{\substack{D/2<|v|\le10H\\v\notin\mathcal P}}s_v^2=o(k).
 \tag{80}
$$
To prove them, take the set $\mathcal W$ from Section 15 with the growing window there. At each fixed scaled depth $t>0$, all selected path vertices at depth $\lfloor t/\beta\rfloor$ eventually belong to $\mathcal P\cap\mathcal W$. Indeed they have more than $k$ vertices of the same open chain both above and below within the window, using $\beta a,\beta k\to0$ and $\beta b\to\infty$. Their total descendant mass tends to $e^{-2t}$ by the total variation approximation of Theorem 4. The argument of (62) therefore gives
$$
 \sum_{\mathcal P\cap\mathcal W} s_v^2
 \ge (1-o(1))/(4\beta r_*).
$$
By (61)–(63), the sum of $s_v^2$ on the remaining vertices at depths $D/2<|v|\le10H$ is $o(k)$. This proves the second assertion of (80) and bounds the square sum of $p_v^\circ$ on $\mathcal P\setminus\mathcal W$ by $o(k\beta^2)=o(\beta/r_*)$. The square sum of $q_v$ there is likewise $o(\beta/r_*)$ by geometric summation, first restricting to any compact subinterval of $0<\beta |v|<\infty$. On $\mathcal P\cap\mathcal W$, apply (50). The squared error from replacing $\widetilde p_v$ by $p_v^\circ$ is $o(\beta/r_*)$, since their $\ell^1$ distance is $o(1/r_*)$ and each weight is $O(\beta)$ by (68). This proves (80).

For a given integer displacement $u$ with $|u|<j$, sum $p_v^\circ p_w^\circ$ over vertices of $\mathcal P$ on the same path with $|w|-|v|=u$. This displacement is an injective partial map on $\mathcal P$. By Cauchy–Schwarz and (80), replacing both weights by $q$ costs $o(\beta/r_*)$, uniformly in $u$. The sum for $q$ is $(1+o(1))\beta/r_*$ by geometric summation, since $\beta j=o(1)$, $\beta a=o(1)$ and $\beta H\to\infty$. The contribution on the same selected path therefore equals
$$
 (1+o(1))A_j\beta/r_* .
 \tag{81}
$$

### Pairs whose last common ancestor is away from the root

Let $1\le l\le D/2$ and $F_l=\sum_{|v|=l}s_v^2$. For pairs with last common ancestor $u$ of depth at least $l$, separate those with one endpoint equal to $u$ and those in two different child subtrees.

In the first case, after excluding (81), we have $u\notin\mathcal P$. For each distance $0\le e<j$ the descendant masses at distance $e$ from $u$ sum to at most $s_u$. Since $p_v^\circ\le K_1\beta s_v$, this case costs at most
$$
 K_{13} j\beta^2
 \sum_{\substack{l\le|u|\le10H\\u\notin\mathcal P}}s_u^2 .
 \tag{82}
$$
In the second case, for ordered distinct children $x,y$ of $u$ at most $j^2$ ordered choices of the two distances are possible. For each choice the product sum is at most $K_1^2\beta^2s_xs_y$. The total cost is bounded by
$$
 K_{14}j^2\beta^2
 \sum_{|u|\ge l}\ \sum_{x\ne y\text{ children of }u}s_xs_y
 \le K_{14}j^2\beta^2 F_l ,
 \tag{83}
$$
because the inner sum is at most $s_u^2-\sum_{x\text{ child of }u}s_x^2$.

First suppose either that there is no degree restriction or that $k\to\infty$. By (60) choose $l=o(k)$ with $\max_{|u|=l}s_u=o(1)$ in the growing case, using a diagonal choice of $\epsilon\downarrow0$. For fixed $k$ without a degree restriction use $l=1$. Then $F_l=o(1)$, and (61) and (80) make (82)–(83) together $o(j(k+j)\beta^2)$. For fixed $d,k$ and $j\to\infty$, take $l\to\infty$ with $l=o(j)$ and $l\le D/2$. Theorem 4 at every fixed depth and monotonicity give $F_l=o(1)$, while the sum in (82) is bounded. This proves the same error bound in that case. It remains to study pairs with common ancestor at depth $<l$ in these cases.

### The central contribution

If $j=o(k)$, then $k\to\infty$ and $l=o(k)$. Both vertices of such a pair have depths $<l+j$. By (68) the contribution is at most $O((l+j)j\beta^2)=o(jk\beta^2)$, which also absorbs $C_j\beta^2$.

If $j$ is bounded away from zero as a fraction of $k$, the above choices give either $l=o(j)$ with $j\to\infty$, or $l=1$ with fixed $j$ and no degree restriction. At all depths $<l+j$ use the approximation (72), dropping the factor $e^{-2\beta a}=1+o(1)$ there. Since $\sum_{|v|=a}c_v(m)\le2$ on every level and $\beta(l+j)=o(1)$, replacing $p_v^\circ$ by $\beta c_v(m)$ in the central contribution costs $o(j^2\beta^2)$. Indeed the $\ell^1$ error there is $o((l+j)\beta)$ and each ball has mass $O(j\beta)$ under either set of weights.

To compute the resulting sum, draw four independent cut labels with law $m$. By (78) and $F_l=o(1)$, their ancestors at depth $l$ are distinct with probability $1-o(1)$. On that event both junctions are at depths $<l$. Every pair of vertices on the two connecting paths, one on each path, has last common ancestor at depth $<l$. The three pairings in Section 6 have average count $B_j+\Psi_j(J_4)$ for distances less than $j$, since the labels lie much deeper than $l+j$. Here $J_4\le2(l-1)$, giving $\Psi_j(J_4)=O(j(l-1))$. This is $o(j^2)$ if $l=o(j)$ and zero if $l=1$. On the exceptional event the count of pairs at distance less than $j$ with last common ancestor at depth $<l$ is at most $4(l+j)^2$ since the paths have at most two vertices per level. Their contribution is negligible. Thus the central contribution equals
$$
 (B_j+o(j^2))\beta^2.
$$
This also gives $(C_j+o(j^2))\beta^2$ when $j\to\infty$ and the degree is bounded, since $C_j=B_j+O_d(1)$.

It remains to treat fixed $d,k,j$. Use $l$ large but fixed. The upper limit of (82)–(83) in units of $\beta^2$ tends to zero as $l\to\infty$, by (61), (80) and the fixed-level convergence in Theorem 4. For fixed $l$ the central sum only involves the first $l+j$ levels. By (72), (78) and Theorem 4, $p_v^\circ/\beta$ at each vertex there tends to the path probability of the regular reference tree. As $l\to\infty$ the central sum in units of $\beta^2$ therefore tends to $C_j$ by monotone convergence and (35)–(36) at equality. Together with (81) this proves (64) also in the last case. The alternatives used above cover arbitrary sequences by passing to subsequences.

### The other scales and simultaneous comparison

If $j/k\to\infty$ and $\beta j\to0$, (79) makes $A_j\beta/r_*=o(C_j\beta^2)$ and (64) gives $D_j(T)\sim 2(\beta j)^2$. If $\beta j\to t\in(0,\infty]$, Theorem 4 gives convergence to the probability that the sum of two independent rate-two exponentials is less than $t$. That probability is $1-(1+2t)e^{-2t}$, interpreted as one at infinity. This proves (65).

Finally the path probability is $(1+o(1))A_j/\sqrt{\pi n}$ uniformly for $1\le j\le k$ by Section 8. Divide (64) at $j$ and $k$ by these probabilities and use (79) to obtain (66). The ratio $C_j/A_j$ is nondecreasing by Section 13, and $C_j/A_j=j-1/2+O(1/j)$ uniformly. Thus the maximum is attained to first order at $k$, and (66) takes the asserted linear form when $k\to\infty$. This completes Theorem 5.

## 24. A converse from height and common path length

There is a two-number criterion for near equality, based on quantities already occurring in Theorem 4. Write $L_0=|X\wedge Y|$ at a survivor median. Equivalently,
$$
 \mathbb E L_0=\mathbb E|X|-\tfrac12\mathbb E d(X,Y).
$$

**Theorem 6.** In either degree regime of Theorem 4, for $1\le k=o(\sqrt n)$ a tree sequence attains (46) if and only if
$$
 h\sim h_*(C_k/B_k)^{2/3},
 \qquad
 \mathbb E L_0=\sigma+\frac{C_k}{2A_k}+o(k).
 \tag{84}
$$
More generally, if only $h\asymp h_*$ is prescribed, then
$$
 D_k(T)\ge C_k\beta^2+A_k\beta/r_*-o(V),
 \qquad
 \mathbb E L_0\ge\sigma+\frac1{4\beta r_*}-o(k).
 \tag{85}
$$
Equality to these respective precisions in either bound implies equality in the other. Under either equality the distance profile (64) holds with the given $\beta,r_*$.

### Bounded common length gives bounded cost

Assume $h\asymp h_*$. Then (67) holds without any bound on $D_k(T)$. The path concentration and pruning in Section 3 apply under this assumption alone. To see why there are two deep root directions, suppose that only one reaches $h-5H$. On the event $G$ that direction wins with a gap at least $3H>E_o$, with the second time taken as zero at a root of degree one. The survivor therefore belongs to that component with probability $1-o(1)$, contradicting the median property. Thus the two deep directions exist and the proof of (68) applies.

Suppose $\mathbb E L_0=O(k)$. On the original tree retain the weights
$$
 (p_v-K_1\beta R^{-10})_+\mathbf1_{\{|v|\le10H\}}\le K_1\beta s_v
$$
from (68), with $s_v$ temporarily referring to the original tree. At each level only $O(r_*)$ vertices have descendant height at least $h/4$, and the others have exponentially small survival probability by the proof of (68). Hence the discarded mass is $O(R^{-20}+\beta R^{-10}H r_*+n^2e^{-c h})=o(1/r_*)$, costing $o(k\beta/r_*)$ by the ball estimate. Apply the ancestor and different-child counts in (82)–(83), now starting at the root and with no paths excluded. They give
$$
 D_k(T)\le O\!\left(\beta^2 k(1+\mathbb E L_0)+\beta^2 k^2\right)
              +o(k\beta/r_*)=O(V).
 \tag{86}
$$

### The two lower bounds and the forward implication

The first bound in (85) follows from Sections 6–8 and 12 whenever $D_k(T)=O(V)$, which suffices by subsequences. For the second we may assume $\mathbb E L_0=O(k)$, so (86) lets us use Sections 20–22. As in Section 18 the mean common length on the pruned tree differs by $o(k)$ from the original one.

Use $F_l=\sum_{|v|=l}s_v^2$ on the pruned tree. The exponential depth law in (77), the width bound (9) and Fatou's lemma give
$$
 \sum_{D/2<l\le10H}F_l\ge (1-o(1))/(4\beta r_*).
 \tag{87}
$$
For fixed $d,k$ and fixed $l\ge1$, the number of vertices at level $l$ is at most $d(d-1)^{l-1}$ and their total descendant mass tends to one. Therefore
$$
 \liminf F_l\ge\frac1{d(d-1)^{l-1}}.
 \tag{88}
$$
Summing first over any fixed number of levels and then passing to the limit gives the additional $\sigma$ in (85). Without a degree bound $\sigma=0$, and for $k\to\infty$ the bounded term $\sigma$ is absorbed by $o(k)$.

Suppose the first bound in (85) is attained up to $o(V)$. The inner and outer costs are then $C_k\beta^2+o(V)$ and $A_k\beta/r_*+o(V)$ separately, by their lower bounds. The proof in Sections 15–18 uses only these two saturations and the scales (67) after (48). More explicitly, (49)–(52) use the outer saturation, (53)–(59) use the bounded cost and scales, and (60)–(61) use the inner saturation. Equations (62)–(63) then give $(4\beta r_*)^{-1}+o(k)$ for the remaining sum, retaining this expression in place of its value at the optimum height. Together these assertions give equality in the second bound of (85).

### The reverse implication

Suppose now
$$
 \mathbb E L_0=\sigma+\frac1{4\beta r_*}+o(k).
$$
The sum in (87) and the contribution through level $D/2$ must separately attain their lower bounds to within $o(k)$, since the sum beyond $10H$ is $o(k)$ by Section 18. Thus
$$
 \sum_{1\le l\le D/2}F_l=\sigma+o(k),\qquad
 \sum_{D/2<l\le10H}F_l=\frac1{4\beta r_*}+o(k).
 \tag{89}
$$
For fixed $d,k$, equality in (88) holds at every fixed level. Equality in the corresponding Cauchy–Schwarz bound forces the full number of vertices at each fixed depth eventually and all masses tending to their equal values. In particular the fixed-radius conclusion of Theorem 4 follows. For fixed $k$ without a degree restriction $F_1=o(1)$. For $k\to\infty$, monotonicity in (89) gives $F_{\lceil\epsilon k\rceil}=o(1)$ for every fixed $\epsilon>0$. These are the central conditions used in Section 23.

We show that they are accompanied by (80). Define
$$
 G_n(t)=r_* F_{\lfloor t/\beta\rfloor}
   \mathbf1_{\{D/2<\lfloor t/\beta\rfloor\le10H\}} .
$$
The lower limit at each $t>0$ is at least $e^{-4t}$ by the proof of (87), and $\int G_n\to1/4$ by (89). Dominated convergence of $\min(G_n,e^{-4t})$ gives $L^1$ convergence to $e^{-4t}$. On every compact subinterval of $(0,\infty)$ the functions are eventually nonincreasing, so convergence is uniform there by comparison with averages over adjacent intervals. Likewise the tail probabilities of $\beta|X'|$ converge uniformly there by (77) and monotonicity.

Writing $N_l$ for the number of vertices at level $l$, Cauchy–Schwarz and (9) now give, for $l=\lfloor t/\beta\rfloor$,
$$
 N_l\sim r_*,\qquad
 \sum_{|v|=l}\left(s_v-e^{-2t}/r_*\right)^2=o(1/r_*),
 \tag{90}
$$
uniformly over such compact intervals. The proof following (51) gives the disjoint paths and their interval $[a,b]$ as in Theorem 4, by the edge budget and monotonicity of the level sizes through $h-100H$. Use $\mathcal P$ as in Section 23. On each of the levels in (90), all but $o(r_*)$ vertices belong to $\mathcal P$. Hence the sum of the squared masses outside $\mathcal P$ there is $o(1/r_*)$. Integrating over compact intervals and using the $L^1$ convergence of $G_n$ for the tails proves the second part of (80).

To prove the first part, fix $0<\epsilon<T_1<\infty$. Choose the cut of Section 22 with $M>T_1+3$. On the selected path interiors through depth $M/\beta$ the mass $m_v$ is constant along each path, since the cut itself lies inside the interval $[a,b]$ of the long paths. Denote the value on path $i$ by $m^{(i)}$. Write $v_i(l)$ for its vertex at depth $l$. At $l_1=\lfloor1/\beta\rfloor$ and $l_2=\lfloor2/\beta\rfloor$,
$$
 s_{v_i(l_1)}-s_{v_i(l_2)}
     =\sum_{l_1\le l<l_2}p_{v_i(l)} .
$$
By (90) and Cauchy–Schwarz, the differences on the left equal $(e^{-2}-e^{-4})/r_*$ with absolute errors summing to $o(1)$ over $i$. By (77), the right sides equal $(e^{-2}-e^{-4})m^{(i)}$ with the same type of error. Consequently
$$
 \sum_i |m^{(i)}-1/r_*|=o(1).
$$
For $l=\lfloor t/\beta\rfloor$, $\epsilon\le t\le T_1$, (77) and the negligible trimming at each level yield
$$
 \sum_i |\Delta_i|=o(1),\qquad
 \Delta_i=p^\circ_{v_i(l)}/\beta-2e^{-2\beta l}/r_* .
$$
In addition,
$$
 |\Delta_i|\le
 K_{16}/r_*+K_{16}|s_{v_i(l)}-e^{-2t}/r_*|
$$
by (68) and the trimming. Multiplying this inequality by $|\Delta_i|$, summing and using (90) gives
$$
 \sum_i\Delta_i^2\le o(1/r_*)+
       o(1/\sqrt{r_*})\sqrt{\sum_i\Delta_i^2}=o(1/r_*)
$$
where the last estimate follows by solving the quadratic inequality. This holds uniformly on the compact interval. Summation over these levels gives $o(\beta/r_*)$ for the squared errors in (80) there. On the remaining levels of $\mathcal P$, the squared weights $(p_v^\circ)^2$ are bounded by $K_1^2\beta^2 s_v^2$ and the squared model weights have geometric tails. Thus (89) and the $L^1$ convergence of $G_n$ allow $\epsilon\downarrow0$ and $T_1\to\infty$, proving all of (80).

The rest of Section 23 uses only (67), $\beta r_*\asymp1/k$, the central conditions above and (80). It gives (64) for all $j=o(1/\beta)$ and in particular equality in the first bound of (85) at $j=k$. This proves the equivalence at prescribed height. At $h\sim h_*(C_k/B_k)^{2/3}$ the two expressions in (85) have their values in (46) and (84) by (48), completing the proof.
