# Stability and the mean length of a shared path

This part uses the notation of [the unrestricted theorem](all-trees.md) and [the theorem with a degree bound](degree-distance.md). We study arbitrary sequences attaining the lower bound to first order. The two survivors are typically far apart. Pairs whose paths back to the center have a long common part are rare, yet their contribution to the expected length of that common part is detectable.

## 14. Shape and probability at near equality

Allow either all trees or trees with a fixed degree bound $d\ge3$. Set
$$
 C=\begin{cases}
 B & \text{without a bound},\\
 C_{d,k} & \text{with a bound},
 \end{cases}
\qquad
 \sigma=\begin{cases}
 0 & \text{without a bound},\\
 \dfrac{d-1}{d(d-2)} & \text{with a bound}.
 \end{cases}
$$
Suppose $1\le k=o(\sqrt n)$ and
$$
D_k(T)\sim V(C/B)^{1/3}.
\tag{46}
$$
Root at any median $o$ of the survivor law. Use $h,\beta,H,D,T'$ as in Sections 2–3, and put $r_*=n/h$. The depth of a vertex is denoted by $|v|$. The last common ancestor of the two survivors $X,Y$ is denoted by $X\wedge Y$.

**Theorem 4.** Under (46) the following assertions hold.

1. The height satisfies $h\sim(n/R)(C/B)^{2/3}$. There is a family of $(1+o(1))r_*$ disjoint descending paths in $T'$ starting at a common depth $a=o(1/\beta)$ and ending at a common depth $b\sim h$. Their interior vertices have degree two in $T'$. They contain $n-o(n)$ of the edges of the original tree.
2. The law of $X$ is within $o(1)$ in total variation of the following experiment. Choose one of these paths uniformly. Independently choose a depth $j$ from $a$ through $b$ with probability proportional to $e^{-2\beta j}$ and return the vertex of that depth on the chosen path.
3. If $k$ is fixed and there is no degree restriction, the largest mass of a component after removing $o$ tends to zero. With a fixed degree bound $d$ and fixed $k$, at each fixed radius the rooted tree eventually agrees with the infinite $d$-regular tree. Each vertex at fixed depth $j\ge1$ has descendant mass tending to $1/(d(d-1)^{j-1})$. In both cases the median is eventually unique.
4. The common path has expected length
$$
\mathbb E|X\wedge Y|=\sigma+\frac{C}{2A}+o(k).
\tag{47}
$$
In particular for $k=1$ this is $1/2+o(1)$ without a degree bound and $115/63+o(1)$ for maximum degree three. For $k\to\infty$ it is asymptotic to $k/2$ in either setting.

Consequently the rescaled depths of any fixed number of independent survivors converge jointly to independent exponentials of rate two. Their pairwise distances multiplied by $\beta$ converge jointly to the pairwise sums of those exponentials. Indeed $k\beta\to0$ and (47) makes all the rescaled common lengths negligible in probability. These distributional conclusions also follow from parts 1 and 2, since independently chosen paths are distinct with high probability.

## 15. Saturation away from the center

The unique minimizers in (28) and (44), applied on subsequences if necessary, give
$$
 h\sim h_*(C/B)^{2/3},\qquad
 \beta r_*\sim A/(2C),\qquad
 D_k(T')\sim 3C\beta^2 .
\tag{48}
$$
The inner and outer probabilities of (24) and (27) must be asymptotic to $C\beta^2$ and $A\beta/r_*$, respectively. This follows from their separate lower bounds and their sum. For the inner bound with fixed degree and fixed $k$ use Section 12. The probability of a close pair straddling the two regions is $o(V)$. In this part use $p_v,s_v,J$ for the pruned tree $T'$.

Take $\mathcal W$ as in Section 7, now with $M=M_n\to\infty$ sufficiently slowly, for instance $M_n=\sqrt{\log R}$. The same exclusions have mass $o(1)$ and $j_0=\lfloor M_n/\beta\rfloor<10H$. Put $f_v=e^{-2\beta |v|}$. For $\widetilde p_v=\Pr(X'=v,G)$ the three bounds used there are
$$
\sum_{\mathcal W}\widetilde p_v^2\le(1+o(1))\beta/r_*,
\quad
\sum_{\mathcal W}\widetilde p_v f_v\ge 1/2-o(1),
\quad
\sum_{\mathcal W} f_v^2\le(1+o(1))r_*/(4\beta).
\tag{49}
$$
The first uses saturation of the outer cost. Thus all three bounds are asymptotic equalities by Cauchy–Schwarz. In particular
$$
 \sum_{\mathcal W}(\widetilde p_v-2\beta f_v/r_*)^2=o(\beta/r_*).
\tag{50}
$$

Write $N_j$ for the size of level $j$ in $T'$. These sizes are nondecreasing through level $h-100H$ and are at most $(1+o(1))r_*$ through $10H$ by (9). For every fixed $t>0$,
$$
 N_{\lfloor t/\beta\rfloor}\sim r_* .
\tag{51}
$$
Otherwise the third sum in (49) would have a fixed relative deficit from the levels through $\lfloor t/\beta\rfloor$. The same conclusion holds at $b=\lfloor(1-\epsilon)h\rfloor$ for every fixed $\epsilon\in(0,1)$. Indeed if $N_b$ exceeded $r_*$ by a fixed fraction then the levels from $b$ through $h-100H$ would force a fixed excess over the budget of $n$ edges, using (51) and monotonicity for the earlier levels.

By diagonal choice take $a\ge 2D+1$ with $\beta a\to0$ and $b\le h-100H$ with $b/h\to1$ such that $N_a,N_b\sim r_*$. All but at most $N_b-N_a=o(r_*)$ vertices at depth $a$ have exactly one descendant at depth $b$. The corresponding paths prove part 1, since every branch in $T'$ reaches depth $b$.

We give details of the total variation assertion, since (50) only controls a subset of vertices. At depths $j\le M/\beta$ with fixed $M>0$, there are $O_M(r_*/\beta)$ vertices. The sum of the absolute errors in (50) over these depths is $o(1)$ by Cauchy–Schwarz. The omitted vertices in $\mathcal W^c$ at these depths carry $o(1)$ survivor mass, and their squared weights $f_v^2$ sum to $o(r_*/\beta)$ by the last equality in (49) and (9). Hence the model weights $2\beta f_v/r_*$ on the omitted vertices also have total $o(1)$ there. The total difference between $\widetilde p$ and $p$ is at most $\Pr(G^c)=o(1)$.

Through these depths the vertices outside the selected paths number $o(r_*/\beta)$, by $\beta a=o(1)$, (9) and the number of paths. The uniform-path experiment has weights $(1+o(1))2\beta f_v/r_*$ on the selected paths by geometric summation. Beyond $M/\beta$ its probability tends to $e^{-2M}$ and the survivor tail is at most $e^{-2M}+o(1)$ by (19). Letting $M\to\infty$ proves part 2 after the coupling with $X$. In particular
$$
\Pr(J\ge t/\beta)\longrightarrow e^{-2t}\qquad(t>0).
\tag{52}
$$

## 16. From a descendant mass to a point probability

We will need control of rare events that total variation alone does not provide. For $v\ne o$ we prove, with an absolute $c>0$ along the sequence,
$$
 p_v\ge c\beta(s_v-R^{-10})_+ .
\tag{53}
$$
Call the labels retained at the end of Section 4 **regular**. They have total winning probability $1-o(1)$ and $Q_i(t_0)\le R^{-1+o(1)}$. At and below the cut in a regular label we prove the sharper bound
$$
 p_v\ge(2-o(1))\beta(s_v-R^{-10})_+ .
\tag{54}
$$

### A longer window

Let $t_1=t(1)$ and $t_-=t(50\log R)$, with $t$ as in Section 4. Throughout $s\ge t_- -20D$ we have
$$
 Q_i(s)\le R^{-1/4+o(1)}\quad\text{for all labels},
 \qquad Q_i(s)\le R^{-1+o(1)}\quad\text{for regular labels}.
\tag{55}
$$
Indeed start at $t_0=t(\sqrt{\log R})$ and move left by $10\log\log R/\beta+20D$. This stays above $h/2$. By (13), a tail in this range is at most $(\log R)^{O(1)}$ times its value at $t_0$ plus $R^{-30}$, using exponent 40 and integrating from a first crossing if necessary. This proves the two bounds on that range by (15) and (16). While moving left, tails of initial size at least $R^{-30}$ grow at logarithmic rate at least $\beta/3$ by (H2). Their sum starts at $(1+o(1))\sqrt{\log R}$ by (15) and exceeds $50\log R$ within the first $10\log\log R/\beta$. This proves (55).

Let $S$ be any subset of the cut labels. Put $r_S(s)=\sum_{i\in S}r_i(s)$ and $\alpha(S)=\sum_{i\in S}\alpha_i$. We claim that
$$
 \alpha(S)\le C_1 r_S(t_1)+R^{-20}.
\tag{56}
$$
First consider the unshifted race. The winning probability of $S$ is
$$
 \int_0^\infty r_S(t(y))e^{-y}\,dy .
$$
This follows by integration by parts, as in the interpretation of (C3). The same formula holds with nonnegative shifts of at most $10D$, using the corresponding shifted functions and inverse. At each $y$ the shifted inverse lies between $t(y)$ and $t(y)+10D$. Thus the shifted integrand before the exponential factor is at most $r_S(t(y)-10D)$ where this is defined, and is always at most $y$.

For $1\le y\le50\log R$, (H2) and (55) give
$$
-\frac{d}{ds}\sum_i r_i(s)\ge (\beta/3)\sum_i r_i(s)
\qquad(t_-\le s\le t_1).
$$
Here terms with $Q_i<R^{-40}$ can be omitted since the entire sum is at least one and the other terms have logarithmic rate at least $(1/2-o(1))\beta$. Therefore $t_1-t(y)\le 3\log y/\beta$. By (13), integrated as above, and (55),
$$
 r_S(t(y)-10D)\le C_2\max(1,y)^{C_2}
              \big(r_S(t_1)+R^{-35}\big)
 \quad(0<y\le50\log R).
$$
For $y<1$ use monotonicity. Integration against $e^{-y}$, bounding the remaining tail by the integral of $ye^{-y}$, proves (56) conditional on any admissible shifts. The root prefixes exceed the shift limit with probability $O(n^{-30})$. This proves the claim.

Each complement of a root direction has winning probability at least $1/2-o(1)$ by (11) and the original median property. For such a complement $S$, (56) implies $r_S(t_1)\gtrsim1$. By going left from $t_0$ we also obtain a time $t_{\rm low}=t_0-10\log\log R/\beta$ for which
$$
 \Pr\big(\max_{i\in S}T_i<t_{\rm low}\big)\le R^{-30}.
\tag{57}
$$
In fact the argument proving (55) gave its tail bounds all the way down to $t_{\rm low}-20D$. At $t_0$ the sum of the tails in $S$ is bounded away from zero by monotonicity from $t_1$. Tails of initial size at least $R^{-30}$ grow by a factor at least $(\log R)^{10/3}$ in this descent, which suffices for (57).

### The two sides of the cut

First let $0<|v|<D$. Condition as in Section 6, with all path sums above the cut excluding $E_v$ at most $10D$. Let $S$ be the labels below $v$. Group their incoming directions together and compare their maximum with that of the complement. The two maxima are independent under the conditioning. Their difference in absolute value bounds the gap of the two largest individual directions from above.

For each group $U=S,S^c$ its conditional density on $[t_1,t_1+1/\beta]$ is at least
$$
 c_1\beta\big(r_U(t_1)-R^{-25}\big)_+ .
$$
Indeed the distribution factor is bounded below by a positive constant, using (14) at $t_1$ and monotonicity. For labels with $Q_i(t_1)\ge R^{-30}$ the tails stay within constant factors of their initial values by (13) with exponent 40, even after the shifts. Apply (H2) and (55) to their logarithmic derivatives, and sum. All smaller labels together cost $o(R^{-25})$ in the initial sum.

The complement contains the complement of the entire root direction leading to $v$, so its initial value is bounded below by (56). Also $s_v\le\alpha(S)$ by the winning path property, including when the survivor is above the cut but in the subtree of $v$. Integrate both densities over the displayed interval with the two arguments within one of each other. This region has area at least $1/\beta$ for large $n$, and $E_v>1$ suffices. Equation (56) and the probability $1-o(1)$ of the conditioning restriction now give (53).

Next let $|v|\ge D$, with cut ancestor $i$. Write $U$ for the downward maximum excluding $v$ and $W$ for the incoming time from the parent side. For a leaf take $U=0$. These variables are independent. The law of $U$ is stochastically bounded above by that of $T_i$ by the path formula. Also $W\ge t_{\rm low}$ except with probability at most $R^{-30}$ by (57).

Set $a=1$ if $i$ is regular and $a=1/4$ otherwise. For fixed $M>0$, $t\ge t_{\rm low}$ and $0\le u\le M$, the upper tail $Q_U$ satisfies
$$
 Q_U(t-u)-Q_U(t+u)
 \ge (2\sqrt a-o(1))\beta u\big(Q_U(t)-R^{-30}\big)_+ .
$$
To see this, when $Q_U(t)>R^{-30}$ integrate (H2) in both directions. By (55) and its extension to $t_{\rm low}-20D$ the logarithmic rate is at least $(\sqrt a-o(1))\beta$ until the tail drops below $R^{-30}$. In the forward direction the decrease is at least $(1-e^{-(\sqrt a-o(1))\beta u})(Q_U(t)-R^{-30})$ even if that crossing occurs. The other direction gives at least the same increase. The claim for a leaf is immediate.

Integrate at $t=W$ against $e^{-u}\,du$ on $[0,M]$. Survival follows from $|U-W|<E_v$, and $\Pr(U>W)\ge s_v-p_v$. Thus
$$
 p_v\ge(2\sqrt a-o(1))\beta
 \left(\int_0^M u e^{-u}\,du\right)(s_v-p_v-2R^{-30}).
$$
Moving the $p_v$ term to the left and letting $M\to\infty$ proves (53) and (54).

## 17. Near the root

Choose the window of Section 5 expanding sufficiently slowly, for instance successively $[1/j,j]$ for integers $j\ge2$ at sufficiently late indices. By diagonal choice we may use (23) with $Z=1-o(1)$ and all the fixed-window errors tending to zero, including the conclusion at depth $\lfloor D/4\rfloor$. There is also the comparison
$$
 \|\mu-\alpha\|_{\rm TV}=o(1).
\tag{58}
$$
Indeed for a fixed window and any subset $S$, apply the shifted integral formula from (56) conditional on the prefixes. For shifts at most $10D$ the inverse changes by at most $10D$, so the sum of the shifted logarithms over $S$ changes by $o(1)$ uniformly in $S$ on the window by Section 5. The omitted labels have logarithmic sum $o(1)$. The integral outside the window is at most $1-Z$ and the normalization in (21) costs at most $1-Z+o(1)$. Prefix failure has probability $o(1)$. This proves (58) by a further slow choice. In particular, for any vertex above the cut, all the component probabilities for $\mu$ agree with those for the survivor up to $o(1)$ uniformly over unions of components. Couple to the actual winning label using (11) and $\Pr(J<D)=o(1)$, then use the pruning coupling.

For $0<j_1\le j_2\le D/2$ with integer endpoints (also allowed to depend on $n$), write $P_{[j_1,j_2]}$ for the probability of an inner close pair whose first depth belongs to the stated interval. For $j_1\ge k$ we have
$$
 \sum_{j_1\le |v|\le j_2}s_v^2
 \le \frac{C_3 P_{[j_1,j_2]}}{k\beta^2}+o(k).
\tag{59}
$$
For each $v$ count it as first endpoint and take the second endpoint to be any ancestor at distance $0,\ldots,k-1$. Their masses $s$ are at least $s_v$. They could include the root only if $|v|<k$. Apply (53) to both endpoints. Replacing $(s_v-R^{-10})_+^2$ by $s_v^2$ costs at most $2R^{-10}$ per level since the $s_v$ sum to at most one, and $DR^{-10}=o(k)$.

### Unrestricted trees and growing thresholds

Suppose first that $C\sim B$, as holds without a degree restriction or when $k\to\infty$. By (23), (48) and the three pairings in Section 6 the excess $\Psi_k(J_4)$ on the distinct-ancestor event has expectation $o(B)$, counting it as zero on the complement. For any fixed $\epsilon>0$ put $l_*=\lceil\epsilon k\rceil$. Then
$$
 \max_{|v|=l_*} s_v=o(1).
\tag{60}
$$
Otherwise some subtree there has $\mu$-mass bounded below by (58). The complement of its first root direction has $\mu$-mass at least $1/2-o(1)$. With probability bounded away from zero two samples are in that subtree and two in the complement, and the distinct-ancestor event holds. Every edge from the root to $v$ separates these samples two and two. Thus $J_4\ge l_*$, forcing $\Psi_k(J_4)\gtrsim_\epsilon B$ by (34), a contradiction. With fixed $k$ choose $\epsilon<1/k$ to obtain part 3 in the unrestricted case.

Now with probability $1-o(1)$ four independent labels already have distinct ancestors at depth $l_*$, by (58) and (60). All the junctions are at smaller depths, so the calculation in Section 6 gives at least $B$ in pairing average using only vertices of depths $<l_*+k$. Therefore $P_{[l_*+k,\lfloor D/2\rfloor]}=o(B\beta^2)$ by saturation. Equation (59) bounds the sum of $s_v^2$ there by $o(k)$. Between $l_*$ and $l_*+k-1$ use (60) and monotonicity of the level sums to get $o(k)$ again. Through depth $l_*-1$, excluding the root, the sum is at most $\epsilon k$.

### Fixed degree and fixed threshold

Take $d,k$ fixed. Repeat Section 12 with the slowly expanding window. Equation (43) holds with a bounded right side directly from (23) and (48). In (42) we can choose $s\to\infty$ with the sum of squared entering masses $o(1)$, by averaging only over the later half of the admissible levels. All nonnegative differences in the splitting inequalities used to obtain (42) sum to $o(1)$. Indeed any fixed positive total would raise the inner lower bound above $(C+o(1))\beta^2$ by a fixed multiple of $\beta^2$, since $a_k>0$.

Consequently at the temporary $\mu$-median the child masses tend to $1/d$ by compactness and the strict root inequality. This vertex lies above the cut. By (58) each direction there has survivor probability at most $1/d+o(1)$ even in the original tree. All are strictly below $1/2$, so this vertex is the unique median $o$. The same uniqueness follows from (60) with $l_*=1$ in the unrestricted case. At every successive fixed level the entering masses converge to the equal-split values by induction and the strict nonroot inequality. All prescribed child slots are occupied eventually since these limiting masses are positive. The degree bound excludes extra children in the original tree at these vertices. This proves part 3.

For each fixed radius $m$, the $c_v$ of (23) through that radius tend to the corresponding probabilities on the regular reference tree. Here a path joins two independent infinite rays from the root sampled by equal splitting, using their doubly infinite connecting path. The sum of $c_v c_w$ for $d(v,w)<k$ over this infinite tree equals $C$ by monotone convergence, the three pairings and (35)–(36) at equality. Four samples diverge at finite depths almost surely and the expected number of separating edges is $6S<\infty$. Thus the inner probability with both vertices through radius $m$ has lower bound $(C-\epsilon_m-o(1))\beta^2$ for $\epsilon_m\to0$. By (59) and saturation the sum of $s_v^2$ at depths $m<|v|\le D/2$ has vanishing upper limit as $m\to\infty$. At fixed depth $j\ge1$ the limiting sum is $1/(d(d-1)^{j-1})$, summing over levels to $\sigma$.

Combining both cases and letting $\epsilon\downarrow0$ where needed yields
$$
 \sum_{1\le |v|\le D/2}s_v^2=\sigma+o(k),
 \qquad \sum_{D/2<|v|<D+k}s_v^2=o(k).
\tag{61}
$$
For the second assertion use monotonicity and the $o(k)$ bound already proved on $D/4\le |v|\le D/2$. For growing $k$ the bounded term $\sigma$ is absorbed by the error. As before, subsequence extraction covers varying thresholds.

## 18. The remaining common length

For a tree rooted at $o$, the expected length of the common path is the sum of squared descendant masses over nonroot vertices. Indeed the edge entering a vertex belongs to both paths exactly when both samples belong to the corresponding subtree. By (61) it remains to evaluate the sum at depths at least $D+k$ and justify the coupling in expectation.

Let $\mathcal L$ consist of the vertices at depths from $D+k$ to $\lfloor10H\rfloor$, and let $\mathcal L_1$ be those with regular cut ancestors and $\mathcal L_2$ the rest. By (52) and the $o(1)$ total winning probability of nonregular labels,
$$
 \sum_{v\in\mathcal L_1}s_v^2
 \ge (1-o(1))\frac1{4\beta r_*}.
\tag{62}
$$
Indeed at level $\lfloor t/\beta\rfloor$ the sum of these masses tends to $e^{-2t}$ for fixed $t>0$, since any survivor below that level has the same cut label as the winner. Use Cauchy–Schwarz with at most $(1+o(1))r_*$ vertices by (9), then integrate the level sums as step functions of $t$. Fatou's lemma gives $\int_0^\infty e^{-4t}\,dt=1/4$ in units of $1/(\beta r_*)$.

For each such vertex $v$ use the $A$ ordered pairs with itself and with each of its first $k-1$ ancestors in both orders for distinct vertices. They all belong to the outer region, and each has both endpoints in the same cut label. All pairs used are distinct. Thus (53)–(54) give
$$
 (1+o(1))A\beta/r_*
 \ge A\beta^2\left((4-o(1))\sum_{v\in\mathcal L_1}s_v^2
                +c^2\sum_{v\in\mathcal L_2}s_v^2-o(k)\right).
$$
As in (59) the total error from subtracting $R^{-10}$ inside the squares is $O(HR^{-10})=o(k)$ by (48). With (62) this proves
$$
 \sum_{v\in\mathcal L}s_v^2
 =\frac1{4\beta r_*}+o(k)=\frac C{2A}+o(k).
\tag{63}
$$

Finally both survivor depths in the coupling of Section 3 have negligible expected contribution from beyond $10H$. To see this, let $\mathcal Z$ be the maximum absolute deviation of centered root path sums in the original tree, as in (H6). There are two root directions of height at least $h-5H$ in both trees. Use (4) with a competing leaf that deep in a different root direction. If the survivor has positive depth $j$, then
$$
 2(j-1-\mathcal Z)\le5H+2\mathcal Z .
$$
Consequently either depth exceeding $10H$ requires $\mathcal Z>H$ for large $n$. By (H6),
$$
 \mathbb E[(H+1+\mathcal Z)\mathbf1_{\{\mathcal Z>H\}}]
 =O(HR^{-20})=o(k).
$$
Indeed choose the constant in $H$ large enough for the (H6) threshold at $u=20\log R$ to be at most $H$. Sum the thresholds at $u=20\log R+j+1$ against $R^{-20}e^{-j}$ for integers $j\ge0$. They are $O((1+j)H)$ by (6). The mean contribution of depths past $10H$ is therefore $o(k)$ for each tree. Through $10H$ the coupling error in expected common length is $O(HR^{-20})$, by coupling two runs independently and truncating the common length. Combining (61) and (63) proves (47) and finishes Theorem 4.
