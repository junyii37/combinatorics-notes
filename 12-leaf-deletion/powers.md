# Several survivors and power sums under uniform leaf deletion

Start with a tree $T$ of $n$ edges. Delete a uniformly chosen leaf at each step until only one vertex remains. Let $p_v$ be the probability that the survivor is $v$. For a fixed real $s>1$ put
$$
 H_s(T)=\sum_v p_v^s .
$$
If $s$ is an integer this is the probability that $s$ independent runs all end at the same vertex. For general $s>1$, minimizing the sum maximizes the Rényi entropy of order $s$.

There is a change in the optimal central tree at $s=2$. A spider consists of paths joined at one common vertex, and is balanced if their lengths differ by at most one. Without a degree restriction, a balanced spider attains the sharp leading constant for $1<s\le2$. For every $s>2$ it is strictly advantageous to spread the central mass over several vertices. We give a finite variational approximation with explicit error estimates for the constants.

We use the clock and cut estimates of [Sharp survivor distances under uniform leaf deletion](trees.pdf), referred to as the main paper. Equations of this paper have labels beginning with P. Other equation numbers, including the H, C and U estimates, refer to the main paper. The scales in this paper depend on $s$. All logarithms are natural.

## 1. Constants and statement

Let $d\ge3$ be fixed, or $d=\infty$ in the unrestricted problem. For finite $d$, take the infinite $d$-regular tree and a nonatomic probability law on its ends, equivalently a distribution of infinite rays from any root with no individual ray of positive probability. The measure assigns a mass to each direction at each vertex. Let
$$
 c_v=1-\sum_{\text{directions }S\text{ at }v}\mu(S)^2 .
$$
Thus $c_v$ is the probability that the path between two independent ends passes through $v$. Define
$$
 J_{s,d}=\inf_\mu\sum_v c_v^s,\qquad
 J_{s,\infty}=\inf_{d\ge3}J_{s,d}.
 \tag{P1}
$$
Lower maximum degrees are included by placing zero mass in spare directions. In particular the finite-degree constants are nonincreasing in $d$.

Put $J=J_{s,d}$ and
$$
 \begin{gathered}
 \lambda_s=\frac{2^{s-1}}s,\qquad
 K_s=\frac{s-1}s\lambda_s,\\
 R=\left(\frac{(2s-1)K_s^2 n}{2\log n}\right)^{1/(2s-1)},
 \qquad
 h_*=\frac nR,\qquad
 \rho=\sqrt{\frac{2\log R}{h_*}} .
 \end{gathered}
 \tag{P2}
$$
Thus $\rho R^{s-1}\to K_s$ and $n\asymp R^{2s-1}\log R$.

**Theorem.** For fixed $s>1$ and $d\in\{3,4,\ldots,\infty\}$,
$$
 \min_{\substack{|E(T)|=n\\ \Delta(T)\le d}} H_s(T)
 \ \sim\
 \frac{2s-1}{s-1}\,\rho^s\,
 J_{s,d}^{(s-1)/(2s-1)} .
 \tag{P3}
$$
Moreover
$$
 J_{s,\infty}=1\quad(1<s\le2),\qquad
 J_{s,\infty}<1\quad(s>2).
 \tag{P4}
$$
At $s=2$ the bounded-degree constant $J_{2,d}$ is exactly $C_{d,1}$ of (31). For every $s>1$ the finite minimizations in Section 2 below determine all the constants to arbitrary accuracy. For finite $d$, Section 10 reduces the exact value to a single finite minimization. In particular $J_{s,d}$ is algebraic for integer $s>1$.

For $d=3$ one has $J_{3,3}=25868/29295$ by (P20), and $0.740507510<J_{3,\infty}<0.740507539$ by the rational certificate in Section 9. For three independent survivors the minimum is of order $(\log n/n)^{6/5}$, with multiplier
$$
 \left(\frac{1024 J_{3,d}^2}{3645}\right)^{1/5}.
$$
This form follows from $\rho\sim K_3/R^2$ and $(2s-1)K_s^2/2=160/81$ at $s=3$. The multiplier is between $0.687911027$ and $0.687911039$ without a degree restriction. It is about $0.73808814$ for maximum degree three and $0.77574768$ for spiders with arbitrary arm lengths, by Section 8.

Every sequence attaining (P3) has height
$$
 h\sim h_*J^{2/(2s-1)}
 \tag{P5}
$$
at any median of the survivor law. A median is a vertex $o$ such that every component of $T-o$ has mass at most $1/2$. The height is the maximum depth $|v|=d_T(o,v)$. As in Theorem 4 of the main paper, all but $o(n)$ edges lie on $(1+o(1))n/h$ disjoint descending paths of lengths $(1+o(1))h$. The survivor law is within $o(1)$ in total variation of choosing one of these paths uniformly and then choosing the depth $j$ on it with weights proportional to $e^{-2\beta j}$, where $\beta=\sqrt{2\log R/h}$.

## 2. Finite variational estimates

A median of an end law is a vertex at which all directional masses are at most $1/2$. One exists, since a walk into components of mass greater than $1/2$ would otherwise follow an infinite ray of mass at least $1/2$. At a median $c_v\ge1/2$. Thus $J_{s,d}\ge2^{-s}$. A finite upper bound depending only on $s$ is obtained by equal binary splitting after three equal branches at the root, since for incoming mass $m_v$ one has $c_v\le2m_v$ away from the root.

Root at a median. At a nonroot vertex with entering mass $x\le1/2$ and child masses $x_i$ summing to $x$, one has
$$
 c_v=2x-x^2-\sum_i x_i^2,\qquad x\le c_v\le2x.
$$
Use $q=d-1$ for finite $d$. To minimize the sum over depths $0,\ldots,t-1$, take $F_0(x)=0$ and compute
$$
 F_{a+1}(x)=
 \min_{\substack{x_i\ge0,\ \sum_{i=1}^q x_i=x}}
 \left[\left(2x-x^2-\sum_{i=1}^q x_i^2\right)^s+
                         \sum_{i=1}^q F_a(x_i)\right].
$$
At the root put
$$
 J^{(t)}_{s,d}=
 \min_{\substack{0\le x_i\le1/2,\ \sum_{i=1}^d x_i=1}}
 \left[\left(1-\sum_{i=1}^d x_i^2\right)^s+
                         \sum_{i=1}^d F_{t-1}(x_i)\right].
 \tag{P6}
$$
These are compact finite minimizations. Continuity of the functions follows by writing the child masses as $x$ times a vector in a fixed simplex. Equivalently (P6) is one minimization over the terminal masses at depth $t$.

Clearly $J^{(t)}_{s,d}\le J_{s,d}$. In an optimal finite split, $\sum_{|v|=a}m_v^s$ is nonincreasing in $a$ and its sum over $1\le a<t$ is at most $J^{(t)}_{s,d}$. The level $t$ sum is therefore at most $J^{(t)}_{s,d}/(t-1)$ for $t\ge2$. Extending every mass there by equal binary splitting costs at most $2^s/(1-2^{1-s})$ times the level sum. We obtain
$$
 J^{(t)}_{s,d}\ \le\ J_{s,d}\ \le\
 J^{(t)}_{s,d}\left(1+\frac{2^s}{(1-2^{1-s})(t-1)}\right).
 \tag{P7}
$$

The restriction to a finite degree is itself quantitative. Let $b\ge2$ be an integer and take any finite-degree end law of cost $E<\infty$ rooted at a median. At every retained vertex with mass $m$ keep its $b$ largest child branches, or all if fewer, and distribute the remaining mass $\tau$ equally among $b$ new children. Below the new children use equal binary splitting. Apply the same prescription recursively on retained old branches. All original children that are removed have mass at most $m/b$, so their total squared mass is at most $m^2/b$. The replacements also have squared sum at most $m^2/b$. Hence the change of $c_v^s$ at this retained vertex is at most $s\,2^{s-1}m^s/b$ by the mean value theorem. All new subtrees attached here together cost at most $2^s b^{1-s}m^s/(1-2^{1-s})$. The retained rays still have no atoms. Since the sum of $m^s$ over all original vertices is at most $1+E$, the new law has maximum degree at most $2b+1$ and cost at most
$$
 E+(1+E)\left(\frac{s\,2^{s-1}}b+
                  \frac{2^s b^{1-s}}{1-2^{1-s}}\right).
$$
Taking infima gives
$$
 0\le J_{s,2b+1}-J_{s,\infty}
 \le (1+J_{s,\infty})
       \left(\frac{s\,2^{s-1}}b+
                   \frac{2^s b^{1-s}}{1-2^{1-s}}\right).
 \tag{P8}
$$

For any end law $\sum c_v^2\ge1$ by the three pairings for four independent rays from Section 6 of the main paper, at threshold one. Indeed almost surely the four ends are distinct, the average number of common vertices of the two paths is at least one, and nonnegative summation gives the stated inequality. Consequently $\sum c_v^s\ge1$ for $1<s\le2$. For equal splitting on the $d$-regular tree,
$$
 \sum_v c_v^s\le (1-1/d)^s+
                   \frac{2^s d^{1-s}}{1-(d-1)^{1-s}} .
 \tag{P9}
$$
The right side tends to one for all $s>1$ and is strictly below one for every fixed $s>2$ once $d$ is sufficiently large. This proves (P4). At $s=2$ the regular reference law has cost $C_{d,1}$ by (35)–(36). The splitting argument in Sections 10–11 of the main paper gives the reverse inequality for arbitrary nonatomic laws, first on finite balls and then letting their radii increase. The boundary term in (42) vanishes since the largest entering mass on a level tends to zero for a nonatomic law on a locally finite tree. Alternatively, equality with $C_{d,1}$ follows by comparing (P3) at $s=2$ to Theorem 2 in the main paper.

## 3. Compactness at the power-sum scale

We recall the clock representation from Section 2 of the main paper. Each vertex $v$ has an independent mean-one exponential clock $E_v$ that starts when $v$ becomes a leaf. Its incoming time from each direction is the maximum sum of clocks on a path from a leaf in that direction to $v$, excluding $v$. It survives if and only if the two largest incoming times differ by less than $E_v$, using zero as the second time at a leaf. The survivor lies on the path from the root to the leaf that wins this competition at the root. Formula (4) bounds the gap to a rival outside the survivor's subtree from below by twice the sum of the clocks strictly between the survivor and the branching point.

We prove a lower bound on sequences satisfying $H_s(T)=O(\rho^s)$. Root at a survivor median $o$, and use $p_v$ for point probabilities and $s_v$ for descendant masses. The subscripted $s_v$ is distinct from the fixed exponent $s$. Since $p_o\le H_s^{1/s}=o(1)$, the vertex estimate (5) gives $p_v\gtrsim s_v/\sqrt{h+\log n}$ up to an additive $O(n^{-20})$ error. At $o$ this yields
$$
 h\gtrsim \rho^{-2}\asymp R^{2s-2},\qquad n/h=O(R\log R).
 \tag{P10}
$$
Here $\rho^{-2}$ is a positive power of $n$ up to logarithmic factors for fixed $s>1$. In particular $h$ grows faster than every fixed power of $\log n$. Raising (5) to the power $s$ after rearranging and summing gives
$$
 \sum_v s_v^s\lesssim h^{s/2}\rho^s .
 \tag{P11}
$$
The error $O(n^{-20})$ in (5) is harmless since $n\,n^{-20s}=o(\rho^s)$.

Define $\beta=\sqrt{2\log R/h}$, $H=C_H\sqrt{h\log R}$ and $D=\lfloor1/(\beta(\log R)^2)\rfloor$. As in Section 3 of the main paper, retain the paths from $o$ to leaves of depth at least $h-100H$, taking the failure probability $O(R^{-B})$ with a sufficiently large fixed $B$, for example $100(s+1)^2$. This is valid by (P10), (H6) and a sufficiently large choice of $C_H$. It suffices to control centered root sums and the root clock here. The two survivors agree outside this exceptional event when run on the same clocks. Both trees have the same height and at least two root directions of height $\ge h-5H$. The change of $H_s$ is $O_s(R^{-B})=o(\rho^s)$ by the Lipschitz bound for $x^s$ on $[0,1]$. The change of (P11) summed over levels is $O_s(h R^{-B})=o(1)$, since on each level the $\ell^1$ change of descendant masses is $O(R^{-B})$. Use $p_v,s_v$ henceforth on the pruned tree and write $J_0$ for the depth of the survivor there.

Each level through $10H$ has at most $M_*=n/(h-110H)$ vertices. Hölder's inequality gives
$$
 \Pr(J_0<m)\lesssim (m M_*)^{1-1/s}\rho
 \qquad(m\le10H).
 \tag{P12}
$$
For $m=O(D)$ this tends to zero because
$$
 M_*D\lesssim \frac n{\sqrt h(\log R)^{5/2}}
       \lesssim R^s/(\log R)^{3/2}.
$$
Cut at depth $D$ as in Section 4 of the main paper, with $\alpha_i$ the probability that the root winner descends from label $i$. Then $\alpha_i\ge s_i$ and $\sum(\alpha_i-s_i)=o(1)$. For a single label the difference is at most the probability on its path of strict ancestors. By (P11), monotonicity of the level sums of $s_v^s$ and Hölder,
$$
 \max_i\alpha_i\lesssim
 \rho\,h^{1/2}D^{-1/s}+\rho D^{1-1/s}
 \le R^{-(s-1)/(2s)+o(1)} .
 \tag{P13}
$$
The final bound uses $h\le n\asymp R^{2s-1}\log R$. The argument holds equally at $\lfloor D/4\rfloor$.

The independent maxima and depth argument of (13)–(18) now applies with $a=(s-1)/(2s)$ in place of $1/4$. At each cut label $i$ let $T_i$ be the maximum clock sum along paths to its descendant leaves, including both endpoints. These maxima are independent. Define $t(y)$ by $\prod_i\Pr(T_i\le t(y))=e^{-y}$. The estimates $M_*=O(R\log R)$, $D\gg\log n$ and $\beta D\to0$ give the prefix and tail-shift estimates. The bound (P13) puts every upper tail at $t_0=t(\sqrt{\log R})$ below $R^{-a+o(1)}$. With probability tending to one at least two independent labels exceed $t_0$. On $J_0\ge x/\beta$, the winning time exceeds the largest competing cut time by at least $(2x-o(1))/\beta$ after removing prefixes, by (4) and concentration of length $\lceil x/\beta\rceil$ paths. Integrating (H2) down to tail $R^{-12}$ and summing over the labels as in (18) therefore gives
$$
 \Pr(\beta J_0\ge x)\le e^{-2\sqrt a\,x}+o(1)
 \qquad(x>0\text{ fixed}).
$$
Combining a fixed positive mass at depths $O(1/\beta)$ with (P12) gives
$$
 (\beta h/n)^{s-1}\lesssim\rho^s\asymp(\rho/R)^{s-1},
 \qquad h\lesssim h_* .
$$

With this sharper height bound (P11) yields
$$
 \sum_{|i|=D}s_i^s
 \lesssim h^{s/2}\rho^s/D
 \lesssim R^{1-s}(\log R)^{(s+4)/2}.
$$
Omit labels with $s_i>e^{\sqrt{\log R}}/R$ or $\alpha_i>2s_i$. The first group has total descendant mass $o(1)$ by the preceding bound and the second group has total winning probability $o(1)$ by $\sum_i(\alpha_i-s_i)=o(1)$. Therefore the remaining labels carry winning probability $1-o(1)$ and each has winning probability $\le R^{-1+o(1)}$. Repeating the depth estimate with exponent $a=1$ on this set gives
$$
 \Pr(\beta J_0\ge x)\le e^{-2x}+o(1)
 \qquad(x>0\text{ fixed}).
 \tag{P14}
$$

## 4. Central and outer probabilities

Fix a window $0<l<1<r<\infty$ and let $Z=\int_l^r y e^{-y}\,dy$. The cut measure argument of Sections 5–6 of the main paper gives a probability measure $\mu$ on the cut and
$$
 p_v\ge(1-o(1))\beta Z\, c_v(\mu)
 \qquad (|v|\le D/2).
 \tag{P15}
$$
Here $c_v(\mu)$ is the probability that $v$ lies between two samples on the cut. For clarity, the inputs to that argument are the maximum bound on all winning probabilities, the same bound aggregated at level $\lfloor D/4\rfloor$, the winning mass $1-o(1)$ of the retained labels with individual probabilities $R^{-1+o(1)}$ or smaller, and the hazard estimates (H2), (H8). They were verified in Section 3 above. The estimate for the length of the fixed time window uses the positive exponent $(s-1)/(2s)$ of (P13) in place of $1/4$. There is no distance threshold in the density overlap argument proving (23). In particular the largest $\mu$-mass below a vertex at level $a=\lfloor D/4\rfloor$ tends to zero.

Replace the descendant mass at each vertex of level $a$ by an infinite binary flow of the same total mass rooted there. Vertices above this level have unchanged path probabilities. The new contribution to the power sum from level $a$ onward is at most
$$
 \frac{2^s}{1-2^{1-s}}\sum_{|v|=a}\mu(\text{descendants of }v)^s=o(1).
$$
The extension respects the degree bound, or has some finite maximum degree in the unrestricted setting. It defines a nonatomic end law after filling empty slots with zero masses as needed. Thus the sum of $c_v(\mu)^s$ through depth $D/2$ is at least $J-o(1)$. Using (P15) and then expanding the fixed window gives
$$
 \sum_{|v|\le D/2}p_v^s\ge(J-o(1))\beta^s .
 \tag{P16}
$$
Since $J>0$, this also gives $h\gtrsim h_*$.

For the outer region take $\mathcal W=\{v:D/2<|v|\le10H\}$ and $f_v=e^{-2(s-1)\beta|v|}$. Equation (P14), integration of the distribution function and Fatou's lemma give
$$
 \sum_{\mathcal W}p_v f_v\ge\frac1s-o(1).
$$
Indeed the limiting lower bound is the expectation of $e^{-2(s-1)x}$ for an exponential of rate two. The omitted early mass is $o(1)$ by (P12) and beyond $10H$ the test function tends uniformly to zero. Also
$$
 \sum_{\mathcal W}f_v^{s/(s-1)}
 \le \frac{M_*}{1-e^{-2s\beta}}\sim\frac{n}{2s\beta h}.
$$
Hölder gives
$$
 \sum_{\mathcal W}p_v^s\ge(1-o(1))\lambda_s(\beta h/n)^{s-1}.
 \tag{P17}
$$
With $x=h/h_*$ bounded above and away from zero, the two estimates give
$$
 \frac{H_s(T)}{\rho^s}
 \ge J x^{-s/2}+\frac{s}{s-1}x^{(s-1)/2}-o(1).
 \tag{P18}
$$
The expression has a unique minimum at $x=J^{2/(2s-1)}$. This proves the lower bound in (P3) and the height assertion.

## 5. Attainment

Fix a finite allowed degree $d_0$ and a finite depth $t\ge2$. When $d<\infty$ take $d_0=d$. Choose a finite split attaining (P6) at $d_0,t$. Take an integer
$$
 r\sim R J^{-2/(2s-1)}
$$
and distribute $r$ arm labels among the positive masses at depth $t$ of this split with rounding error at most one each. There are only finitely many such terminal vertices and each receives at least two labels for large $n$. Remove empty branches of the finite split. At every terminal vertex divide its labels as evenly as possible into $d_0-1$ groups, repeating recursively as in Section 13 of the main paper. Each singleton group becomes an arm, and each larger group creates a child in the core. The core has $O_{d_0,t}(r)$ vertices, diameter $O_{d_0,t}(\log r)$, and every leaf of the core receives an arm. In particular the root has at least two positive directions by its median constraint. Assign arm lengths differing by at most one and totaling the required number of edges after subtracting the core edges.

For a uniformly chosen arm let $\mu_*$ be its attachment point and let $c_v^*$ be the probability that $v$ lies between two independent such attachment points, including endpoints. On levels $<t$, these probabilities converge to those of the finite split. Starting at a terminal group $u$ of mass $m_u$, a core vertex $a$ levels below it has incoming arm mass at most $(m_u+O(1/r))(d_0-1)^{-a}+1/r$ by balanced rounding. The sum of these masses at that level is at most $m_u+O(1/r)$, and $c_v^*$ is at most twice the incoming arm mass. Therefore
$$
 \limsup_{n\to\infty}\sum_{v\text{ in core}}(c_v^*)^s
 \le J^{(t)}_{s,d_0}+O_s\left(\sum_{|u|=t}m_u^s\right)
 \le J_{s,d_0}+O_s(1/t).
 \tag{P19}
$$
For the tail estimate use the largest mass to the power $s-1$ times the sum on the level, the geometric series over $a$, and the vanishing error $O_{d_0,t,s}(r^{1-s}\log r)$.

Let $c$ be the shortest arm length and put $\eta=\sqrt{2\log r/c}$. We use the estimates (U2)–(U9) in the balanced construction of the main paper. Here $r=n^{1/(2s-1)+o(1)}$ and $c\sim n/r=n^{(2s-2)/(2s-1)+o(1)}$. For every fixed $s>1$ both $r$ and $c$ grow polynomially in $n$. The proof of (U2)–(U9) only needs $c\eta^2=2\log r$, $\eta\log n=o(1)$, $c$ growing faster than every fixed power of $\log n$, and $n^{-8}=o(\eta/r^2)$, in addition to the stated core properties. All hold here. More explicitly, the error $O(\eta+u\eta^2+u^2/c)$ in the downward Poisson ratio tends to zero through displacements $u\le M/\eta$ for each fixed $M$. The core time bound $O(\log n)$ is still an $o(1)$ shift on the $\eta$ scale, the dominating tails in (U5)–(U6) depend only on $r$, and $e^{-c_1 c}=o(\eta/r^2)$. No estimate involving a growing short-distance threshold is needed.

By (U8), the arm probabilities at depths $1\le j\le M/\eta$ satisfy $p_{ij}=(2\eta/r)(e^{-2\eta j}+o(1))$ and globally $\sup p_{ij}=O(\eta/r)$. Their total mass through these depths tends to $1-e^{-2M}$. Summing the $s$-powers on this range by a Riemann sum and using the global bound times the remaining mass for the tail gives
$$
 \sum_{i,j\ge1}p_{ij}^s\sim\lambda_s(\eta/r)^{s-1}.
$$
By the ordered pair estimate (U9) and its evaluation, the mass on a core vertex is at most $(1+o(1))\eta c_v^*$ apart from a single exceptional event of total mass $O(n^{-8})$. The exceptional vector has $\ell^s$ norm at most $O(n^{-8})=o(\eta)$, so by the triangle inequality and (P19) the core contributes at most $(J_{s,d_0}+O_s(1/t)+o(1))\eta^s$. As $n\to\infty$, $\eta\sim\rho\sqrt{r/R}$. Now let $t\to\infty$ and in the unrestricted case let $d_0\to\infty$. This achieves the minimum in (P18) to first order and proves (P3).

A balanced spider with any $r\asymp R$ has central probability $(1+o(1))\eta$ by (U9), since the two-sided estimate on compact windows and their exhaustion give this value when all distinct arms are distinct directions at the hub. Thus choosing $r\sim R$ gives the constant in (P3) with $J=1$. No other choice of $r$ can improve that constant within the balanced family. Indeed any sequence with $H_s(T)=O(\rho^s)$ has $h\asymp h_*$. The diameter of a balanced spider is comparable to $n/r$, so the height from any vertex is also comparable to $n/r$, forcing $r\asymp R$. The same calculation at each limit of $r/R$ is minimized at $r/R=1$. This verifies the strict advantage over all balanced spiders when $s>2$.

## 6. Long paths and the survivor law

At near equality in (P3) the two lower bounds (P16)–(P17) are both attained to leading order. Write $r_*=n/h$. All factors in the Hölder argument for (P17) must attain their bounds asymptotically. In particular
$$
 \sum_{\mathcal W}e^{-2s\beta|v|}\sim r_*/(2s\beta).
$$
The level sizes in the pruned tree are nondecreasing through $h-100H$ and are at most $(1+o(1))r_*$ through $10H$. The argument of (51) therefore applies. At each fixed $u>0$ the size at level $\lfloor u/\beta\rfloor$ is asymptotic to $r_*$. The edge budget implies the same at level $\lfloor(1-\epsilon)h\rfloor$ for each fixed $\epsilon>0$. A diagonal choice as in Section 15 of the main paper yields $(1+o(1))r_*$ disjoint paths from depth $a=o(1/\beta)$ to $b\sim h$ accounting for $n-o(n)$ edges, with interior degree two in the pruned tree.

For $v\in\mathcal W$ put $q_v=(2\beta/r_*)e^{-2\beta|v|}$. Equality in the Hölder bounds implies
$$
 \sum_{\mathcal W}p_v^s\ \sim\
 \sum_{\mathcal W}q_v^s\ \sim\
 \sum_{\mathcal W}p_v q_v^{s-1}\ \sim\
 \lambda_s(\beta/r_*)^{s-1}.
$$
It follows that
$$
 \sum_{\mathcal W}|p_v-q_v|^s=o((\beta/r_*)^{s-1}).
$$
Indeed $x^s-y^s-sy^{s-1}(x-y)$ is nonnegative and, where $|x-y|\ge\epsilon(x+y)$, it bounds a fixed positive multiple of $x^s+y^s$ by homogeneity and strict convexity. Its sum is negligible by the three asymptotic equalities. On the other pairs use $|x-y|^s\le2^{s-1}\epsilon^s(x^s+y^s)$ and let $\epsilon\downarrow0$.

Through each fixed depth range $j\le M/\beta$ there are $O_M(r_*/\beta)$ vertices, so the absolute error summed there is $o(1)$ by Hölder. Depths $\le D/2$ carry $o(1)$ probability by (P12), and the vertices through the fixed depth range outside the selected paths number $o(r_*/\beta)$. The model weights on those vertices sum to $o(1)$. Geometric summation normalizes the selected-path law as in Theorem 4 of the main paper. Finally the survivor tail above $M/\beta$ is bounded by $e^{-2M}+o(1)$ from (P14), and the model tail has the same limit. Letting $M\to\infty$ and applying the pruning coupling proves the total variation assertion.

## 7. Three runs with maximum degree three

For three independent runs and degree at most three there is an explicit evaluation
$$
 J_{3,3}=\frac{25868}{29295}.
 \tag{P20}
$$
The unique minimizing end law, up to rooting at its median and tree symmetries, is the equal splitting law on the regular tree.

To prove (P20), put
$$
 P(x)=\frac{32}3x^3-\frac{144}7x^4+
             \frac{72}5x^5-\frac{108}{31}x^6 .
$$
For a binary split of a nonroot mass $0\le x\le1/2$ into $x/2+z,x/2-z$, $|z|\le x/2$, the relevant path probability is $2x-3x^2/2-2z^2$. By expansion,
$$
\begin{aligned}
 &(2x-3x^2/2-2z^2)^3+
      P(x/2+z)+P(x/2-z)-P(x)\\
 &\qquad=z^2\left[32x(1-x)^3+
 \frac{(x^2/4-z^2)
   \{9576x^2-20832x+8928+3248(x^2/4+z^2)\}}{217}\right].
\end{aligned}
$$
The quadratic $9576x^2-20832x+8928$ is decreasing on $[0,1/2]$ and equals $906$ at $1/2$. Thus the expression is nonnegative and equality requires the equal split.

At the root, for $x_1+x_2+x_3=1$ with $0\le x_i\le1/2$ put
$$
 G(x_1,x_2,x_3)=\left(1-\sum_i x_i^2\right)^3+\sum_iP(x_i).
$$
Writing $u=\sum_{i<j}x_ix_j$ and $v=x_1x_2x_3$, this is a polynomial in $u,v$ with
$$
 \partial_v G=-\frac8{217}(819u+567v-22)<0,
$$
since $u\ge1/4$. For fixed $u$, the product $v$ is at most the one for $(t,t,1-2t)$ with $1/6\le t\le1/3$ and $2t-3t^2=u$. Indeed the centered coordinates $z_i=x_i-1/3$ have a fixed sum of squares, and $v=1/27-\sum z_i^2/6+\sum z_i^3/3$. Inequality (39) in the main paper maximizes the third moment at one large and two equal smaller coordinates, allowing the largest entry to exceed $1/2$ in this comparison. By direct expansion,
$$
 G(t,t,1-2t)-\frac{25868}{29295}
 =\frac{16}{5859}(3t-1)^2(6t-1)^2
                           (47+252t-504t^2)\ge0 .
$$
The last factor is positive throughout the interval. Equality at $t=1/6$ in the product comparison would require a root mass $2/3$, excluded by the median property. Thus the only equality case at the root is $t=1/3$.

Add the inequalities over the first $m$ levels. The terminal sum of $P(x)$ tends to zero because $P(x)=O(x^3)$ and the largest mass on level $m$ tends to zero. This proves the lower bound and the equality conditions. Equal splitting attains equality at every vertex, giving (P20).

## 8. Further consequences for degrees and spiders

For every fixed $s>1$ and finite $d\ge3$,
$$
 J_{s,\infty}<J_{s,d+1}<J_{s,d}.
 \tag{P21}
$$
First a minimizing law exists at each fixed finite degree. Choose laws approaching the infimum, root each at a median, and take a diagonal limit of their masses on all the rooted levels of the full $d$-regular tree. The conservation identities and median bounds persist and the cost of the limit is at most the lower limit of the costs. The limiting law is nonatomic because an atom would give a positive lower bound on $c_v\ge m_v$ along an entire ray, contradicting finiteness of the cost.

Take a positive nonroot mass $x$ in this minimizing law arbitrarily small, possible by nonatomicity. With $q=d-1$, the total cost at and below this vertex is at least
$$
 \frac{(2x)^s(1-x)^s}{1-q^{1-s}} .
$$
Indeed for a mass $y\le x$ its path probability is at least $2y(1-y)\ge 2y(1-x)$. At depth $a$ in this subtree at most $q^a$ masses sum to $x$, so their $s$-powers sum to at least $q^{a(1-s)}x^s$. Replace the subtree by equal splitting into $q+1$ children at every step. The maximum degree is now at most $d+1$. The new cost here is at most
$$
 \frac{(2x)^s}{1-(q+1)^{1-s}},
$$
using $c_v\le2m_v$. For sufficiently small $x$ this is strictly smaller. Path probabilities elsewhere are unchanged, proving (P21) by applying the strict inequality twice.

This also gives a quantitative gap. Take $\delta<1/d$ so small that the bracket below is positive. Follow a heaviest child at every step until first reaching mass $x\le\delta$. Nonatomicity guarantees termination, and $\delta/q<x\le\delta$ since the first mass is at least $1/d$. The same substitution gives
$$
 J_{s,d}-J_{s,d+1}\ge
 \left(\frac{2\delta}q\right)^s
 \left(\frac{(1-\delta)^s}{1-q^{1-s}}-
              \frac1{1-(q+1)^{1-s}}\right).
$$

The minimum over **all spiders**, allowing arbitrary arm lengths, has the leading constant in (P3) with $J$ replaced by $1$ for every $s>1$. The balanced construction gives the upper bound. For the lower bound, any spider of the bounded cost in Section 3 has its hub strictly above level $\lfloor D/4\rfloor$. Otherwise there are at most two vertices there in the pruned tree, contradicting (P13) at that level since the winning probabilities sum to one. The hub also survives pruning. Otherwise the remaining tree lies in one arm and has at most two vertices at the cut, again contradicting the vanishing maximum cut mass. Each direction at the hub contains at most one cut label at depth $D$, even when the median lies in an arm. The maximum cut mass of $\mu$ in (P15) tends to zero by its bound at level $\lfloor D/4\rfloor$. Thus $c_v(\mu)=1-o(1)$ at the hub, giving (P16) with $1$ in place of $J$. Equation (P18) proves the claim. In particular the strict improvement in (P4) for $s>2$ compares the unrestricted optimum with all spiders.

## 9. Numerical bounds for three runs without a degree restriction

There is a sharper practical approximation to (P1) for three survivors. The accompanying calculation in [check_powers.py](check_powers.py) gives
$$
 0.740507510\ < J_{3,\infty}<0.740507539.
 \tag{P22}
$$
Here are the bounds and the proof of the certificate. They use a scalar lower bound for each subtree and allow any finite number of children throughout.

### Subtree cost and interpolation

For a nonroot mass $x\in[0,1/2]$, let $P_\infty(x)$ be the infimum of the cost at and below this vertex, in the unrestricted problem. The parent direction has mass $1-x$. Put $\phi(x)=P_\infty(x)/x$ for $x>0$ and $\phi(0)=0$. Then
$$
 P_\infty(x)\le8x^3
$$
by splitting into arbitrarily many groups followed by binary splitting. For a fixed subtree law normalized to have mass one at its top, let $m_v$ be the relative mass reaching a vertex $v$ of this subtree. The path probability there under total mass $x$ is
$$
 x m_v(2-\alpha_v x),\qquad
 \alpha_v=m_v+\frac{\sum_{w\text{ child of }v}m_w^2}{m_v}
             \in[0,2],
$$
ignoring vertices of zero mass. Thus for purposes of the infimum we may restrict to laws with $\sum_v m_v^3\le9$. Indeed $2-\alpha_v x\ge1$ and all other laws have cost greater than $9x^3$.

On an interval of length $1/N$ inside $[0,1/2]$, the graph of $\phi$ is above the chord of its endpoint values minus $18/N^2$. For $P_\infty$ the analogous loss is $27/N^2$. To check this, for $0\le \alpha\le2$ the second derivatives of $x^2(2-\alpha x)^3$ and $x^3(2-\alpha x)^3$ are bounded above respectively by $16$ and $48x\le24$. Summing with weights $m_v^3$ gives upper bounds $144$ and $216$. The second derivative series converge uniformly by the same summability and the bounds $0\le\alpha_v\le2$. Subtracting half the upper bound times $x^2$ makes each function concave. Taking the infimum preserves concavity. The chord error for second derivative bounded above by $B$ is at most $B/(8N^2)$, as claimed.

### Lower bounds at the mesh points

Take $N=100000$ and $x_i=i/N$ for $0\le i\le N/2$. Starting with $L_i=0$, do four updates of lower bounds $L_i\le\phi(x_i)$. Leave $L_0=0$. In one update choose any nonnegative tangent parameter $a_i$, write $b_i=3a_i^2$, and put
$$
 \begin{aligned}
 M_i&=\min_{0\le q\le i}(L_q-b_i x_q)-18/N^2,\\
 L_i^{\rm new}&=
 \max\{0,\ b_i(2-x_i)-2a_i^3/x_i+M_i\}
 \quad(i\ge1).
 \end{aligned}
 \tag{P23}
$$
Round down to the nearest multiple of $N^{-3}$. The interpolation estimate gives $\phi(y)-b_i y\ge M_i$ on $[0,x_i]$. For a split of $x_i$ into masses $y_j$, use $z^3\ge 3a_i^2 z-2a_i^3$ at $z=2x_i-x_i^2-\sum y_j^2$. The resulting lower bound on the cost divided by $x_i$ is
$$
 b_i(2-x_i)-2a_i^3/x_i+
 \sum_j \frac{y_j}{x_i}\bigl(\phi(y_j)-b_i y_j\bigr).
$$
This proves (P23) regardless of the choice of tangent.

### The median split

Let $m$ be the largest mass at the root. First suppose $m>1/4$, with $x_{i-1}<m\le x_i$. Choose a tangent $a_i$ and form $b_i,M_i$ as in (P23) from the last table. Separate one child of mass $m$. Applying the tangent inequality at the root gives the lower bound
$$
 b_i(1-m^2)-2a_i^3+P_\infty(m)+(1-m)M_i.
$$
The chord estimate for $P_\infty$, together with concavity of $-b_i m^2$, bounds this below by
$$
 \min_{z\in\{i-1,i\}}\big\{
 b_i(1-x_z^2)-2a_i^3+x_z L_z+(1-x_z)M_i\big\}
 -27/N^2.
 \tag{P24}
$$
Round down to a multiple of $N^{-3}$ and take the minimum over $N/4<i\le N/2$.

Now suppose $m\le1/4$ and let $r$ be the number of children with masses strictly greater than $1/8$. Use the two choices
$$
 (a,h)=
 \begin{cases}
 (79/100,-135/1000),&r\le4,\\
 (4/5,-16774/100000),&r\ge5.
 \end{cases}
$$
With $b=3a^2$ compute
$$
 \begin{aligned}
 u&=\min_{0\le i\le N/8}(L_i-bx_i-h)-18/N^2,\\
 v&=\min_{N/8\le i\le N/4}x_i(L_i-bx_i-h)-27/N^2 .
 \end{aligned}
$$
The calculation verifies $u\ge0$ in both cases. Thus $\phi(y)-by-h\ge0$ below $1/8$. On $[1/8,1/4]$, the interpolation bound for $P_\infty$ and concavity of $-by^2-hy$ give $P_\infty(y)-by^2-hy\ge v$. Summing these estimates and the tangent at the root gives
$$
 b-2a^3+h+rv .
 \tag{P25}
$$
In the first case $v<0$, so we can set $r=4$ in the lower bound. In the second case $v>0$ and we can set $r=5$.

Run `python3 -ESB check_powers.py` and compare [the transcript](check_powers.txt). The program computes (P23)–(P25) with integer or exact rational arithmetic. For each prefix of mesh points it maintains the lower convex hull of $(q,N^3 L_q)$. A new point deletes preceding hull vertices whenever their consecutive slopes fail to be strictly increasing. Minimizing a linear form is then a binary search for its supporting slope. The tangent search in (P23)–(P24) merely chooses a useful $a_i=j/N$, since the inequalities hold for every such choice. Direct scans check the selected supporting values at four smaller mesh sizes. The minimum of the three certified lower bounds is
$$
 \frac{740507510181257}{1000000000000000}.
$$
The same program checks the polynomial identities in Section 7 by rational interpolation.

For the upper bound, split equally into five groups at the root, then eight per vertex and then $55$ per vertex. The incoming masses at the next three levels are $1/5,1/40,1/2200$. Below the last level take the infimum by splitting into arbitrarily many groups. This gives
$$
 \begin{aligned}
 J_{3,\infty}&\le
 (4/5)^3+(1/5)^2(2-1/5-1/40)^3\\
 &\quad+(1/40)^2(2-1/40-1/2200)^3+8(1/2200)^2\\
 &=\frac{197123106681}{266200000000}.
 \end{aligned}
$$
This proves (P22).

## 10. An exact finite minimization at bounded degree

For every fixed finite $d\ge3$ and real $s>1$, each minimizing end law in (P1) splits equally at every sufficiently deep vertex. We give a depth bound depending only on $d,s$. Consequently, for integer $s>1$ the number $J_{s,d}$ is algebraic.

### Small entering masses

Put $q=d-1$, $\alpha=1+1/q$ and
$$
 \epsilon=\min\left\{\frac14,\frac{s-1}{16s\,2^{s-1}q^{(s-2)_+}}\right\}.
$$
For $0\le x\le1/2$ let $F(x)$ denote the cost of the subtree with entering mass $x$ and equal splitting into $q$ at every vertex, including its top. Thus
$$
 F(x)=\sum_{a=0}^\infty q^a
       \left(2xq^{-a}-\alpha x^2 q^{-2a}\right)^s.
 \tag{P26}
$$
We claim that equal splitting uniquely minimizes the cost below every $x\le\epsilon$, including the contribution at the top vertex.

Write $g(z)=2z-\alpha z^2$. For $0<z\le\epsilon$ one has $z\le g(z)\le2z$, $g'(z)\ge1$, and
$$
 (g(z)^s)''=s g(z)^{s-2}\big((s-1)g'(z)^2-2\alpha g(z)\big)
       \ge\tfrac14 s(s-1)z^{s-2}.
$$
Indeed $2\alpha g(z)\le8z\le(s-1)/2$. By continuity at zero, $g(z)^s-z^s/4$ is convex on $[0,\epsilon]$. Hence $F(z)-z^s/4$ is convex there as well, by applying the estimate to the first term and using convexity for every later term.

For $0<x\le\epsilon$ split $x$ into masses $y_1,\ldots,y_q$, writing $u=x/q$ and $\Delta=\sum_i(y_i-u)^2$. Then
$$
 \sum_i F(y_i)-qF(u)
 \ \ge\ \frac14\left(\sum_i y_i^s-qu^s\right)
 \ \ge\ \frac{s-1}{8q^{(s-2)_+}}x^{s-2}\Delta .
 \tag{P27}
$$
For $1<s\le2$ use the lower bound $s(s-1)x^{s-2}$ on the second derivative of $z^s$ for $0<z\le x$. For $s\ge2$ multiply the tangent inequality $t^{s-1}\ge1+(s-1)(t-1)$ by $t=y_i/u$ to obtain
$$
 t^s-1-s(t-1)\ge(s-1)(t-1)^2 .
$$
The path probability at the top changes from $g(x)$ to $g(x)-\Delta$, losing at most $s(2x)^{s-1}\Delta$ in its $s$-power. By the definition of $\epsilon$ this is at most half the gain in (P27). Since $F(x)=g(x)^s+qF(u)$, we conclude
$$
 (g(x)-\Delta)^s+\sum_iF(y_i)\ge F(x),
$$
with strict inequality for every unequal split. Summing down the subtree telescopes. The sum of $F$ on the last level tends to zero by $F(y)=O_{s,d}(y^s)$ and nonatomicity. This proves the claim.

### A uniform depth

Set $B_s=2^s/(1-2^{1-s})$. For a minimizing law rooted at a median let $E_j$ be the sum of $c_v^s$ over all depths at least $j$. For $j\ge1$ the use of equal binary splitting from level $j$ onwards gives
$$
 E_j\le B_s\sum_{|v|=j}m_v^s\le B_s(E_j-E_{j+1}).
 \tag{P28}
$$
The second inequality uses $c_v\ge m_v$. Since $E_1\le B_s$, we have $E_j\le B_s(1-1/B_s)^{j-1}$. Choose $t\ge1$ such that this last expression at $j=t$ is at most $\epsilon^s$. All level-$t$ masses of every minimizing law are then at most $\epsilon$. Replacing a subtree of that size by the optimizer above leaves all other costs unchanged, so every minimizer must split equally from that level onward.

In (P6) one may therefore take that single depth $t$ and add the terminal cost $\sum_{|v|=t}F(m_v)$. Every finite split has an admissible continuation of exactly this cost, and some minimizing law occurs among these continuations by Section 8 and (P28). This proves the exact reduction. The same argument with the finite energy through depth $t-1$ gives an exponential improvement of (P7) for $t\ge2$. Indeed the last level mass sum is at most the penultimate one, bounded by $J^{(t)}_{s,d}(1-1/B_s)^{t-2}$, so the relative error is at most $B_s(1-1/B_s)^{t-2}$.

For integer $s>1$, expanding (P26) gives a polynomial with rational coefficients,
$$
 F(x)=\sum_{i=0}^s\binom si
       \frac{2^{s-i}(-\alpha)^i x^{s+i}}{1-q^{1-s-i}} .
$$
The objective in the finite minimization is now polynomial over a compact rational polytope of terminal masses. By the [Tarski–Seidenberg theorem](https://www.math.uni-konstanz.de/~kuhlmann/Lehre/WS18-19-ReelleAlgGeo/Scripts/Notes09-181122.pdf) its set of values is semialgebraic over the rationals. Its minimum must be a real algebraic number, as claimed.
