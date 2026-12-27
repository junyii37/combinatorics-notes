# Explicit recovery from the terminal vertices

**Research draft for independent review.** Let $P_H$ be the matrix of last discoveries by simple random walk on a connected simple graph $H$, with the start counted as already visited. This note gives an algorithm for the range of [the recognition theorem after pruning](pruned-recovery.md), hereafter **P**. Use **F** for [the forest argument](forest-recovery.md). Equation references with either prefix refer to those notes.

**Theorem.** Suppose $H$ has the law of $G(n,p)$ conditioned on connectivity, with
$$
 d=np=o(\log n),\qquad d/\log\log n\longrightarrow\infty.
 \tag{1}
$$
The rule below recovers $H$ with probability tending to one from the exact matrix $P=P_H$ alone. It uses at most four matrix inversions of order at most $n+1$, and $O(n^3)$ further arithmetic operations and comparisons.

The new steps are to recover enough individual rows to find a terminal set, and then to infer integer path coordinates of the unknown low forest by two more inverses. The second step avoids having to identify the precise rate of a difficult mark. The asymptotic statement supplies no numerical guarantee at a given finite order.

## 1. Setup and known incidences

Use the notation and typical properties of P under (1). Set $\Lambda=\log n$, $K=\lceil2\Lambda/d\rceil$, $a=d-\log d$, $k_0=\Lambda/(2a)$ and $T=\max_{k\ge1}k(\Lambda-ka)$ over integers. Use $\alpha=10^{-10}$ in the pruning of P. This choice satisfies the low-tail requirement even with $4\alpha$ in its place. Write $U$ for the first deleted vertices, called low, and $H_0$ for the high graph on its complement. Write $B,C$ for noncuts and cuts, $L$ for the combinatorial Laplacian, $Z=LP$, $c_x=-Z(x,x)$ for $x\in B$ and $R_x$ for the row of $Z$ divided by $c_x$ off the diagonal and zero on the diagonal. Then $R$ on $B$ is stochastic and reversible for the weights $c_x$.

As in P, Section 10, identify $C$ from the zero columns and recover all edges at cuts. This uses two inverses, of $Q=P[B,B]$ and of the first-hit ratio matrix in F, Section 8. Thus the indirect terms $k_{xy}$ in the trace conductances F(35) are known, as is
$$
 S=Q^{-1}-J/|B|,
$$
where $J$ is the all-ones matrix. In our typical graphs
$$
 0\le k_{xy}\le1,\qquad k_{xy}\mathbf1_{\{xy\in E(H)\}}=0
 \qquad(x\ne y\text{ in }B).
 \tag{2}
$$
Every path supplying an indirect term has only cuts in its interior. Two such simple paths with different first cut neighbors would contain a cycle through a cut with at most two noncuts. The same holds for an indirect path and a direct edge. All cuts belong to the enlarged set $U_2$ in P, Section 9, where such cycles were excluded. Hence at most one cut neighbor contributes, and the contribution is a first-hit probability. Every positive indirect term is at least $(10\Lambda)^{-2K}$ by following the path through a cut component.

## 2. Recovering the rows with small final probabilities

Put $b_n=\lfloor\log_2 n\rfloor$ and $p_x=\max_i P_{ix}$. Select $x\in B$ if
$$
 p_x\le 2^{-\lfloor\alpha b_n^2/100\rfloor}.
 \tag{3}
$$
For every selected $x$ and $y\in B\setminus\{x\}$ use the rule
$$
 xy\in E(H)\quad\Longleftrightarrow\quad
 k_{xy}=0\quad\text{and}\quad S_{xy}>
 \tfrac12\max_{z\in B\setminus\{x\}} S_{xz}.
 \tag{4}
$$
This identifies every selected row, and every high noncut is selected. We prove both assertions next.

### Rough estimates for arbitrary marks

For every $y\in B$ and every $j\in D_{k_*}$ at $\delta$-distance at least $3h$ from $y$, P, Section 8 gives
$$
 Z(y,j)\ge\exp[-r_y T-o(\Lambda^2)],
$$
where $k_*$ is a maximizing length for $T$. Indeed P(29) and the following estimate give the bound with $r_{\{y,j\}}(t_++1)$ instead of $r_yT$, and their difference is $O(\Lambda K\log\Lambda)=o(\Lambda^2)$. The extra high label used in P(28) is immaterial to this lower bound. The single-mark upper bound P(24), the early estimate following P(26) and the last-jump identity F(31) give $p_y\le\exp[-r_y T+o(\Lambda^2)]$. Since $Z(y,j)\le c_y\le d_y p_y$, we get
$$
 -\log p_y=r_yT+o(\Lambda^2),\qquad
 -\log c_y=r_yT+o(\Lambda^2).
 \tag{5}
$$
Consequently $R_y(j)\ge e^{-o(\Lambda^2)}$. For any two rows we can choose a common such $j$ by separation and P(6). Thus their minimum overlap $\zeta$ as defined in F(34) is at least $e^{-o(\Lambda^2)}$. Moreover the column means $\bar p_y$ of $Q$ satisfy $\bar p_y/c_y\le e^{o(\Lambda^2)}$.

A high noncut has $r_x\ge (1-o(1))\alpha d$ by P(13) and P(18) with the empty set. Since $T\sim\Lambda^2/(4d)$, (5) implies (3) for every high noncut. Conversely (3) implies $r_x\ge c d$ for some absolute $c>0$, even if a selected vertex is low. It also implies $c_x\le e^{-\Omega(\Lambda^2)}$.

### A selected low vertex

For every selected $x$ and every other noncut $y$, we claim
$$
 r_{\{x,y\}}-r_y\ge c' d .
 \tag{6}
$$
For high $x$ use P(19). For low $x$, consider the branches from $x$ until first reaching another high vertex, in the original low forest of P, Section 2. For each neighbor $z$ put
$$
 h_z=\Pr_z(\text{reach the high graph before }x).
$$
This is one for a high neighbor. At most one branch can meet the mark $y$ before or at its first high vertex, by acyclicity. Call the other branches unaffected.

We have $g_x(z)\le (1+e^{-cd})h_z+O(\Lambda^{O(1)}/n)$ uniformly with a possibly smaller $c$. To justify this, the eigenvalue equation makes the difference between $g_x$ and its neighbor average $O(\Lambda/V)$ away from $x$. Stop the walk at $x$ or its first high vertex. The expected number of steps to this stopping is $\Lambda^{O(1)}$, by the grounded Laplacian estimate of P, Section 11 on the original low component of size at most $K$. Telescoping up to the stop, using P(11) on the boundary, gives the bound. It follows from $r_x=\sum_{z\sim x}g_x(z)$ that
$$
 W'=\sum_{z\text{ unaffected}} h_z
 \ge (1-o(1))r_x-O(1)\gtrsim d .
$$

By superharmonicity and P(13), on every unaffected branch
$$
 g_y(z)\ge(1-o(1))h_z+(1-h_z)g_y(x),
 \qquad g_{\{x,y\}}(z)\ge(1-o(1))h_z.
$$
These follow by the same stopping argument with the two boundary lower bounds. Using $d_xg_y(x)\ge\sum_{z\sim x}g_y(z)$ and dropping at most one term gives $(W'+1)g_y(x)\ge(1-o(1))W'$. The sum of $g_{\{x,y\}}$ at the neighbors of $x$ is at least $(1-o(1))W'$. The increment identity P(18) now proves (6).

By P(24), F(31) and P's early error bound, $Z(y,x)\le\exp[-r_{\{y,x\}}t_-+O(\log\Lambda)]$ up to a negligible additive early error. Together with (5)–(6), $r_{\{y,x\}}\le40\Lambda$ and $\Lambda K\log\Lambda=o(\Lambda^2)$, this gives
$$
 \max_{y\in B}R_y(x)\le e^{-\Omega(\Lambda^2)}
 \quad\text{for every selected }x.
 \tag{7}
$$

### Inversion at a selected row

Use the algebra of F, Section 8 with $L_0=\lceil\Lambda^6/\zeta\rceil=e^{o(\Lambda^2)}$ in the convergent series for the zero-sum solution $v$ of $v(I-R)=e_x^{\mathsf T}-\bar p$. This series is only a proof device. The remainder is at most $2\zeta^{-1}e^{-\Lambda^6}$ in absolute sum. By (5), all ratios $c_x/c_j$ are at most $e^{O(K\Lambda^2)}$. By stationarity of $c$, $(\bar p R^l)_j\le e^{o(\Lambda^2)}c_j$ for all $l$. Reversibility and (7) therefore give
$$
 \frac{c_x}{c_j}|v_j-\mathbf1_{\{j=x\}}|
 \le L_0\max_i R_i(x)+(L_0+1)e^{o(\Lambda^2)}c_x+e^{-\Omega(\Lambda^6)}
 \le e^{-\Omega(\Lambda^2)}
$$
for selected $x$. By F(36), $-S_{x,\cdot}=v\operatorname{diag}(c)^{-1}K_H$, with $K_H$ the trace Laplacian on $B$. Its absolute column sums are at most $20\Lambda$. Consequently
$$
 c_x S_{xy}=\mathbf1_{\{xy\in E(H)\}}+k_{xy}+O(e^{-c'\Lambda^2})
 \qquad(y\ne x,\ y\in B)
 \tag{8}
$$
for an absolute $c'>0$.

If there is an ordinary neighbor in $B$ the maximum in row (8) off the diagonal is $1+o(1)$ by (2), so (4) works. Otherwise there is an indirect neighbor because the trace is connected. Its positive conductance is at least $(10\Lambda)^{-2K}=e^{-o(\Lambda^2)}$, much larger than the error. All entries with zero indirect term are then below the half-maximum threshold, again giving (4). This proves the selected-row assertions. If at most one member of $B$ remains unselected, all edges have been decided and the rule returns them at this stage.

## 3. Locating a usable terminal set from the known edges

Keep the recovered incidences at cuts and the edges found by (4), with all other edges provisionally absent. Denote the resulting graph by $H'$. It differs from $H$ only on pairs inside the original low set $U$.

Compute
$$
 b=\lfloor\log_2(n/|C|)\rfloor,\qquad t=\lceil2\alpha b\rceil .
$$
Here $|C|>0$ and $\log(n/|C|)=d+O(\log\Lambda)$ by P, Section 3. Hence $\alpha d\le t\le4\alpha d$ eventually. In $H'$ repeat the first deletion of P with threshold $t$ in place of $\alpha d$. Its remaining graph is exactly the one obtained in the true $H$. Indeed any induced graph of minimum degree $t$ lies inside $H_0$ by maximality, and all edges there are known. Conversely every such graph of $H'$ is one of $H$.

The enlargement of P, Section 9 can now be performed with the new threshold $t$, starting with the newly deleted vertices and all their neighbors and then adding vertices with fewer than $t/2$ external neighbors. All possible discrepancies of $H'$ are internal to the initial deleted set, so both this enlargement and its final complement $Y$ are correct. Write $W$ for the complement of $Y$.

The resulting set $Y$ satisfies the geometric conclusion of P, Section 9. To be explicit about the random threshold, apply the witness exclusions of P, Sections 2 and 9 simultaneously with external degree allowance $4\alpha d$. All binomial lower-tail estimates there still use $\alpha'(1-\log\alpha')<\beta/4$ with $\alpha'=4\alpha$. The cycle and component exclusions count arbitrary choices of the low marks satisfying those external tests. They therefore apply for every threshold in $[\alpha d,4\alpha d]$ at once. The enlargement requires only that at least two old neighbors are present at each addition, which holds since $t/2\to\infty$. Thus the edges meeting $W$ form a forest, with each tree having at most $O(K\Lambda^2)$ vertices. Isolated vertices of $Y$ may be retained as one-vertex trees.

Importantly $Y$ lies in the original high graph and none of its vertices has an original low neighbor. Thus its members are suitable high marks for the probability estimates of P without changing their parameters. All edges at $Y$ are known. The graph induced by $Y$ stays connected after any one vertex deletion by its internal minimum degree and P, Section 2.

## 4. A third inverse and the first terminal hit

Let $U^Y_{iy}$ be the probability from $i$ of first hitting $Y$ at $y$, including time zero. The rows indexed by $Y$ form the identity. Let $K^Y$ be the Laplacian obtained by eliminating $W$ from $L$. Then
$$
 LU^Y=\begin{pmatrix}K^Y\\0\end{pmatrix}
$$
in the order $Y,W$. This is the symmetric Schur complement since the first-hit functions are harmonic on $W$. In particular $K^Y$ is connected as a weighted graph and its absolute column sums are at most $20\Lambda$.

For $y\in Y$ compute $c_y=\sum_{i\sim_H y}P_{iy}$ from the known edges. Put $\Gamma_Y=\operatorname{diag}(c_y:y\in Y)$, and define
$$
 B_0=P[Y,Y]\Gamma_Y^{-1},\qquad
 B_1=P[V(H),Y]\Gamma_Y^{-1}.
$$
Consider the unknown matrix $D$ whose column $y$ on $Y$ is the distribution obtained by starting at a label distributed as $R_y$ and first hitting $Y$,
$$
 D_{zy}=\sum_i U^Y_{iz} R_y(i).
$$
It is column stochastic. Applying $(U^Y)^{\mathsf T}$ to $LP[\cdot,Y]\Gamma_Y^{-1}$ gives
$$
 K^Y B_0=D-I.
 \tag{9}
$$

### Polynomial overlap on the chosen columns

For $y\in Y$ and $j\in D_{k_*}$ at $\delta$-distance at least $3h$ from $y$, we claim
$$
 R_y(j)\ge\Lambda^{-O(1)}e^{-T/k_*}.
 \tag{10}
$$
For this we use the relative coverage estimate P(25) with the pair $A=\{y,j\}$. To justify the extra case, every survivor belongs to the positive component, since $y$ is noncut and the leaf keeps its parent. The added mark $y$ touches no low component, and the low component of $j$ is a simple pendant path. Thus for any surviving low $i$ we have $r_{A\cup\{i\}}-r_A\gtrsim K^{-2}$ exactly as in P(22). On other low components compare with the surviving high boundary, all of whose values are at least $1/2$. On the marked path each of the two factors in P(18) is at least $1/(2K)$ by linear comparison to its surviving high root. High increments still use P(19). These are all the extra requirements for the omitted labels close to the marks in the proof of P(25), with at most $2K$ close lows. The rest of its argument uses only the distant omission estimates and the endpoint bound valid for up to three marks. This proves the pair estimate.

The pair identity F(31) and the uniform lower bounds P(17) at surviving neighbors now give $Z(y,j)\ge\Lambda^{-O(1)} I_{\{y,j\}}$. The integral defining $I_y$ has relative tail $o(1)$ above $T'=t_++K\log\Lambda$ by P(23) and $r_y\ge1/(2K)$. On the rest of that integral the extra exponent from the second mark is at most
$$
 (r_{\{y,j\}}-r_y)T'
 = (r_j+O(e^{-cd}))T'\le T/k_*+O(\log\Lambda)
$$
by P(16), P(18), P(20) and $k_*\sim K/4$. Dividing by $c_y$ from P(27) gives (10). For any pair of rows, at most two labels are excluded by distance, and $|D_{k_*}|\sim e^{T/k_*}$ by P(6). Therefore the overlap of any two such rows is at least $\Lambda^{-O(1)}$. Applying the common stochastic map $U^Y$ cannot decrease overlap, by mapping the common subprobability measure. Consequently
$$
 \|(D-I)u\|_1\ge\Lambda^{-O(1)}\|u\|_1
 \quad\text{when }\mathbf1^{\mathsf T}u=0.
 \tag{11}
$$
Indeed $D$ contracts such columns in absolute sum by a factor at most one minus the minimum overlap, by the mixture argument of F, Section 8.

### Removing the unknown additive constant

Compute the inverse of the bordered matrix
$$
 \mathcal B=\begin{pmatrix}B_0&\mathbf1\\\mathbf1^{\mathsf T}&0\end{pmatrix}.
 \tag{12}
$$
It is invertible. If $B_0u+b\mathbf1=0$ with $\mathbf1^{\mathsf T}u=0$, multiplication by $K^Y$ gives $(D-I)u=0$. Then (11) gives $u=0$ and $b=0$. Write $(u_j,b_j)$ for the first $|Y|$ columns of the inverse, splitting off the last coordinate. From (9),
$$
 (D-I)u_j=K^Y e_j,\qquad \mathbf1^{\mathsf T}u_j=0.
$$
Thus $\|u_j\|_1\le\Lambda^{O(1)}$ uniformly, even though the original probabilities may be extremely small.

Estimate the first-hit probabilities by
$$
 \widehat U_{ij}=(B_1u_j)_i+b_j,\qquad j\in Y.
 \tag{13}
$$
On $Y$ these rows form the identity by construction. On $W$, $LB_1$ has entries $R_y(i)$ with $y\in Y$, all $\Lambda^{-\omega(1)}$ by P(27). Thus $L\widehat U$ has entries $\Lambda^{-\omega(1)}$ on $W$. The inverse of $L[W,W]$ has absolute row sums $\Lambda^{O(1)}$. Indeed every component of $H[W]$ has polynomial size in $\Lambda$, the inverse on that block has each diagonal entry bounded by its size by the grounded path argument of P, Section 11, and positive definiteness bounds all its entries by that size. The difference from $U^Y$ has zero boundary values, so
$$
 \max_{i,j}|\widehat U_{ij}-U^Y_{ij}|\le\Lambda^{-\omega(1)}.
 \tag{14}
$$
The choice of the border in (12) is what permits these columnwise bounds using only contraction on the zero-sum space.

## 5. The last inverse and integer path coordinates

Ignore edges internal to $Y$, all already known. Write $\mathcal F$ for the forest of all remaining edges, including isolated terminals, and use the vertices of $Y$ as terminals. Every tree meets $Y$ by connectivity of $H$. Its unknown edge structure will be inferred from its boundary responses.

### Finding the trees

Let $C^Y$ be the trace Laplacian of $\mathcal F$ on its terminals. First hitting $Y$ from $W$ is unchanged by omitting edges internal to $Y$. Hence for $u\ne v$ in $Y$ the trace weight equals
$$
 a_{uv}=\sum_{i\in W:\,i\sim_H u} U^Y_{iv}.
$$
Compute estimates by (13), average the two directions and retain the resulting weight only if greater than $\eta=b_n^{-100}$. Otherwise set it to zero. Denote the Laplacian of these estimated weights by $\widehat C$. No weight joins terminals of different trees by (14). Within any true tree of size $s\le b_n^5$ all estimated weights have error at most $2\eta$ eventually, hence the restricted Laplacian operator norm error is at most $4s\eta$ by absolute row sums. All true tree sizes obey this bound by Section 3.

The positive-weight components of $\widehat C$ are exactly the terminal sets of the trees of $\mathcal F$. For a tree with $m\ge2$ terminals the true trace Laplacian has gap at least $1/s^2$. Indeed take a mean-zero vector on its terminals and extend harmonically to the tree. Its energy is the terminal trace energy. A path between maximum and minimum terminal values gives energy at least the squared range divided by $s$, by Cauchy–Schwarz. The terminal squared norm is at most $s$ times the squared range. This proves the gap, which remains positive under the perturbation just bounded. For a single terminal the component assertion is immediate.

Assign each $i\in W$ to the terminal component containing a largest coordinate of its row of $\widehat U$. Since the true row is supported on the terminals of its tree and sums to one, its largest coordinate is at least $1/s$. Equation (14) proves the assignment correct.

### Unit currents between terminals

Add the block $J/m$ on every terminal component of size $m$ to $\widehat C$ and invert the resulting matrix, writing $\widehat B$ for the inverse. This is the fourth and final inverse. Let $B^*$ use the same construction with the true $C^Y$. On a tree of size $s$, the true inverse has norm at most $s^2$, the estimated inverse has norm at most $2s^2$, and the difference has norm at most $8s^5\eta$ by the inverse identity and the gap just proved.

For each ordered pair $u,v$ of distinct terminals of the same tree, form on that tree
$$
 \widehat f_{uv}(i)=
 (\widehat U\widehat B(e_v-e_u))_i-
 (\widehat U\widehat B(e_v-e_u))_u .
 \tag{15}
$$
Round to the nearest integer. This gives exactly the distance along the tree path from $u$ to $v$, measured from $u$ to the nearest point of that path to $i$. Indeed this integer-valued function is harmonic off the endpoints and has Laplacian $e_v-e_u$ on the tree. The harmonic extension of the terminal solution $B^*(e_v-e_u)$ gives that same function up to an additive constant, fixed by subtracting the value at $u$. The error in (15) is $O(s^5\eta)+\Lambda^{-\omega(1)}=o(1)$ by (14), since the true rows are probability vectors, the relevant columns of both inverses are supported on at most $s$ terminals, and $s\le b_n^5$. This proves the rounding assertion.

### Reading the edges

On each recovered tree put
$$
 \widehat d(i,j)=\max_{u,v}|f_{uv}(i)-f_{uv}(j)|
$$
using the rounded coordinates in (15), with the empty maximum zero. If $S_*$ is the minimal subtree spanning its terminals and $p(i)$ the nearest point of $S_*$ to $i$, this is exactly the tree distance between $p(i)$ and $p(j)$. Projections onto a subpath do not increase that distance. If the projected points are distinct, the path between them extends at both ends to terminals since every edge of $S_*$ separates terminals on its two sides. That terminal path attains equality.

Partition the vertices of each tree by zero $\widehat d$. A noncut in $W$ is either on $S_*$ with a singleton class, or off $S_*$ and in a nonsingleton class. Indeed any attachment point of a nonempty pendant tree is a cut. Its internal vertices are cuts as well. Thus an edge between distinct noncuts in $W$ must have both ends on $S_*$. We conclude that two such vertices are adjacent exactly when they belong to the same recovered tree, their classes are singletons, and
$$
 \widehat d(i,j)=1.
 \tag{16}
$$
Together with the known incidences at cuts and at $Y$, this recovers the whole graph.

## 6. Complexity and scope

All operations are in the exact supplied entries and use no estimate of $p$ from outside the matrix. The maximum threshold in (3), the integer base-two logarithms and the ceiling for $t$ can be computed by integer arithmetic and comparisons, for instance by repeated doubling. The first two inverses give cut incidences, the third inverse (12) gives $\widehat U$, and the fourth gives $\widehat B$. The matrix products have cubic arithmetic cost. Compute $\widehat U\widehat B$ once, so that each coordinate (15) uses only a constant number of accesses. The work over all trees for their distance tables is at most $\sum s^4\le n b_n^{15}=O(n^3)$. Rounding can use binary search in $[0,s]$ for each coordinate, with the same overall bound. Restrict these calculations to estimated trees of size at most $b_n^5$ and report failure if a prerequisite is missing or this test fails. This convention and the bounds on the numbers of operations apply on all inputs. The proof above shows high-probability success under (1). $\square$

## 7. A single rule above the lower bound

**Corollary.** Under just $np/\log\log n\to\infty$, a single rule with at most four matrix inversions and $O(n^3)$ further arithmetic operations and comparisons recovers $G(n,p)$ conditioned on connectivity with probability tending to one.

Use the present rule when $|C|^8\ge n$, and use [the earlier one-inverse rule](conditional-recovery.md#1-rule-and-scope) otherwise. The two branches start from the same zero-column test. We verify the overlap in their guarantees.

For $d=o(\Lambda)$ under the present lower bound, P, Section 3 gives $\log(n/|C|)=d+O(\log\Lambda)$ with high conditional probability. The present branch therefore applies. In the fixed-ratio range
$$
 \rho_0\Lambda\le d\le(19/20)\Lambda
$$
for any fixed $\rho_0>0$, F gives the following inputs to the proof above.

* The cut recovery is exact. Formula F(37) gives (8) on every row, now with error $n^{-\xi}$ for some $\xi>0$ by the series estimate preceding F(37), decreasing $\xi$ to absorb the column sums. The bounds (2) still hold. Two distinct contributing branches through cuts or one together with a direct edge would give a bounded-length cycle through a cut. Each cut is within bounded distance of a low leaf in F, contradicting the low-centered tree balls. Positive indirect entries are at least $d^{-O(1)}$ by F, Section 8. Thus (4) works on all selected rows.
* Every noncut of ordinary degree at least $\alpha d$ is selected. In F take its low-degree constant smaller than the present $\alpha$. Each vertex has at most a fixed number of those low neighbors, and F(15) and its high estimate give $r_x\ge(1-o(1))\alpha d$ at such a noncut. For $\rho=d/\Lambda$, the time $T_F$ of F(2) satisfies $d T_F\ge0.04\Lambda^2$. Indeed for $\rho\ge1/3$ use $k=1$ and $\rho(1-\rho)\ge0.0475$. For $\rho<1/3$ choose $k=\lfloor1/(2\rho)\rfloor$ so $1/4\le k\rho\le1/2$. By F(38), $-\log p_x\ge(0.04-o(1))\alpha\Lambda^2$, implying (3).
* By F(8) the threshold $t$ of Section 3 is in $[\alpha d,4\alpha d]$. The omitted edges now have both ends of ordinary degree below $\alpha d$, so the entire threshold-$t$ graph and enlargement are computed correctly. The geometry of P, Sections 2 and 9 holds throughout this range too. Their witness bounds use $K=\lceil 2\Lambda/d\rceil$ bounded here, $h\to\infty$, $d/\log\Lambda\to\infty$, $Kd\ge2\Lambda$ and $d\le\Lambda$. The star bound still holds since $ed/(10\Lambda)\le e/10$, and all other counting estimates are unchanged. The same simultaneous external test with $4\alpha d$ applies.
* The only probabilistic inputs for the last two inverses are polynomial overlap and small entries of $R_y$ for $y\in Y$. F(33)–(34) supply these for every noncut $y$. Thus (9)–(16) apply without changing the rule.

Below $(3/4)\Lambda$ in this fixed-ratio range, F(8) puts the input in the present branch with high probability. In the overlap $[(3/4)\Lambda,(19/20)\Lambda]$ both branches work. Above $(19/20)\Lambda$ there are fewer than $n^{1/8}$ cuts with high conditional probability by F, Section 12, and the earlier rule applies. Passing to a further subsequence on which $d/\Lambda$ converges in $[0,\infty]$ proves the corollary. $\square$

## 8. Exact checks

A [reference implementation](reconstruct_terminal.py) uses Python rational arithmetic and imports [the cut procedures](reconstruct_forest.py) and [the earlier rule](reconstruct_conditioned.py). Run `python3 -ESB reconstruct_terminal.py < input.json` with a square array of integers or strings representing rational numbers. The arithmetic bound in Section 6 refers to a matrix algorithm using dense arithmetic and bounded searches. Exact rational bit lengths and the cost of preparing the input matrix are separate issues.

Run `python3 -ESB verify_terminal_recovery.py --max-order 6` for the [verification script](verify_terminal_recovery.py), keeping the earlier verification scripts in the same directory. The [output](terminal-recovery.txt) records exact checks of the bordered identity and grounded residual on all 770 connected labelled graphs of orders three through five, using finishing matrices computed by conditioning on visited sets. It also records how often the whole rule gives the correct graph in these small orders, where the asymptotic thresholds give no success guarantee.

Separately, the forest calculation recovered the required 8,442 edges and no extra edges over 29,652 assignments of a nonempty independent terminal set to labelled trees of orders two through six. The tests use a clique on the terminals to decide noncuts. In 55 assignments the data come from solving prescribed source equations. In the others the exact hitting probabilities are perturbed by small rational errors. A final example uses four terminal components in a single graph. These checks address deterministic steps of the proof.
