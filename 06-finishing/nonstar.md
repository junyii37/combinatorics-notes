# A tree with at least two internal vertices is determined by its finishing matrix

**Theorem.** Let $T$ be a finite labelled tree with at least two internal vertices. A connected simple graph on the same labels with the same random-walk finishing matrix has exactly the edges of $T$.

This is a computer-assisted proof. The [sibling reduction](extension.md) and its certificate through order seven handle the small cases. The [integer calculation here](verify_nonstar.py) checks an integral inequality on four continuous parameter ranges. It uses no cutoff on the size of the tree or its candidate sibling components.

The main idea is to consider an adjacent pair of siblings in the competing graph. An excursion hitting just one of them supplies **two** independent pieces of path, one on each side of that visit. We also bound how much the probability of coverage decreases on removing an endpoint piece. These two comparisons give a lower bound on a mixture of two last-discovery probabilities that the tree forces to be smaller.

## 1. The comparison to be proved

Suppose a competing graph exists. By [cut reconstruction](cuts.md) and the [sibling reduction](extension.md), it is obtained from the tree by adding edges between siblings. Fix a nontrivial connected component $S$ of the added graph, with parent $c$, order $s$ and maximum added degree $d$. We may assume $s\ge8$, by the order-seven certificate, and no vertex in $S$ is universal. Minimum added degree is at least two by [the degree argument](sparse.md).

Use the Poisson excursion clock at $c$. Let $G(t)$ be the distribution function of the time to cover all leaves outside $S$. Let $f_i(t)$ be the density for local coverage of $S$ at time $t$ with $i$ last. Write $a=P_{xy}$ for distinct $x,y\in S$ and $b=P_{ci}$ for $i\in S$. By [the clock identities, Sections 1–3](clocks.md), $a>b$ and

$$
\int f_i G\,dt=b,\qquad
\int f_i G'\,dt=sb-(s-1)a<b,\qquad
G(t)=(1-e^{-t})W(t)
\tag{1}
$$

with $W$ nonnegative and nondecreasing. Here and below an integral without bounds runs over $[0,\infty)$. The hypothesis on internal vertices enters only in the last assertion. An excursion reaching an outside leaf beyond an internal edge must start along that edge, so this leaf has hitting rate at most one.

For an added edge $xy$, the path weight $Z_{xy}$ in [the degree argument, Section 2](sparse.md) satisfies

$$
Z_{xy}=2a-b=\int G(t) k(t)\,dt,\qquad
k(t)=h_x h_y e^{-L t} H(t).
\tag{2}
$$

Here $h_x,h_y$ are the rates at which excursions from $c$ first hit the pair at $x,y$, respectively, and $L=h_x+h_y$. For $H(t)$ take all excursions in $S$ avoiding the pair up to time $t$, and add independent pieces $X,Y$ with the laws of the paths from $c$ to the first hit of the pair conditional on hitting $x,y$, respectively, before returning to $c$. Then $H(t)$ is the probability of covering $S\setminus\{x,y\}$ by these paths. Reversal of $X$ recovers the initial piece used in (2). Write $H_x(t)$ and $H_y(t)$ for the same coverage test with just $X$ or just $Y$, respectively. All three functions are nondecreasing.

Set $A=h_x/L$, $B=h_y/L$ and $\alpha=37/40$. We will choose the edge and show

$$
\int \big(\alpha G'+(1-\alpha)G\big)(A f_y+B f_x)\,dt
\ \ge\ \int Gk\,dt.
\tag{3}
$$

This contradicts (1) and (2), since the left side is strictly less than $b$ and the right side exceeds $b$.

## 2. Two estimates for endpoint pieces

In the cone on $S$ with apex $c$, let $p$ be the probability of hitting $y$ before $c$ from $x$, and $q$ the corresponding probability from $y$ of hitting $x$. Both are at most $1/2$. The trace of the cone on $x,y,c$ has conductances $h_x,h_y$ to $c$ and $w$ between $x,y$, with

$$
p=\frac{w}{h_x+w},\qquad q=\frac{w}{h_y+w}.
$$

These identities also follow by summing path weights to the next distinct boundary vertex. Use the product of reciprocal interior degrees as in (2). Reversal preserves weights. Eliminating a boundary vertex of total incident conductance $D$ adds, between each pair of remaining vertices, the product of their conductances to the removed vertex divided by $D$, by summing over visits to it.

**Hitting one more vertex.** For any $v\in S\setminus\{x,y\}$ we claim

$$
\Pr(v\in X)\le r(p),\qquad \Pr(v\in Y)\le r(q),\qquad
r(z)=\min\left(\frac12,\frac{2-z/(1-z)}3\right).
\tag{4}
$$

Use the trace on $x,y,v,c$. Denote the conductances $xc,vc,xv,yv,xy$ there by $a_0,b_0,g,h,z$, respectively. We have $g,z\le a_0$ and $h\le b_0$. Indeed any path counted in $xv$ or $xy$ can redirect its last step to $c$ with the same weight, injectively for each specified endpoint. This works also for $vy$. With $D=b_0+g+h$,

$$
h_x=a_0+gb_0/D,\qquad w=z+gh/D,\qquad
R:=\Pr(v\in X)=gb_0/(Dh_x).
$$

Thus $R(1+g/b_0+h/b_0)=g/h_x\le1-R$, and
$R(1-h/b_0)\le1-w/h_x$ by $z\le a_0$. These give $2R\le1$ and $3R\le 2-w/h_x$. This proves (4) in both orientations.

**Removing a piece.** We also have

$$
H_x'\ge h_y(H-H_x),\qquad H_y'\ge h_x(H-H_y).
\tag{5}
$$

For the first inequality consider the marginal gain in $H_x$ from adding $Y$. The direct path from $c$ to $y$ gives no gain. Every other path contributing to $h_y$ ends with a step from some $v$ to $y$. Redirect that step to $c$. This injects the paths, with unchanged weights and unchanged visits to $S\setminus\{x,y\}$, into the ordinary excursions avoiding both endpoints. The derivative $H_x'$ sums the rates of all such ordinary excursions times their expected marginal gains, as seen by extending the clock by an infinitesimal interval. This proves (5).

## 3. Two pieces from a single excursion

The rates of excursions hitting $x$ and avoiding $y$, and hitting $y$ and avoiding $x$, are respectively

$$
\eta_x=h_x(1-p),\qquad \eta_y=h_y(1-q).
$$

Write $\lambda_i$ for the rate of hitting $i$. Thus $\lambda_y=L-\eta_x$ and $\lambda_x=L-\eta_y$.

Each complete excursion hitting $x$ and avoiding $y$ supplies two independent paths with law $X$, after reversal of the second. Take the path to the first $x$ and the reverse of the path from the last $x$ back to $c$. By the Markov property the first piece is independent of what follows conditional on the hit at $x$ and subsequent avoidance of $y$. For the final piece, restart at each return to $x$ until the path hits $c$ or $y$ before returning again. Conditional on exit at $c$, the final piece has the normalized path weights for $x$ to $c$ avoiding the pair internally. This gives the claimed law by reversal.

Consider a completion at $y$ at time $t$. No preceding excursion hits $y$, with factor $e^{-\lambda_y t}$. The number of preceding excursions that hit $x$ and avoid $y$ has independent Poisson law of mean $\eta_x t$, also independent of the excursions avoiding both.

* The terminal excursion may hit $x$ first and then $y$, with rate $h_xp$. We can use its first piece as $X$ in the test for $H_x$.
* It may hit $y$ first, with rate $h_y$. Take its piece $Y$ and all ordinary excursions avoiding the pair. If these already cover $S\setminus\{x,y\}$, we still require at least one previous excursion hitting $x$. This gives the factor $1-e^{-\eta_x t}$ on $H_y$.
* Otherwise, condition on what is still missing from $S\setminus\{x,y\}$. Write $\rho$ for the probability that one independent $X$ covers all those missing vertices. By (4), $0\le\rho\le r=r(p)$. With $k$ previous excursions hitting $x$ and avoiding $y$, the chance that at least one of the $2k$ pieces suffices is $1-(1-\rho)^{2k}$. Poisson averaging gives $1-e^{-\rho(2-\rho)\eta_x t}$, at least $\rho(1-e^{-r(2-r)\eta_x t})/r$. Indeed $(1-e^{-z(2-z)v})/z=(2-z)\int_0^v e^{-z(2-z)w}\,dw$ decreases for $0<z\le1$. Averaging $\rho$ over this case, including the probability of the case, gives $H-H_y$.

Consequently

$$
f_y\ge e^{-\lambda_y t}
\left[h_xpH_x+
h_y\left((1-e^{-\eta_x t})H_y+
\frac{1-e^{-r(2-r)\eta_x t}}r(H-H_y)\right)\right].
\tag{6}
$$

Exchanging the two endpoints gives a lower bound for $f_x$.

Normalize time by $u=Lt$. Let $\delta=\eta_x/L=A(1-p)$, $\epsilon=\eta_y/L=B(1-q)$ and define, for the $x$ orientation,

$$
F_x=e^{\delta u}-1,\qquad
R_x=\frac{e^{\delta u}-e^{(1-r(p))^2\delta u}}{r(p)}-F_x,\qquad
C_x=\frac{Ap}{B}e^{\delta u}.
$$

Use $\epsilon,q,Bq/A$ in place of $\delta,p,Ap/B$ for the $y$ orientation. Both $R$ functions are nonnegative and increasing in their exponent argument $\delta u$ or $\epsilon u$, by differentiation. They increase as the bound $r$ decreases by the integral formula above.

With $H,H_x,H_y$ now evaluated at $u/L$, (6) and its counterpart give

$$
\frac{L(Af_y+Bf_x)}{h_xh_y e^{-u}}
\ge (F_x+F_y)H+R_x(H-H_y)+R_y(H-H_x)+C_xH_x+C_yH_y .
\tag{7}
$$

Every term on the right is nonnegative. In particular any independent lower bounds on the six coefficient functions are permitted.

## 4. Choosing the edge

Take $x$ maximizing $\lambda_x=M$, then choose a neighbour $y$ minimizing $q=\Pr_y(\tau_x<\tau_c)$ among its added neighbours. Since $M-\lambda_y=h_x(1-p)-h_y(1-q)$ and $w$ is common to the two formulas for $p,q$, we have $h_x\ge h_y$ and $p\le q$. Thus $1/2\le A<1$. We claim the following parameter ranges suffice.

| Maximum added degree $d$ | Lower bound $m_0$ for $M$ | Upper bound $q_0$ for $q$ |
|---|---:|---:|
| 2 | $11/5$ | $2/5$ |
| 3 | $34/13$ | $7/16$ |
| 4 or 5 | $81/26$ | $35/76$ |
| at least 6 | $4$ | $1/2$ |

For any chosen centre $v\in S$, let $Y_0$ be its set of added neighbours and $U=S\setminus(Y_0\cup\{v\})$. Write $q_i=\Pr_i(\tau_v<\tau_c)$ and $\Delta_i=1/2-q_i$ for $i\ne v$. The $\Delta_i$ are nonnegative. Summing first-step equations, or using reversal, gives

$$
\lambda_v=1+|Y_0|/2+\sum_{i\in Y_0}\Delta_i,\qquad
2\sum_{i\in Y_0}\Delta_i
=\sum_{\substack{i\in Y_0,\ j\in U\\ i\sim j}}(q_i-q_j)
=\sum_{j\in U}q_j .
\tag{8}
$$

For $d\ge6$ the table follows at once by taking $v$ of maximum degree in the first identity. For $d=2$ the component is a cycle. The two neighbours of $x$ have the same value $q$, the next vertices along the cycle have common value $z$, and no vertex in $U$ has a larger value than $z$ by the maximum principle. Since $s\ge8$, $3q=1+z$ and $3z\le q+z$. This gives the first row.

Now suppose $3\le d\le5$. Then $|U|\ge2$. Write $q_*=\min_{i\in Y_0}q_i$. We bound the last sum of (8) from below by fixing all values in $Y_0$ at $q_*$, which only decreases the solution on $U$. At this common boundary value the sum is $q_*$ times the effective conductance from the boundary to $c$ through $U$, including the edges to $c$ from every vertex in $U$. Deleting edges can only decrease the conductance, as seen by minimizing the Dirichlet energy with boundary values one and zero.

If just one edge joins $Y_0$ and $U$, say $ij$ from $i$ to $j$, then $j$ has a neighbour in $U$ by the minimum degree bound. From $j$ to $c$ we can retain a direct edge and a two-edge path, of combined conductance $3/2$. In series with $ij$, this gives a lower bound $3q_i/5$ for the sum. If at least two edges cross and have distinct ends in $U$, retain two paths of length two, giving at least $q_*$. If all crossing edges end at one $j$, it has a neighbour in $U$ by connectivity. Retain two crossing edges and conductance $3/2$ from $j$ to $c$, giving at least $6q_*/7$.

For a maximum-degree centre, (8) therefore yields $\sum_{Y_0}\Delta_i\ge \max(1/2-q_*,3q_*/10)\ge3/26$. This proves the asserted lower bounds on $M$.

For the centre $v=x$, if there are at least two crossing edges then $2d(1/2-q)\ge6q/7$, so $q\le d/(2d+6/7)$. In the one-edge case the first-step equation at $i$ gives

$$
(2+\deg_{Y_0}(i))\Delta_i
=\sum_{k\sim i,\ k\in Y_0}\Delta_k+q_i-q_j
\ge 3q_i/5 .
$$

Since $\deg_{Y_0}(i)\le d-2$, this gives $q\le q_i\le d/(2d+6/5)$, a stronger bound. This finishes the table.

## 5. Reduction to two parameters

The two free parameters will be $A$ and $q$. Put $\ell=1/L$. By $w=h_xp/(1-p)=h_yq/(1-q)$ and $M=h_x+h_yq$,

$$
p=\frac{qB}{A+(1-2A)q},\qquad
\delta=\frac{A^2(1-q)}{A+(1-2A)q},\qquad
\epsilon=B(1-q),\qquad
\ell=\frac{A+Bq}{M}.
\tag{9}
$$

In particular $\delta\ge1/4$. Fix a box $A_-\le A\le A_+$, $q_-\le q\le q_+$ inside one table range and use

$$
D=\frac{A_++(1-A_+)q_+}{m_0}\ge\ell.
$$

**The outside clock.** Let $V$ be the right side of (7), allowing smaller nonnegative coefficients. By (1), $G'/G\ge1/(e^t-1)$. In (3) substitute $u=Lt$ and divide the difference of the two sides by the positive factor $h_xh_y/L^2$. A lower bound is

$$
\int e^{-u} W(u/L) D_\ell(u)
\big(R_\ell(u)V(u)-H(u/L)\big)\,du,\quad
D_z(u)=\frac{1-e^{-zu}}z,\quad
R_z(u)=\frac{\alpha z}{e^{zu}-1}+(1-\alpha)z .
\tag{10}
$$

For $u\ge28$ use the actual coefficients in (7). We have $uR_\ell(u)\ge 1/8$. Indeed for $\ell u\le3$ the first summand after multiplication by $u$ is at least $3\alpha/(e^3-1)>1/8$, and otherwise the second is at least $3(1-\alpha)$. Thus $R_\ell F_x\ge (e^{u/4}-1)/(8u)>1$ on this tail, making its contribution nonnegative.

For the rest we use the lower bound

$$
R_\ell(u)\ge\frac{g(u)}{D_D(u)},\qquad
g(u)=\alpha e^{-Du}+(1-\alpha)(1-e^{-Du})\min(1,3/(Du)).
\tag{11}
$$

To check it, the function $\alpha z/(e^z-1)+(1-\alpha)z$ decreases on $[0,3]$. In fact $z/(e^z-1)$ is convex there by differentiation, and its derivative at three is less than $-2e^{-3}$. For $\ell u\le3$, increase $\ell u$ to $\min(Du,3)$, then use monotonicity of $z/(e^z-1)$ for the first term. If $\ell u>3$, bound the two terms separately. This proves (11).

The function $g$ is nonnegative and nonincreasing. Its expression is $c+(\alpha-c)e^{-Du}$ with $c=(1-\alpha)\min(1,3/(Du))$ nonincreasing and no larger than $\alpha$. Also $D_\ell(u)/D_D(u)$ is nondecreasing since its logarithmic derivative is $\ell/(e^{\ell u}-1)-D/(e^{Du}-1)\ge0$. Hence

$$
Q(u)=W(u/L)D_\ell(u)/D_D(u)
$$

is nonnegative and nondecreasing. It remains to show

$$
\int_0^{28} e^{-u}Q(u)\big(g(u)V(u)-D_D(u)H(u/L)\big)\,du\ge0.
\tag{12}
$$

**Lower bounds on the coefficients.** We can bound the six coefficients in (7) by using the following arguments throughout a box. The symbols in the second column give the corner at which the expression is to be evaluated.

| Quantity | Corner $(A,q)$ for its lower bound |
|---|---|
| $p$ | $(A_+,q_-)$ |
| $q$ | $(A_-,q_-)$ |
| $\delta$ | $(A_-,q_+)$ |
| $\epsilon$ | $(A_+,q_+)$ |
| $Ap/B=Aq/(A+(1-2A)q)$ | $(A_-,q_-)$ |
| $Bq/A$ | $(A_+,q_-)$ |

These directions follow from (9) by differentiation. The lower bounds for $p,q$ give upper bounds for $r(p),r(q)$, as required in (7). At a corner with $A_+=1$, use the displayed rational formulas, which extend continuously. In time, all six coefficients are nondecreasing, so lower bounds on a cell can be taken at its left endpoint.

## 6. The finite check

Let $n$ be the reciprocal of a time step and put $h=1/n$. Index the cells $[kh,(k+1)h]$ by $0\le k<28n$. Use the lower bounds of Section 5 at their left endpoints, and let $g_k$ and $d_k$ be the values of $g$ and $D_D$ at the right endpoints. Write $(x)_+=\max(0,x)$. On this cell the expression in parentheses in (12) is at least

$$
P_k H + P_{x,k} H_x + P_{y,k} H_y,
$$

where

$$
\begin{aligned}
P_k &=g_k\big(F_x+F_y+\min(C_x,R_y)+\min(C_y,R_x)\big)-d_k,\\
P_{x,k} &= g_k(C_x-R_y)_+,\qquad
P_{y,k} = g_k(C_y-R_x)_+ .
\end{aligned}
\tag{13}
$$

For example, $C_xH_x+R_y(H-H_x)\ge \min(C_x,R_y)H+(C_x-R_y)_+H_x$, since $0\le H_x\le H$. These formulas apply to the six lower coefficients themselves, so a difference of two lower bounds in (13) is legitimate. At the last stage use lower bounds for all three $P$ values.

**Using (5).** Write $\beta_x=B$ and $\beta_y=A$. Then for $i=x,y$,

$$
H_i(u/L)\ge
\int_0^u \beta_i e^{-\beta_i(u-v)}H(v/L)\,dv
$$

by integrating (5). Substitute this for the positive terms in (13), interchange integrals and use $Q(u)\ge Q(v)$ for $u\ge v$. At $v$ in cell $k$, retain only contributions from later cells $l>k$. Then $u-v\le(l-k+1)h$. If $\beta_i^-,\beta_i^+$ bound $\beta_i$ on the box and $E_i=e^{-(1+\beta_i^+)h}$, (12) is bounded below by

$$
\sum_k\int_{kh}^{(k+1)h} e^{-v}Q(v)H(v/L) U_k\,dv,\qquad
U_k=P_k+h\sum_{i=x,y}\beta_i^-\sum_{l>k} E_i^{\,l-k+1} P_{i,l}.
\tag{14}
$$

The extra one in the decay rate comes from $e^{-u}$ in (12).

The multiplier $Q(v)H(v/L)$ is nonnegative and nondecreasing. Thus it suffices that every suffix integral of the step function $U_k$ against $e^{-v}$ be nonnegative. This follows by writing the multiplier as a nonnegative mixture of indicators of suffixes. Between consecutive grid points a suffix integral is monotone. At the grid points, after division by $(1-e^{-h})e^{-kh}$, these integrals satisfy

$$
T_{28n}=0,\qquad T_k=U_k+e^{-h}T_{k+1}.
$$

**Integer arithmetic.** Run the following commands with Python 3.10 or later.

~~~sh
python3 -B verify_siblings.py
python3 -B verify_nonstar.py > nonstar.run
diff -u nonstar.txt nonstar.run
~~~

[The second program](verify_nonstar.py) starts with $[1/2,1]\times[0,q_0]$ for each row of the table. It accepts a box only if it certifies $T_k\ge0$ for every $k$. Otherwise it divides both parameter intervals in half and checks all four child boxes. A depth limit causes an error if reached without certification.

The bounds use rational arithmetic and integers scaled by $2^{80}$. The exponential for one mesh step has argument of absolute value at most one. For a nonnegative argument the degree-24 Taylor polynomial is a lower bound, and adding $3/25!$ gives an upper bound. Reciprocals handle negative arguments. Repeated multiplication with downward or upward rounding gives the required powers. For example $R_x$ uses a lower bound for $e^{\delta u}$ with positive coefficient $(1-r)/r$ and an upper bound for $e^{(1-r)^2\delta u}$ with negative coefficient $-1/r$. In the backward calculation, the inner sum in (14) is updated by multiplying by $E_i$ and adding $E_i^2 P_{i,k}$. Only nonnegative quantities are multiplied by rounded-down weights. The test rejects a negative suffix bound before using it in another step.

The [recorded run](nonstar.txt) verifies 673 boxes, with 2,366,336 mesh cells in the accepted boxes. This proves (12), then (3), and completes the contradiction.
