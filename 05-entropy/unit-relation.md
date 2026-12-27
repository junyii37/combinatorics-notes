# Arbitrary multiplicities along one count relation

**Research draft with integer polynomial checks.** [Combined paper](multiplicities.pdf) · [LaTeX](multiplicities.tex)

Fix $k$ positive weights $w_i$ and multiplicities $n_i\ge1$. Let $I_i\sim\mathrm{Bin}(n_i,p)$ be independent, and let $H(p)$ be the entropy in nats of $S=\sum_i w_i I_i$.

Suppose there is a sign vector $\varepsilon\in\{-1,1\}^k$ such that $\sum_i \varepsilon_i w_i=0$. Assume that every integer vector $v$ satisfying $|v_i|\le n_i$ and $\sum_i v_i w_i=0$ is an integer multiple of $\varepsilon$. Thus each fibre of the count vector is an interval of lattice points in the direction $\varepsilon$. Let $a,b$ be the numbers of positive and negative signs, with $a\ge b$ after reversing signs if necessary.

**Theorem.** If $a\le7$ and $k\le12$, then

$$
-p(1-p)H''(p)\ge17/250\qquad(0<p<1).
$$

In particular, under the relation hypothesis the entropy is strictly concave on $[0,1]$ for arbitrary multiplicities whenever $k\le8$. For $9\le k\le12$ the result applies if each side has at most seven terms. For example the weights $u,v,u+v$ qualify for all multiplicities if $u/v$ is irrational. For an integer example at any chosen multiplicities, take $1,B,1+B$ with $B>n_1+n_3$. The equation $(v_1+v_3)+B(v_2+v_3)=0$ forces both parentheses to vanish. The condition is on differences of counts. At the level of individual bits there may be many ways to realize the same difference.

## 1. The conditional covariance

Write $q=1-p$, $\lambda=pq$. For each group use the notation

$$
r_i=\mathbb E[I_i\mid S]/n_i,\quad
X_i=\operatorname{Var}(I_i\mid S)/(n_i\lambda),\quad
T_i=n_i(r_i-p)^2/\lambda .
$$

On each fibre the counts are $c_i+\varepsilon_i L$ for a single random integer $L$. Thus $M=\operatorname{Var}(L\mid S)$ equals every conditional count variance and the conditional covariance of two bits in different groups $i,j$ is

$$
\delta_{ij}=\frac{\varepsilon_i\varepsilon_j M}{n_i n_j}.
\tag{1}
$$

We need
$$
M\le n_i r_i(1-r_i),\qquad
\mathbb E(T_i+X_i)=1,\qquad
\sum_i\mathbb E X_i\le1.
\tag{2}
$$

For the first inequality, fix a group. Conditional on $S$, its bit configurations of size $t$ have individual masses proportional to $p^t q^{n_i-t} g_t$, where $g_t$ is a product of binomial probabilities evaluated at integer translates of $t$ or $-t$. The nonzero support of $g$ is an interval and $g$ is log-concave. This follows because the successive ratios of a binomial mass function decrease and the class of such sequences is closed under reflection, translation and termwise products with interval support. Summing out one bit replaces $g_t$ by $q g_t+p g_{t+1}$, preserving both properties. Indeed, on expanding the log-concavity inequality the mixed coefficient is $g_tg_{t+1}-g_{t-1}g_{t+2}\ge0$. Summing out all but two bits shows their conditional table satisfies $P_{00}P_{11}\le P_{01}P_{10}$. Therefore within-group covariances are nonpositive. The variance bound follows by expanding the variance of the count, and holds with equality for a singleton group.

The second assertion of (2) is total variance. For the third, the standardized counts $(I_i-n_i p)/\sqrt{n_i\lambda}$ have identity covariance and their conditional fluctuations lie along the fixed vector $(\varepsilon_i/\sqrt{n_i})_i$. Projecting onto its unit direction gives conditional variance $\sum_i X_i$ and unconditional variance one.

## 2. Reduction to two scalar inequalities

Use the conditional pair cost $C$ from [Section 1 of the posterior identity](two-weights.md). We repeat its definition here. For conditional bit means $r,s$ write

$$
A=r(1-s),\qquad B=(1-r)s,\qquad U=rs,\qquad V=(1-r)(1-s).
$$

For a feasible covariance $\delta$ set

$$
\begin{aligned}
D(x,y)&=x\log(x/y)-x+y,\\
C(r,s,\delta)&=D(A-\delta,A)+D(B-\delta,B)\\
&\phantom{={}}-\frac qpD(U+\delta,U)-\frac pqD(V+\delta,V).
\end{aligned}
$$

Take $D(0,y)=y$. The identity gives

$$
-\lambda H''=\sum_i\mathbb E T_i-\mathbb E\sum_{\ell\ne m} C_{\ell m}
\tag{3}
$$

where $\ell,m$ run over ordered pairs of distinct bits and $C_{\ell m}$ is their conditional cost. In the same group the means are equal and the covariance is nonpositive, so $C_{\ell m}\le0$. We also use that $C/\delta^2$ is increasing in $\delta$, and $C\le0$ for $\delta<0$ unless $r,s$ straddle $q$. These statements follow from the derivatives in Section 1 of the linked note.

Define signed posterior means and a quadratic form by

$$
m_i=\sqrt{n_i/\lambda}\,(r_i-p),\qquad
Q_{ij}=m_i^2+m_j^2-\tfrac43m_i m_j.
$$

In particular $m_i^2=T_i$. We claim the following bounds for pairs across groups.

$$
n_i n_j C(r_i,r_j,\delta_{ij})\le
\begin{cases}
(X_i+X_j)/4+21 Q_{ij}/500,&\varepsilon_i=\varepsilon_j,\\
11 Q_{ij}/500,&\varepsilon_i\ne\varepsilon_j .
\end{cases}
\tag{4}
$$

The case $M=0$ is immediate because $Q_{ij}\ge0$. Otherwise both marginal means lie in $(0,1)$. Put $r=r_i,s=r_j$ and let $z$ denote either $\sqrt{A/B}$ or its reciprocal. Define

$$
\mu=z+1/z,\qquad B_*(z)=\min\left\{\frac{10}3(\mu-2),\ \frac59(\mu^2-4)\right\}.
$$

A useful lower bound for the quadratic form is

$$
\frac{\lambda}{M}Q_{ij}\ge pq B_*(z).
\tag{5}
$$

To see this, let $h_i=(r-p)/\sqrt{r(1-r)}$ and $h_j=(s-p)/\sqrt{s(1-s)}$. Write $c_i=\sqrt{\lambda/M}\,m_i$ and similarly for the other group. By (2), $c_i$ has the same sign as $h_i$ and $|c_i|\ge|h_i|$. Set

$$
D_*=q^2\sqrt{\frac{rs}{(1-r)(1-s)}}+
p^2\sqrt{\frac{(1-r)(1-s)}{rs}}\ge2pq.
$$

Direct expansion gives $h_i^2+h_j^2=\mu D_*-4pq$ and $h_i h_j=D_*-\mu pq$. If $h_i h_j\le0$,

$$
c_i^2+c_j^2-\tfrac43c_i c_j
\ge h_i^2+h_j^2-\tfrac43h_i h_j
\ge\tfrac{10}3 pq(\mu-2).
$$

Otherwise $D_*\ge\mu pq$. Completing a square gives

$$
c_i^2+c_j^2-\tfrac43c_i c_j
\ge\tfrac59\max(c_i^2,c_j^2)
\ge\tfrac59(h_i-h_j)^2
=\tfrac59(\mu-2)(D_*+2pq)
\ge\tfrac59 pq(\mu^2-4).
$$

This proves (5).

For a positive covariance, assume $r\le s$. The maximum feasible covariance is $A$. The first scalar inequality below is

$$
\frac{\lambda C(r,s,A)}{A}
\le\frac14\left(\frac r s+\frac{1-s}{1-r}\right)
+\frac{21}{500}pq B_*(z).
\tag{6}
$$

By monotonicity of $C/\delta^2$, multiply its right side by $\delta/A$ to obtain an upper bound for $\lambda C(r,s,\delta)/\delta$. Now multiply by $M/\lambda$ and use (1). The two fractions in the first term give at most $X_i$ and $X_j$, respectively. For instance,

$$
\frac M\lambda\frac{\delta}A\frac r s
=\frac{M^2}{\lambda n_i n_j s(1-s)}\le X_i.
$$

The last term uses $\delta/A\le1$ and (5). For a negative covariance, put $\Delta=-\delta$. The second scalar inequality is

$$
\frac{\lambda C(r,s,-\Delta)}{\Delta}\le\frac{11}{500}pq B_*(z).
\tag{7}
$$

Again (1) and (5) suffice to deduce (4).

## 3. Positive covariance

For (6), put $x=r$, $y=1-s$ and $z=\sqrt{xy/[(1-x)(1-y)]}\in(0,1]$. Also write

$$
W=\frac{x}{1-y}+\frac{y}{1-x}.
\tag{8}
$$

Let $L(t)=D(1+t,1)/t^2$, with $L(0)=1/2$, and let $\psi(t)=-\log(1-t)/t-1$. Direct substitution gives

$$
\frac{\lambda C(r,s,A)}A
=pq\left(1+z^2 L(-z^2)\right)-p^2\psi(x)-q^2\psi(y).
$$

For $0\le t\le1$, $L(-t)\le(1+t)/2$ by the nonnegative power series and $L(-1)=1$. Also $\psi(t)\ge t/2+t^2/3$, so

$$
p^2\psi(x)+q^2\psi(y)\ge pq\left(\sqrt{xy}+\tfrac23 xy\right)
$$

by applying the arithmetic-geometric mean inequality separately to the two powers. As $1/(4pq)\ge1$, (6) follows if

$$
W+\tfrac{21}{500} B_*(z)+\sqrt{xy}+\tfrac23xy
\ \ge\ 1+\tfrac12z^2+\tfrac12z^4.
\tag{9}
$$

At $z=1$ we have $W=2$ and the claim follows. Otherwise the two summands of $W$ have product $z^2$ and both lie in $[0,1]$. We have

$$
2z\le W\le1+z^2,\qquad xy=\frac{z^2(1-W+z^2)}{(1-z^2)^2}.
$$

The left side of (9) is concave in $W$ for fixed $z$. At $W=1+z^2$ the first term suffices. At $W=2z$ we have $\sqrt{xy}=z/(1+z)$. Check both branches of $B_*$. Multiplying the difference of the two sides by $150z(1+z)^2$ in the first branch and $300z^2(1+z)^2$ in the second gives the two univariate polynomials `positive` in the [integer certificate](check_unit_relation.py). Section 5 describes the positivity check.

## 4. Negative covariance

For (7) it suffices to treat $r<q<s$, by exchange and the sign of the quadratic term at zero. Keep $x=r$, $y=1-s$ but now let $z=\sqrt{B/A}\ge1$ be the reciprocal of the previous ratio. The function $B_*$ is unchanged. Write $t=\Delta/\sqrt{AB}\in(0,1]$ and define $F(h)=h L(h)$ and $G(h)=h L(-h)$. Then

$$
\frac{\lambda C(r,s,-\Delta)}{\Delta}
=pq[F(tz)+F(t/z)]-q^2G(\Delta/U)-p^2G(\Delta/V).
$$

The last two arguments are in $[0,1]$ and have product $t^2$. The power series of $G$ has nonnegative coefficients, so the sum of the two subtracted quantities is at least $2pq G(t)$ by the arithmetic-geometric mean inequality for each power. Thus it suffices to prove

$$
F(tz)+F(t/z)-2G(t)\le\tfrac{11}{500}B_*(z).
\tag{10}
$$

For $h\ge-1$ put

$$
R(h)=\int_0^1\frac{v(1-v)}{1+hv}\,dv,\qquad
R_0(h)=\frac{27h^2+140h+140}{60(h+2)(h^2+7h+7)}.
$$

We have $F(h)=h/2-h^2R(h)$ for $h\ge0$ and $G(t)=t/2+t^2 R(-t)$ for $0\le t\le1$ by the integral formula for $L$. Moreover $R\ge R_0$. Indeed, for

$$
P(v)=\frac{9h^2+21h+14-7h(3h+2)v+14h^2v^2}{(h+2)(h^2+7h+7)}
$$

the integral of $v(1-v)[2P(v)-(1+hv)P(v)^2]$ equals $R_0(h)$ by expansion. The difference of the two integrands is $v(1-v)[1-(1+hv)P(v)]^2/(1+hv)\ge0$.

It remains to check

$$
\tfrac{11}{500}B_*(z)-\tfrac t2(z+z^{-1}-2)+
t^2[z^2R_0(tz)+z^{-2}R_0(t/z)+2R_0(-t)]\ge0.
\tag{11}
$$

Substitute $u=1/z\in(0,1]$. With $D(X,Y)=60(X+2Y)(X^2+7XY+7Y^2)$ set $D_1=D(t,u)$, $D_2=D(tu,1)$, $D_3=D(-t,1)$. These are positive on the domain. Multiplying (11) by $150uD_1 D_2 D_3$ in the first branch and $900u^2 D_1 D_2 D_3$ in the second gives the two bivariate polynomials `negative` in the certificate.

## 5. Integer checks and conclusion

Run `python3 -ESB check_unit_relation.py` and compare with the [reference output](unit-relation.txt). This standard-library script verifies the equality of polynomial integrals in Section 4 and the identities defining the four cleared polynomials. Each cleared form has degree at most ten in each variable. Evaluating at eleven distinct rational values per variable proves the identities by interpolation. The positivity checks then use integer arithmetic. For an interval $[a/h,(a+1)/h]$ in a variable of degree $m$, it substitutes

$$
x=\frac{a+(a+1)y}{h(1+y)}
$$

and multiplies by $h^m(1+y)^m$. Nonnegative coefficients in $y$ certify the closed interval, with its upper endpoint included by continuity. Each univariate polynomial passes on 16 equal intervals. Each bivariate polynomial passes on the product of eight equal intervals in each variable.

To finish let $x_i=\mathbb E X_i$. By (1), unconditional independence and total covariance,

$$
\mathbb E[m_i m_j]=-\varepsilon_i\varepsilon_j\sqrt{x_i x_j},
$$

since $x_i=\mathbb E M/(n_i\lambda)$. Also $\mathbb E T_i=1-x_i$. For equal signs use $\sqrt{x_i x_j}\le(x_i+x_j)/2$, and for opposite signs drop the nonpositive cross term in $\mathbb E Q_{ij}$. Thus the expected cost of an unordered pair of groups in (4) is at most

$$
\begin{cases}
[42+118(x_i+x_j)]/500,&\varepsilon_i=\varepsilon_j,\\
[22-11(x_i+x_j)]/500,&\varepsilon_i\ne\varepsilon_j.
\end{cases}
$$

Set

$$
\begin{aligned}
A_0&=\frac{21[a(a-1)+b(b-1)]+22ab}{500},\\
B_0&=\frac1{500}\max\left(0,\ 118(a-1)-11b,\ 118(b-1)-11a\right).
\end{aligned}
$$

The constant terms sum to $A_0$ and each coefficient on $x_i$ is at most $B_0$. By (2) this gives a bound $A_0+B_0$. Doubling for ordered pairs and using (3) and $\sum_i\mathbb E T_i\ge k-1$ proves

$$
-\lambda H''\ge k-1-2(A_0+B_0).
$$

The [script](check_unit_relation.py) evaluates the right side exactly for each sign count. Its minimum over the stated cases is $17/250$ at $(a,b)=(7,1)$.

The additional [regression tests](check_count_fibres.py) compare the pair estimates with direct differentiation for 284 examples on two to four active groups. Run `python3 -ESB check_count_fibres.py` and compare with the [reference output](count-fibres.txt). These examples have no role in the proof.
