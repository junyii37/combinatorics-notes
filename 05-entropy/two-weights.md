# Strict entropy concavity for two arbitrary positive weights

**Research draft with a computer-assisted scalar estimate.** [Combined paper](multiplicities.pdf) · [LaTeX](multiplicities.tex)

Let $I\sim\mathrm{Bin}(n,p)$ and $J\sim\mathrm{Bin}(m,p)$ be independent, with $n,m\ge 1$. For arbitrary $a,b>0$, set $S=aI+bJ$ and let $H(p)$ be its discrete Shannon entropy in nats.

**Theorem.** For every $0<p<1$,

$$
-p(1-p)H''(p)>\frac1{100}.
$$

In particular the entropy is strictly concave on $[0,1]$. The weights may be equal, may have an irrational ratio, and may have arbitrary multiplicities. This covers the two-value case of the [weighted Bernoulli formulation](https://mathoverflow.net/a/515134) of [Neunhäuserer’s question](https://mathoverflow.net/questions/514729), extending the [two-block](https://github.com/junyii37/combinatorics-notes/blob/main/05-entropy/two-blocks.md) result to every ratio and complementing the [large-weight](https://github.com/junyii37/combinatorics-notes/blob/main/05-entropy/large-block.md) argument. The parameter is common to every Bernoulli variable.

The proof first expresses the curvature of an arbitrary weighted sum in terms of the **conditional laws of pairs of bits**. For two weights, observing the sum forces the two group counts to vary along a line. This gives a single fourth-moment estimate that controls both groups. All unbounded integers disappear before the interval calculation.

[Roland and Codex](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) prove strict concavity for a binomial plus one weighted bit in a range of large weights, and for a single unordered pair of colliding count vectors. The [fixed-alphabet result](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/dense-lattice-repetitions-agent36.md) gives eventual strict concavity when weights generating the lattice occur in proportions bounded below. Here the two-group bound has no restrictions on proportions or total length, and the sufficient multiplicity threshold for many groups depends only on their number. For related estimates near the endpoints see the [posterior type bounds](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-types-endpoint-agent22.md).

The signed four-term formula for a mixed second derivative also appears in the [public note on conditional Bregman divergences](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-pair-curvature-agent22.md), Section 1. To translate it, at an output of mass $g$ let $P$ be the conditional two-bit table and $Q$ the product of its marginals. In cell $(a,b)$ the two arguments of that divergence are $gP_{ab}/\pi_{ab}$ and $gQ_{ab}/\pi_{ab}$, where $\pi_{ab}$ is the prior cell mass. Homogeneity and multiplication by $p(1-p)$ give the pair term below. We include the derivation to specify the signs and normalization.

## 1. A posterior identity for arbitrary weights

Write $q=1-p$, $\lambda=pq$. For independent Bernoulli$(p)$ bits $B_i$ and a deterministic weighted sum $S=\sum_i w_i B_i$, let

$$
r_i=\mathbb E[B_i\mid S],\qquad
\delta_{ij}=\operatorname{Cov}(B_i,B_j\mid S).
$$

For a pair with conditional means $r,s$, let $Q_{uv}$ be the product of its conditional marginals at $(u,v)\in\{0,1\}^2$. Its actual conditional probabilities are $P_{uv}=Q_{uv}+(-1)^{u+v}\delta$. Define

$$
\begin{aligned}
D(x,y)&=x\log(x/y)-x+y,\\
C(r,s,\delta)&=D(P_{10},Q_{10})+D(P_{01},Q_{01})\\
&\phantom{={}}-\frac qp D(P_{11},Q_{11})-\frac pq D(P_{00},Q_{00}).
\end{aligned}
$$

Here $D(0,y)=y$, including $D(0,0)=0$. A deterministic marginal gives $\delta=0$ and $C=0$. For any list of weights we have

$$
-\lambda H''(p)
=\mathbb E\sum_i\frac{(r_i-p)^2}{\lambda}
-\mathbb E\sum_{i\ne j} C(r_i,r_j,\delta_{ij}).
\tag{1}
$$

The second sum is over ordered pairs. To prove (1), let $g$ be the mass function of $S$. Its finite support is independent of $p$ on $(0,1)$. Differentiating the product measure gives

$$
\lambda g'(S)/g(S)=\sum_i(r_i-p),\qquad
\lambda^2g''(S)/g(S)=\sum_{i\ne j}\mathbb E[(B_i-p)(B_j-p)\mid S].
$$

Use $-H''=\sum (g')^2/g+\sum g''\log g$. In the term with $\log g(S)$ and a fixed ordered pair, we may replace that logarithm by

$$
\log\frac{P_{B_i B_j}}{Q_{B_i B_j}}.
$$

Only realized cells occur here, so both masses in the logarithm are positive. The difference is a signed sum of log joint masses for $(B_i,S)$, $(B_j,S)$ and $(B_i,B_j,S)$. For example the first of those log masses is the sum of the log mass of $B_i$ and the log mass of $S-w_iB_i$ at its realized value. Each summand depends on bits excluding at least one of $i,j$, and has zero expectation after multiplication by $(B_i-p)(B_j-p)$. The same argument applies to the other two joint masses.

The off-diagonal contribution from the square of the first derivative uses $\mathbb E[(r_i-p)(r_j-p)]=-\mathbb E\delta_{ij}$. Since $\sum_{u,v}(u-p)(v-p)(P_{uv}-Q_{uv})=\delta_{ij}$, the linear terms in $D$ give exactly this correction. Dividing by $\lambda$ proves (1).

For nondegenerate marginals, view $C$ as a function of $\delta$. We have $C(0)=C'(0)=0$, $C'''(\delta)>0$ on the interior of the feasible interval, and

$$
C''(0)=-\frac{(q-r)(q-s)}{\lambda r(1-r)s(1-s)}.
\tag{2}
$$

The sign of the third derivative follows from $\partial_x^3D(x,y)=-1/x^2$ and the four signs in the definition of $C$. Thus

$$
C(\delta)/\delta^2=\int_0^1 (1-t)C''(t\delta)\,dt
$$

is increasing, with the continuous limiting conventions at zero and at the endpoints. In particular, for $\delta\le0$ we have $C\le0$ unless $r$ and $s$ straddle $q$.

## 2. Conditional moments for two groups

For the group of $n$ bits write

$$
r=\mathbb E[I\mid S]/n,\qquad
u=\frac{r(1-r)}{\lambda},\qquad
R=\frac{(r-p)^2}{\lambda},\qquad
X=\frac{\operatorname{Var}(I\mid S)}{n\lambda},\qquad T=nR.
$$

Use $s,v,R',Y,T'$ for the other group. By exchangeability within groups all the conditional bit means in the first group equal $r$. For $n\ge2$ the within-group covariance is $\lambda(X-u)/(n-1)$. Also define

$$
A=X-u+(n-1)R,\qquad Q_*=\frac n{n-1}A^2,
$$

and take $Q_*=0$ for $n=1$. Then

$$
\mathbb E Q_*\le2.
\tag{3}
$$

Indeed $n\lambda A$ is the conditional expectation of $\sum_{i\ne j}(B_i-p)(B_j-p)$ in this group. The unconditional second moment of the sum is $2n(n-1)\lambda^2$, by orthogonality for distinct unordered pairs. Conditional Jensen gives (3).

Let $U=(I-np)/\sqrt{n\lambda}$ and $V=(J-mp)/\sqrt{m\lambda}$. Write $W$ for the unit linear combination of $U,V$ in the direction $(a\sqrt n,b\sqrt m)$ and $Z$ for its orthogonal counterpart. Then $W$ is determined by $S$ and

$$
X+Y=\operatorname{Var}(Z\mid S),\qquad
\mathbb E(X+Y)\le1,\qquad
\mathbb E(T+T')=2-\mathbb E(X+Y)\ge1.
\tag{4}
$$

The normalized conditional covariance of $U,V$ equals $-\sqrt{XY}$, since any conditional deviations lie on a line with negative slope. The covariance of any pair across groups is therefore $-\lambda\sqrt{XY/(nm)}$.

Put $x_+=\max(x,0)$ and

$$
D_p=\frac94+\left(\frac1\lambda-6\right)_+.
$$

The two variances share the bound

$$
\mathbb E\left[(X-\tfrac12)_+^2+(Y-\tfrac12)_+^2\right]\le D_p.
\tag{5}
$$

Indeed their sum of positive-part squares is at most $(X+Y-\tfrac12)_+^2$. By monotonicity and conditional Jensen its expectation is at most $\mathbb E(Z^2-\tfrac12)^2$. If $Z=\sum c_i(B_i-p)/\sqrt\lambda$ with $\sum c_i^2=1$, expansion gives $\mathbb E Z^4=3+(1/\lambda-6)\sum c_i^4$. This proves (5).

## 3. The scalar estimate

By complementation it suffices to take $0<p\le1/2$. We will select nonnegative constants $c,d,e,f$ depending only on $p$, with

$$
c+4d+e+f<99/100.
\tag{6}
$$

The amount allocated to the first group is

$$
\mathcal B=\frac{c}{D_p}(X-\tfrac12)_+^2+dQ_*+eT+fX.
\tag{7}
$$

Write $\mathcal B'$ for the other group. Our goal is the pointwise inequality

$$
\sum_{i\ne j}C(r_i,r_j,\delta_{ij})\le\mathcal B+\mathcal B'.
\tag{8}
$$

This implies the theorem immediately by (1) and (3)–(6), since the normalized negative curvature is at least $(1-e)\mathbb E(T+T')-c-4d-f$.

If one group count is conditionally constant then both are, and all pair covariances are nonpositive. Equation (2) gives (8), since cross-group covariances are zero. We may therefore take $0<r,s<1$ and $X,Y>0$.

Introduce

$$
z=1/n,\qquad h=\frac{X}{nu},\qquad x=\frac zh.
$$

The bound $\operatorname{Var}(I/n\mid S)\le r(1-r)$ gives $0<h\le1$. Use $k$ for the corresponding variance fraction in the other group. For $n=1$ we have $h=z=x=1$ and the within-group cost is zero.

Define

$$
K_h(r)=\left(\frac{C(r,r,h r(1-r))}{h^2}\right)_+.
$$

This is increasing in $h$ by Section 1. The within-group covariance is $r(1-r)(h-z)/(1-z)$ for $n\ge2$. If $h>z$, the ratio $(h-z)/(1-z)$ is at most $h$. If $h\le z$, use (2). Thus the entire within-group cost is at most

$$
n^2h^2\frac{(1-x)_+^2}{1-z} K_h(r).
$$

The displayed expression is zero by convention when $n=1$. After subtracting this upper bound from (7) and dividing by $n^2h^2$, the remainder is

$$
\begin{aligned}
F(r,h,z)={}&
\frac{c}{D_p}(u-x/2)_+^2+
\frac{d}{1-z}\left((1-x)u+(1-z)R/h\right)^2\\
&+exR/h+fxu-\frac{(1-x)_+^2}{1-z}K_h(r).
\end{aligned}
\tag{9}
$$

At $n=1$ both terms with denominator $1-z$ are defined to be zero.

Write $F'$ for the analogous remainder from the other group. A sufficient condition for (8) is that $F,F'\ge0$, and when $r<q<s$,

$$
\frac{C(r,s,-\sqrt{r(1-r)s(1-s)hk})}{hk}\le\sqrt{F F'}.
\tag{10}
$$

Indeed the cross-group contribution is a sum over $2nm$ ordered pairs, so (10) and the arithmetic-geometric mean inequality suffice. The opposite ordering follows by exchange of the groups. All remaining cross-group costs are nonpositive by (2).

## 4. The small parameter range

We prove $F\ge0$ and (10) analytically for $p\le1/1024$. Choose $(c,d,e,f)=(0,1/10,1/4,1/4)$.

Direct substitution gives

$$
K_1(r)=\frac{[r(1-r)+q^2 r\log r+p^2(1-r)\log(1-r)]_+}{\lambda}.
$$

For every $0<p<1$ it follows that $K_h(r)=0$ if $q^2(1-r)\ge4p$, by $\log r\le -(1-r)-(1-r)^2/2$. In general $K_h(r)\le 2r(1-r)/q$ by just the linear bound on $\log r$. For $p\le1/1024$ we may therefore subtract at most $11p$ in (9), and this loss occurs only when $r>1-5p$. Here we used $(1-x)_+^2/(1-z)\le1$.

Let $b_0=u+R/h$. For $0<x\le1$, $1-z\ge1-x$ so the positive square term in (9) is at least $(1-x)^2 b_0^2/10$. For $x\ge1$ we drop it. Thus before subtracting the last term, (9) is at least

$$
\tfrac1{10}(1-x)_+^2 b_0^2+\tfrac14 x b_0\ \ge\ \tfrac1{10}\min(b_0,b_0^2).
$$

When $r>1-5p$, $b_0\ge R>0.9/p$, which absorbs the loss. Hence

$$
F\ge0.09\min(b_0,b_0^2).
\tag{11}
$$

For $s>q$ the corresponding quantity satisfies $v+R'/k\ge0.99/(pk)$. It follows that $\sqrt{F F'}\ge0.08\min(b_0,\sqrt{b_0})/\sqrt{pk}$. If $b_0\ge1/4$ this exceeds $1/2$, an upper bound for the left side of (10) by (2).

Otherwise $b_0\ge u+R=[p^2+(q-p)r]/\lambda$ forces $r<p/2$. In this case $b_0\ge r/p+p/(4h)$. Set $t=\sqrt{rp}$, $t_*=\max(t,p^{3/2})$. We have

$$
b_0\sqrt{h/p}\ge\max\left(\sqrt{r/p},\sqrt p/4\right)\ge t_*/(4p).
$$

For an upper bound in (10), omit the two negative terms of $C$. Put $\Delta=\sqrt{r(1-r)s(1-s)hk}$. For the positive term with $y=r(1-s)$, use $D(y+\Delta,y)\le\Delta\log(1+\Delta/y)$, $\Delta\le\sqrt{yhk}$ and the monotonicity of $w\log(1+1/w)$ for $w>0$. For the term with $y=(1-r)s$ use $D(y+\Delta,y)\le\Delta^2/(2y)$. Together these give

$$
\begin{aligned}
\frac{C(r,s,-\Delta)}{hk}
&\le\frac{t\log(1+1/t)+t^2/2}{\sqrt{hk}}\\
&\le\frac{t_*[\log(1+p^{-3/2})+1/2]}{\sqrt{hk}}
\le\frac{0.02t_*}{p\sqrt{hk}}\le\sqrt{F F'}.
\end{aligned}
$$

The numerical step uses $p[\log 2+\tfrac32\log(1/p)+1/2]<0.02$. Its left side is increasing up to $1/1024$ and $\log 2<1$. This proves (10).

## 5. A finite certificate for the remaining parameter range

The [exact verifier](verify_two_weights_exact.cpp) covers $1/1024\le p\le1/2$ by the 511 closed intervals $[i/1024,(i+1)/1024]$. On each interval it chooses four coefficients by linear interpolation at the midpoint from the table in Appendix A of the [paper](multiplicities.pdf). It rescales them by a common factor to give $c+4d+e+f=989/1000$. The coefficients are fixed throughout the interval and (6) is checked directly.

For $h$ use the 14 closed intervals between consecutive entries of `levels`. For a fixed interval write $H$ for its right endpoint. The same variance intervals apply to $k$. The exact verifier takes the endpoints in millionths and checks their strict ordering and the exact endpoints $0,1$.

An alternative [binary64 verifier](verify_two_weights.cpp) uses the same argument, with outward rounding. In this version decimal constants in the partition stand for their stored binary values. The routine `choose` proposes the coefficients and checks (6) for the stored values.

### Lower bounds for (9)

Define

$$
L(t)=\frac{(1+t)\log(1+t)-t}{t^2}
=\int_0^1 \frac{1-y}{1+ty}\,dy,\qquad -1\le t<\infty.
$$

This is decreasing, with $L(-1)=1$ and $L(0)=1/2$. Expand each $D$ as $D(y+\Delta,y)=\Delta^2 L(\Delta/y)/y$. It follows that $K_h(r)\le K_H(r)$, where

$$
K_H(r)=\left[
2r(1-r)L(-H)
-\frac qp(1-r)^2 L\left(\frac{H(1-r)}r\right)
-\frac pq r^2 L\left(\frac{Hr}{1-r}\right)
\right]_+ .
\tag{12}
$$

The verifiers bound (12) from above using the extrema of the factors and monotonicity of $L$. A subtracted term can be dropped when its argument is unbounded. We also use the zero criterion $q^2(1-r)\ge4p$ from Section 4.

On each closed box in $p,r,h$ let $u_0,u_1$ bound $u$ from below and above. Let $R_0$ be a lower bound on $R$, $t=R_0/H$, and $K$ an upper bound on (12). Write $\gamma$ for a lower bound on $c/D_p$. For $0\le x\le1$ expand (9) to obtain the lower bound

$$
\begin{aligned}
&\gamma(u_0-x/2)_+^2
+d t^2(1-Hx)+2dtu_0(1-x)
+(et+fu_0)x\\
&\hspace{25mm}+(du_0^2-K)\frac{(1-x)^2}{1-z}.
\end{aligned}
\tag{13}
$$

Each substitution uses $R/h\ge t$, $z=h x\le Hx$ and nonnegative multipliers. In the rounded calculation the code replaces $dt^2$ and $2dtu_0$ by lower bounds while they still multiply $1-Hx$ and $1-x$. Only then does it expand the products. These same stored lower bounds therefore appear with a minus sign in the new affine slope. For $n=1$, $x=H=1$ and the quotient in (13) is defined to be zero. For $n\ge2$ we have $z\le1/2$.

If the last coefficient is nonnegative we may replace the quotient by $(1-x)^2$. If it is negative, use the following linear upper bounds for the quotient.

| Range of $x$ | Upper bound |
|---|---|
| $[0,1/2]$ | $1-2(1-g)x$ with $g=1/[4(1-H/2)]$ |
| $[1/2,3/4]$ | $5/4-3x/2$ |
| $[3/4,1]$ | $(1-x)/2$ |

The first row is the chord of the convex function $(1-x)^2/(1-Hx)$. The other two are chords of $2(1-x)^2$. All three bounds also respect the singleton convention.

For $x\ge1$ use instead

$$
\gamma(u_0-x/2)_+^2+(et+fu_0)x+
d\,[t+u_1-(R_0+u_1)x]_+^2.
\tag{14}
$$

Indeed the expression inside the square of (9) is $R(1/h-x)-(x-1)u$. First use $1/h-x=(1-z)/h\ge0$ to replace $R$ by $R_0$. Next replace $1/h$ by $1/H$ and $u$ by $u_1$. This gives a lower bound even when $1/H-x<0$. Squaring the positive part and using $1/(1-z)\ge1$ gives the last term in (14). At the singleton $H=x=1$ this term is zero. The two positive parts in (14) vanish for $x\ge 2u_0+2+1/H$, after which the bound is nondecreasing.

The routine `slack` thus needs lower bounds on finite intervals for a linear function plus at most two nonnegative multiples of squares of positive parts of affine functions. The exact verifier cuts at the zeros of the affine functions. On each resulting piece it tests both endpoints and any interior minimum of the quadratic. The binary64 routine `conv` chooses approximate tangent points and uses only

$$
(y_+)^2\ge 2by-b^2\qquad(b\ge0).
$$

The resulting affine lower bound is minimized at an endpoint. This calculation is valid for **every** choice of nonnegative tangent parameters. It requires no accuracy guarantee on the estimates used to choose them.

### Upper bounds for (10)

Let $\rho=\sqrt{hk}$ and put

$$
A=r(1-s),\quad B=(1-r)s,\quad U=rs,\quad V=(1-r)(1-s).
$$

For $r<q<s$, begin with the bound $(1-r/q)(1-(1-s)/p)/2$ from (2). We may subtract any subset of the four nonnegative corrections

$$
\begin{aligned}
&B\left[\tfrac12-L(\rho\sqrt{B/A})\right],
&&A\left[\tfrac12-L(\rho\sqrt{A/B})\right],\\
&\frac q{6p}\,V\rho\sqrt{V/U},
&&\frac p{6q}\,U\rho\sqrt{U/V}.
\end{aligned}
\tag{15}
$$

This follows by expanding the four terms using $L$, with $L(-t)\ge1/2+t/6$ for $0\le t\le1$ in the two negative terms. The range follows from nonnegativity of $P_{00}$ and $P_{11}$. The verifier does not have to test feasibility. The bounds apply to every feasible point in a box. The corrections use lower bounds on all numerators and upper bounds on denominators.

If $q\in[q_0,q_1]$, the verifier first checks nonnegativity of (9) on both $[0,q_1]$ and $[q_0,1]$ for every variance interval. It then checks (10) on the product of these two marginal ranges for every ordered pair of variance intervals. The routines `single` and `cross` bisect closed intervals whenever their estimates are insufficient. Every recursive split tests both children and reaching the resolution limit with an unresolved inequality is a failure. Thus the subdivision covers a continuum of marginals and variances, including arbitrarily large group sizes.

### Exact arithmetic and reproduction

For $0\le t\le1/8$, the exact verifier evaluates

$$
L(t)=\sum_{j\ge0}\frac{(-t)^j}{(j+1)(j+2)} .
$$

The partial sums through degrees 24 and 25 give upper and lower bounds respectively. For $t>1/8$, put $u=\sqrt{1+t}-1$. Then

$$
L(t)=\frac{1+2(1+u)L(u)}{(2+u)^2}.
$$

Holding $L(u)$ at a fixed nonnegative value, the right side decreases in $u$. It increases in $L(u)$ for fixed $u$. The verifier uses integer square roots and directed rounding at scale $2^{80}$ for the kernel enclosures. It uses $L(-H)=1-L(H/(1-H))$ for $H<1$ and $L(-1)=1$. All remaining comparisons are rational, including the test of (10) by squaring a positive upper bound for its left side. Appendix A gives the full details.

The exact calculation needs C++17 and the GMP C++ development files. Keep assertions enabled. The [reference output](two-weights-exact.txt) records 410,194 marginal boxes, 1,840,242 quadratic pieces and 10,352,620 product visits, with 59,067 accepted marginal leaves and 5,226,388 accepted products.

~~~sh
g++ -std=c++17 -O3 verify_two_weights_exact.cpp -lgmpxx -lgmp -o verify_two_weights_exact
./verify_two_weights_exact > two-weights-exact.run
diff -u two-weights-exact.txt two-weights-exact.run
~~~

### Alternative interval calculation

The faster verifier uses IEEE binary64 arithmetic, round-to-nearest with gradual underflow, correctly rounded square root, and the adjacent representable number in the required direction after each inexact operation that contributes to a proof bound. Powers of two are exact in the normal range. The routines `up` and `dn` use `nextafter`. The code avoids calls to a library logarithm.

For $0\le t\le2$ put $w=t/(2+t)$. The identity

$$
L(t)=\frac12-\sum_{j\ge1}\frac{w^{2j-1}}{4j^2-1}
$$

follows by expanding $\operatorname{arctanh}w$. After 16 terms the omitted sum is bounded above by $w^{33}/66$ by telescoping the denominators. For $t>2$ the code bounds $1+t$ on the desired side, scales it exactly to $2^j m$ with $1\le m<2$, and uses $\log m=2\operatorname{arctanh}((m-1)/(m+1))$. The exact argument $v=(m-1)/(m+1)$ is at most $1/3$. After the term $v^{35}/35$ in $\operatorname{arctanh}v$, the tail is at most $9v^{37}/(8\cdot37)$. The positive polynomial and this tail bound both increase with $v$, so evaluating them at a rounded upper bound slightly above $1/3$ remains safe. The same rational bounds at $v=1/3$ give $0.69314718055994<\log2<0.69314718055995$, with room for binary rounding of these literals. For $t>10^{30}$ the crude bounds $0\le L(t)\le10^{-27}$ suffice by monotonicity and $L(t)\le\log(1+t)/t$. For negative arguments the identity $L(-H)=1-L(H/(1-H))$ applies when $H<1$.

Run the following commands in this directory. The independent [Python regression check](check_two_weights.py) verifies the rational logarithm bounds and compares (1) with direct differentiation for 48 examples. See the [Python transcript](two-weight-checks.txt). The [binary64 transcript](two-weights.txt) records 410,126 marginal boxes evaluated and 10,349,786 products visited. These counts include intermediate nodes. The exact and binary64 counts differ because their partitions and bounds differ. The [optional exact replay](replay_two_weights.py) verifies 65,885 accepted marginal leaves and 5,224,971 accepted products.

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -frounding-math verify_two_weights.cpp -o verify_two_weights
./verify_two_weights > two-weights.run
diff -u two-weights.txt two-weights.run
python3 -ESB check_two_weights.py
~~~

The slower replay also needs a GCC toolchain and the GMP C++ development files. Run `python3 -ESB replay_two_weights.py` and compare with [the replay transcript](two-weights-replay.txt). It uses integer arithmetic at scale $2^{80}$ to check the bounds on $L$, exact rational minimization of the quadratic pieces to check the marginal bounds, and exact comparisons for each accepted product. Appendix B of the [combined paper](multiplicities.pdf) gives details. The smallest accepted marginal lower bound is about $2.39\cdot10^{-20}$. All tests use the required sign with no tolerance.

The calculation proves (9) is nonnegative and verifies (10) throughout the indicated parameter range. Section 4 handles the remaining range, so (8) and the curvature bound follow. Entropy is continuous at $0$ and $1$, so strict concavity extends to the closed interval. The method uses the one-dimensional conditional fluctuations of the two group counts in (4)–(5). For three or more distinct weights that reduction is generally unavailable.
