# Strict entropy concavity with one independent relation between counts

Let $I_1,\ldots,I_k$ be independent, $I_i\sim\operatorname{Bin}(n_i,p)$, $n_i\ge1$. Set $S=\sum_i w_i I_i$ for positive real weights, $q=1-p$, $\lambda=pq$, and

$$
J=-\lambda\frac{d^2}{dp^2} H(S)
$$

for Shannon entropy in nats. Write

$$
\mathcal D=\{v\in\mathbb Z^k\mid w\cdot v=0,\ |v_i|\le n_i\},
\qquad r_*=\dim_{\mathbb R}\operatorname{span}\mathcal D .
$$

A feasible difference is exactly the difference of two count vectors in the same fibre of $S$.

**Theorem.** If $r_*=0$, then $J\ge k$. If $r_*=1$, then

$$
J\ge
\begin{cases}
21/1000,&2\le k\le4,\\
(k-1)/4-39/40,& k\ge5.
\end{cases}
\tag{1}
$$

In particular $J\ge1/50$ throughout $0<p<1$ and the entropy is strictly concave on $[0,1]$ by continuity. There is no restriction on the size of the integer steps, the number on either side of the relation, or the multiplicities. Zero steps are allowed. This includes all two-weight sums and all lists of $k$ weights of rational rank at least $k-1$. The condition can also hold for integer weights with many rational relations when the admissible differences are restricted by the multiplicities.

For example, the weights $1,\sqrt2,(2+3\sqrt2)/4$ have the single primitive relation $(2,3,-4)$. More generally, if the span of $\mathcal D$ has a basis of feasible differences with disjoint supports, apply the theorem on each support and on the unused coordinates separately. Indeed, every feasible difference has zero weighted sum on each block. Thus $S$ determines the block sums, which conversely determine $S$. Their independence gives additivity of entropy, and each block has rank at most one.

This is a partial result for the [weighted formulation](https://mathoverflow.net/a/515134) of [Neunhäuserer’s question](https://mathoverflow.net/questions/514729). The parameter is common to every bit. The proof uses a posterior identity, the fourth moment of a single projection, and scalar inequalities verified with rationals in `check_all_lines.py`.

[Roland and Codex, Theorem 2](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) treat exactly one unordered colliding pair of count vectors. A one-dimensional span can contain many colliding pairs and long fibres. It is also important to distinguish the [collision rank on individual bits](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/seven-variable-complete-agent50.md) from $r_*$. With $N=\sum_i n_i$ the former is $N-k+r_*$. Indeed summation within groups maps bit differences onto all feasible count differences, and its kernel is spanned by within-group swaps, each itself a bit collision. Thus the two ranks can differ by an arbitrarily large amount.

The signed four-term formula for a mixed second derivative also appears in the [public note on conditional Bregman divergences](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-pair-curvature-agent22.md), Section 1. To translate it, at an output of mass $g$ let $P$ be the conditional two-bit table and $Q$ the product of its marginals. In cell $(a,b)$ the two arguments of that divergence are $gP_{ab}/\pi_{ab}$ and $gQ_{ab}/\pi_{ab}$, where $\pi_{ab}$ is the prior cell mass. Homogeneity and multiplication by $p(1-p)$ give the pair term below. We include the derivation to specify the signs and normalization.

## 1. A posterior identity

Temporarily index the individual independent Bernoulli bits by $\ell$. For a pair of distinct bits with conditional means $r,s$ given $S$ and conditional covariance $\delta$, write

$$
A=r(1-s),\qquad B=(1-r)s,\qquad U=rs,\qquad V=(1-r)(1-s).
$$

Define
$$
\begin{aligned}
D(x,y)&=x\log(x/y)-x+y,\\
C(r,s,\delta)&=D(A-\delta,A)+D(B-\delta,B)\\
&\quad-\frac qpD(U+\delta,U)-\frac pqD(V+\delta,V).
\end{aligned}
$$

Use $D(0,y)=y$, including $D(0,0)=0$. If $r_\ell=\mathbb E[B_\ell\mid S]$ denotes the mean of bit $B_\ell$, then

$$
J=\mathbb E\sum_\ell\frac{(r_\ell-p)^2}{\lambda}
-\mathbb E\sum_{\ell\ne j} C_{\ell j}.
\tag{2}
$$

Here and throughout, pairs are ordered. For a proof let $g$ be the mass function of $S$. The support is finite and fixed on $0<p<1$. Differentiating the product measure gives

$$
\lambda g'(S)/g(S)=\sum_\ell (r_\ell-p),\qquad
\lambda^2g''(S)/g(S)=\sum_{\ell\ne j}\mathbb E[(B_\ell-p)(B_j-p)\mid S].
$$

Use $-H''=\sum(g')^2/g+\sum g''\log g$. In the term with $\log g(S)$ for a fixed pair, one may replace it by $\log(P_{B_\ell B_j}/Q_{B_\ell B_j})$, where $P$ is the conditional table and $Q$ the product of its conditional marginals. The difference is a signed sum of log joint masses of $(B_\ell,S)$, $(B_j,S)$ and $(B_\ell,B_j,S)$ at their realized values. Each of those log masses splits by independence into terms missing at least one of the two bits, so its expectation after multiplication by $(B_\ell-p)(B_j-p)$ is zero. Only realized cells are used in the logarithms.

For off-diagonal terms of the score square, $\mathbb E[(r_\ell-p)(r_j-p)]=-\mathbb E\delta_{\ell j}$ by total covariance. Since $\sum_{u,v}(u-p)(v-p)(P_{uv}-Q_{uv})=\delta_{\ell j}$, the linear corrections in $D$ give this term. Division by $\lambda$ proves (2).

For nondegenerate marginals, as a function of $\delta$, $C(0)=C'(0)=0$, $C'''(\delta)>0$ on the interior, and

$$
C''(0)=-\frac{(q-r)(q-s)}{\lambda r(1-r)s(1-s)} .
\tag{3}
$$

Thus $C(\delta)/\delta^2=\int_0^1(1-t)C''(t\delta)\,dt$ is increasing, using continuous limits. If $\delta<0$, the cost is nonpositive unless $r,s$ straddle $q$.

## 2. One shared fourth moment

Return to the group indices and put

$$
U_i=\frac{I_i-n_i p}{\sqrt{n_i\lambda}},\quad
m_i=\mathbb E[U_i\mid S],\quad M_i=\mathbb E[U_i^2\mid S].
$$

By exchangeability (2) becomes

$$
J=\mathbb E\sum_i m_i^2-\mathbb E\sum_{ij}n_i(n_j-\mathbf1_{i=j})C_{ij},
\tag{4}
$$

where $C_{ij}$ uses a specified pair of distinct bits in groups $i,j$. Missing pairs are omitted. On a singleton fibre all cross covariances vanish, and within-group covariances are nonpositive at equal means. This proves the $r_*=0$ case since $\mathbf U$ has identity covariance.

Suppose now $r_*=1$. Let $\omega$ be the unit vector along the standardized differences $(v_i/\sqrt{n_i})_i$ and set $W=\omega\cdot\mathbf U$. The projection $\mathbf U-\omega W$ is determined by $S$, giving $\mathbb E\sum_i m_i^2\ge k-1$. On each nonsingleton fibre put $V_*=\operatorname{Var}(W\mid S)$ and $T=(W-\mathbb E[W\mid S])/\sqrt{V_*}$. Conditional on that fibre, $T$ has mean zero and variance one and

$$
I_i/n_i=r_i+\varepsilon_i u_i T,\qquad
r_i=\mathbb E[I_i\mid S]/n_i,\quad
u_i=|\omega_i|\sqrt{\lambda V_*/n_i},\quad
\varepsilon_i=\operatorname{sign}\omega_i .
$$

Assign either sign to zero components. A constant count has zero cross covariance and nonpositive within-group cost. Write

$$
B_i=u_i^2+(r_i-p)^2,\qquad M_i=n_i B_i/\lambda.
$$

For $i\ne j$ the bit covariance is $\delta_*=\varepsilon_i\varepsilon_j u_i u_j$. For two distinct bits in group $i$ it equals $(n_i u_i^2-r_i(1-r_i))/(n_i-1)\le u_i^2$. If positive we may increase it to $\delta_*=u_i^2$ in the positive part of $C$ by (3). This is feasible because $u_i^2\le r_i(1-r_i)$.

Let $\tau>0$ solve $\tau^{-1}-\tau=\mathbb E[T^3\mid S]$. A variable $T_0$ supported on $-\tau,\tau^{-1}$ with probabilities $1/(1+\tau^2),\tau^2/(1+\tau^2)$ has the same first three moments as $T$. Both support points lie in every closed interval containing $T$. Indeed $T\ge-z$ implies $\mathbb E[(T+z)(T-1/z)^2\mid S]\ge0$, or $\tau^{-1}-\tau\ge 1/z-z$, hence $z\ge\tau$. Reflect to obtain the upper endpoint. Therefore both support points may be used in the constraints $0\le r_i+\varepsilon_i u_i T\le1$.

By Cauchy–Schwarz on $T$ and $T^2-1$ we have $\mathbb E[T^4\mid S]\ge1+(\mathbb E[T^3\mid S])^2$, with equality for $T_0$. Thus

$$
\mathbb E[W^4\mid S]\ge V_*^2 H,\qquad
H=\min_z\mathbb E(T_0+z)^4=(\tau^{2/3}+\tau^{-2/3}-1)^3 .
\tag{5}
$$

For this evaluation use $\min_{x+y=d}(a x^4+b y^4)=d^4/(a^{-1/3}+b^{-1/3})^3$ for $a,b>0$. We reserve $H(S)$ for entropy and $H$ alone for the factor in (5).

Set $K=\max(3,1/\lambda-3)$ and $\gamma=\lambda K/3=\max(\lambda,1/3-\lambda)$. Every unit linear combination of $\mathbf U$ has fourth moment at most $K$. Indeed for a unit linear combination of standardized independent bits the fourth moment is $3+(1/\lambda-6)\sum_\ell c_\ell^4$, where $c_\ell$ are the coefficients. For $i\ne j$,

$$
\mathbb E M_i M_j\le\tfrac14\mathbb E(M_i+M_j)^2
\le\tfrac14\mathbb E(U_i^2+U_j^2)^2\le(K+1)/2.
\tag{6}
$$

## 3. Pair estimates and summation for two to four groups

By complementation take $0<p\le1/2$. Choose $a,b,d$ from this table. At a shared endpoint either row may be used.

| Parameter interval | $a$ | $b$ | $d$ |
|---|---|---|---|
| $[0,0.35]$ | 0.257 | 0 | 0.050 |
| $[0.35,0.40]$ | 0.283 | 0.016 | 0.016 |
| $[0.40,0.44]$ | 0.300 | 0.019 | 0.0105 |
| $[0.44,0.47]$ | 0.306 | 0.022 | 0.006 |
| $[0.47,0.50]$ | 0.309 | 0.024 | 0.004 |

The scalar estimates below concern nonconstant counts. Define $g_{ij}=[-(r_i-p)(r_j-p)]_+$. The claims, proved in Sections 4–6, are

$$
\frac{K\lambda^2}3 C(r_i,r_j,\delta_*)\le
\begin{cases}
a H\delta_*^2,&i=j,\\
a H\delta_*^2+d B_i B_j+b(|\delta_*|+g_{ij})^2,
  &i\ne j,\ \delta_*<0,\\
(3/8)H\delta_*^2+(11/100)B_i B_j,
  &i\ne j,\ \delta_*>0 .
\end{cases}
\tag{7}
$$

After multiplying by $3n_i n_j/(K\lambda^2)$, a term $a H\delta_*^2$ is at most $(3a/K)\omega_i^2\omega_j^2\mathbb E[W^4\mid S]$ by (5), and hence contributes at most $3a\omega_i^2\omega_j^2$ in expectation. The term $d B_i B_j$ contributes at most $2d$ by (6). The corresponding estimates apply with the coefficients from the positive case.

For the remaining term on a negative pair, $\sqrt{B_i B_j}\ge|\delta_*|+|(r_i-p)(r_j-p)|$ by Cauchy–Schwarz. Hence

$$
\begin{aligned}
\lambda\mathbb E[(U_i-U_j)^2\mid S]
&=n_i B_i+n_j B_j+2\sqrt{n_i n_j}(|\delta_*|-(r_i-p)(r_j-p))\\
&\ge4\sqrt{n_i n_j}(|\delta_*|+g_{ij}).
\end{aligned}
$$

By conditional Jensen and $\mathbb E(U_i-U_j)^4\le4K$, this term contributes at most $3b/4$. In particular the expected cost beyond the shared fourth moment is at most $0.10$ per negative ordered pair and $0.22$ per positive one.

Both signs occur since all weights are positive. For $k=2$ the total cost is at most $3a+4d+3b/2\le0.979$. For $k=3,4$ put

$$
P_*=\sum_{i\ne j:\,\varepsilon_i=\varepsilon_j}\omega_i^2\omega_j^2.
$$

Each sign class has size at most $k-1$, so $P_*\le1-1/(k-1)$ by applying Cauchy–Schwarz within each class. The first terms of (7) therefore cost at most $3[(3/8)P_*+0.309(1-P_*)]$. For $k=3$ the two equal-sign and four opposite-sign pairs give total cost at most $1.026+2\cdot0.22+4\cdot0.10=1.866$. For $k=4$ at most six of the twelve ordered pairs have equal signs. The bound is $1.059+6\cdot0.22+6\cdot0.10=2.979$. With (4), these estimates prove (1) through four groups.

## 4. Fourth moment bounds and the diagonal estimate

Write $v=\tau^{2/3}+\tau^{-2/3}\ge2$. As a function of $\tau^2+\tau^{-2}=v^3-3v$, $H=(v-1)^3$ is convex since its derivative is $(v-1)/(v+1)$. For any coefficient $a>0$ and tangent point $v_0\ge2$ we may therefore use

$$
aH\ge c(\tau^2+\tau^{-2})+e,\qquad
c=a\frac{v_0-1}{v_0+1},\qquad e=a(v_0-1)^3-c(v_0^3-3v_0).
\tag{8}
$$

The verifier uses $v_0=2,3,4,6,10,20$, also $5/2$ in the negative case. At $v_0=2$ we have $c=e=a/3$.

Write $F(t)=\int_0^1(1-v)/(1+tv)\,dv$ for $t\ge-1$, with continuous limits. Then $D(y+h,y)=h^2 F(h/y)/y$. For $t\ge0$ we have
$$
F(t)\ge f(t)=\frac{15+7t}{30+24t+3t^2}.
$$
Indeed the derivative of $\log(1+t)-(t+t^2 f(t))/(1+t)$ equals $t^5/[(1+t)^2(t^2+8t+10)^2]$. The difference starts at zero. Both $f(t)$ and $t f(t)$ are monotone, decreasing and increasing respectively. For $0\le z\le1$ we also use $F(-z)\le(1+z)/2$ by the series with nonnegative coefficients.

By simultaneously complementing the two conditional bits and exchanging $p,q$ if needed, take the common mean $r\ge1/2$. For a fixed $r$ the cost at this mean is largest for the smaller of $p,q$ assigned to $p$, since $D(y+h,y)$ decreases with $y$ for fixed positive $h$. Thus it suffices to check $p\le1/2$ in the original row. Put

$$
t=(1-r)/r,\qquad z=u_i^2/[r(1-r)],\qquad m=\max(t,z).
$$

Take $T$ with sign such that $r+u_i T$ is the count fraction. This replaces $\tau$ by its reciprocal if needed and preserves $H$. Since $u_i/\tau\le1-r$ we have $\tau^2\ge z/t$. Thus $t aH\ge(a/3)(t+m+t^2/m)$ by (8). Dividing (7) on the diagonal by $u_i^4$ and multiplying by $t$, the bounds on $F$ reduce the claim to

$$
\gamma(1+t)^2
\left[pq(1+z)-q^2 t f(zt)-p^2 f(z/t)/t\right]
\le\frac a3 (t+m+t^2/m).
\tag{9}
$$

When $t,z\le1/256$, use $f(v)\ge1/(2+2v/3)$ for $v\ge0$ by direct multiplication. The bracket is at most $(1+z)^2(t+z/3)/2$ by maximizing $p(1+z)-p^2/[2(t+z/3)]$. Now $\gamma\le1/3$, $2(t+z/3)\le t+m+t^2/m$ and $(257/256)^4<4a$ suffice.

## 5. Positive cross covariance

Take $r=r_i\le s=r_j$ and write

$$
w=1-s,\quad x=r/p,\quad y=w/q,\quad h=xy,\quad
M=|(1-x)(1-y)|,\quad L=y|1-x|,\quad N=x|1-y|.
$$

Choose the sign of $T$ so that both fractions increase. The support gives $u_i\le r/\tau$ and $u_j\le w\tau$. Scale (7) by $h/\delta_*^2$ and take $a=3/8$, $b=11/100$ in this section. By (8) and the arithmetic-geometric mean inequality the right side is at least

$$
P_{c,e}=(e+b)h+b M^2/h+
2\sqrt{(c x^2+b(1-x)^2)(c y^2+b(1-y)^2)}.
\tag{10}
$$

Indeed the product of second moments after scaling is bounded below by $h+M^2/h+(\tau^2 L^2+\tau^{-2} N^2)/h$.

By (3) we may bound $C(\delta_*)/\delta_*^2$ at $\delta_*=A=rw$. For $T_*=rw/((1-r)(1-w))\le1$,

$$
\frac{C(r,s,A)}A=1+g(T_*)-\frac qp j(w)-\frac pq j(r),
$$

where $j(t)=-\log(1-t)/t-1\ge t/(2-4t/3)$ by Jensen in $t\int_0^1 v/(1-tv)\,dv$, and $g(t)=1+(1-t)\log(1-t)/t\le(t+t^2)/2$ by the logarithm series. As $A=\lambda h$ it suffices to check

$$
\gamma\left[1+\frac{T_*+T_*^2}{2}
-\frac{q^2 y}{p(2-4w/3)}-\frac{p^2 x}{q(2-4r/3)}\right]
\le\max_{c,e} P_{c,e}.
\tag{11}
$$

Here $y\le2$. For $x\ge4$ the left side is at most $2/3$ and (10) with $c=e=1/8$ is at least $2c x\sqrt{b/(c+b)}>2/3$. This leaves a bounded interval check.

## 6. Negative cross covariance

By (3) assume $r\le q\le s$. Keep $w,x,y,h,M,L,N$ from Section 5, so $y\le p/q\le1$. Put $\Delta=-\delta_*$ and $u=rw/\Delta>0$. Orient $T$ so that the first fraction increases and the second decreases. Now $u_i\le r/\tau$ and $u_j\le w/\tau$. Scale (7) again by $h/\delta_*^2$. In the scaled product of second moments the term from the product of squared mean shifts is exactly $M^2 u^2/h$. By (8), $H\ge1$ and the arithmetic-geometric mean inequality, the right side is bounded below by

$$
\begin{aligned}
R_*+d M^2u^2/h+2b M_+u+b M_+^2u^2/h,\quad
&M_+=[(1-x)(1-y)]_+,\\
R_*=\max\bigg((a+b+d)h,\;
&\max_{c,e}\left[(e+b+d)h+
2\sqrt{c(ch^2+d(L^2+N^2))}\right]\bigg).
\end{aligned}
\tag{12}
$$

In fact the two single mean-shift terms in $h B_i B_j/\delta_*^2$ are at least $\tau^2(L^2+N^2)/h$, and $g_{ij}/\Delta=M_+ u/h$.

For the left side put

$$
\alpha=w/(1-w),\quad \beta=r/(1-r),\quad
A_0=q\alpha/p,\quad B_0=p\beta/q .
$$

Both $A_0,B_0$ are at most one. For $t=1/u$ we have

$$
\frac{rw}{\Delta^2}C=F(t)+\alpha\beta F(t\alpha\beta)
-A_0 F(-t\alpha)-B_0 F(-t\beta).
$$

By $F(t\alpha\beta)\le1/2$ and $F(-v)\ge1/2+v/6+v^2/12$ for $0\le v\le1$, this is at most

$$
D_*(u)-\phi-\psi/u-\zeta/u^2,
$$

where
$$
\begin{aligned}
D_*(u)&=F(1/u)=u[(1+u)\log(1+1/u)-1],\\
\phi&=(A_0+B_0-A_0 B_0)/2,\quad
\psi=(A_0\alpha+B_0\beta)/6,\quad
\zeta=(A_0\alpha^2+B_0\beta^2)/12 .
\end{aligned}
$$

The scaled left side of (7) is therefore bounded by $\gamma$ times this expression. It suffices to verify (12) against this upper bound for $0<x\le1$. Indeed for fixed $p,y,u$ and $x\ge1$ the upper bound decreases. Dropping the nonnegative term with $L^2$ in each square root shows that $R_*$ is at least $x$ times its value at one. At $x=1$ all the terms beyond $R_*$ in (12) vanish.

On $0<x,y\le1$ we have $M_+=M$. The function $D_*$ is concave, since it is the integral of $(1-v)u/(u+v)$. The other $u$-dependent terms in the upper bound are also concave. Take a tangent at $s_0>0$ to bound $D_*(u)-\psi/u-\zeta/u^2$ by $I+B u$, where

$$
\begin{aligned}
I&=s_0-s_0^2\log(1+1/s_0)-2\psi/s_0-3\zeta/s_0^2,\\
B&=(1+2s_0)\log(1+1/s_0)-2+\psi/s_0^2+2\zeta/s_0^3 .
\end{aligned}
$$

When $M>0$, completing the square in $u\ge0$ gives the sufficient test

$$
\gamma(I-\phi)+
\frac{(\gamma B-2b M)_+^2 h}{4(b+d)M^2}\le R_* .
\tag{13}
$$

The constant upper bound $D_*\le1/2$ also gives the sufficient test $\gamma(1/2-\phi)\le R_*$ for all $M$.

For $x,y\le2^{-20}$ we may drop the three subtracted terms in the upper bound and use the tangent to $D_*$ alone at $s_0=h$. Then $M\ge1/2$, $I\le h$, $B\le\log(2/h)$, $b+d\ge0.028$. The left side of (13) is at most

$$
h\left(\frac13+\frac{\log^2(2/h)}{9(b+d)}\right)<\frac{\sqrt h}{100}
\quad(h\le 2^{-40}),
$$

since $\sqrt h\log^2(2/h)$ increases there and $\log(2^{41})<29$. The entry of (12) with $c=e=a/3$ gives $R_*\ge2\sqrt{2cdMh}>\sqrt h/100$ by $L^2+N^2\ge2hM$ and $d\ge0.004$. This handles the small corner. The rational checks below complete the proof of (7).

## 7. A different estimate when there are many groups

The bound (7) charges a fixed amount to each pair through the product of second moments. For large $k$ we replace that product by a mixed term containing a factor of the shared standard deviation. Put

$$
a_0=\frac{13}{40},\qquad \beta_0=\frac14\sqrt{\frac{5K}{K+4}}.
$$

We claim for $i\ne j$ that

$$
\frac{K\lambda^2}3 C(r_i,r_j,\delta_*)
\le a_0 H\delta_*^2+
\beta_0\sqrt H\,|\delta_*|\sqrt{B_i B_j}.
\tag{14}
$$

On the diagonal the bound from Section 4 is stronger since $a<a_0$. Summing the first terms and taking expectations therefore costs at most $3a_0$. After multiplying by $3n_i n_j/(K\lambda^2)$, the mixed terms sum to at most

$$
\frac{3\beta_0}K\sqrt{\mathbb E[W^4\mid S]}
\sum_{i\ne j}|\omega_i\omega_j|\sqrt{M_i M_j}
\le \frac{3\beta_0}K\sqrt{\mathbb E[W^4\mid S]}\,
\frac{k-1}{k}\sum_i M_i.
$$

For the inequality first subtract the diagonal from $(\sum_i |\omega_i|\sqrt{M_i})^2$, bounding the removed part below by $1/k$ times that square, then use $\sum_i \omega_i^2=1$. Conditional Jensen gives

$$
\mathbb E\left(\sum_i M_i\right)^2\le
\mathbb E\left(\sum_i U_i^2\right)^2\le k(K+k-1).
$$

Cauchy–Schwarz thus bounds the total expected mixed contribution by

$$
\frac{3(k-1)}4\sqrt{\frac{5(K+k-1)}{k(K+4)}}\le\frac{3(k-1)}4
\quad (k\ge5).
$$

Indeed $k(K+4)-5(K+k-1)=(k-5)(K-1)$. In (4) this proves the large-$k$ assertion once we verify (14).

### Positive covariance

Recall from Section 5 the definitions

$$
M=|(1-x)(1-y)|,\qquad L=y|1-x|,\qquad N=x|1-y|.
$$

As before scale (14) by $h/\delta_*^2$. The same left side as in (11) suffices. The scaled right side is bounded below by

$$
a_0h+\beta_0\sqrt{\mathcal P},\qquad
\mathcal P=H(h^2+M^2+\tau^2 L^2+\tau^{-2}N^2).
\tag{15}
$$

This uses $H\ge1$ and the two bounds on $u_i,u_j$ from the positive case. For $x\ge4$, the lower estimate $\sqrt{\mathcal P}\ge3x/5$ proved next gives $\beta_0\sqrt{\mathcal P}>2/3$, as $\beta_0\ge\sqrt{15/7}/4$.

The first lower bound used on the remaining box is

$$
\mathcal P\ge\frac9{25}\max\{x^2,y^2,(1-x)^2,(1-y)^2\}.
\tag{16}
$$

Indeed both $H/(1+\tau^2)$ and $H/(1+\tau^{-2})$ are at least $9/25$. Substituting $v=\tau^{2/3}$ in the first gives $(v^2-v+1)^2/[v^3(1+v)]$. Its derivative has the sign of $v^2-v-1$ and its minimum equals $10\sqrt5-22>9/25$. Use Cauchy–Schwarz on a pair of terms in $\mathcal P$, for instance

$$
H(h^2+\tau^{-2} N^2)\ge \tfrac9{25}(h+N)^2\ge\tfrac9{25}x^2.
$$

Pairing $h$ with $L$, $M$ with $L$, and $M$ with $N$ gives the other three bounds.

For a second estimate set $D=L^2+N^2$, $T'=h^2+M^2$ and $z=\max(\tau^2,\tau^{-2})$. By (8) we have $H\ge(1+z+1/z)/3$. Also $H/z\ge27/64$ by $H\tau^2=(1-\tau^{2/3}+\tau^{4/3})^3$ and reflection. Bounding $H T'+(H/z)D$ below on the intervals $[1,3/2]$, $[3/2,2]$, $[2,3]$, $[3,\infty)$ gives

$$
\mathcal P\ge\min\left\{
T'+\frac{19}{27}D,\;
\frac{19}{18}T'+\frac7{12}D,\;
\frac76T'+\frac{13}{27}D,\;
\frac{13}9T'+\frac{27}{64}D
\right\}.
\tag{17}
$$

The verifier uses the larger of (16) and (17) to compare (15) with the left side of (11). It bounds $\beta_0^2$ below at the upper endpoint in $p$, since $K$ decreases on $0<p\le1/2$.

### Negative covariance

This part has a direct analytic proof. Use the orientation and variables of Section 6. By the support bounds $u_i\le r/\tau$ and $u_j\le w/\tau$, we have $u=rw/(u_i u_j)\ge\tau^2$. After the same scaling, the left side of (14) is at most $\gamma F(1/u)$ by Section 6. The right side is at least

$$
a_0 h+\beta_0\sqrt{H(h^2+\tau^2(L^2+N^2)+u^2M^2)}
\ge a_0 h+\frac{\sqrt{27}}8\beta_0\sqrt{L^2+N^2+uM^2},
$$

using $H\tau^2\ge27/64$. By Cauchy–Schwarz the square root on the right is at least $(L+N+M)/\sqrt{2+1/u}$. Since $h+L+N+M=(x+|1-x|)(y+|1-y|)\ge1$, the entire right side is at least

$$
\min\left(a_0,\ \frac{\sqrt{27}\,\beta_0}{8\sqrt{2+1/u}}\right).
$$

To finish, for $t\ge0$ we have

$$
F(t)\le \frac1{2\sqrt{1+2t/3}}\le \frac1{\sqrt{2(2+t)}}.
$$

For the first inequality set $s=\sqrt{1+2t/3}$ and differentiate $[t+t^2/(2s)]/(1+t)-\log(1+t)$ in $s$. The derivative is

$$
\frac{9(s-1)^4(s+1)(3s+1)}{4s^2(3s^2-1)^2}\ge0,
$$

and the difference starts at zero. Now $\gamma/2\le1/6<a_0$, and $\sqrt{27}\,\beta_0/8\ge \sqrt{27}\sqrt{15/7}/32>1/(3\sqrt2)\ge\gamma/\sqrt2$. This proves (14).

## 8. Rational verification

Run `python3 -ESB check_all_lines.py`. Only standard-library rational arithmetic is used. The verifier repeatedly bisects every side of each unresolved box. All comparisons involving a square root are made by squaring when the other side is nonnegative. The script verifies the two-group budget in every row. It subdivides the first parameter interval at $0.10,0.15$, and the last at $0.485$.

For (9) it covers $(t,z)\in[0,1]^2$. The right side increases in each variable. On a box $[t_0,t_1]\times[z_0,z_1]$, it bounds the bracket by

$$
pq(1+z_1)-q^2 t_0 f(z_1 t_0)-p^2 f(z_1/t_1)/t_1 .
$$

This follows from the monotonicity of $f(v)$ and $v f(v)$. The upper bound is a concave quadratic in $p$ whose maximum on the row interval is attained at the vertex clipped to the interval.

For the negative case it uses $(x,y)\in[0,1]^2$, omitting boxes where $y>p/q$ throughout. If $[p_0,p_1]$ is the parameter interval, lower bounds on $\alpha,A_0$ use the smallest $y$ and $p=p_1$, while those on $\beta,B_0$ use the smallest $x$ and $p=p_0$. These give lower bounds on $\phi,\psi,\zeta$. An upper bound for $\gamma$ is $\max(p_1(1-p_1),1/3-p_0(1-p_0))$. Use it on the entire bracket $D_*(u)-\phi-\psi/u-\zeta/u^2$ before taking a tangent, since only a nonnegative bracket needs verification. The same convention applies to the brackets in (9) and (11). The verifier takes the lower bounds on $M$ and the upper bound on $h$ in the quadratic correction in (13). It selects candidate tangents by bisection among $s_0=2^j l/4$ for $-25\le j\le7$ and $l=4,5,6,7$. Any candidate proves the inequality if its upper bound passes the final rational comparison. Optimality of the selection is unnecessary.

To enclose a logarithm, reduce the argument by powers of two to $v\in[1,2]$ and set $z=(v-1)/(v+1)$. The first 16 terms of the series for $2\operatorname{arctanh} z$ give a lower bound and adding $2z^{33}/(33(1-z^2))$ gives an upper bound. The same rule is used for $\log 2$.

The two positive covariance bounds use $(p,x,y)\in[0,1/2]\times[0,4]\times[0,2]$. The verifier omits boxes violating $r+w\le1$ throughout and caps the upper bound for $T_*$ at one. In (10), (12), (16) and (17) it uses lower bounds on each nonnegative square, accounting for the sign of the coefficient multiplying $h$ outside the square root. Across the eight parameter intervals the diagonal and negative checks use 3,062 and 4,154 terminal boxes, respectively. The two positive checks use 17,767 and 15,982. The script prints the per-interval counts and maximum depth in each check.
