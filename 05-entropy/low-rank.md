# A curvature bound for positive Bernoulli sums with few independent count relations

Let $I_i\sim\operatorname{Bin}(n_i,p)$ be independent, $n_i\ge1$, and let $S=\sum_{i=1}^k w_i I_i$ with $w_i>0$. Use natural logarithms and write $q=1-p$, $\lambda=pq$, $J=-\lambda H(S)''$. Let

$$
r=\dim_{\mathbb R}\operatorname{span}\{v\in\mathbb Z^k\mid w\cdot v=0,\ |v_i|\le n_i\}.
$$

Thus $r$ counts independent differences of feasible count vectors within fibres of $S$. Its value can be smaller than the rational relation rank $k-\dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{w_i\}$.

**Theorem.** For every $0<p<1$ and every choice of multiplicities,

$$
J\ \ge\ k-r-\left[1+\log\left(1+\frac{2r}{5}\right)\right]
\begin{cases}
0,& r=0,\\
\displaystyle\frac{64\,2^{r/2}}{(e\log 2)^2},&1\le r\le5,\\
4r^2,&r\ge6 .
\end{cases}
\tag{1}
$$

In particular, whenever $r^2\log(2+r)=o(k)$ the entropy is strictly concave for all sufficiently large $k$, with no lower bound on any multiplicity. This includes distinct weights appearing only once. For example $r=2$ and $k\ge60$ suffice. The separate one-dimensional analysis gives a better bound for $r=1$.

The main estimate is an exponential moment for two conditionally independent copies. The proof combines midpoint summation in the parity classes of the relation space with a one-variable binomial inequality. A second argument controls even very unbalanced conditional bit marginals by a random variable of mean at most $r$. No interval calculation or finite enumeration is used.

## 1. Conditional copies and an exponential moment

Let $I,\tilde I$ be independent copies conditional on the same $S$. Put

$$
d_i=I_i-\tilde I_i,\quad K_i=I_i+\tilde I_i,\quad L_i=2n_i-K_i,
\quad R=\sum_i d_i^2\left(\frac1{K_i}+\frac1{L_i}\right),
$$

with zero-numerator terms defined as zero. We claim

$$
\mathbb E\,2^{R/4}\le 2^r.
\tag{2}
$$

Let $P(x)$ be the product binomial mass and $\pi_s(x)=\Pr(I=x\mid S=s)$. For fixed $K=x+y$, the shared $s=w\cdot K/2$ is determined. The joint probability of $x,y$ in that fibre equals

$$
\sqrt{P(x)P(y)}\sqrt{\pi_s(x)\pi_s(y)}.
$$

Summed over $x+y=K$ in the fibre the second factor alone gives at most one by Cauchy–Schwarz. For a single group of size $n$, with mass function $P_j=\binom nj p^j q^{n-j}$, define

$$
A_n(B)=\max_{\substack{x+y=B\\0\le x,y\le n}}
\sqrt{P_xP_y}\,2^{\frac{(x-y)^2}4(\frac1B+\frac1{2n-B})}.
$$

The variables $x,y$ here are integers. In Section 2 we prove

$$
\sum_{\substack{0\le B\le2n\\ B\equiv b\ (2)}}A_n(B)\le1
\qquad (b=0,1).
\tag{3}
$$

For each $K$ the contribution to (2) is therefore at most $\prod_i A_{n_i}(K_i)$. The parity of $K$ equals that of $d=x-y$. These parities occupy a subspace of $\mathbb F_2^k$ of dimension at most $r$. Indeed the matrix of all feasible differences has real rank $r$ and reduction modulo two cannot increase its rank, by the minor criterion. Summing over each parity vector separately and dropping the remaining restrictions on $K$ proves (2).

## 2. The binomial midpoint bound

Put $c=(\log 2)/4$. For fixed $B$ and $h=|x-y|$, the expression maximized in $A_n(B)$ is a constant times a product of two terms, indexed by $D=B,2n-B$, of the form

$$
\left[((D-h)/2)!\,((D+h)/2)!\right]^{-1/2}e^{c h^2/D}.
$$

For $h\ge2$, compare with $h=\epsilon$ where $\epsilon$ is the parity of $h$. The logarithm of the ratio of the factorial parts is bounded above by $-(h^2-\epsilon^2)/(4(D+1))$, by summing

$$
\frac12\log\frac{D+2-j}{D+j}\le-\frac{j-1}{D+1}
$$

for $j=\epsilon+2,\epsilon+4,\ldots,h$. Since $D\ge h$, this absorbs the exponential whenever $D\ge3$, as $\log 2<3/4$. If $D=2$ and $h=2$ the two effects cancel exactly. Thus the maximum occurs at $h=\epsilon$. The even sum in (3) is consequently $\sum_j P_j=1$. The odd sum is

$$
\sum_{i=0}^{n-1}\sqrt{P_iP_{i+1}}
 \exp\left[c\left(\frac1{2i+1}+\frac1{2n-2i-1}\right)\right].
\tag{4}
$$

For $n=1$ this equals $\sqrt{2pq}\le1$. Take $n\ge2$ and let

$$
M(m)=\frac{\Gamma(n+1)p^m q^{n-m}}
 {\Gamma(m+1)\Gamma(n-m+1)},\qquad
a_i=\frac{\Gamma(i+3/2)^2 e^{c/(i+1/2)}}{i!(i+1)!}-1.
$$

A summand in (4) is $M(i+1/2)\sqrt{(1+a_i)(1+a_{n-i-1})}$. Differentiating in $p$ and telescoping, then evaluating at $p=0$ by the beta integral, gives

$$
\sum_{i=0}^{n-1}M(i+1/2)=1-b(p)-b(q),
\quad b(p)=\frac{\Gamma(n+1)}{\sqrt\pi\,\Gamma(n+1/2)}
\int_0^q t^{n-1/2}(1-t)^{-1/2}\,dt.
$$

By the arithmetic-geometric mean inequality and reflection, it suffices to prove $\sum_i M(i+1/2)a_i\le2b(p)$. Put $N=n+1/2$ and $x=Np/q$. Substitution $t=qv$ and Jensen's inequality for $(1-qv)^{-1/2}$ under density $Nv^{N-1}$ yield

$$
\frac{2b(p)}{M(1/2)}
\ge\frac{1}{\sqrt{x(x+N/(N+1))}}\ge\frac1{x+1/2}.
$$

Here $a_0=\pi\sqrt2/4-1<0.111$ and $a_1=9\pi\,2^{1/6}/32-1<-0.008$, using $\pi<355/113$, $\sqrt2<1.4143$, $2^{1/6}<1.1225$. For $i\ge2$, with $m=i+1/2$,

$$
\log\frac{1+a_{i+1}}{1+a_i}
=\log\left(1+\frac1{4(m+1/2)(m+3/2)}\right)-\frac c{m(m+1)}
\ge\frac1{4(m+1)^2}-\frac c{m(m+1)}\ge0,
$$

since $\log 2<7/10$ and $m\ge5/2$. By Stirling's formula $a_i\to0$, so the entire tail is nonpositive. Finally $M(3/2)/M(1/2)=2(1-1/N)x/3\ge2x/5$. Thus

$$
(x+1/2)\sum_i\frac{M(i+1/2)}{M(1/2)}a_i
\le(x+1/2)(0.111-0.0032x)<1.
$$

This proves (3).

## 3. From bit-pair costs to the copy discrepancy

We use the bit-pair identity in Section 1 of [the one-relation note](single-relation.md). For conditional means $u,v$ of a specified pair of distinct bits and conditional covariance $\delta$, put $A=u(1-v)$, $B=(1-u)v$, $U=uv$, $V=(1-u)(1-v)$ and

$$
C=D(A-\delta,A)+D(B-\delta,B)
-\frac qpD(U+\delta,U)-\frac pqD(V+\delta,V),
\qquad D(x,y)=x\log(x/y)-x+y .
$$

Use $D(0,y)=y$ and $D(0,0)=0$. With $u_i=\mathbb E[I_i\mid S]/n_i$, that identity gives

$$
J=\mathbb E\sum_i \frac{n_i(u_i-p)^2}{\lambda}
-\mathbb E\sum_{i,j} n_i(n_j-\mathbf1_{i=j}) C_{ij},
\tag{5}
$$

where absent pairs are omitted. The first term is at least $k-r$. The standardized counts have identity covariance, and their projection perpendicular to the standardized feasible differences is observable.

For the rest of this section all expectations are conditional on $S$. Set

$$
W_{ij}=\frac{d_i^2d_j^2}{K_i L_j},\quad
Z=\max_{i:\,\mathbb E|d_i|>0}\frac{|d_i|}{\mathbb E|d_i|},\qquad
L(z)=1+\log(1+2z/5)
$$

and let $Z=0$ for an empty maximum. Two useful facts are

$$
\sum_{i,j}W_{ij}\le R^2/4,\qquad \mathbb E Z\le r.
\tag{6}
$$

The first follows by the arithmetic-geometric mean inequality. For the second, the signed functions $g_i=d_i/\mathbb E|d_i|$ have linear span of dimension at most $r$, since the difference vectors lie in a fixed $r$-dimensional space. Select a basis among these functions of maximum absolute determinant in fixed coordinates on their span. By replacing one column at a time, each $g_i$ has coefficients of magnitude at most one in this basis. Thus $Z$ is bounded by the sum of the absolute values of the basis functions, each of which has mean one.

We prove, for each ordered pair,

$$
n_i(n_j-\mathbf1_{i=j})C_{ij}
\le \tfrac12 \mathbb E[(W_{ij}+W_{ji})L(Z)].
\tag{7}
$$

Put $\delta_*=\operatorname{Cov}(I_i,I_j\mid S)/(n_i n_j)$. For $i\ne j$ this is the actual bit covariance. For $i=j$ the actual covariance for distinct bits is $\delta=(n_i\delta_*-u_i(1-u_i))/(n_i-1)\le\delta_*\le u_i(1-u_i)$. A nonpositive diagonal covariance gives $C\le0$, by $C(0)=C'(0)=0$, $C''(0)=-(q-u_i)^2/(\lambda u_i^2(1-u_i)^2)\le0$ and $C'''(\delta)>0$ in the interior. If it is positive, discard the two subtracted divergences and increase $\delta$ to $\delta_*$ in the remaining terms. A deterministic marginal gives zero cost.

Write $f=|d_i d_j|$, $g=K_i L_j$, $t=\mathbb E f$. Then
$$
2n_i n_j|\delta_*|\le t,\qquad
\mathbb E g=4n_i n_j(A-\delta_*/2).
$$

For $-1\le z<\infty$ set

$$
G(z)=(1+z/2)\frac{(1+z)\log(1+z)-z}{z^2},
$$

with the continuous limits. The resulting estimate is

$$
n_i n_j D(A-\delta_*,A)
\le\frac{t^2}{\mathbb E g}G(-\delta_*/A).
\tag{8}
$$

If $\delta_*\ge0$ we have $G(-\delta_*/A)\le1/2$ by $\log x\le2(x-1)/(x+1)$ for $0<x\le1$. Apply Cauchy–Schwarz to get $t^2/\mathbb E g\le\mathbb E W_{ij}$, and do the same with $B$. This gives (7) since $L\ge1$.

Suppose $\delta_*=-\Delta<0$ and $A\le B$, the reverse case following by exchange. We may keep only the first divergence in $C$. Indeed $D(B+\Delta,B)\le\Delta^2/(2B)$ and the two subtracted divergences with their coefficients sum to at least $\Delta^2/\sqrt{UV}=\Delta^2/\sqrt{AB}$ by $D(x-\Delta,x)\ge\Delta^2/(2x)$ and the arithmetic-geometric mean inequality.

For $z\ge0$ we use

$$
2G(z)\le 1+\log(1+z/5).
\tag{9}
$$

For $z>0$ the derivative of the right side minus the left side has the sign of

$$
\log(1+z)-\frac{z(9z+20)}{(z+5)(3z+4)}.
$$

This last difference starts from zero and has derivative $z^2(9z^2+3z+10)/[(z+1)(z+5)^2(3z+4)^2]\ge0$. Both sides of (9) equal one at zero.

Let $\alpha=\mathbb E|d_i|$, $\beta=\mathbb E|d_j|$. Since $\alpha\le2n_i u_i$ and $\beta\le2n_j(1-u_j)$, we have $\Delta/A\le2t/(\alpha\beta)$. Under the conditional law tilted by $f/t$ we have $Z>0$ and

$$
\mathbb E_f[1/Z]\le\alpha\beta/t,
$$

because $f/Z\le\alpha |d_j|$. The function $x\mapsto\sqrt{L(1/x)}$ is decreasing and convex on $x>0$. Indeed, writing $b=2/5$, $h=1+\log(1+b/x)$ gives $2h h''-(h')^2=b[2h(2x+b)-b]/(x^2(x+b)^2)>0$. Jensen and (9) yield

$$
\sqrt{2G(\Delta/A)}
\le\sqrt{L(t/(\alpha\beta))}
\le\mathbb E_f\sqrt{L(Z)}.
$$

Using (8) and Cauchy–Schwarz, we conclude

$$
n_i n_j C_{ij}
\le\frac{(\mathbb E[f\sqrt{L(Z)}])^2}{2\,\mathbb E g}
\le\tfrac12 \mathbb E[W_{ij}L(Z)].
$$

This proves (7). Summing and taking unconditional expectations in (5) now gives

$$
J\ge k-r-\tfrac14\mathbb E[R^2 L(Z)].
\tag{10}
$$

## 4. Completion

The function $L(z)^2$ is concave on $z\ge0$, since its second derivative is $-2\log(1+2z/5)/(z+5/2)^2$. Consequently (6), conditional Jensen and Cauchy–Schwarz give

$$
\mathbb E[R^2 L(Z)]\le(\mathbb E R^4)^{1/2} L(r).
$$

If $r=0$ then $R=0$. For $r\ge1$ we may always use (2) with $x^4\le (4/(ce))^4 e^{cx}$ for $x\ge0$ and $c=(\log2)/4$. For $r\ge6$ we have the sharper estimate $\mathbb E R^4\le(4r)^4$. In fact set $b=r\log2\ge4$. For all $x\ge0$,

$$
x^4\le b^4+4b^3(e^{x-b}-1).
$$

To see this, $x^3 e^{-x}$ first increases and then decreases, so the difference of the right and left sides takes its minimum at $0$ or $b$. At zero the value is nonnegative because $b\ge4$, and at $b$ it vanishes. Substitute $x=cR$ and apply (2). These bounds in (10) prove (1).
