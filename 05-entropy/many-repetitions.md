# Entropy concavity with many copies of each weight

**Analytic research draft.** [Combined paper](multiplicities.pdf) · [LaTeX](multiplicities.tex)

Let $a_1,\ldots,a_k$ be arbitrary distinct positive reals, let $I_i\sim\mathrm{Bin}(n_i,p)$ be independent, and let $H(p)$ be the entropy in nats of $S=\sum_i a_i I_i$. Write $d=\dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{a_i\}$.

**Theorem.** If each $n_i\ge2304$, then throughout $0<p<1$,

$$
-p(1-p)H''(p)\ \ge\ d-104 k\sum_{i=1}^k\frac1{n_i}.
\tag{1}
$$

In particular, if $k\ge3$ and every multiplicity is at least $(16k)^2$, then $-p(1-p)H''(p)\ge19/32$. Under this last hypothesis the entropy is strictly concave on $[0,1]$ by continuity. There is no separation or size restriction on the weights. For example every fixed positive weighted Bernoulli sum has strictly concave entropy after sufficiently many independent copies are added together, with a threshold uniform over all choices of the weights.

The proof uses the posterior identity in [Section 1 of the two-weight argument](two-weights.md), which holds for any number of weights. Everything beyond that identity in this note is analytic. In particular the two-weight interval certificate is not an input.

[Roland and Codex](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) prove strict concavity for a binomial plus one weighted bit in a range of large weights, and for a single unordered pair of colliding count vectors. The [fixed-alphabet result](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/dense-lattice-repetitions-agent36.md) gives eventual strict concavity when weights generating the lattice occur in proportions bounded below. Here the two-group bound has no restrictions on proportions or total length, and the sufficient multiplicity threshold for many groups depends only on their number. For related estimates near the endpoints see the [posterior type bounds](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-types-endpoint-agent22.md).

## 1. Grouping the posterior identity

By complementation take $0<p\le1/2$. Set $q=1-p$ and $\lambda=pq$. Within group $i$ define

$$
\begin{aligned}
U_i&=(I_i-n_i p)/\sqrt{n_i\lambda},&
r_i&=\mathbb E[I_i\mid S]/n_i,\\
T_i&=\mathbb E[U_i\mid S]^2,&
X_i&=\operatorname{Var}(U_i\mid S),\\
u_i&=r_i(1-r_i)/\lambda,&
Z_i&=X_i/u_i.
\end{aligned}
$$

Set $Z_i=0$ if $r_i\in\{0,1\}$. Always $Z_i\le n_i$, since $I_i/n_i\in[0,1]$.

For each ordered pair of groups $i,j$, let $\delta_{ij}$ be the conditional covariance of a specified bit of group $i$ and a specified **distinct** bit of group $j$, given $S$. The within-group and across-group bounds are

$$
\delta_{ii}=\frac{\lambda(X_i-u_i)}{n_i-1},\qquad
|\delta_{ij}|\le \lambda\sqrt{\frac{X_i X_j}{n_i n_j}}\quad (i\ne j).
\tag{2}
$$

These follow from conditional exchangeability and Cauchy–Schwarz. Put $N_{ij}=n_i(n_j-\mathbf 1_{i=j})$ and let $C$ be the conditional pair cost in the [posterior identity](two-weights.md). Use $C_+=\max(C,0)$. In this notation the identity reads

$$
-\lambda H''(p)=\sum_i\mathbb E T_i-
\sum_{i,j}\mathbb E\left[N_{ij} C(r_i,r_j,\delta_{ij})\right].
\tag{3}
$$

There is a stronger estimate when there are few independent relations. Write $\mathcal L$ for the real span of

$$
\left\{(v_i/\sqrt{n_i})_{i=1}^k:\quad v_i\in\mathbb Z,\quad
|v_i|\le n_i,\quad \sum_i v_i a_i=0\right\}.
$$

Let $r=\dim\mathcal L$, let $P$ be orthogonal projection onto $\mathcal L$, and put $\tau_i=\|P e_i\|^2$ for the coordinate unit vectors $e_i$. Thus $\sum_i\tau_i=r$. We have $r\le k-d$ since the rational relation space has dimension $k-d$ and real extension and diagonal scaling preserve its dimension.

The projection of $\mathbf U=(U_i)$ onto $\mathcal L^\perp$ is determined by $S$, since differences within each fibre belong to $\mathcal L$. Its expected squared norm is $k-r$ since $\mathbf U$ has identity covariance. Consequently $\sum_i\mathbb E T_i\ge k-r\ge d$.

We will prove

$$
\begin{aligned}
\mathbb E\left[N_{ij}\,C(r_i,r_j,\delta_{ij})_+\right]
&\le34\tau_i\tau_j\left(\frac1{n_i}+\frac1{n_j}\right)\\
&\quad +61\left(e^{-n_i/256}+e^{-n_j/256}\right).
\end{aligned}
\tag{4}
$$

Summing (4) in (3) gives the stronger version

$$
-\lambda H''\ge k-r-68r\sum_i\frac{\tau_i}{n_i}
-122k\sum_i e^{-n_i/256}.
\tag{5}
$$

For $n\ge2304$, $61 n e^{-n/256}\le61\cdot2304e^{-9}<18$. Hence (5) implies (1). If $r=1$, for example, (5) already gives strict concavity for arbitrary $k\ge2$ with every $n_i\ge2304+256\log k$. The two error terms are then bounded above by $68/2304$ and $122 k e^{-9}$.

## 2. Three bounds on a conditional pair

We give the details so that the use of signs and normalizations can be checked independently. Fix means $r,s$ in $(0,1)$ and write

$$
A=r(1-s),\quad B=(1-r)s,\quad U=rs,\quad V=(1-r)(1-s).
$$

For a feasible covariance $\delta$ the cost is

$$
C=D(A-\delta,A)+D(B-\delta,B)
-\frac qpD(U+\delta,U)-\frac pqD(V+\delta,V),
$$

where $D(x,y)=x\log(x/y)-x+y$. With a deterministic marginal the cost is zero, so all the bounds below apply by the stated convention.

**A bound for exceptional events.** By $\log t\le t-1$,
$D(y+h,y)\le h^2/y$. Dropping the negative terms gives

$$
C_+\le\frac{\delta^2}{r(1-r)s(1-s)}
$$

since $A+B\le1$. For a within-group pair with $\delta\le0$ we have $C\le0$ by (2) of the [posterior argument](two-weights.md). Thus (2) here yields in both cases

$$
N_{ij} C_+\le\frac{2304}{2303}Z_i Z_j.
\tag{6}
$$

**A zero criterion.** If both means are at most $b\le q$ and

$$
\frac qp\left(\frac{\log(1/b)}{1-b}-1\right)\ge2,
\tag{7}
$$

then $C\le0$. For $\delta\le0$ use the second derivative at zero as above. For $\delta>0$ use monotonicity of $C/\delta^2$ to check just the largest feasible $\delta$. Assume $r\le s$ by symmetry. This endpoint is $\delta=A\le B$. The first two terms are bounded above by $A+A^2/B\le2A$. The subtracted term $(q/p)D(U+A,U)$ equals $(q/p)A[\log(1/s)/(1-s)-1]$. The bracket decreases with $s$, proving the claim.

We use (7) for $p\le1/4$ with $b=5/16$, and also for $p\le1/8$ with $b=1/2$. The elementary logarithm bounds $\log(16/5)>55/48$ and $\log 2>2/3$ follow from the first three terms of $2\operatorname{arctanh}((x-1)/(x+1))=\log x$.

**A cubic bound near the prior means.** Suppose $p\ge1/4$ and $|r-p|,|s-p|\le1/16$. Then

$$
C\le\frac{\delta^2[(r-p)^2+(s-p)^2]}{4\lambda r(1-r)s(1-s)}
+\frac{10}{3}\frac{(\delta_+)^3}{\lambda^3}.
\tag{8}
$$

For the quadratic term start with
$C''(0)=-(q-r)(q-s)/[\lambda r(1-r)s(1-s)]$ and use
$-(q-r)(q-s)\le(r-s)^2/4\le[(r-p)^2+(s-p)^2]/2$.
This suffices for $\delta\le0$. For $\delta>0$ use

$$
D(y-\delta,y)\le\frac{\delta^2}{2y}+\frac{\delta^3}{2y^2},\qquad
D(y+\delta,y)\ge\frac{\delta^2}{2y}-\frac{\delta^3}{6y^2}.
$$

The first inequality follows by expanding at zero and bounding every power of $\delta/y$ of degree at least three by $(\delta/y)^3$. The second follows by integrating $1/(1+t)\ge1-t$ twice from zero. Since $r,s\ge3p/4$ and $1-r,1-s\ge7q/8$, the cubic coefficient times $\lambda^3$ is bounded by

$$
\lambda^3\left(\frac1{2A^2}+\frac1{2B^2}+
\frac q{6pU^2}+\frac p{6qV^2}\right)
\le \frac{256}{441}+\frac83+\frac1{24(7/8)^4}<\frac{10}{3}.
$$

This proves (8).

## 3. Moment and tail estimates

Let $n=n_i$, $U=U_i$ and $t=n\lambda$. Elementary expansion gives

$$
\mathbb E U^6\le15+\frac{25}t+\frac1{t^2},
\qquad
\mathbb E U^8\le105+\frac{490}t+\frac{119}{t^2}+\frac1{t^3}.
\tag{9}
$$

Indeed the $j$th absolute moment of a centered bit is at most $\lambda$ for $j\ge2$. In a power of the sum, independence removes all set partitions with a singleton block. Each partition with $b$ blocks contributes at most $t^{b-j/2}$ to the standardized moment of order $j$. Counting such partitions gives (9).

For $p\ge1/8$, $t\ge252$, so the sixth moment is below $16$ and the eighth below $108$. Since $X_i+T_i=\mathbb E[U_i^2\mid S]$, conditional Jensen also gives $\mathbb E T_i^3\le16$ and $\mathbb E X_i^4\le108$.

For the remaining third moment we use $\mathbb E X_i^3\le16\tau_i^3$. When $\tau_i=0$, $U_i$ is determined by $S$. Otherwise let $W_i=\langle \mathbf U,P e_i\rangle/\sqrt{\tau_i}$. We have $X_i=\tau_i\operatorname{Var}(W_i\mid S)$ since the orthogonal part is fixed conditionally. It suffices by Jensen to bound $\mathbb E W_i^6$ by $16$. This is the same count as in (9) with $t=\lambda\min_j n_j$. In fact $W_i$ is a sum of standardized bits with coefficients $b_\ell$ satisfying $\sum_\ell b_\ell^2=1$ and $\max_\ell b_\ell^2\le1/\min_j n_j$. A block of size $h\ge2$ contributes at most $\lambda^{1-h/2}\sum_\ell|b_\ell|^h\le t^{1-h/2}$. Allowing labels from different blocks to coincide only increases this absolute upper bound.

The posterior mean $n r_i$ satisfies the same moment generating function upper bounds as $I_i$, by conditional Jensen. We use the standard binomial Chernoff estimates

$$
\Pr(|r_i-p|>1/16)\le2e^{-n/128},\qquad
\Pr\left(r_i\notin[p/2,1-q/2]\right)\le2e^{-np/8}.
\tag{10}
$$

For completeness, the first follows by optimizing the exponential bound from $\mathbb E e^{t(I_i-np)}\le e^{nt^2/8}$, since the second derivative of the single-bit log moment generating function is at most $1/4$. For the lower tail at $np/2$, use $\mathbb E 2^{-I_i}=(1-p/2)^n\le e^{-np/2}$ and $\log2<3/4$. Apply the same estimate to $n-I_i$ for the upper tail. For $p<1/2$, optimization at $t=\log(q/p)$ gives

$$
\Pr(r_i>1/2)\le(4pq)^{n/2}.
\tag{11}
$$

On $[p/2,1-q/2]$ we have $u_i\ge1/2$. Outside it use $Z_i\le n$. It follows that

$$
(\mathbb E Z_i^4)^{1/2}\le
\begin{cases}
42,&p\ge1/8,\\
260/p^2,&p<1/8.
\end{cases}
\tag{12}
$$

For the first case the fourth moment is at most $16\cdot108+2n^4e^{-n/64}<42^2$ for $n\ge2304$. For the second case $np\le1$ implies $Z_i\le1/p$. Otherwise $t=n\lambda>1/2$ gives $\mathbb E U^8\le1569$, and

$$
p^4\mathbb E Z_i^4\le16\cdot1569+2(np)^4e^{-np/8}
\le16\cdot1569+2(32/\mathrm e)^4<260^2.
$$

## 4. Proof of the pair estimate

First let $p\ge1/8$ and call the event $|r_i-p|,|r_j-p|\le1/16$ good. On the complement, (6), (10), (12) and Cauchy–Schwarz give

$$
\mathbb E[\mathbf1_{\mathrm{bad}} N_{ij} C_+]
\le 43\sqrt{2}\left(e^{-n_i/256}+e^{-n_j/256}\right)
\le61\left(e^{-n_i/256}+e^{-n_j/256}\right).
\tag{13}
$$

Here $43\sqrt2<61$.

On the good event with $p\le1/4$, both means are at most $5/16$ and (7) makes the cost nonpositive. For $p\ge1/4$, we have $u_i,u_j\ge3/4$ on the good event. Indeed, if $r_i\le p$ use $r_i\ge3p/4$ and $1-r_i\ge q$. Otherwise use $r_i\ge p$ and $1-r_i\ge7q/8$. In (8) for $i\ne j$ use (2) and $Z_i\le4X_i/3$. This gives

$$
N_{ij} C_+
\le\frac49 X_i X_j\left(\frac{T_i}{n_i}+\frac{T_j}{n_j}\right)
+\frac{10 (X_i X_j)^{3/2}}{3\sqrt{n_i n_j}}.
$$

Taking expectations with the good-event indicator and using Hölder with the third moments above gives at most
$(64/9+80/3)\tau_i\tau_j(1/n_i+1/n_j)\le34\tau_i\tau_j(1/n_i+1/n_j)$.
For $i=j$ the quadratic term can be dropped because $C''(0)\le0$ for equal means. By (2) the expected positive cost on the good event is then at most
$(160/3)\tau_i^3 n_i/(n_i-1)^2\le68\tau_i^2/n_i$. Adding (13) proves (4) throughout this range.

Finally, for $p<1/8$ the only positive costs have at least one mean above $1/2$ by (7). Use (6), (11), (12) and Cauchy–Schwarz as in (13). The result is at most

$$
\frac{270}{p^2}\left((4p)^{n_i/4}+(4p)^{n_j/4}\right)
\le17280\left(2^{-n_i/4}+2^{-n_j/4}\right)
\le61\left(e^{-n_i/256}+e^{-n_j/256}\right).
$$

The last step uses $\log 2>2/3$ and $n_i,n_j\ge2304$. This completes the proof.

The [exact arithmetic checks](check_many_repetitions.py) verify the partition counts and the elementary numerical inequalities used above. Run `python3 -ESB check_many_repetitions.py` in this directory and compare with the [reference output](many-repetitions.txt).

## 5. A refinement for a small space of relations

There is a stronger uniform consequence of the same method. Set $N=\min_i n_i\ge2304$. With $r=\dim\mathcal L$ as in Section 1,

$$
-\lambda H''\ge k-r-\frac{96r^2}{N}-\frac{2kr}{N^2}.
\tag{14}
$$

In particular if $r=1$ and $k\ge2$, strict concavity holds already for $N\ge2304$ independently of the number of weights or the coefficients of the relation.

Here are the additional estimates. The argument for the projected sixth moment in Section 3 applies also to the fourth and eighth moments. With $W_i$ defined there, for $\tau_i>0$ we have

$$
\mathbb E W_i^4\le3+\frac1{N\lambda},\qquad
\mathbb E W_i^8\le
\begin{cases}
108,&p\ge1/8,\\
1569 p^{-3},&p<1/8 .
\end{cases}
$$

For the second eighth-moment estimate one can replace $N\lambda$ by $p/2$ in (9) and bound each power of $1/p$ by $p^{-3}$. In particular $(\mathbb E X_i^2)^{1/2}\le\tau_i(\mathbb E W_i^4)^{1/2}$ and $(\mathbb E X_i^4)^{1/2}\le\tau_i^2(\mathbb E W_i^8)^{1/2}$. If $\tau_i=0$ the corresponding $X_i$ vanishes and no cost involving group $i$ can be positive.

Call a group exceptional when $u_i<1/16$. This requires $r_i<p/16$ or $1-r_i<q/16$. The binomial exponential estimate at $-\log16$ and its counterpart for failures give

$$
\Pr(i\ \mathrm{exceptional})\le 2e^{-3n_i p/4},
\tag{15}
$$

since $(15-\log16)/16>3/4$. In each case below we bound the expectation of the positive ordered pair cost $N_{ij} C_+$ on the indicated events.

**Neither group exceptional.** The good event of Section 4 for $p\ge1/8$ costs at most $68\tau_i\tau_j/N$. When both $u_i,u_j\ge1/2$, on the bad event use (6) with $Z_i Z_j\le4X_i X_j$. If at least one $u$ lies below $1/2$, use $Z_i Z_j\le256 X_i X_j$ and note that one of the two posterior means is outside $[p/2,1-q/2]$. By (10), Cauchy–Schwarz and $(\mathbb E X_i^2X_j^2)^{1/2}\le11\tau_i\tau_j$, the two additional bounds together are at most

$$
\tau_i\tau_j\left[90 e^{-N/256}+5700 e^{-N/128}\right]\le27\tau_i\tau_j/N.
$$

For $p<1/8$ positivity requires a mean above $1/2$. We now use $(\mathbb E X_i^2X_j^2)^{1/2}\le40p^{-3/2}\tau_i\tau_j$. Using (11) and the same estimate with $Z_i Z_j\le256 X_i X_j$ gives at most $20560 \tau_i\tau_j p^{-3/2}(4p)^{N/4}\le\tau_i\tau_j/N$. Thus the bound $95\tau_i\tau_j/N$ covers this case for all $p$.

**Group $i$ exceptional, with $j$ nonexceptional or $j=i$.** The positive cost is at most $16 n_i X_j$. Indeed for different groups (6) holds with prefactor one, by (2), and $Z_i\le n_i$. Within a group only positive covariance matters, in which case $C\le2\delta_{ii}$ since both positive terms satisfy $D(y-\delta,y)\le\delta$. Now use (2).

For $p\ge1/8$, Cauchy–Schwarz and (15) give a bound $46\tau_j n_i e^{-3n_i/64}\le\tau_j/N^2$. For $p<1/8$, combine the probability in (15) with the requirement that a mean exceed $1/2$. The square root of the probability of their intersection is at most $2e^{-3n_i p/16}(4p)^{N/8}$ by the geometric mean and (11). Thus the bound in this range is

$$
96\tau_j n_i p^{-1/2} e^{-3n_i p/16}(4p)^{N/8}
\le192\tau_j p^{-3/2}(4p)^{N/8}
\le\tau_j/N^2 .
$$

Including both orientations costs at most $2kr/N^2$ in total.

**Distinct exceptional groups.** First $C_+\le4\sqrt{|\delta|}$. For positive $\delta$ use $C\le2\delta$. For $\delta=-\Delta<0$ the cell notation of Section 2 gives $\Delta^2\le UV=AB$, whence $A,B\ge\Delta^2$. Each positive term is at most $\Delta\log(1+1/\Delta)\le2\sqrt\Delta$.

Let $\widetilde I$ be a conditionally independent copy of $I$ given $S$, and define $\widetilde U,\widetilde W$ accordingly. The conditional covariance as a mean of products of differences gives

$$
|\delta_{ij}|\le \tfrac12\Pr(I_i\ne\widetilde I_i,\ I_j\ne\widetilde I_j\mid S).
$$

Here the integer counts are useful. The product of the fourth powers of both count differences is at least one whenever both are nonzero. Moreover $U_i-\widetilde U_i=\sqrt{\tau_i}(W_i-\widetilde W_i)$ and $\mathbb E(W_i-\widetilde W_i)^8\le256\,\mathbb E W_i^8$. In detail,

$$
\begin{aligned}
2\mathbb E|\delta_{ij}|
&\le\mathbb E[(I_i-\widetilde I_i)^4(I_j-\widetilde I_j)^4]\\
&\le256(n_i n_j)^2\lambda^4\tau_i^2\tau_j^2
\sqrt{\mathbb E W_i^8\,\mathbb E W_j^8}.
\end{aligned}
$$

Using $\lambda\le1$ and the eighth-moment bounds gives

$$
(\mathbb E|\delta_{ij}|)^{1/2}\le640 n_i n_j p^{-3/2}\tau_i\tau_j.
$$

If $P_*$ is the probability that both groups are exceptional and the cost is positive, a further application of Cauchy–Schwarz bounds their expected contribution by

$$
2560\, n_i^2 n_j^2 p^{-3/2}\tau_i\tau_j\sqrt{P_*}.
$$

For $p\ge1/8$, (15) gives $\sqrt{P_*}\le2e^{-3(n_i+n_j)/128}$. The bound is at most $120000 N^4 e^{-3N/64}\tau_i\tau_j\le\tau_i\tau_j/N$.

For $p<1/8$ consider first the event $r_i>1/2$. On this part the square root of the probability is at most $2(4p)^{n_i/8} e^{-3n_jp/16}$ by (11) and (15). Use $n_j^2e^{-3n_jp/16}\le16/p^2$ and $n_i^2(4p)^{n_i/8}\le N^2(4p)^{N/8}$. Including the case $r_j>1/2$ therefore costs at most

$$
163840 N^2 p^{-7/2}(4p)^{N/8}\tau_i\tau_j\le\tau_i\tau_j/N.
$$

The estimates use $y^a e^{-by}\le(a/(be))^a$ for positive $a,b,y$. A factor $N^a e^{-bN}$ decreases for $N\ge a/b$. In terms with $(4p)^{N/c}$, the power of $p$ after simplification is positive, so $p=1/8$ gives an upper bound. The script checks the endpoint constants by rational arithmetic. Summing the three cases and using $\sum_i\tau_i=r$ proves (14).
