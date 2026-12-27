# A differential inequality for covering a cone

**Lemma.** Let $S$ be a nonempty finite simple graph of minimum degree at least two, possibly disconnected. Add a vertex $c$ adjacent to every vertex in $S$. At $c$ use independent rate-one Poisson clocks on the edges into $S$, each ring triggering a simple random walk along its edge and back to $c$, with clocks frozen until the return. If $F(t)$ is the probability of having covered $S$ by time $t$, then

$$
F(t)(1-F(t))\ \le\ \frac{29}{50} F'(t).
\tag{1}
$$

The proof couples two copies by letting them share some excursions. When one extra excursion makes both copies finish, the order in which they finish matters. We use two restrictions on a strictly later finish. The first copy has already visited the missing vertex in its own past, and we can charge some of the second copy's finishes to the same bound that accounts for ties.

## 1. Rates and last discoveries

Keep the order of visits within each excursion. Write $\lambda_i$ for the rate of excursions hitting $i$, $D_{ij}$ for the rate of excursions hitting both $i$ and $j$, and $p_{ij}$ for the chance of hitting $j$ before $c$ from $i$, for distinct $i,j$ in $S$. We use

$$
p_{ij}\le\frac12,\qquad \lambda_i\ge2,\qquad
\sum_{j\ne i}\frac{p_{ij}}{\lambda_j}=1-\frac1{\lambda_i},\qquad
D_{ij}\le \frac34\lambda_j.
\tag{2}
$$

Indeed the first-step equations for hitting $j$ before $c$ give the first bound by taking a maximum outside $\{j,c\}$. There is one edge to $c$ and at most one edge to $j$ at every such vertex. For the next two assertions, let $B=I+L_S$ for the Laplacian $L_S$ of $S$, and let $v$ have entries $v_i=p_{ij}$ for $i\ne j$, $v_j=1$. Then $Bv$ vanishes off $j$, with entry $1+\sum_{i\sim_S j}(1-p_{ij})$ at $j$. Since $B$ has column sums one this entry equals $\sum_i v_i=\lambda_j$, by summing over starting edges of excursions. It is at least two by the degree hypothesis. Hence $(B^{-1})_{ij}=p_{ij}/\lambda_j$ off the diagonal, with diagonal $1/\lambda_j$, proving the sum identity by $B\mathbf 1=\mathbf 1$.

For the last bound, let $h_j$ be the rate of excursions first hitting the pair at $j$. Reversing paths gives
$h_j=d(j)\Pr_j(\tau_c<\min(\tau_i,\tau_j^+))$ and
$\lambda_j=d(j)\Pr_j(\tau_c<\tau_j^+)$, where $d(j)$ includes the edge to $c$. Each path from $j$ ending at $i$ before a return to $j$ or a visit to $c$ can redirect its last step to $c$, injectively with unchanged probability. Therefore
$d(j)\Pr_j(\min(\tau_c,\tau_i)<\tau_j^+)\le 2h_j$,
and the left side is at least $\lambda_j$. Consequently $\lambda_j-D_{ij}=h_j(1-p_{ji})\ge\lambda_j/4$.

Write $f_i(t)$ for the density of finishing at $i$ at clock time $t$, so that $F'=\sum_i f_i$. Equivalently $f_i(t)$ is the rate of extra excursions which, appended to all excursions by $t$, make an incomplete sample finish at $i$, averaged over that sample. This follows by looking at arrivals in an infinitesimal interval. Only the ordered list of distinct vertices first seen by an excursion is needed for the coverage events, so there are finitely many relevant types.

## 2. Two copies and a shared excursion

Fix $t>0$. For $0\le\theta\le t$ put $s=t-\theta$. Give two copies a common Poisson sample of excursions of duration $\theta$ and independent private samples of duration $s$ each. Denote the two coverage indicators by $I_1,I_2$. For an extra excursion $\omega$ write $\Delta_\omega I_k$ for the change on appending it to copy $k$. If $\mu$ is the excursion rate measure, then

$$
\frac{d}{d\theta}\mathbb E[I_1 I_2]
=\int\mathbb E[(\Delta_\omega I_1)(\Delta_\omega I_2)]\,d\mu(\omega).
\tag{3}
$$

Increasing the common duration adds an excursion to both copies and decreasing each private duration subtracts the effect of adding it to just that copy. The two first-order terms cancel, giving (3). Integration from zero to $t$ gives $F(1-F)$ since the endpoint probabilities are $F^2$ and $F$.

For an extra excursion completing both copies, compare the two positions of the last discoveries along the excursion. By symmetry we can count ties once and the cases where copy 1 finishes strictly earlier twice, ignoring cases where copy 2 finishes strictly earlier.

Suppose the extra excursion completes copy 1 at $i$. Condition on this event and on its prefix through that first visit to $i$. The total rate for such completions, before conditioning, is $f_i(t)$. The remaining suffix of the excursion is a fresh walk from $i$ to $c$, independently of the two samples. The previous excursions of copy 1 all avoided $i$, so no common excursion hit $i$.

* If copy 2 has not seen $i$ in its previous excursions, its expected contribution, with the counting weights just specified, is at most one. Indeed, if the prefix completes it, the weight is one. Otherwise it needs some specified vertex $j\ne i$ still missing after the prefix, and the suffix hits $j$ with probability at most $1/2$, offsetting the weight two. The chance that copy 2 has not seen $i$ in its past is $e^{-\lambda_i s}$.
* If copy 2 has seen $i$ earlier, it cannot finish at this position. To finish strictly later it must be missing some $j$ after the prefix, then hit $j$ in the suffix. Use a union bound over $j$ with cost $2p_{ij}$ for each such missing vertex.

In the second case we need a bound on the conditional chance that copy 2 has already seen $i$ and still misses $j$ after the prefix. If the prefix contains $j$ this chance is zero. Otherwise copy 1 had to see $j$ in its previous excursions. Put $x=\lambda_i$, $y=\lambda_j$ and $D=D_{ij}$. Given that copy 1 avoided $i$, the number $K$ of its previous excursions hitting $j$ is Poisson with mean $(y-D)t$, before imposing the rest of the condition that it finishes at $i$. That condition requires $K\ge1$, and conditional on $K=k$ its probability is nondecreasing in $k$. Indeed the $k$ excursions are independent with the prescribed type constraint and adding another can only help cover everything outside the prefix. Thus the conditional $K$ stochastically dominates the Poisson count conditioned on being positive. This follows also by reweighting the positive-count law by a nondecreasing function of $k$.

The common or private labels of those excursions remain independent of the coverage condition, which depends only on their union of visits. Given $K$, the chance none of them is common is $(s/t)^K$. The preceding domination bounds its conditional expectation above by

$$
\frac{e^{-(y-D)\theta}(1-e^{-(y-D)s})}{1-e^{-(y-D)t}} .
$$

Independently, the private excursions of copy 2 must avoid $j$ but hit $i$, with probability $e^{-ys}(1-e^{-(x-D)s})$. Multiplying, then integrating (3) in $\theta$, gives

$$
F(1-F)\le\sum_i f_i(t) K_i(t)
$$

with

$$
K_i(t)=\frac{1-e^{-xt}}x+
2\sum_{j\ne i} p_{ij}
\int_0^t\frac{e^{-Ds}(1-e^{-(x-D)s})(1-e^{-(y-D)s})}
{e^{(y-D)t}-1}\,ds .
\tag{4}
$$

Here $x=\lambda_i$ throughout, and $y,D$ depend on the index $j$.

## 3. A bound in three real variables

In each summand put $\gamma=x/y$, $\sigma=D/y$, $z=yt$. On substituting $u=ys$, the integral in (4) becomes $Q/y$ with

$$
Q=Q(\gamma,\sigma,z)=
\int_0^z e^{-u}
\frac{e^{(1-\sigma)u}-1}{e^{(1-\sigma)z}-1}
(1-e^{-(\gamma-\sigma)u})\,du .
$$

By (2), $K_i$ is a weighted average with weights $(p_{ij}/y)/(1-1/x)$ of the quantities

$$
\frac{T}{x}+2(1-1/x)Q,\qquad T=1-e^{-\gamma z}.
\tag{5}
$$

We have $0\le\sigma\le3/4$ and $\gamma\ge\sigma$. For $0\le u\le z$ the exponential ratio in $Q$ is at most $u/z$ by convexity. Consequently

$$
Q\le T\int_0^z e^{-u}\frac uz\,du\le T/e
$$

since $u e^{-u}\le1/e$. Formula (5) increases with $1/x$ for fixed $\gamma,\sigma,z$. It also increases with $\gamma$ for fixed $x,\sigma,z$. If $\gamma<1$ first increase it to one. Now $x\ge 2\gamma$ by $x,y\ge2$, including when $\gamma$ was increased. Put $b=1/\gamma\in(0,1]$. It suffices to bound

$$
\frac b2(1-e^{-z/b})+(2-b)Q(1/b,\sigma,z)
\tag{6}
$$

above by $29/50$.

For $z\le1/4$, $Q\le z/2$, so (6) is at most $3z/2$. For $z\ge8$, use that $(e^{cu}-1)/(e^{cz}-1)$ is nonincreasing in $c>0$ for $u\le z$, by logarithmic differentiation. Taking $c=1/4$ and dropping the last factor in $Q$ gives

$$
Q\le\frac{1}{e^2-1}\int_0^\infty(e^{-3u/4}-e^{-u})\,du<1/18 .
$$

Hence (6) is at most $1/2+1/18$ using $2Q\le T$.

### Finite check

On a box $b\in[l,h]$, $\sigma\in[r,R]$ and $z\in[v,V]$, first replace the coefficient $b/2$ of $T$ by $h/2$ and the coefficient $2-b$ of $Q$ by $2-h$. This is valid by $2Q\le T$. Next bound $T$ by $1-e^{-V/l}$, taken as one when $l=0$. To bound $Q$, use $R$ in the exponential ratio and $r,l$ in the last factor. Decrease $z$ in the denominator to $v$ and increase the integration endpoint to $V$. For $J(a)=\int_0^V e^{-au}du$ and $w=1/l+R-r$, this gives

$$
Q\le
\frac{J(R)-J(1)-J(w)+J(w+1-R)}{e^{(1-R)v}-1}.
\tag{7}
$$

Omit the last two terms when $l=0$.

Run with Python 3.10 or later.

~~~sh
python3 -B verify_covariance.py > covariance.run
diff -u covariance.txt covariance.run
~~~

[The program](verify_covariance.py) checks these bounds on $[0,1]\times[0,3/4]\times[1/4,8]$ by recursive bisection. It splits a box whenever the computed upper bound is at least $29/50$. Reaching the depth limit without certification raises an error. The [recorded run](covariance.txt) certifies 1,909 boxes.

The only transcendental evaluations needed are $e^{-t}$ for nonnegative rational $t$. For $t\ge96$ the interval $[0,2^{-96}]$ suffices. Otherwise the program applies alternating Taylor sums through degrees 21 and 20 to $-t/128$ and rounds the bounds outward to multiples of $2^{-96}$. Seven squarings with the same outward rounding give the desired enclosure. All remaining interval operations use exact fractions, with $J(0)=V$. This proves the bound on (6) and hence (1).
