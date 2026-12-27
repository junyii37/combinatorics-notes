# Adding arbitrarily many copies of a large weight

**Research draft.** Consider [Neunhäuserer's common-parameter entropy question](https://mathoverflow.net/questions/514729) in [weighted-sum form](https://mathoverflow.net/a/515134). The result below gives an induction step even when the new block overlaps the old support in many layers.

**Theorem.** Let $X=\sum_{i=1}^n w_i X_i$ with $0<w_i\le1$, where the $X_i$ are independent Bernoulli variables of common parameter $p$. Suppose $H(X)$ is concave in $p$. Let $Y\sim\operatorname{Bin}(m,p)$ be independent of $X$, with any $m\ge1$. If
$$
W\ge 2+\sqrt{6n\log n},
$$
then $H(X+WY)$ has strictly negative second derivative in $0<p<1$. Thus it is strictly concave on $[0,1]$. The weights can first be divided by their maximum, since a common rescaling preserves entropy.

For a binomial base $X\sim\operatorname{Bin}(n,p)$, the smaller bound $W\ge 2+\sqrt{4n\log(2n)}$ suffices. In either case the block size $m$ is unrestricted. For instance $n=1000$ unit weights allow any number of copies of weight $177$. A single output can merge configurations with several distinct values of $Y$. The [two-block calculation](two-blocks.md) also covers $W=n$ at small $n$.

## 1. A quantitative loss estimate

Use $q=1-p$, $\lambda=pq$, $P_x=\Pr(X=x)$, $b_{m,j}=\binom mj p^j q^{m-j}$, $A_{xj}=P_x b_{m,j}$ and $S=X+WY$. Sums use $x$ in the finite support of $X$ and $0\le j\le m$ unless specified. Probabilities outside their supports are zero. The entropy loss from replacing the pair by its sum is
$$
L=H(X)+H(Y)-H(S)=\sum_{x,j}A_{xj}\ell_{xj},\qquad
\ell_{xj}=\log\frac{\Pr(S=x+Wj)}{A_{xj}}.
$$
For $h\ge1$ denote by $B_h$ the affinity of the base distribution with its shift through $hW$,
$$
B_h=\sum_x\sqrt{P_x P_{x-hW}}.
$$
We claim the following upper bound, with no dependence on $m$:
$$
-\lambda L''\le
\frac2\lambda\sum_{h\ge1} B_h
 \left(n+2nh+2h(h+1)+\frac{(n+h)^2}4\right). \tag{1}
$$
For a binomial base, $(n+h)^2$ may be replaced by $h^2(W-1)^2$.

**Differentiation.** If $K=\sum_i X_i$ then
$$
\lambda P_x'/P_x=\mathbb E[K\mid X=x]-np,\qquad
-\lambda^2 P_x''/P_x
=\mathbb E[Kq^2+(n-K)p^2-(K-np)^2\mid X=x]\le n .
$$
In particular $|\lambda P_x'|\le nP_x$. Twice differentiating the loss gives
$$
-\lambda L''=-\lambda\sum_{x,j} A_{xj}''\ell_{xj}
 +\frac1\lambda \mathbb E\operatorname{Var}(Z\mid S),\qquad
 Z_{xj}=\lambda A_{xj}'/A_{xj}=\mathbb E[K\mid X=x]+j-(n+m)p .
$$
Indeed the score of an output probability is the average score over its fibre. The variance is a sum over unordered pairs $u,v$ in each fibre with terms
$A_u A_v (Z_u-Z_v)^2/\Pr(S=s)$ after averaging over $s$. Each coefficient is at most $\sqrt{A_u A_v}/2$. Orient each pair as $(x,j),(x-hW,j+h)$ for $h>0$. The score difference has magnitude at most $n+h$, or exactly $h|W-1|$ if $X=K$. By Cauchy-Schwarz,
$$
\sum_{x,j}\sqrt{A_{xj}A_{x-hW,j+h}}\le B_{|h|}\qquad(h\ne0).
\tag{2}
$$
This accounts for the last term of (1).

## 2. Controlling derivatives from the large block

Fix $x$ and abbreviate $\ell_{xj}$ to $\ell_j$. For $h\ne0$ write
$$
z_{h,j}=\frac{A_{x-hW,j+h}}{A_{xj}}
 =\frac{P_{x-hW}}{P_x}\left(\frac pq\right)^h
   \frac{\binom m{j+h}}{\binom mj},\qquad
\ell_j=\log\left(1+\sum_{h\ne0}z_{h,j}\right).
$$
All differences below keep $x,p$ fixed. Put $R_h=\mathbb E_m\sqrt{z_{h,J}}$, where $\mathbb E_s$ denotes expectation for $J\sim\operatorname{Bin}(s,p)$. We prove
$$
\begin{aligned}
\mathbb E_m\ell_J&\le \sum_{h\ne0} R_h,\\
m\mathbb E_{m-1}|\Delta\ell_J|&\le\frac1\lambda\sum_{h\ne0}|h|R_h,\\
m(m-1)\mathbb E_{m-2}[-\Delta^2\ell_J]
 &\le\frac2{\lambda^2}\sum_{h\ne0}|h|(|h|+1)R_h .
\end{aligned} \tag{3}
$$
The last line is omitted for $m=1$. The first follows from $\log(1+z)\le\sqrt z$. For the second, the function $\log(1+\sum_i u_i^2)$ has all partial derivatives bounded in absolute value by one. Thus it suffices to sum absolute differences of $\sqrt{z_{h,j}}$.

Take $h>0$, $l=m-j\ge1$, and write $z_j=z_{h,j}$. If $l\ge h$ then
$$
\frac{z_{j+1}}{z_j}=\frac{l-h}{l}\frac{j+1}{j+h+1}
$$
when $z_j>0$. By changing the two factors successively and using $1-\sqrt{1-u}\le u$ and $\sqrt{1+u}-1\le u/2$,
$$
0\le\sqrt{z_j}-\sqrt{z_{j+1}}
\le\frac{h}{l}\sqrt{z_j}+\frac{h}{2(j+1)}\sqrt{z_{j+1}} .
$$
If $z_j=0$, both terms vanish. Multiply by $m b_{m-1,j}$ and sum. The two terms contribute at most $hR_h/q$ and $hR_h/(2p)$, respectively. Their sum is at most $hR_h/\lambda$. For $h<0$ reflect $j\mapsto m-j$ and interchange $p,q$.

**Second differences.** By Cauchy-Schwarz,
$$
-\Delta^2\ell_j
\le2\log\frac{1+\sum_h z_{h,j+1}}
                {1+\sum_h \sqrt{z_{h,j} z_{h,j+2}}}
\le2\sum_h
\left(\sqrt{z_{h,j+1}}-(z_{h,j} z_{h,j+2})^{1/4}\right)_+ .
$$
Here the last step uses the same partial derivative bound, with all $h$ nonzero. For $h>0$, when $z_{j+1}>0$ we have $l\ge h+1$ and
$$
\frac{z_j z_{j+2}}{z_{j+1}^2}
=\frac{l(l-h-1)}{(l-1)(l-h)}
 \frac{(j+h+1)(j+2)}{(j+1)(j+h+2)}
\ge 1-\frac{h}{(l-1)(l-h)} .
$$
Since $1-u^{1/4}\le1-u$ for $0\le u\le1$, the positive part is at most
$$
\frac{h\sqrt{z_j}}{(l-1)(l-h)}
\le \frac{h(h+1)}{l(l-1)}\sqrt{z_j}.
$$
The last bound also holds when $z_{j+1}=0$. Multiplying by $m(m-1)b_{m-2,j}$ and summing replaces the denominator $l(l-1)$ by $q^2$. Reflection gives $p^2$ for negative $h$, proving (3).

Finally expand $A_{xj}''$ by the product rule. For the terms with zero, one and two derivatives of $b_{m,j}$ the sums against $\ell_j$ are, respectively,
$$
P_x''\mathbb E_m\ell_J,\quad
2P_x' m\mathbb E_{m-1}\Delta\ell_J,\quad
P_x m(m-1)\mathbb E_{m-2}\Delta^2\ell_J,
$$
by binomial differentiation with the values $\ell_j$ held fixed. Multiply by $-\lambda$ and apply the bounds on $P_x',P_x''$ and (3). Since $\sum_x P_x R_h\le B_{|h|}$ by (2), summing gives the first three terms of (1).

## 3. A shift estimate uniform in the Bernoulli parameter

Let $V=\sum_i w_i^2\le n$ and $d=hW>2$. For any $t>0$,
$$
B_h\le e^{-dt/2}\sqrt{\mathbb E e^{tX}\mathbb E e^{-tX}}
=e^{-dt/2}\prod_i (1+4\lambda\sinh^2(w_i t/2))^{1/2}.
$$
This is Cauchy-Schwarz with opposite exponential tilts. For $u>0$ choose $t$ by $2\sqrt\lambda\sinh(t/2)=\sinh(u/2)$. Then $t\ge u$. Moreover
$$
2\sqrt\lambda \sinh(w_i t/2)\le\sinh(w_i u/2)
$$
because $\sinh(w_i v)/\sinh(v)$ decreases for $v>0$ when $0<w_i\le1$. This follows by differentiating the logarithm and using that $v\coth v$ increases. The product above is at most $\prod_i\cosh(w_i u/2)\le\exp(Vu^2/8)$. Also $e^{-t}/\lambda\le1/\sinh^2(u/2)\le4/u^2$. Take $u=2(d-2)/V$ to obtain
$$
\frac{B_h}{\lambda}
\le\frac{V^2}{(d-2)^2}\exp\left(-\frac{(d-2)^2}{2V}\right).
\tag{4}
$$

## 4. Sufficient sizes

If $W>\sum_i w_i$ the two summands are separately recoverable and $L=0$. Thus the statement is immediate for $n\le 7$ under either size bound. For the first bound and $n\ge8$, the parenthesis in (1) is at most $h^2 n^2$ since $3n+4+(n+1)^2/4\le n^2$. Put $a=W-2$. By (4) with $V\le n$ and $hW-2\ge ha$,
$$
-\lambda L''\le\frac{2n^4}{a^2}\sum_{h\ge1} e^{-h^2a^2/(2n)}
\le\frac1{3\log n\,(1-n^{-3})}<1
$$
when $a^2\ge6n\log n$.

For a binomial base use the sharper parenthesis bound $h^2(3n+4+(a+1)^2/4)$. When $a^2\ge4n\log(2n)$ and $n\ge8$, this is at most $h^2 a^2$, since $a^2\ge 8n$ and $a\ge8$. Hence
$$
-\lambda L''\le2n^2\sum_{h\ge1} e^{-h^2a^2/(2n)}
\le\frac{2n^2}{4n^2-1}<1.
$$

In either case $-\lambda H(Y)''\ge1$ by [the binomial estimate](two-blocks.md), while $-\lambda H(X)''\ge0$ by hypothesis. Subtracting the loss proves the theorem.

The independent [rational checks](verify_blocks.py) include the size-1000 binomial example and a base with two distinct weights. The [record](blocks.txt) checks sampled parameters. The proof itself has no finite verification step.
