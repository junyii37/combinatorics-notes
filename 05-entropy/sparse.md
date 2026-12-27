# A collision criterion for concavity in every dimension

Consider the positive-weight formulation of [MathOverflow 514729, answer by Amir](https://mathoverflow.net/a/515134), motivated by [Jörg Neunhäuserer's recursive overlap conjecture](https://arxiv.org/abs/2609.05546). The following sufficient condition applies to an arbitrary number of weights. It does not settle the unrestricted conjecture.

For the special case of at most two preimages see [mxym](https://github.com/mxym/math/issues/136) and [an extension to arbitrary two-point fibres](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/arbitrary-double-partition-agent21.md). See also [a collision-pair criterion](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/sparse-collision-concavity-agent19.md) involving support size and cardinality differences.

## Statement

Let $`w_1,\ldots,w_n>0`$, $n\ge1$, and let $`X_i`$ be independent Bernoulli variables with common parameter $p$. Write $`S=\sum_iw_iX_i`$ and $H(p)=H(S)$ in nats. For a subset $A$ of $[n]$ put $`s(A)=\sum_{i\in A}w_i`$ and $`F_y=\{A:s(A)=y\}`$.

**Theorem.** If

```math
2^{-n}\sum_y |F_y|^2 \le 2,
```

then $`H''(p)<0`$ for $`0<p<1`$. In particular, $H$ is strictly concave on $[0,1]$.

The left side is the expected size of the fibre containing a uniformly chosen subset. The condition holds if every sum has at most two representations, as for the weights $`1,1,2,4,\ldots,2^{n-2}`$ with $n\ge2$. Some fibres may be arbitrarily large, as shown below.

## Entropy loss and the second derivative

The single-variable case is immediate. Take $n\ge2$. Write $q=1-p$, $\lambda=pq$, $x=4\lambda$, $b=(1-2p)/2$, and $C=n\lambda+b^2=(1+(n-1)x)/4$. For the random subset $`A=\{i:X_i=1\}`$ define

```math
K=|A|,\qquad T=K-np-b,\qquad
a_A=p^K q^{n-K},\qquad Q_y=\sum_{A\in F_y}a_A.
```

Within a fibre the posterior probabilities are $`\pi_A=a_A/Q_{s(A)}`$. Put $`\ell_A=-\log \pi_A`$ and $`L=\mathbb E\ell_A=nh(p)-H(p)`$, with $h$ the binary entropy. Finally set $V=\mathbb E\operatorname{Var}(K\mid S)$.

Since $`a_A'/a_A=(K-np)/\lambda`$ and $`\lambda^2 a_A''/a_A=T^2-C`$, twice differentiating $`L=\sum_y Q_y\log Q_y-\sum_A a_A\log a_A`$ gives

```math
\lambda^2 L''=\mathbb E[(T^2-C)\ell_A]-V.
```

Indeed $`Q_y'/Q_y`$ is the conditional mean of $`a_A'/a_A`$ given $S=y$, so the difference of the two sums of squared scores contributes $-V$ after scaling. Consequently

```math
-\lambda^2 H''=n\lambda - V+\mathbb E[T^2\ell_A]-C L. \tag{1}
```

## Pair estimates

Let $\mathcal R$ contain every unordered pair $`\{U,W\}`$ of disjoint nonempty subsets with $s(U)=s(W)$. For each pair let $r=|U|+|W|$ and $d=|U|-|W|$ in either orientation. Positivity of the weights ensures that no proper containment occurs within a fibre. Removing the common intersection from two distinct members of a fibre gives precisely such a pair. Conversely one may adjoin any common subset of the remaining $n-r$ positions. Thus

```math
B:=\sum_{\mathcal R}2^{1-r}
=2^{-n}\sum_y |F_y|^2-1\le1.
```

For each fixed pair in $\mathcal R$, summing $`\sqrt{a_Aa_{A'}}`$ over all choices of the common subset gives $`\lambda^{r/2}(p+q)^{n-r}=\lambda^{r/2}`$. Two bounds follow.

* Within a fibre, Jensen's inequality gives $`\sum \pi_A\ell_A\le 2\log\sum\sqrt{\pi_A}`$. Applying Jensen again across fibres gives

```math
L\le\log\sum_y\left(\sum_{A\in F_y}\sqrt{a_A}\right)^2
=\log\left(1+\sum_{\mathcal R}2^{1-r}x^{r/2}\right)
\le\log(1+x).
\tag{2}
```

* The pair formula for variance and $`Q_y\ge a_A+a_{A'}\ge 2\sqrt{a_Aa_{A'}}`$ give

```math
V=\sum_y \sum_{\{A,A'\}\subset F_y}
\frac{a_Aa_{A'}}{Q_y}(|A|-|A'|)^2
\le\frac12\sum_{\mathcal R}\lambda^{r/2}d^2
=\lambda\sum_{\mathcal R} 2^{1-r} x^{(r-2)/2}d^2.
\tag{3}
```

The inner sum is over unordered pairs of distinct members.

## Proof of strict concavity

**Outer range, $`0<x\le1/(n-1)`$.** Write $j=r-2$, so $|d|\le j\le n-2$. For $j\ge1$, $x\le1/(j+1)$ and $`j\le(j+1)^{j/2}`$, hence $`x^{j/2}d^2\le j`$. The same bound holds at $j=0$. By (3), $V\le\lambda(n-2)B\le\lambda(n-2)$. Since $C\le1/2$ and $`L\le\log(1+x)<x`$, we have $`CL<2\lambda`$. Equation (1) is strictly positive.

**Central range, $1/(n-1)\le x\le1$.** For any probability vector $`(\pi_i)`$ with positive entries and reals $`t_i`$,

```math
\left(\sum_i\pi_i t_i\right)^2
+\sum_i \pi_i t_i^2(-\log\pi_i-\log 2)
\ge \sum_{i<j}\pi_i\pi_j(t_i+t_j)^2\ge0.
\tag{4}
```

Indeed, insert $`-\log(2\pi_i)\ge1-2\pi_i`$ on the left and expand. Apply (4) within each fibre with $`t_A=T(A)`$. The inequality is strict after averaging because $`F_0=\{\varnothing\}`$ and $T(\varnothing)=-(n-1)p-1/2\ne0$. Since $\mathbb ET^2=C$ and $V=C-\mathbb E[(\mathbb E[T\mid S])^2]$, equations (1), (2) and (4) imply

```math
-\lambda^2 H''
> C\log\frac{2}{1+x}-b^2
\ge \frac{(1-x)((n-1)x-1)}{8}
\ge 0.
```

The middle step uses $-\log(1-u)\ge u$ at $u=(1-x)/2$. This proves the theorem, with continuity at the endpoints.

## A family with large exceptional fibres

Take $t\ge2$ blocks of size $k\ge2$ with $`t\le 2^{k-1}`$. Distribute the $t(k-1)$ distinct powers $`3^0,\ldots,3^{t(k-1)-1}`$ among the blocks, $k-1$ powers per block. In each block add the positive integer needed to make its total $`M=3^{t(k-1)}`$.

Two subsets have the same sum precisely when one can be obtained from the other by emptying some full blocks and filling the same number of previously empty blocks. To see this, expand a difference of sums in powers of three. The lower coefficients lie between $-2$ and $2$, so the absolute contribution below $M$ is at most $M-1$. The coefficient of $M$ must vanish. Reducing modulo three and dividing by three repeatedly then forces every lower coefficient to vanish. Thus the indicators of inclusion in the two subsets differ by a constant within each block, and those constants sum to zero.

Every reduced pair in $\mathcal R$ exchanges $j$ whole blocks for $j$ others. Counting first with both orientations gives

```math
B=\sum_{j=1}^{\lfloor t/2\rfloor}
\binom tj\binom{t-j}j 2^{-2kj}
\le \sum_{j\ge1}\left(\frac{t}{2^k}\right)^{2j}\le\frac13.
```

Yet the sum $\lfloor t/2\rfloor M$ has $\binom{t}{\lfloor t/2\rfloor}$ representations. This illustrates why the average-size hypothesis can apply far beyond the two-representation case.

The companion script [check_sparse.py](check_sparse.py) checks exact counting identities for small examples. The proof does not rely on computation.
