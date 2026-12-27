# Four weights by hand

An analytic proof for all positive weights in four variables also appears in [Tang and Ding](https://github.com/Tang1206cc/bernoulli4-entropy-concavity). This is an alternative proof of strict concavity.

This note proves strict concavity for **all four positive real weights** in [the common-parameter problem](https://mathoverflow.net/a/515134). It uses the entropy-loss identity (1) from [the collision criterion](sparse.md) without imposing that criterion's hypothesis. No classification of subset-sum patterns or numerical verification is needed.

Retain the notation of that identity, with $n=4$. By taking complements it suffices to consider $`0<p\le1/2`$. Let $z=1-2p$, $q=1-p$, $\lambda=pq$, and

```math
m_k=\mathbb E[\ell_A\mid K=k],\qquad c_{y,k}=|\{A\in F_y: |A|=k\}|.
```

Both endpoint fibres are singletons. On layers $k=1,2,3$ the values of $T^2-C$ are $-6pz$, $2(1-6\lambda)$ and $6qz$, respectively. Dropping the nonnegative terms in (1) and dividing by $\lambda$ therefore gives

```math
-\lambda H''(p)\ge 4-\frac V\lambda
-24\lambda qz\,m_1
-12\lambda(6\lambda-1)_+\,m_2.
\tag{5}
```

## Counting only the cross-layer pairs

Write $a\le b\le c\le d$ for the weights. Let $u$ count equalities of one weight with the sum of two others, with the indices distinguished and the summands unordered. Let $v$ count equalities of one weight with the sum of the other three.

* $u\le3$. An equality targeting $c$ can only use $a+b$. If it holds, $d$ can be represented by at most two of the three pairs from $a,b,c$, since three representations would require $a=b=c$. If it fails, only $d$ can be a target.
* $v\le1$, and $v=1$ implies $u\le1$ since then $d=a+b+c$ cannot be a summand or a target in a two-summand equality.

In (3) of [the collision criterion](sparse.md), the only terms with nonzero $d^2$ there correspond to these two types. Their support sizes are three and four, and their squared cardinality differences are one and four. Since $4\lambda\le1$,

```math
V/\lambda\le u/4+v/2\le3/4.
```

If all weights coincide, $V=0$.

## Two bounds on average surprise

Suppose first that the weights are not all equal. We have $`\sum_y c_{y,1}^2\le 3^2+1^2=10`$. Also $`\sum_y c_{y,2}^2\le 4^2+2^2=20`$. Indeed, five of the six pair sums cannot coincide unless all four weights are equal. After relabelling the possibly exceptional edge as $cd$, equality of $a+b,a+c,a+d$ forces $b=c=d$, and $a+b=b+c$ gives $a=c$.

Conditionally on $K=k$, the subset is uniform on its layer. Thus Jensen's inequality bounds $`m_k`$ by the logarithm of the average of $`Q_{s(A)}/a_A`$ there. Put $t=p/q$. The cross products $`\sum_y c_{y,1}c_{y,2}`$ and $`\sum_y c_{y,2}c_{y,3}`$ both equal $u$ by complementation, and $`\sum_y c_{y,1}c_{y,3}=v`$. Consequently

```math
m_1\le\log\frac{10+tu+t^2v}{4}
\le\log(7/2)<4/3.
```

When $\lambda\ge1/6$, we have $`t+t^{-1}=1/\lambda-2\le4`$, giving

```math
m_2\le\log\frac{20+(t+t^{-1})u}{6}
\le\log(16/3)<7/4.
```

The last two strict inequalities follow by truncating the exponential series at degrees three and four, respectively.

When all weights coincide, $`m_1=\log4<3/2`$ and $`m_2=\log6<2`$. In this case multiply (5) by $7/8$. Then the leading term becomes $7/2>13/4$, and the scaled bounds on $`m_1,m_2`$ are at most $4/3,7/4$.

## Finishing the estimate

In either case it suffices to prove

```math
\frac{13}4-32\lambda qz-21\lambda(6\lambda-1)_+>0.
```

If $\lambda\le1/6$, use $\lambda z=z(1-z^2)/4\le1/(6\sqrt3)$ and $q\le1$. This leaves at least $13/4-16/(3\sqrt3)>0$.

Otherwise substitute $\lambda=(1-z^2)/4$ and $q=(1+z)/2$. The left side becomes

```math
\frac58-4z+\frac{13}2z^2+z^3\left(4-\frac{31}8z\right).
```

The quadratic has positive leading coefficient and discriminant $-1/4$. The remaining term is nonnegative for $0\le z\le1$. Thus $`H''(p)<0`$ throughout the open interval. Continuity gives strict concavity up to the endpoints.
