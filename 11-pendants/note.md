# Strict log-concavity under uniform pendant extensions

A strong independent set of a hypergraph meets each edge in at most one vertex. Write $`P(x)=I_s(H;x)`$ for the polynomial counting these sets by size. Following [Lale Baylar, §3](https://arxiv.org/pdf/2612.40931v1#page=5), form $`H^{[a,b]}`$ by attaching $b$ new hyperedges at each vertex, each consisting of that vertex and $a$ fresh vertices. All new vertices are distinct.

**Theorem.** If $P$ has only real roots, then for every pair of positive integers $a,b$, the coefficients $`c_j`$ of $`I_s(H^{[a,b]};x)`$ are positive and satisfy

```math
c_j^2>c_{j-1}c_{j+1}\qquad(1\le j< b|V(H)|).
```

In particular they are unimodal. This addresses the third question in [Baylar, §7](https://arxiv.org/pdf/2612.40931v1#page=17) under the real-rooted input hypothesis. For $b\ge3$ and a positive-degree input, Baylar's Theorem 3.5 shows that the output has a nonreal root.

For ordinary graphs with $a=1$, [Wang and Zhu, Proposition 3.1](https://arxiv.org/pdf/1008.2605#page=7) treat a path with the same number of leaves at each vertex. [Galvin and Hilyard, Proposition 1.10](https://arxiv.org/pdf/1701.02204#page=6) establish log-concavity for any fixed graph when the number of leaves per vertex is sufficiently large. Their paper also uses grouping of polynomial factors in other families. The proof here uses the leading and linear coefficients of $P$ to determine how many binomial factors to group with each root.

## 1. The factorization and its obstruction

Let $n=|V(H)|$ and $d=\deg P$. Given a strong independent set of $j$ original vertices, exactly $b(n-j)$ pendant edges remain available, each contributing $1+ax$. This gives Baylar's transform

```math
I_s(H^{[a,b]};x)=(1+ax)^{bn}P\left(\frac{x}{(1+ax)^b}\right).
```

If $n=0$ the claim is immediate. Otherwise $P(0)=1$ and all its roots are negative, so

```math
P(x)=\prod_{i=1}^d(1+\lambda_i x),\quad
\lambda_i>0,\quad
\sum_i\lambda_i=n,\quad \prod_i\lambda_i\ge1.
```

Indeed, every singleton is allowed and the number of sets of size $d$ is a positive integer. Put $y=ax$. The output in the variable $y$ becomes

```math
(1+y)^{b(n-d)}
\prod_{i=1}^d\left((1+y)^b+\frac{\lambda_i}{a}y\right). \tag{1}
```

Returning to $x$ multiplies the coefficient at index $j$ by $a^j$, preserving all the inequalities. When $b=1,2$ each factor inside the product is linear or a quadratic with positive, strictly log-concave coefficients, and the remaining power of $1+y$ is binomial. Section 3 justifies passing to products. When $b\ge3$, individual factors can fail. For example, $(1+y)^4+12y$ has $`6^2<16\cdot4`$ at index two. The extra power of $1+y$ in (1) is crucial.

## 2. A binomial estimate

**Lemma.** For integers $N\ge b\ge3$ the polynomial

```math
(1+y)^N+u y(1+y)^{N-b}
```

has strictly log-concave positive coefficients whenever

```math
0\le u<\frac{b(N+1)}{2(b-2)}. \tag{2}
```

The threshold is sharp for $N=b$, as the index-two inequality shows.

**Proof.** Write $`C_j=\binom Nj`$, $`D_j=\binom{N-b}{j-1}`$ and $`w_j=D_j/C_j`$ for $0\le j\le N$, with out-of-range binomial coefficients zero. The key bound, for $`1\le j<N`$, is

```math
j(N-j)(w_{j-1}+w_{j+1}-2w_j)\le\frac{2(b-2)}{b}. \tag{3}
```

To see this, colour a uniformly chosen $b$-subset of $N$ positions red. Let $`K_j`$ count the red positions among the first $j$. Then $`b w_j=\Pr(K_j=1)`$. Write $`f(k)=\mathbf 1_{k=1}`$, $`M=K_{j-1}`$, and let $X,Y$ be the red indicators at $j,j+1$. By exchangeability, $b$ times the second difference of $w$ is the expectation of

```math
f(M+X+Y)-f(M+X)-f(M+Y)+f(M).
```

This vanishes unless $X=Y=1$, in which case it equals $`\mathbf 1_{M=1}-2\mathbf 1_{M=0}`$. Given a feasible $`K_j=k`$, the two groups of positions on opposite sides of the cut at $j$ have independent uniform red subsets of sizes $k,b-k$. Thus the conditional probability of $X=Y=1$ is $k(b-k)/(j(N-j))$. It follows that

```math
b j(N-j)(w_{j-1}+w_{j+1}-2w_j)
=2(b-2)\Pr(K_j=2)-2(b-1)\Pr(K_j=1),
```

proving (3).

Put $`\rho=C_{j-1}C_{j+1}/C_j^2=j(N-j)/((j+1)(N-j+1))`$. With $`v_j=C_j+uD_j`$, expand

```math
\begin{aligned}
\frac{v_j^2-v_{j-1}v_{j+1}}{C_j^2}
={}& (1-\rho)(1+2uw_j)
 -u\rho(w_{j-1}+w_{j+1}-2w_j)\\
 &+u^2\frac{D_j^2-D_{j-1}D_{j+1}}{C_j^2}.
\end{aligned}
```

The last term is nonnegative by the log-concavity of the shifted binomial coefficients, including the zero tails. Since $\rho/(1-\rho)=j(N-j)/(N+1)$, (3) bounds the whole expression below by

```math
(1-\rho)\left(1-\frac{2u(b-2)}{b(N+1)}\right)>0.
```

This proves the lemma.

## 3. Allocating the extra binomial factors

Suppose $b\ge3$. For each $i$ set $`k_i=\lfloor\lambda_i/4\rfloor`$. The elementary inequality

```math
\lfloor t/4\rfloor\le t-1-\log t\qquad(t>0)
```

follows from $\log t\le t-1$ for $`t<4`$. For $t\ge4$ the function $3t/4-1-\log t$ is increasing and already positive at four. Consequently

```math
\sum_i k_i\le\sum_i(\lambda_i-1-\log\lambda_i)
=n-d-\log\left(\prod_i\lambda_i\right)\le n-d.
```

Hence (1) supplies enough copies of $(1+y)^b$ to multiply the $i$-th factor by $`(1+y)^{bk_i}`$ for every $i$. This gives the polynomial in the lemma with $`N=b(1+k_i)`$ and $`u=\lambda_i/a`$. Since $b^2-8(b-2)=(b-4)^2\ge0$,

```math
u\le\lambda_i<4(1+k_i)
\le \frac{b^2(1+k_i)}{2(b-2)}
<\frac{b(N+1)}{2(b-2)}.
```

Each resulting factor therefore has strictly log-concave coefficients. Any remaining power of $1+y$ has the same property.

For completeness, the product of two such polynomials retains strict log-concavity. Extend each coefficient sequence $f$ by zeros outside $[0,\deg f]$ and consider the upper triangular matrix $`T_f=(f_{j-i})_{i,j\ge0}`$. All its two-by-two minors are nonnegative. Indeed the product on the main diagonal of any minor uses two indices between the two indices on the other diagonal, with the same sum. Decreasing consecutive ratios give the claim when the latter product is positive, and otherwise it is immediate. For sequences $f,g$, matrix multiplication gives $`T_{f*g}=T_f T_g`$. Expand its minor on rows $0,1$ and columns $j,j+1$ by Cauchy–Binet, truncating to indices through $j+1$. Choose $j=r+s$ with $r,s$ in the respective supports. The term with intermediate columns $r,r+1$ is

```math
(f_r^2-f_{r-1}f_{r+1})(g_s^2-g_{s-1}g_{s+1})>0,
```

including at the support endpoints. All other terms are nonnegative. This proves strict log-concavity of the product and completes the proof.

## 4. Scope and reproducibility

The proof also works for any input $P$ with constant term one, only negative real zeros and $P'(0)-\log([x^d]P)\le n$ with $d\le n$. These hypotheses give the same allocation inequality.

Uniformity matters for this factorization. Dropping the input hypothesis altogether allows even unimodality to fail for every $b\ge3$. Indeed, on a graph base the clique graph of this pendant extension is the graph corona obtained by attaching a disjoint union of $b$ copies of $`K_a`$ at every vertex. This attached graph has independence number $b$, so it cannot be a complete graph with one edge removed. The counterexamples therefore follow from [Pham and Vu, Theorem 1.1](https://arxiv.org/pdf/2612.26438v2#page=2).

The [companion note](joins.md) proves that the input can even have a strictly unimodal independence sequence, using the Pham–Vu construction. It includes an integer certificate for a smaller example with 47,556 original vertices.

Run `python3 verify.py` with Python 3.10 or later. The [recorded checks](verification.txt) verify the hypergeometric identity and the non-strict inequality at the threshold on 68,440 indices, compare grouped products with the transform on 3,252 disjoint-clique examples, and directly enumerate strong sets in 34 small pendant extensions. These checks are independent of the proof.
