# The entire Fibonacci-like embedding family

**Research draft with a computer-assisted step.** The [question on MathOverflow](https://mathoverflow.net/questions/514729) specifically mentions the recursion below. This note treats every allowed second term. It uses the [Fibonacci proof](fibonacci.md), including its interval calculation for strictly increasing Fibonacci weights.

**Theorem.** For every integer $a_2>2$, set $a_1=2$ and $a_{i+1}=a_i+a_{i-1}+1$ for $i\ge2$. Let $H_N$ denote the entropy of the question's embedded probability vector at length $N$, using natural logarithms. For $0<p<1$ and $\lambda=p(1-p)$,
$$
-\lambda H_N''>1\qquad (N\ge2).
$$
A [sharper estimate](fib_sharp.md) gives the best possible intercept in a linear curvature bound. An [independent integer certificate](fib-integer.md) handles the finite calculations. In particular the entropy is strictly concave on $[0,1]$ at every length. The rate $H_N/N$ converges to the same strictly concave function $G$ as in the [Fibonacci proof](fibonacci.md).

We also get strict concavity for the real weights $a,b,a+b,a+2b,\ldots$ starting at **any** positive $a,b$, including $a\ge b$. The different starting weights affect only a bounded term in the entropy.

## 1. What the starting weights change

Write $H_{i:j}$ for the entropy of the sum of independent Bernoulli bits at positions $i,\ldots,j$, multiplied by their respective weights. Use zero for an empty sum. For $n\ge2$ let $I_n$ denote the conditional mutual information of the first and last bits given the weighted sum through $n$. The entropy identity from [the preceding proof](fibonacci.md) gives
$$
I_n=H_{2:n}+H_{1:n-1}-H_{2:n-1}-H_{1:n},\qquad
H_{1:N}=h+H_{2:N}-\sum_{n=2}^N I_n ,
\tag{1}
$$
where $h$ is binary entropy. In particular the entire correction lies between zero and $h$, since conditioning on the first bit gives $H_{1:N}\ge H_{2:N}$.

As before, only nonsingular tables of the endpoint bits at a fixed sum contribute to $I_n$. Write $q=1-p$. Let $E_{s,j}$ be the initial table
$$
\begin{pmatrix}
0 & p^j q^{s-j}\\
p^{s-j}q^j&0
\end{pmatrix}.
$$
We can also exchange its columns without affecting any subsequent information, since the operations
$$
L=\begin{pmatrix}pq&pq\\0&q^2\end{pmatrix},
\qquad
R=\begin{pmatrix}p^2&0\\pq&pq\end{pmatrix}
\tag{2}
$$
act on the left. Write $J_{s,j,k}$ for the sum of the information contributions of all $2^k$ tables obtained from $E_{s,j}$ by $k$ operations (2). They occur at length $s+2k$. Define
$$
A_{s,j}(M)=\sum_{k\ge0:\ s+2k\le M} J_{s,j,k}.
$$

### Arbitrary real Fibonacci weights

First let the weights be $a,b,a+b,a+2b,\ldots$ with $a,b>0$. Denote by $F_N$ the entropy for any strictly increasing Fibonacci weights of length $N$, with $F_0=0$. The suffix starting at position two is strictly increasing. We claim
$$
H_{1:N}=F_N-
\begin{cases}
 A_{2,1}(N) & a=b,\\
 A_{4,2}(N) & a=2b,\\
 0 & \text{otherwise}.
\end{cases}
\tag{3}
$$
In fact, at length two the exceptional case $a=b$ gives $E_{2,1}$. At length three there is always the same table $E_{3,2}$ as for increasing starts. At length four opposite endpoint values in two representations of one sum require the middle weights $b,a+b$ to realize a difference $2b$ or $2a+2b$. The latter exceeds their total. The former is possible only for $a=b$ or $a=2b$. For $a=b$ the sums $3b,4b$ have tables $L E_{2,1},R E_{2,1}$ by direct enumeration. For $a=2b$ only $5b$ contributes, with table $E_{4,2}$.

For all $n\ge5$ the recursion of [Section 1](fibonacci.md) applies because $w_{n-3}-b<w_{n-2}$. Thus every odd length has the usual tables, and any extra even family is precisely the one indicated in (3). Equation (1) proves (3).

### The original embedding

Set $c=a_2-2\ge1$. The [weighted-sum representation](https://mathoverflow.net/a/515134) gives
$$
w_1,w_2,w_3,w_4,w_5,\ldots=1,c,3,c+3,c+6,\ldots .
$$
The weights starting at $w_2$ obey the Fibonacci rule. Interchanging $p,q$ only reflects the support. When $c=2$ the whole sequence is increasing Fibonacci and $H_N=F_N$. For $c\ne2$ we claim
$$
H_N=h+F_{N-1}-A,
\quad\text{with }A\text{ given below.}
\tag{4}
$$

| $c$ | $A$ | Origin |
| --- | --- | --- |
| $1$ | $A_{2,1}(N)$ | first pair |
| $3$ | $A_{2,1}(N-1)$ | suffix (3) |
| $4$ | $A_{3,1}(N)$ | length three |
| $5$ | $A_{5,3}(N)$ | length five |
| $6$ | $A_{4,2}(N-1)$ | suffix (3) |
| $7$ | $A_{5,2}(N)$ | length five |
| $c\ge8$ | $0$ | no extra tables |

To verify this, the suffix contributes exactly the two rows marked (3). The remaining rows are obtained from the endpoints of the whole prefix, as follows.

* At length two only $c=1$ gives a table. At length three the middle weight must be $3\pm1$. For $c=4$ the sum $4$ gives $E_{3,1}$ after exchanging the columns. We have already treated $c=2$.
* At length four the middle weights $c,3$ need to realize $c+2$ or $c+4$. Only $c=1$ works and the two sums $4,5$ give $L E_{2,1},R E_{2,1}$.
* The total weight through $m\ge1$ is $w_{m+2}-2$. Thus for $n\ge5$ the same two-range proof giving (2) applies provided $w_{n-3}-2<w_{n-2}$. This holds for $n\ge6$ and also for $n=5$ when $c\le4$.
* For $n=5$ and $c\ge5$, the middle weights $c,3,c+3$ must realize $c+5$ or $c+7$ as a difference. Write the difference as $\alpha c+3\beta$, where $\alpha,\beta$ are sums of two signs from $\{-1,0,1\}$ sharing the sign of $c+3$. A coefficient $\alpha\le0$ is too small and $\alpha=1$ is impossible modulo three. Thus $\alpha=2$ and $\beta\in\{0,1,2\}$. Only $\beta=0$ works for $c\ge5$, forcing the middle difference $c+(c+3)-3$. For $c=5$ one gets $E_{5,3}$ at sum $14$. For $c=7$ one gets $E_{5,2}$ at sum $17$ after a column exchange.

This proves (4) by (1).

## 2. The additional information terms

It remains to show for each of the five starting tables above that
$$
\sum_{k\ge0}(-\lambda J_{s,j,k}'')_+<5/3.
\tag{5}
$$
Use $p\le1/2$ by complement symmetry, which exchanges the two branches and both pairs of endpoint labels. For each table let $T$ be its total, $u$ its first-row mass divided by $T$ and $\delta=|\det C|/T$. By (2),
$$
u_L=\frac p{p+q(1-u)},\quad
u_R=\frac{pu}{q+pu},\qquad
f(u)=\frac{\delta_L+\delta_R}{\delta}=
\frac{p q^2}{p+q(1-u)}+\frac{p^2q}{q+pu}.
$$
We claim
$$
\sum_{\text{level }k}\frac\delta\lambda\le
\tfrac12\min(2p,3/8)^k.
\tag{6}
$$
Initially $\delta/\lambda$ is $1/2,\lambda,\lambda/2,\lambda^2$ for $s=2,3,4,5$ respectively. The possible initial $u$ are $1/2,p,q$.

Put $U=\max(p/q,1/(1+q))$. Both maps preserve $[0,U]$ since they increase, $u_R\le u$, and $u_L\le u$ for $u\ge p/q$. The convex function $f$ is bounded on this interval by its values at $0,p/q,1/(1+q)$. The first two are at most $\min(p,3/8)$ by the [previous calculation](fibonacci.md). The third is
$$
\lambda(1+q)\left(1-\frac{\lambda q}{1+q^2}\right)\le 2p .
$$
It is also at most $3/8$. For $\lambda\le3/16$ use $1+q\le2$. Otherwise $q/(1+q^2)\ge2/5$ and $\lambda(1+q)=q(1-q^2)\le 2/(3\sqrt3)<2/5$, giving a bound $(2/5)(37/40)<3/8$.

Only an initial $u=q$ could exceed $U$. Its two children have first-row fractions $1/(1+q)$ and $p/(1+p)$, both in $[0,U]$. Moreover $f(q)=(1-\lambda)/(2+\lambda)\le1/2$. Since in this case initially $\delta/\lambda\le\lambda$, the first level contributes at most $\lambda/2\le\tfrac12\min(2p,3/8)$. This proves (6).

At $n=s+2k$, the counts in each table have width at most $k+1$ and belong to $[1,n-1]$ as before. Therefore the [curvature calculation](fibonacci.md) applies unchanged, with $n$ bounded above by $m=2k+5$ in its final estimate. It gives
$$
(-\lambda J_{s,j,k}'')_+
\le\tfrac12\min(2p,3/8)^k C_k(\log(1/p)),
\qquad C_k(v)=2(m-1)(m-2)+\tfrac m2(1+mv)+2(k+1)^2.
\tag{7}
$$
At $k=0$ the exact information terms in order of increasing $s$ are $2\lambda\log2,\lambda h,2\lambda^2\log2,\lambda^2 h$. Direct differentiation using $(q-p)h'\ge0$ gives the upper bound $4\lambda\log2<14\lambda/5\le7/10$ for their negative scaled second derivatives. For instance the last one is at most $\lambda^2(4\log2+1)$.

If $p\le1/200$, then for $k\ge1$ both $p^k$ and $p^k\log(1/p)$ increase in this range. Since $\log 200<6$, the sum for $k\ge1$ is at most
$$
\tfrac12\sum_{k\ge1}100^{-k} C_k(6)=392237/352836<1.112 .
$$
Together with $14/(5\cdot200)$ this suffices. For $p\ge1/200$, the tail is at most
$$
\tfrac12\sum_{k\ge9}(3/8)^k C_k(6)=2996677701/8388608000<0.358 .
$$

For $1/200\le p\le1/2$ the [additional interval checker](verify_fibonacci_initial.py) proves the following bounds simultaneously for all five starting tables.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Upper bound on $1000(-\lambda J_{s,j,k}'')$ | 250 | 130 | 80 | 50 | 35 | 25 | 15 | 10 |

It imports the identical 96-bit Arb curvature routine and child recursion from [the first checker](verify_fibonacci.py). The starting count vectors encode $E_{s,j}$ with determinant magnitude $(pq)^s$. Run `python verify_fibonacci_initial.py` with `python-flint==0.9.0` to reproduce [the record](fibonacci-initial.txt). The table sums to $595$ and $0.700+0.595+0.358<5/3$, proving (5).

## 3. Conclusion

The [bound for increasing starts](fibonacci.md) gives $-\lambda F_N''\ge 2+(N-2)/200$ for $N\ge2$. By (3) and (5) this remains strictly positive for all real positive starting weights after subtracting the possible correction. By (4) for the original embeddings with $N\ge3$ and $c\ne2$ we obtain
$$
-\lambda H_N''>1+2+(N-3)/200-5/3>1.
$$
For $N=2$ the entropy is $2h$ unless $c=1$, in which case $-\lambda H_2''=2-4\lambda\log2>1$. The case $c=2$ is immediate. Continuity handles the endpoints. Finally (1) bounds the change from removing one starting weight between zero and $h$. Removing at most two starting weights leaves an increasing Fibonacci sequence, proving the rate assertion.
