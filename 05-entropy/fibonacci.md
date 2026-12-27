# Strict concavity for all finite Fibonacci sums and their entropy rate

**Research draft with a computer-assisted step.** [Neunhäuserer's question](https://mathoverflow.net/questions/514729) singles out the recursion $a_{j+1}=a_j+a_{j-1}+1$. With $a_1=2$, $a_2=4$, its [Bernoulli shifts](https://mathoverflow.net/a/515134) are $1,2,3,5,8,\ldots$. The result below includes this starting pair for every length. This is the Fibonacci graph case in [the introduction to Neunhäuserer's paper](https://arxiv.org/pdf/2609.05546#page=2). [The extension](fibonacci-initial.md) treats every allowed second term.

**Theorem.** Let $0<w_1<w_2$ be real and $w_{j+2}=w_{j+1}+w_j$. For independent Bernoulli variables $X_i$ of common parameter $p$, use entropy in nats and write
$$
S_N=\sum_{i=1}^N w_i X_i,\qquad H_N=H(S_N),\qquad q=1-p,\quad \lambda=pq.
$$
Then for $N\ge2$,
$$
-\lambda H_N''(p)\ \ge\ 2+(N-2)/200\qquad(0<p<1).
\tag{1}
$$
Moreover $G(p)=\lim_{N\to\infty}H_N(p)/N$ exists and $G-h/200$ is concave on $[0,1]$, where $h(p)=-p\log p-q\log q$. Thus both $H_N$ and $G$ are strictly concave and uniquely maximized at $1/2$.

Taking $w_1=1$ and $w_2=(1+\sqrt5)/2$ identifies $G$ with the unnormalized Garsia entropy (nats per digit) at the golden ratio. Reversing a finite string and rescaling exchanges powers of the golden ratio with powers of its reciprocal. For historical context on the symmetric case see [Alexander and Zagier](https://doi.org/10.1112/jlms/s2-44.1.121).

## 1. Conditional information between the endpoints

Let $I_n=I(X_n;X_1\mid S_n)$ for $n\ge2$. We show that it depends only on $n,p$ and vanishes for even $n$. At each sum $s$, form the unnormalized table
$$
C_n(s)_{ij}=\Pr(S_n=s,X_n=i,X_1=j),\qquad i,j\in\{0,1\}.
$$
A singular table contributes zero to $I_n$ because its two endpoint bits are conditionally independent whenever its mass is positive. For a table $C$ of total mass $T>0$ with row and column sums $r_i,c_j$ its contribution is
$$
D(C)=\sum_{i,j} C_{ij}\log\frac{C_{ij}T}{r_i c_j},
$$
omitting zero cells. The full list of nonsingular tables is as follows.

* For $n=2$ there are none. For $n=3$ there is just $\lambda\left(\begin{smallmatrix}0&p\\q&0\end{smallmatrix}\right)$.
* For $n\ge4$ every nonsingular table at length $n-2$ gives two nonsingular tables at length $n$, each counted with multiplicity. Their matrices are
$$
L C=\begin{pmatrix}pq&pq\\0&q^2\end{pmatrix} C,\qquad
R C=\begin{pmatrix}p^2&0\\pq&pq\end{pmatrix} C .
\tag{2}
$$
There are no others.

To prove this, write $b=w_2$. The total weight through position $j$ is $w_{j+2}-b$. Both values of the last bit can occur only for $s=w_n+t$ with $0\le t\le w_{n-1}-b$. The two leading bits $(X_n,X_{n-1})$ then have to be $(0,1)$ or $(1,0)$ since the total through $n-2$ is $w_n-b$. The respective sums required of the first $n-2$ bits are $w_{n-2}+t$ and $t$.

For $0\le t\le w_{n-3}-b$, the second sum forces $X_{n-2}=0$. Its mass at a given $X_1$ is $q/p$ times the $X_{n-2}=1$ mass for the first sum. Hence the new table is $L C_{n-2}(w_{n-2}+t)$. For $w_{n-2}\le t\le w_{n-1}-b$, the first sum forces $X_{n-2}=1$ and we get $R C_{n-2}(t)$. Between these ranges the two sums force opposite values of $X_{n-2}$ with identical residual sum $t$ on the preceding bits, so the table is singular. Each outer range uses the entire possible overlap interval for length $n-2$ once, and the two ranges are disjoint. The initial cases follow by inspection. This proves (2).

In particular $I_n$ is the same on any consecutive block of length $n$. By independence and the entropy identity for conditional mutual information,
$$
I_n=H(S_n,X_n)+H(S_n,X_1)-H(S_n,X_n,X_1)-H_n.
$$
Fixing an endpoint bit just translates the shorter sum. Induction from $H_0=0$, $H_1=h$ now shows $H_n$ is independent of the initial weights and $I_n=2H_{n-1}-H_{n-2}-H_n$. Thus
$$
H_N=Nh-\sum_{2k+3\le N}(N-2k-2) I_{2k+3},\qquad k\ge0 .
\tag{3}
$$
The first differences of $H_N$ decrease and are nonnegative by conditioning on the last bit, so $G$ exists. It suffices to show
$$
\sum_{k\ge0}\left(-\lambda I_{2k+3}''\right)_+ \le 199/200.
\tag{4}
$$
Indeed (3) then gives (1). Dividing by $N$, subtracting $h/200$, and taking the pointwise limit preserves concavity, including the endpoints by continuity of each finite entropy.

## 2. Decay of determinants

Take $0<p\le1/2$ by complement symmetry. At level $k$, meaning $n=2k+3$, all nonsingular tables have negative determinant. Write $d=-\det C>0$, $\delta=d/T$ and $u=r_0/T$. At the initial table $u=p$, $\delta=\lambda^2$. At the two children in (2),
$$
u_L=\frac{p}{p+q(1-u)},\qquad
u_R=\frac{pu}{q+pu},\qquad
\frac{\delta_L+\delta_R}{\delta}
=\frac{p q^2}{p+q(1-u)}+\frac{p^2 q}{q+pu}.
$$
The interval $0\le u\le p/q$ is invariant. On it the ratio is at most $pq+p^2=p$. It is also at most $3/8$, since it is convex in $u$ and has endpoint values $p(1-p+p^2)$ and $\lambda+\lambda^2/(p^2+q^2)$, both at most $3/8$. Consequently
$$
\sum_{C\text{ at level } k}\frac{\delta}{\lambda}
\le\lambda\,\min(p,3/8)^k.
\tag{5}
$$

## 3. A curvature identity and a uniform tail

For each nonzero cell $x=C_{ij}$ let $\mu_x$ be the conditional mean of $J=\sum_{l=1}^n X_l$ within that cell, and define $\mu_{r_i},\mu_{c_j},\mu_T$ by the corresponding averages. Write
$$
\ell_x=\log(xT/(r_i c_j)),\qquad
\alpha_x=\lambda^2 x''/x
=\mathbb E[(J-np)^2-Jq^2-(n-J)p^2\mid x].
$$
The score is $\lambda x'/x=\mu_x-np$. Twice differentiating $D$ gives
$$
\begin{aligned}
-\lambda^2 D''={}&-\sum_x x\alpha_x\ell_x
 -2\delta(\mu_{r_0}-\mu_{r_1})(\mu_{c_0}-\mu_{c_1})\\
 &-\sum_{i,j:\,x>0} x(\mu_x-\mu_{r_i}-\mu_{c_j}+\mu_T)^2 .
\end{aligned}\tag{6}
$$
Indeed the quadratic score contribution is $\sum x(\mu_{r_i}^2+\mu_{c_j}^2-\mu_x^2-\mu_T^2)$. Completing the square leaves twice the row-column covariance times $T$, equal to the determinant term displayed.

At level $k$ all counts $J$ in one table lie in an interval of width at most $k+1$. This holds at the initial table and (2) adds either zero or one to each count in a left child and either one or two in a right child. Also $1\le J\le n-1$. Consequently
$$
-n/4\le\alpha_x\le(n-1)(n-2).
$$
For the lower bound complete the square in $J-np$, giving $-n\lambda-(1-2p)^2/4\ge-n/4$. For the upper bound use $J(J-1)q^2-2J(n-J)pq+(n-J)(n-J-1)p^2$.

On the diagonal $r_i c_j=xT+d$ and $-x\ell_x\le\delta$. Off the diagonal $r_i c_j=xT-d$, hence with $z=d/(r_i c_j)$,
$$
x\ell_x=\delta (1+1/z)\log(1+z)
\le\delta(1+\ell_x)\le\delta(1+n\log(1/p)).
$$
Indeed $xT/(r_i c_j)\le T/x\le p^{-n}$ since a nonempty cell contains at least one word. Use these estimates in (6) and discard the final nonpositive term. By (5),
$$
(-\lambda I_n'')_+\le\lambda\,\min(p,3/8)^k B_k(\log(1/p)),\quad
B_k(v)=2(n-1)(n-2)+\tfrac n2(1+nv)+2(k+1)^2 .
\tag{7}
$$

The first level is explicit. Since $I_3=\lambda h$ and $(q-p)h'\ge0$,
$$
-\lambda I_3''\le(1+2\log2)\lambda<\tfrac{12}5\lambda\le 3/5.
$$
For $p\le1/10$ both $\lambda$ and $\lambda\log(1/p)$ increase on this interval, as is seen by differentiation. Hence the remaining sum in (4) is at most
$$
\frac9{100}\sum_{k\ge1}10^{-k}B_k(7/3)=\frac{4396}{6075},
$$
using $\log10<7/3$. Adding $(12/5)(9/100)$ proves (4) in this range.

For all $p$ under consideration, $\lambda\le1/4$ and $\lambda\log(1/p)\le1/e<3/8$. The tail starting at $k=9$ is at most
$$
\frac14\sum_{k\ge9}(3/8)^k B_k(3/2)
=\frac{2902081203}{33554432000}<87/1000.
\tag{8}
$$
Both sums follow by differentiating the geometric series twice.

## 4. Certified finite part

For $1/10\le p\le1/2$, the [interval checker](verify_fibonacci.py) proves the following upper bounds for $1000(-\lambda I_{2k+3}'')$.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Bound | 192 | 58 | 35 | 12 | 5 | 3 | 2 | 1 |

Their sum is $308$. Adding $600$ from the initial table and $87$ from (8) proves (4).

To reproduce the [recorded run](fibonacci.txt), install `python-flint==0.9.0` and run `python verify_fibonacci.py`. The checker uses Arb ball arithmetic at 96-bit precision. It bisects exact rational endpoints and covers each closed subinterval by a ball. A subinterval passes only when an enclosure of the sum lies strictly below the stated bound. An unresolved subinterval triggers further bisection or a hard failure.

The checker stores each cell by its exact counts of words with each value of $J$, generated by (2). The determinant magnitude is a monomial $p^e q^{2n-e}$ starting at $e=3$. The two matrices increase $e$ by one or three respectively. For numerical stability, evaluate $x\ell_x/\delta$ on the diagonal as $-\phi(\delta/x)$ and off the diagonal as $(1+z)\phi(z)$, with $\phi(v)=\log(1+v)/v$. The first expression increases with its argument and so does the second, by differentiation. The checker encloses these by evaluation at both ends of the argument interval. It uses (6) in full for $k=1,2$ and drops the last nonpositive term for larger levels.

An [integer-only check](fib-integer.md) reproduces these bounds without third-party dependencies. The computer-assisted step is confined to these eight levels. The argument for unlimited length uses (5)–(8).
