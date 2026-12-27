# Higher-order Fibonacci sums and multinacci entropy rates

**Research draft.** The [Fibonacci argument](fibonacci.md) extends to every higher order. This gives another family in the [weighted-sum entropy question](https://mathoverflow.net/a/515134). The proof below is computer-assisted for orders three through nine and analytic for all higher orders.

**Theorem.** Let $d\ge3$. Take positive weights $w_i$ with
$$
w_j>\sum_{i<j}w_i\quad(1\le j\le d),\qquad
w_j=\sum_{i=j-d}^{j-1} w_i\quad(j>d).
$$
Use natural logarithms and independent Bernoulli variables $X_i$ of common parameter $p$. Write $S_N=\sum_{i=1}^N w_i X_i$, $H_N=H(S_N)$, $q=1-p$, $\lambda=pq$. Then
$$
-\lambda H_N''(p)\ge N-\frac{47}{50}(N-d)_+\qquad (0<p<1).
$$
The limit $G_d=\lim H_N/N$ exists and $G_d-3h/50$ is concave on $[0,1]$, with $h$ binary entropy. In particular every $H_N$ and the rate $G_d$ are strictly concave.

This applies to $w_i=\beta^{i-1}$ for the multinacci root $\beta\in(1,2)$ satisfying $\sum_{j=1}^d\beta^{-j}=1$. The first $d$ weights obey the strict inequalities by taking proper partial sums in this identity. Reversal and rescaling identify the limit with the Garsia entropy in nats per digit for powers of $\beta^{-1}$.

## 1. Endpoint tables

Use the conditional mutual information $I_n=I(X_n;X_1\mid S_n)$ and tables $C_n(s)$ from [the Fibonacci argument](fibonacci.md). Write $T_i=\sum_{l=1}^i w_l$. The weights are increasing, and $T_{i-2}<w_i$ for $i\ge2$ by induction, since $w_i\ge w_{i-1}+w_{i-2}$ for $i\ge3$.

There are no nonsingular tables for $2\le n\le d$. At $n=d+1$ there is just
$$
C=\begin{pmatrix}0&p^d q\\p q^d&0\end{pmatrix}.
$$
For $n>d+1$ put $m=n-d$. Both values of $X_n$ occur only at $s=w_n+t$ with $0\le t\le T_{m-1}$ because $T_{n-1}=w_n+T_{m-1}$. As $w_{m+1}>T_{m-1}$, the bits in positions $m+1,\ldots,n-1$ are forced. They are all zero if $X_n=1$, and all one if $X_n=0$, the latter by counting omitted weights. Thus the first $m$ bits have to sum to $t$ or $w_m+t$, respectively.

For $t\le T_{m-1}-w_m$ the first sum forces $X_m=0$. For $t\ge w_m$ the second forces $X_m=1$. These ranges are disjoint since $T_{m-1}<2w_m$. Between them both lower sums leave exactly the same residual sum $t$ after removing $X_m$, so the table is singular. In the two outer ranges the same computation as for [order two](fibonacci.md) gives $L C_m(w_m+t)$ or $R C_m(t)$, respectively, where
$$
L=\begin{pmatrix}q p^{d-1}&q p^{d-1}\\0&q^d\end{pmatrix},
\qquad
R=\begin{pmatrix}p^d&0\\p q^{d-1}&p q^{d-1}\end{pmatrix}.
\tag{1}
$$
Each range covers every nonsingular parent once. Therefore the only nonzero $I_n$ occur at $n=d(k+1)+1$, $k\ge0$, with $2^k$ tables at level $k$.

Every consecutive block satisfies the same hypotheses. For the first $d$ terms of such a block the strict inequalities hold because each new recurrence sum contains at least one weight before the block whenever the original first-$d$ assumption no longer applies. By the same entropy identity and induction as for order two,
$$
H_N=Nh-\sum_{k\ge0:\ d(k+1)<N}(N-d(k+1))I_{d(k+1)+1}.
$$
The first differences decrease and are nonnegative by conditioning on the last bit. Thus $G_d$ exists. For both claims it suffices to prove
$$
\sum_{k\ge0}(-\lambda I_{d(k+1)+1}'')_+\le47/50.
\tag{2}
$$
Indeed after the finite curvature estimate one passes to a pointwise limit of concave functions $H_N/N-3h/50$.

## 2. Uniform bounds

Assume $p\le q$ by reflection. Let $u$ be the fraction of mass in row zero and let $\delta$ be the absolute determinant divided by total mass. Put $v=(p/q)^{d-1}\le1$. Initially
$$
u=\frac v{1+v},\qquad
\frac\delta\lambda=\frac{\lambda^{d-1}}{p^{d-1}+q^{d-1}}\le\min(p^{d-1},2^{-d}),
$$
using convexity for the second bound. Under (1) the new fractions are $v/(v+1-u)$ and $vu/(1+vu)$, preserving $0\le u\le v$. Moreover
$$
\frac{\delta_L+\delta_R}{\delta}
=\frac{q^d v}{v+1-u}+\frac{p^d}{1+vu}
\le q p^{d-1}+p^d=p^{d-1}.
$$
At level $k$ with $n=d(k+1)+1$, set $M=\sum\delta/\lambda$. We have
$$
M\le\min(p^{(d-1)(k+1)},\, 2^{-d-(d-1)k}).
$$
The [curvature identity and tail estimate](fibonacci.md) apply to every nonsingular endpoint table. All counts lie in $[1,n-1]$. Bounding their width by $n$ gives
$$
(-\lambda I_n'')_+
\le M\left(2(n-1)(n-2)+\tfrac n2(1+n\log(1/p))+2n^2\right).
\tag{3}
$$
For $a\ge2$, $p^a\log(1/p)$ increases on $0<p\le1/2$. Using the first bound for $M$ on the logarithmic term and the second elsewhere thus allows $\log(1/p)$ in (3) to be replaced by $2\log2$ with prefactor $2^{-d-(d-1)k}$. Since $n\ge4$ and $n\le4d(k+1)/3$, this gives
$$
(-\lambda I_n'')_+\le 5n^2 2^{-d-(d-1)k}
\le9d^2(k+1)^2 2^{-d-(d-1)k}.
\tag{4}
$$

* For $d\ge10$ the entire sum in (4) is at most $\frac{900}{1024}\sum_{k\ge0}(k+1)^2/512^k<0.89$.
* For all $d\ge3$ the part starting at $k=6$ is at most $\frac{81}8\sum_{k\ge6}(k+1)^2/4^k=183/1024<0.179$.
* For $p\le1/12$, using $p^{(d-1)(k+1)}$ throughout (3) and $\log12<5/2$ gives a bound $6n^2 12^{-(d-1)(k+1)}\le11d^2(k+1)^2 12^{-(d-1)(k+1)}$. Its sum is at most $\frac{99}{144}\sum_{k\ge0}(k+1)^2/144^k<0.71$.

In each line the majorant decreases with $d$ in the indicated range.

## 3. Verified remainder

For $3\le d\le9$ and $1/12\le p\le1/2$ the [checker](verify_multinacci.py) gives the following common upper bounds.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- | --- |
| Upper bound on $1000(-\lambda I_{d(k+1)+1}'')$ | 560 | 120 | 40 | 20 | 10 | 5 |

Run `python verify_multinacci.py` with `python-flint==0.9.0` to reproduce [the record](multinacci.txt). The checker uses the same 96-bit Arb curvature routine as [the Fibonacci checker](verify_fibonacci.py). It starts with the table at $d+1$ and shifts the counts of ones according to (1). The exponent of $p$ in the absolute determinant starts at $d+1$ and increases by $d-1$ or $d+1$, respectively. Every closed parameter interval is certified by enclosure, with rational bisection on failure.

The six bounds sum to $755$. Adding the tail gives $0.755+0.179<47/50$, proving (2).

A [second checker](verify_multinacci_integer.py) uses the [integer method](fib-integer.md) with the two shifts from (1), starting the verification at level zero. Run `python3 -ESB verify_multinacci_integer.py` for the [2,004 intervals](multinacci_integer.txt). This proof route needs only the Python standard library.
