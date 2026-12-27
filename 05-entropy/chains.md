# Concavity of each entropy increment with variable Fibonacci recurrences

**Research draft with a computer-assisted step.** For [the weighted Bernoulli entropy question](https://mathoverflow.net/a/515134), consider an increasing sequence of weights. At each step either choose a weight greater than all previous weights combined or choose the sum of a final segment of at least two previous weights. The segment lengths can vary arbitrarily. For example $1,2,3,6,9,18,27$ uses successive segment lengths $2,3,2,3,2$ after the first two terms.

**Theorem.** Let $X_j$ be independent Bernoulli variables of parameter $p$, let $w_1>0$, and suppose for every $j\ge2$ that either
$$
w_j>\sum_{l<j} w_l
\quad\text{or}\quad
w_j=\sum_{l=j-d_j}^{j-1}w_l\quad\text{for some }2\le d_j\le j-1 .
\tag{1}
$$
Write $H_N$ for entropy in nats of $\sum_{j=1}^N w_j X_j$, set $H_0=0$ and $\lambda=p(1-p)$. Then
$$
-\lambda (H_N-H_{N-1})''\ge 1/8\quad (0<p<1).
\tag{2}
$$
In particular every entropy increment is strictly concave on $[0,1]$, and $-\lambda H_N''\ge2+(N-2)/8$ for $N\ge2$ since the first two increments are binary entropy $h$.

The fixed order $d_j=d$ after $d$ initial terms satisfying the strict inequality in (1) includes all multinacci orders $d\ge2$. For $\beta\in(1,2)$ with $\sum_{l=1}^d \beta^{-l}=1$, take $w_j=\beta^{j-1}$. The first $d$ inequalities follow by taking proper partial sums in the identity. Reversal and rescaling identify the rate $G=\lim_N H_N/N$ with the Garsia entropy in nats per digit for powers of $\beta^{-1}$. The limit exists since $H_{m+n}\le H_m+H_n$ by independence and scaling. Thus $G-h/8$ is concave by a pointwise limit, and $G$ is strictly concave.

## 1. A single chain of endpoints

Let $S_{i:j}=\sum_{l=i}^j w_l X_l$ and $H_{i:j}=H(S_{i:j})$, zero on empty intervals. Set $I_{i,j}=I(X_j;X_i\mid S_{i:j})$ for $i<j$. Fixing an endpoint translates the shorter sum. Independence and the entropy formula for conditional mutual information give
$$
I_{i,j}=H_{i+1:j}+H_{i:j-1}-H_{i+1:j-1}-H_{i:j}.
$$
Telescoping over $i$ shows
$$
H_j-H_{j-1}=h-\sum_{i<j} I_{i,j}.
\tag{3}
$$

At a sum $s$ take the unnormalized table $C_{i,j}(s)$ with cells $\Pr(S_{i:j}=s,X_j=a,X_i=b)$ in row $a$ and column $b$, ordered $0,1$. Write $T$ for its mass, $r_a,c_b$ for row and column masses. Its contribution is
$$
D(C)=\sum_{a,b:\,x>0} x\log\frac{xT}{r_a c_b},\qquad x=C_{ab}.
$$
Only nonsingular tables contribute.

For the first option in (1) there are no nonsingular tables ending at $j$. For the second option put $d=d_j$ and $m=j-d$, calling $m$ the parent of $j$. If $i>m$ there are again none. For $i=m$ there is exactly one, at the sum $w_j$,
$$
E_d=\begin{pmatrix}0&p^d q\\p q^d&0\end{pmatrix},\qquad q=1-p.
$$
For $i<m$ we claim that each nonsingular table on $[i,m]$ produces exactly two on $[i,j]$, by left multiplication by the matrices
$$
L_d=\begin{pmatrix}q p^{d-1}&q p^{d-1}\\0&q^d\end{pmatrix},\qquad
R_d=\begin{pmatrix}p^d&0\\p q^{d-1}&p q^{d-1}\end{pmatrix}.
\tag{4}
$$

Indeed $\sum_{l=1}^{b-2}w_l<w_b$ by induction since $w_b\ge w_{b-1}+w_{b-2}$ for $b\ge3$. Write $A=\sum_{l=i}^{m-1} w_l$. Both last-bit values require $s=w_j+t$ with $0\le t\le A$. Since $w_{m+1}>A$, the intervening bits $m+1,\ldots,j-1$ are all zero if $X_j=1$ and all one if $X_j=0$, the latter by counting omitted weights. The sums required of $[i,m]$ are therefore $t$ and $w_m+t$ respectively.

For $t\le A-w_m$ the first sum forces $X_m=0$. Its mass at fixed $X_i$ is $q/p$ times the $X_m=1$ mass for the second sum. This gives $L_d C_{i,m}(w_m+t)$. For $t\ge w_m$ the second sum forces $X_m=1$ and one gets $R_d C_{i,m}(t)$. These outer ranges are disjoint since $A<2w_m$, and each covers every nonsingular parent once. In between, the two sums leave the identical residual sum $t$ upon removing $X_m$, giving a singular table. This proves (4).

In (3), only ancestors of $j$ can therefore contribute. For fixed $j$ there is at most one ancestor at each distance $k+1$ counted in steps toward the parent. In forward order let the successive gaps on this path be $d_0,\ldots,d_k$. Its tables are $E_{d_0}$ followed by all $2^k$ choices of (4) for the remaining gaps. Put
$$
M=\sum_{l=0}^k d_l=2(k+1)+e,\qquad n=M+1,\qquad W=M-k-1=k+1+e .
$$
Here $n$ is the number of bits and $e\ge0$ is the excess over the shortest possible path. In each table all counts of ones lie within an interval of width $W$. The initial width is $d_0-1$ and each new matrix adds either $0,d-1$ or $1,d$ to the old counts, increasing the width by at most $d-1$.

## 2. An integral bound on curvature

All nonsingular tables have negative determinant and $|\det C|$ is a monomial $p^l q^{2n-l}$. Define
$$
Z(C)=\frac{|\det C|}{\sqrt{r_0 r_1}}.
$$
We first show
$$
-\lambda^2 D(C)''\le (n/4+5W^2/4)\,D(C),
\qquad D(C)\le 2\log 2\, Z(C).
\tag{5}
$$

For the first inequality compare each cell $x$ with $y=r_a c_b/T$. We have $|x-y|=|\det C|/T$. Taylor's formula for $x\log x$, with the linear terms canceled by the matching margins, gives
$$
D(C)=\sum_{\text{cells}}\int_0^1
 \frac{(1-t)|\det C|^2}{T\,Y(t)}\,dt,
\qquad Y(t)=(1-t)r_a c_b+t xT.
$$
If $x=0$ the factor $1-t$ cancels. All integrands can therefore be differentiated twice on every compact subinterval of $0<p<1$.

Use $\theta=\log(p/q)$, so $\partial_\theta=\lambda\partial_p$. For a homogeneous sum $P=\sum_j A_j p^j q^{s-j}$ of degree $s$ with nonnegative coefficients, one has $\partial_\theta^2\log P=V_P-s\lambda$, where $V_P$ is the variance of $j$ with probabilities proportional to the terms. For an integrand $f$ and $g=\partial_\theta\log f$ this gives
$$
\partial_\theta g=-n\lambda-V_T-V_Y,\qquad
-\lambda^2 f''/f=n\lambda+V_T+V_Y+(q-p)g-g^2 .
$$
Indeed the numerator monomial has degree $4n$ and the two denominator degrees are $n,2n$. The exponent widths in $T,Y$ are at most $W,2W$. Since the variance of a variable in an interval is at most one quarter of the squared width, completing the square in $g$ proves the first bound of (5).

For the second, the two conditional laws of the column given the row have total variation distance $\tau=|\det C|/(r_0 r_1)$. They share a common subprobability measure of mass $1-\tau$, obtained by taking coordinatewise minima. One can first flip an independent coin of parameter $\tau$. On failure use the common part, on success the appropriate residual law, with each part normalized when it has positive mass. Revealing this coin bounds the mutual information by $\tau h(u)$, where $u=r_0/T$. Consequently
$$
D(C)\le T\tau h(u)=Z(C)\frac{h(u)}{\sqrt{u(1-u)}}\le2\log 2\,Z(C).
$$
For the last inequality set $v=|2u-1|$. The difference $(\log2)\sqrt{1-v^2}-h((1+v)/2)$ vanishes at $0,1$. At $v=\tanh t$, $t>0$, its derivative in $v$ has the sign of $t/\sinh t-\log2$, changing exactly once from positive to negative.

## 3. A contraction uniform in the gap sequence

For a matrix pair (4) and $u=r_0/T$, direct substitution shows
$$
\frac{Z(L_d C)+Z(R_d C)}{Z(C)}
=\lambda^{(d-1)/2}\big(q\sqrt u+p\sqrt{1-u}\big)
\le \lambda^{(d-1)/2}\sqrt{1-2\lambda}.
$$
Since $Z(E_{d_0})=\lambda^{(d_0+1)/2}$, summing over one path gives
$$
\sum_C Z(C)/\lambda\le \lambda^{W/2}(1-2\lambda)^{k/2}.
$$
This increases in $\lambda\le1/4$ because $W\ge k$. By (5) and $\log2<7/10$, a path at level $k$ contributes at most
$$
(-\lambda I_{i,j}'')_+
\le (0.35 n+1.75 W^2)\lambda^{W/2}(1-2\lambda)^{k/2}
\le B(k,e):=(0.7n+3.5W^2)2^{-M+k/2}.
\tag{6}
$$

For $p\le1/100$ the middle expression is bounded by $(0.35n+1.75W^2)10^{-W}$. This starts at $0.28$ for $k=e=0$ and is multiplied by at most $0.4$ upon increasing either $k$ or $e$ by one. Hence the sum over all ancestors is below $1/2$. By symmetry only $1/100\le p\le1/2$ remains.

For $W\ge3$ the bound $B(k,e)$ decreases with $e$ since $(W+1)^2/(2W^2)<1$. For $k\ge9$ we sum $B(k,0)$, whose first term is below $0.008$ and whose successive ratios are bounded by $(11/10)^2/(2\sqrt2)<0.43$. The entire tail is below $0.015$.

## 4. Finite verification

The following bounds hold for all paths at the indicated levels.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Largest $e$ checked by computer | 6 | 7 | 8 | 9 | 8 | 7 | 6 | 5 | 4 |
| Upper bound for $1000(-\lambda I_{i,j}'')$ | 598 | 180 | 45 | 12 | 7 | 5 | 4 | 3 | 2 |

Above each cutoff, substituting the next integer $e$ into (6) gives a value below the stated bound divided by $1000$, and monotonicity handles the rest. For the finite cases the [checker](verify_chains.cpp) generates all ordered gap lists by distributing at most the specified excess over $k+1$ positions. It stores each table as exact counts of words by numbers of ones, using (4). The exponent of $p$ in the absolute determinant starts at $d_0+1$ and increases by $d-1$ or $d+1$. See the [recorded run](chains.txt).

The checker uses the [exact curvature identity in Section 3](fibonacci.md). In brief, set $\delta=|\det C|/T$, $\alpha_x=\lambda^2 x''/x$, and let $\mu_x,\mu_{r_a},\mu_{c_b},\mu_T$ be conditional means of the number of ones in a cell, row, column, or table. Then
$$
\begin{aligned}
-\lambda^2 D''={}&-\sum_{x>0}x\alpha_x\log(xT/(r_a c_b))
-2\delta(\mu_{r_0}-\mu_{r_1})(\mu_{c_0}-\mu_{c_1})\\
&-\sum_{x>0}x(\mu_x-\mu_{r_a}-\mu_{c_b}+\mu_T)^2 .
\end{aligned}
$$
The checker omits the nonpositive last term for $k>4$. Each word with $j$ ones contributes its mass times $(j-np)^2-jq^2-(n-j)p^2$ to $x\alpha_x$. The logarithm on the diagonal equals $-\log(1+\delta/x)$, off the diagonal $\log(1+|\det C|/(r_a c_b))$.

Use IEEE 754 binary64 arithmetic with round-to-nearest, gradual underflow and separate operations, as on the tested x86-64 system. Keep assertions enabled.

```sh
g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math verify_chains.cpp -o /tmp/verify_chains
/tmp/verify_chains
```

Every elementary operation on a bound is rounded out by one adjacent representable number. The comparison threshold is an exact integer. Bisection starts from a closed interval containing $[1/100,1/2]$ and the two children share the same floating-point midpoint. Any unresolved interval below the minimum width aborts the program.

For the logarithm the checker uses powers of two to reduce to $\log(1+x)$ with $-0.01\le x\le1.01$. Set $y=x/(2+x)$ and $z=y^2$. The first six terms of $\operatorname{atanh}(y)/y$ give
$$
\log(1+x)=2y\left(\sum_{j=0}^5\frac{z^j}{2j+1}+\eta z^6\right),\qquad
0\le\eta\le\frac1{13(1-z)}<0.1 .
$$
The two constants enclosing $\log 2$ can be checked by the same series at $y=1/3$ through degree $29$, bounding the remaining geometric tail. There are no calls to a floating-point logarithm.

The independent [exact checks](check_chains.py) verify the cutoffs, tail, logarithm constants and count of 7,644 gap lists. They also compare the endpoint recurrences with direct weighted-sum enumeration for every choice of recurrence steps through length eight, taking the strict option to mean one greater than the preceding total. See the [output](chain-checks.txt). These short tests do not replace the proof of the recurrence.

The nine bounds sum to $856$. With the tail, the sum of positive parts in (3) is below $0.856+0.015<7/8$. Since $-\lambda h''=1$, this proves (2).
