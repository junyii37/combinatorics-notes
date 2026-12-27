# A count overlap criterion and multiplicities at most two

**Research draft.** [Combined paper](multiplicities.pdf) · [LaTeX](multiplicities.tex)

For independent $I_i\sim\mathrm{Bin}(n_i,p)$ and positive weights $w_i$, write $H(p)$ for the entropy in nats of $S=\sum_i w_i I_i$. Put $q=1-p$, $\lambda=pq$, $N=\sum_i n_i$. An admissible difference is a nonzero integer vector $v$ satisfying

$$
\sum_i w_i v_i=0,\qquad |v_i|\le n_i.
$$

Let $r$ be the dimension of the real span of these differences, and let $k$ be the number of groups.

**Theorem.** If $r\le1$ and $n_i\le2$ for each group, then $H$ is strictly concave on $[0,1]$, with no bound on $k$. In fact only groups occurring with a nonzero coordinate in an admissible difference need the multiplicity restriction.

We also give a sufficient condition without either restriction. An [earlier collision criterion](https://github.com/junyii37/combinatorics-notes/blob/main/05-entropy/sparse.md) counts representations by individual bit configurations. Here we measure overlap between the distributions of the binomial counts. Exchanging bits within groups leaves these counts fixed.

## 1. A general test

Write $\pi_{n,p}$ for a binomial mass function and choose upper bounds $b(n,h)$ valid for all $0<p<1$ such that

$$
\sum_{x=0}^{n-h}\sqrt{\pi_{n,p}(x)\pi_{n,p}(x+h)}\le b(n,h).
$$

One always has $b(n,h)=e^{-h^2/(2n)}$ as an option. Indeed write each summand as $e^{-th/2}\sqrt{\pi_{n,p}(x)e^{-tx}\pi_{n,p}(x+h)e^{t(x+h)}}$ and apply Cauchy–Schwarz. The result is bounded by $e^{-th/2+nt^2/8}$, using the centered binomial moment generating function at $t$ and $-t$ as in [the moment estimates](many-repetitions.md). Take $t=2h/n$.

From every pair $\{v,-v\}$ of admissible differences take one representative. Put $g(v)=\gcd_i |v_i|$ and

$$
B=\sum_v\frac{\|v\|_1^2}{g(v)+1}\prod_i b(n_i,|v_i|).
$$

Then

$$
-\lambda H''(p)\ \ge\ k-r-B\log(4+N^2/B).
\tag{1}
$$

At $B=0$ take the logarithmic term to be zero.

To prove this, sample an independent copy $\widetilde I$ of the vector of counts **conditionally on** $S$. For $i,j$ let

$$
A_{ij}=\frac12\mathbb E[|I_i-\widetilde I_i|\,|I_j-\widetilde I_j|\mid S],
\qquad A=\sum_{i,j}A_{ij}.
$$

We first show $\mathbb E A\le B$. Let $P_x=\Pr(I=x)$. If $x$ and $x+v$ give the same sum $s$, the segment between them contains all $g(v)+1$ lattice points $x+jv/g(v)$ with $0\le j\le g(v)$. Each is in the count box and gives $s$. Along that segment the product of binomial probabilities is log-concave, by log-concavity in each coordinate. Its geometric interpolation between the endpoint masses is a lower bound. Pairing opposite positions in the interpolation gives

$$
\Pr(S=s)\ge(g(v)+1)\sqrt{P_x P_{x+v}}.
$$

The unconditional probability of the ordered draw $(x,x+v)$ is $P_x P_{x+v}/\Pr(S=s)$. Summing the resulting bound over $x$ gives a product of the displayed binomial overlaps divided by $g(v)+1$. The two orientations cancel the factor $1/2$ in $A$, proving $\mathbb E A\le B$.

Use the [posterior curvature identity](two-weights.md). The sum of its diagonal terms is at least $k-r$ by the projection argument in [Section 1 of the multiplicity bound](many-repetitions.md). For distinct groups the covariance $\delta$ of any two specified bits satisfies $n_i n_j|\delta|\le A_{ij}$. For a within-group pair with positive covariance, $n_i(n_i-1)\delta\le\operatorname{Var}(I_i\mid S)=A_{ii}$. Within-group pairs with nonpositive covariance never have positive cost.

Let $a\le b$ be the two off-diagonal product probabilities and $u,v$ those at $(1,1)$ and $(0,0)$. With $C_+=\max(C,0)$, the conditional pair cost satisfies

$$
C_+\le
\begin{cases}
2\delta,&\delta>0,\\
\Delta\log(1+\Delta/(2a)),&\delta=-\Delta<0.
\end{cases}
\tag{2}
$$

For the first line use $D(y-\delta,y)\le\delta$ for each of the two positive terms. For the second line we may take both means to be nondegenerate. Then $ab=uv\ge\Delta^2$ by feasibility, and $a\ge\Delta^2$. By concavity of the logarithm,

$$
D(a+\Delta,a)=\int_0^\Delta\log(1+t/a)\,dt
\le\Delta\log(1+\Delta/(2a)).
$$

The other positive term is at most $\Delta^2/(2b)$ by $\log(1+x)\le x$. The sum of the two subtracted terms is at least

$$
\frac{\Delta^2}2\left(\frac q{pu}+\frac p{qv}\right)
\ge\frac{\Delta^2}{\sqrt{uv}}\ge\frac{\Delta^2}{b},
$$

using $D(y-\Delta,y)\ge\Delta^2/(2y)$. This proves (2).

Since $a\ge\Delta^2$, the second line is at most $\Delta\log(1+1/(2\Delta))$. As $|\delta|\le1/4$ and $\log8>2$, both cases give $C_+\le|\delta|\log(4+1/|\delta|)$. Consequently the total cost of an ordered group pair is at most $A_{ij}\log(4+n_i n_j/A_{ij})$. This uses monotonicity of $x\log(4+y/x)$ in both variables, with extension by zero at $x=0$. Summation and the concavity of $\log$ bound the total by $A\log(4+N^2/A)$. Taking expectations and applying concavity and monotonicity in $A$ proves (1).

For instance, put $m=\max_i n_i$. A sufficient condition is that every admissible difference satisfy

$$
\sum_i\frac{v_i^2}{n_i}\ge 8\log N+2r\log(2m+1).
$$

Indeed, projection onto a suitable set of $r$ coordinates is injective on the span of the differences. There are at most $(2m+1)^r$ signed differences. Using $g(v)+1\ge2$, $\|v\|_1\le N$ and the exponential overlap estimate gives $B\le1/(4N^2)$. For $N\ge2$ the loss in (1) is then at most $\log(4+4N^4)/(4N^2)<1$ and $k-r\ge1$. In particular, for a single primitive direction supported on all $k$ groups, the condition holds as soon as $k/m\ge8\log N+2\log(2m+1)$. This covers any fixed bound on multiplicities as the number of active groups grows.

## 2. One direction and multiplicities at most two

Assume $r=1$. All differences are integer multiples of one primitive integer vector $\ell$. Coordinates where $\ell_i=0$ are determined by $S$ and can be split off. In fact the observed sum is equivalent to knowing those counts together with the sum over the remaining coordinates. The two parts are independent. Each separated binomial has normalized negative curvature at least one by the posterior identity, since its within-group covariances are nonpositive and its count is observed. This also proves the case $r=0$.

Henceforth use $k\ge2$ for the number of remaining groups. Put $L=\sum_i|\ell_i|$ and $M=\operatorname{Var}(T\mid S)$ where the count vector on each fibre has the form $x+T\ell$. The overlap argument gives

$$
\mathbb E M\le\sum_{h\ge1}\frac{h^2}{h+1}\prod_i b(n_i,h|\ell_i|),
$$

where the sum runs over feasible multiples. Write $V$ for any positive upper bound on $\mathbb E M$. For different groups we have $n_i n_j\delta=\ell_i\ell_j M$. The contribution of all ordered pairs within group $i$ is at most $2\ell_i^2 M$ by (2).

Assume $n_i\le2$ throughout. Let $a,b$ be the sums of $|\ell_i|$ on the two signs, so $a+b=L$. Let $N_+,N_-$ be the sums of the multiplicities on these signs. By (2) and concavity in $M$, the expected total cost over all ordered bit pairs is at most

$$
2(L^2-2ab)V+2ab V\log\left(1+\frac{N_+N_-}{2ab V}\right).
\tag{3}
$$

Indeed the logarithmic part is obtained by Jensen over opposite signs with weights $|\ell_i\ell_j|$, followed by Jensen in $M$. For any $d>0$, $M\log(1+d/M)$ increases and is concave in $M$. To conclude strict concavity of entropy it suffices to bound this total cost strictly below $k-1$.

For $n=1$ the shift-one overlap is $\sqrt{\lambda}\le1/2$. For $n=2$ the shift-one and shift-two overlaps are $\sqrt{2\lambda}\le1/\sqrt2$ and $\lambda\le1/4$. With $c$ the number of coordinates where $|\ell_i|=2$, we have $L=k+c$ and may take

$$
V=\begin{cases}
2^{-1-k/2}+\tfrac43\,4^{-k},&c=0,\\
2^{-1-(k+3c)/2},&c>0 .
\end{cases}
\tag{4}
$$

The second term in the first line allows for a multiple of size two. If $c>0$ only the primitive shift is possible.

## 3. Checking all sizes

### Unit steps

Suppose $c=0$. When $k\le8$ the [unit-relation theorem](unit-relation.md) applies, since both signs must occur. For $k\ge9$ we may enlarge $V$ in (4) to $(51/100)2^{-k/2}$ since $(4/3)2^{-3k/2}<1/100$. As $N_+\le2a$ and $N_-\le2b$, the logarithm in (3) is bounded by $\log(1+2/V)$. This upper bound exceeds $2$, so $2ab\le k^2/2$ gives an upper bound on (3) of

$$
k^2 V[1+\tfrac12\log(1+2/V)]
\le k^2\frac{51}{100}2^{-k/2}\left(2+\frac{3k}{16}\right).
$$

Here $1+2/V\le5\cdot2^{k/2}$, $\log5<2$ and $\log2<3/4$. The right side is below eight at $k=9$ and decreases thereafter by the ratio bound $(10/9)^3/\sqrt2<1$.

### A step of size two

Suppose $c>0$. Each conditional support contains at most two points, separated by $\ell$ if distinct. Groups with $|\ell_i|=1$ have no positive internal cost. In fact a group of size two then takes a fixed count or two adjacent counts, so $P_{00}P_{11}=0$ for its bits. For $|\ell_i|=2$ the two bits are equal on any two-point fibre and have covariance $M$. Their two ordered pairs cost at most $4M$ by (2), also valid on one-point fibres. The coefficient on the linear part of (3) therefore decreases by $2(k-c)+4c=2L$.

For opposite signs, the two-point support also improves the logarithm in (3). On a fibre $\{x,x+\ell\}$ let $t$ be the conditional mass at $x+\ell$. Thus $M=t(1-t)$. If $\ell_i>0>\ell_j$, put $d_{ij}=|\ell_i\ell_j|/(n_i n_j)$ and $\Delta=-\delta_{ij}=d_{ij}M$. Write $r_i,r_j$ for the conditional bit means in the two groups. Then

$$
r_i(1-r_j)\ge d_{ij} t^2,\qquad (1-r_i)r_j\ge d_{ij}(1-t)^2.
$$

Indeed $I_i\ge\ell_i$ and $n_j-I_j\ge|\ell_j|$ at $x+\ell$. At $x$ we have $n_i-I_i\ge\ell_i$ and $I_j\ge|\ell_j|$. Hence both off-diagonal products are at least $d_{ij}M^2=\Delta M$. The logarithmic bound in (2) gives

$$
C_+\le\Delta\log(1+1/(2M)).
$$

Summing and applying Jensen once more gives the improved upper bound

$$
2(L^2-L-2ab)V+2ab V\log\left(1+\frac{1}{2V}\right).
\tag{5}
$$

For $k\ge3$ put $s=k+3c\ge6$ so $V=2^{-1-s/2}$. As $2<\log(1+2^{s/2})\le3s/8+1/8$ and $2ab\le L^2/2$, (5) is at most

$$
\frac{L^2 V}{16}D,\qquad D=17+3s-\frac{32}{L}.
$$

At fixed $k$ this decreases with $c$. Indeed $L\ge4$, $D\ge27$ and a unit increase in $c$ adds $9+32/[L(L+1)]<11$ to $D$. The ratio is at most $(5/4)^2(38/27)/\sqrt8<1$.

When $c=1$ we have $k=L-1$, $s=L+2$ and

$$
\frac{L^2D}{k-1}=3L^2+29L+26+\frac{52}{L-2}.
$$

Increasing $L$ by one raises the polynomial part by a factor at most $4/3$, since $3L^2+11L-70\ge0$ for $L\ge4$. The fraction decreases and $V$ gains a factor of $1/\sqrt2$. Thus the cost bound divided by $k-1$ decreases. At $k=3,c=1$ the bound itself is $27/16<2$.

Finally $k=2,c=1$ forces the direction $(2,-1)$ up to order and sign. Count pairs $x,x+\ell$ of masses $P,Q$ contribute $PQ/(P+Q)$ to $\mathbb E M$. With multiplicities $(2,1)$ the only pair joins $(0,1)$ to $(2,0)$ and gives $\lambda^2$. With multiplicities $(2,2)$ there is also a pair joining $(0,2)$ to $(2,1)$. Together the two pairs give

$$
2\lambda^2\left(\frac q{2-p}+\frac p{1+p}\right)
=2\lambda^2\frac{1+2\lambda}{2+\lambda}\le1/12 .
$$

Thus $V=1/12$ suffices in either case. The bound (5) is now $(1+\log7)/3<1$, as required. This proves the theorem.

The [rational checker](check_group_overlap.py) verifies the scalar constants above. As a separate check it also verifies (5) is below $k-1$ directly on all 117 triples with $3\le k\le8$, $1\le c<k$ and $1\le a\le L/2$, $b=L-a$. It replaces $\sqrt2$ by $14142/10000$ in the denominator of $V$, then tests $\log x<t$ by $\sum_{j=0}^{23}t^j/j!>x$ for $t>0$. Run `python3 -ESB check_group_overlap.py` and compare with the [reference output](group-overlap.txt).

The additional [regression tests](check_count_fibres.py) compare the pair estimates with direct differentiation for 284 examples on two to four active groups. Run `python3 -ESB check_count_fibres.py` and compare with the [reference output](count-fibres.txt). These examples have no role in the proof.
