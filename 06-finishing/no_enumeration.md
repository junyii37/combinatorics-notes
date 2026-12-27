# A proof variant without graph enumeration

The [tree theorem](README.md) can be proved without generating any graphs. This variant still uses two exact checks of real-variable inequalities. It gives the needed changes to the proofs for [stars](covariance.md) and [nonstars](nonstar.md).

## Two elementary reductions

By the [sibling argument](extension.md), all leaves in a putative counterexample belong to nontrivial added components without universal vertices. Each component has minimum degree at least two by the [degree argument](sparse.md). Thus it has at least four vertices, with equality only for a four-cycle.

**The four-cycle.** Label its vertices $0,1,2,3$ in cyclic order. From the inclusion-exclusion formula in [Section 5](extension.md) we obtain

$$
e^{4t}\big(q_{20}(t)-q_{10}(t)\big)
=\frac17 e^{13t/7}-\frac14 e^t+\frac16 e^{2t/3}-\frac1{33} e^{t/3}.
$$

Indeed for $A=\{0\}$ the vector $r_A$ on $1,2,3$ is $(4,5,4)/7$. For the three pairs containing zero it is constant on the two remaining vertices, equal to $1/2$ for adjacent pairs and $1/3$ for the opposite pair. For a triple the sole remaining vertex has value $1/3$. This gives the displayed coefficients. The right side is positive at zero and has positive derivative for $t\ge0$, since $13/49>1/4+1/99$. This contradicts equality of the two sibling probabilities after averaging over outside completion times. Hence every component has at least five vertices.

**A common rate bound.** In any such component, a vertex $v$ of added degree $d_v$ satisfies

$$
\lambda_v\ge 1+\frac{d_v}2+\frac1{10}\ge\frac{21}{10}.
$$

Indeed $\lambda_v$ is the effective conductance to $c$ by the hitting-potential formula in [Section 1](covariance.md). Since the component is connected and $v$ is not universal, retain an edge $ij$ from a neighbour $i$ of $v$ to a non-neighbour $j$, and delete every added edge other than $ij$ and those incident to $v$. This can only decrease conductance by the Dirichlet principle. Besides the direct edge to $c$, there are $d_v-1$ ordinary branches of conductance $1/2$, and the branch through $i$ has conductance $3/5$.

## Stars

Use the argument through (5) in [the covariance proof](covariance.md) for either side of the race. The preceding rate bound applies on both sides, including in a disconnected union. With the same increase of $\gamma$ to at least one, $x\ge21\gamma/10$. We prove

$$
aT+2(1-a)Q\le C,\qquad a=\frac{10}{21\gamma},\qquad C=\frac{281}{500}.
$$

Since the star has $N\ge10$ leaves, the [two-density inequality](geometry.md) now gives the contradiction
$(5/8)/C=625/562>10/9\ge N/(N-1)$.

Here are details of the polynomial check. Write $r=1-\sigma\in[1/4,1]$. Then

$$
T=1-e^{-\gamma z},\qquad
Q=\int_0^z e^{-u}\frac{e^{ru}-1}{e^{rz}-1}
            (1-e^{-(\gamma-1+r)u})\,du .
$$

By $2Q\le T$ we may first increase $a$ alone. We may then increase $\gamma$ in $T$ and in the last factor of $Q$. The exponential ratio decreases with $r$ for $0\le u\le z$ by logarithmic differentiation, so we may decrease $r$ there while increasing it in the last factor.

Set $n=20$, $v=e^{-z/n}$ and $J_k=n(1-v^k)/k$. On a rectangle

$$
i\le n\gamma\le i+1,\qquad d\le nr\le d+w,
$$

put $A=10n/(21i)$ and $m=i+1+w$. The indicated bounds give

$$
T\le 1-v^{i+1},\qquad
Q\le\frac{v^d}{1-v^d}(J_{n-d}-J_n-J_m+J_{m+d}).
$$

Thus we check nonnegativity on $[0,1]$ of the polynomial

$$
(1-v^d)\big(C-A(1-v^{i+1})\big)
-2(1-A)v^d(J_{n-d}-J_n-J_m+J_{m+d}).
$$

For $n\le i<4n$ take $w=1$ and $n/4\le d<n$. For $4n\le i<13n$ take $d=n/4$ and $w=3n/4$. For $\gamma\ge13$ take $i=13n$, $d=n/4$ and replace $T$ and the final factor of $Q$ by one. This gives a last polynomial with $v^{i+1}$ and the last two $J$ terms removed.

After clearing denominators with a positive multiplier, let $P(v)=\sum p_k v^k$ be one such polynomial of degree $D$. Its coefficients in the Bernstein basis $\binom Dj v^j(1-v)^{D-j}$ multiplied by $D!$ are

$$
b_j=\sum_{k=0}^j p_k\binom jk k!(D-k)!
$$

by the binomial theorem. Nonnegative coefficients suffice. Otherwise split at the midpoint by repeated adjacent averaging. More precisely, set $b^{(0)}=b$ and $b^{(r+1)}_j=b^{(r)}_j+b^{(r)}_{j+1}$. For $r=0,\ldots,D$ the left row uses $2^{D-r}b^{(r)}_0$ in order, and the right row uses $2^{D-r}b^{(r)}_{D-r}$ in reverse order. These are the rows for the half intervals with an additional multiplier $2^D$. Indeed the left row before this multiplier replaces $b_r$ by the average of $b_j$ for $j$ binomial with parameters $r,1/2$. Sampling $r$ itself as a binomial with parameters $D,v$ gives a binomial with parameters $D,v/2$. Reversing the indices gives the right row.

The [integer verifier](verify_covariance_small.py) checks [1,081 polynomials](covariance_small.txt) through degree 285 and depth six.

## Nonstars

Two modifications suffice for [the nonstar proof](nonstar.md).

**A stronger endpoint bound.** In the notation of its Section 2 let $M=\max_i\lambda_i$. Replace $r(p)$ in (4) and thereafter by

$$
r(p,k)=\min\left(\frac{1-k}{2-k},
\frac{2-p/(1-p)-k}{3-k}\right),\qquad k=\frac{h_x}{2M},
$$

and use $q,h_y$ in the reverse orientation. To check this put $s_0=(g+h)/b_0$ in the four-vertex trace. From $g,z\le a_0$ we already have

$$
R(2+s_0)\le1,\qquad R(1-h/b_0)\le1-p/(1-p).
$$

Assume $R>0$. The hitting potential of $v$ is at most $1/2$ at $x,y$, so the current from $v$ is
$\lambda_v\ge b_0+(g+h)/2$. Hence

$$
g/b_0 = R(1+s_0)h_x/b_0\ge Rk(1+s_0)(2+s_0).
$$

Consequently

$$
h/b_0\le s_0-Rk(1+s_0)(2+s_0)
\le (1-k)/R-2+k .
$$

The last inequality uses $s_0\le1/R-2$ and monotonicity on that interval, since the derivative is at least $1-k(2-R)\ge0$ by $k\le1/2$. Combining this bound with $h/b_0\ge0$ and the second inequality for $R$ proves both entries of the minimum.

For the chosen edge, $M=h_x+h_yq\le 3h_x/2$ and $M\le L$. Since both entries decrease with $k$, use $k=1/3$ for the $x$ orientation and $k=(1-A_+)/2$ for the $y$ orientation on a box with upper endpoint $A_+$. The previous corner choices for $p,q$ are unchanged.

**The table.** Use the following bounds in Section 4.

| Maximum degree | $m_0$ | $q_0$ |
|---|---:|---:|
| 2 | $11/5$ | $2/5$ |
| 3 | $13/5$ | $9/20$ |
| 4 | $31/10$ | $6/13$ |
| at least 5 | $7/2$ | $1/2$ |

The cycle argument works for all lengths at least five. For other degrees the lower bounds follow immediately from the common rate bound. To bound $q$ at $x$ write $Y_0,U$ as in Section 4. There is at least one crossing edge. If at least two edges cross then the effective conductance from $Y_0$ to $c$ through $U$ is at least $2/3$, by retaining only two edges and the edges from their ends in $U$ to $c$. The ends in $U$ may coincide. Hence (8) gives $2d(1/2-q)\ge 2q/3$. If only $ij$ crosses with $i\in Y_0$, then $q_i-q_j\ge q_i/2$ by retaining the path $ijc$. From the first-step equation at $i$ we obtain $d(1/2-q_i)\ge q_i-q_j\ge q_i/2$, since $i$ has at most $d-2$ neighbours in $Y_0$. This implies the stronger bound $q\le q_i\le d/(2d+1)$. The table follows.

The [verifier](verify_nonstar_tight.py) differs from the main one only in this table and the bound for $r$. The [recorded run](nonstar_tight.txt) uses 598 boxes.

## Reproduction

~~~sh
python3 -B verify_covariance_small.py > covariance_small.run
diff -u covariance_small.txt covariance_small.run
python3 -B verify_nonstar_tight.py > nonstar_tight.run
diff -u nonstar_tight.txt nonstar_tight.run
~~~
