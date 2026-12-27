# Last discoveries in almost complete graphs

**Research draft for independent review.** In a connected simple graph $H$ let $P_H(x,y)$ be the probability that simple random walk from $x$ discovers $y$ last, counting $x$ at time zero. Call $H$ *determined* if its matrix distinguishes it from all other connected simple graphs on the same labels. Simultaneous permutation of rows and columns then gives the analogous unlabelled result. This is the problem of [Philip Weiss](https://mathoverflow.net/questions/519774).

## 1. Results

**Theorem 1.** If $p=p_n\to1$, then with probability tending to one the random graph $G(n,p)$ is connected and is either complete or determined. More generally for each fixed $\epsilon>0$ and all $p=p_n$ with $np\ge(1+\epsilon)\log n$,
$$
 \Pr\big(G(n,p)\text{ is connected and determined}\big)
 =1-p^{\binom n2}+o(1).
 \tag{1}
$$
In particular if $n^2(1-p)\to\lambda\in[0,\infty)$ the limit is $1-e^{-\lambda/2}$. Under the same lower bound on $np$, if $n^2(1-p)\to\infty$ the limit is one.

The exception in (1) is necessary. The complete graph and the cycle both have the uniform last-vertex law off the diagonal, as in [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505). A [previous argument for sparse random graphs](sparse-recovery.md) covers $p$ bounded away from one. The new issue is that, as $p\to1$, the matrices approach that of the complete graph.

All estimates are uniform over vertices. Write $F$ for the complement of $H$, let $f_i$ be the degree of $i$ in $F$, $F_{ij}$ its adjacency entries, and $b_{ij}=|N_F(i)\cap N_F(j)|$ for $i\ne j$. In bounds, $n^{o(1)}$ permits any subpolynomial factor. In particular a bound of $n^{-a+o(1)}$ is at most $n^{-a+\eta}$ eventually for every fixed $\eta>0$.

**Theorem 2.** The following two conditions on $F$ each suffice for $H$ to be connected and determined for all sufficiently large $n$.

* For some $t=o(n)$ with $t/(\log n)^3\to\infty$, the degrees satisfy $\max_i|f_i-t|=o(t/\log n)$, the maximum codegree is $o(t)$, and for a fixed $c>0$ every cut $U,V\setminus U$ has at least $ct\min(|U|,n-|U|)$ crossing edges in $F$.
* The graph $F$ has at least one edge and $\Delta(F)\le n^{o(1)}$. Either $F$ has an isolated vertex, or the number of minimum-degree vertices of $F$ is at most $n^{o(1)}$.

In the second case the other components can be arbitrary, subject to the degree bound. For example deleting just one edge, or a nonempty matching leaving at least one vertex untouched, already gives uniqueness for sufficiently large orders. The [separate regular-complement result](near_complete.md) handles other cases, including a perfect matching.

Section 9 removes the multiplicity restriction for all nonregular $F$ with $\Delta(F)\le n^{o(1)}$. This extension uses a further cancellation for two starts of the same complement degree at distance at least three in $F$ from the target.

The proof has three ingredients. Differences between rows are bounded accurately enough to detect missing edges. When the complement expands, these differences force a competing graph to retain nearly all edges at each vertex. For very sparse complements a second-order computation first produces just **one** vertex of nearly full degree. We then use a bound for the walk traced on its neighborhood to control every degree.

## 2. A column comparison

Write $P=P_H$, $Z=L_HP$ for the combinatorial Laplacian $L_H$, and $\bar p_y=n^{-1}\sum_xP_{xy}$. Let $\Pi=I-J/n$, where $J$ is the all-ones matrix. Since $L_H=n\Pi-L_F$ and $\|L_F\|\le2\Delta(F)=o(n)$ in either case of Theorem 2, $H$ is connected and
$$
 n(P-\mathbf1\bar p)=(I-L_F/n)^{-1}Z .
 \tag{2}
$$
Here $\bar p$ is a row. For any connected competitor $G$ with $P_G=P$,
$$
 P_{xy}\ \ge\ \frac1{d_G(x)}\sum_{z\in N_G(x)}P_{zy}\qquad(x\ne y).
 \tag{3}
$$
Indeed after the first step, counting $x$ as already seen can only help $y$ be last. In particular, if $xy$ is missing from $G$, all entries on the right are off the diagonal.

If $\delta(G)=n-o(n)$, then $G=H$ eventually. Indeed both graphs have Laplacian gap $n-o(n)$ by the complement bound and satisfy [Theorem 4 of the unequal-degree note](precise.md) with reference degree $n$, lower degree and gap constants $1/2$, and upper degree constant one.

For later use let $\Delta=\Delta(F)$. For $i\ne j$ and $l\ge1$ we have
$$
 |(L_F^l)_{ij}|\le l(2\Delta)^{l-1}.
 \tag{4}
$$
This follows by telescoping against the diagonal matrix of degrees. Each term has an adjacency factor with entries at most one between two matrices bounded in absolute row or column sum by the corresponding powers of $2\Delta$. The series in (2) thus has off-diagonal terms of total absolute size $O(\Delta^{m-1}/n^m)$ from power $m$ onwards for fixed $m\ge1$.

## 3. Expanding complements

Assume the first case of Theorem 2. Let $d=n-1-t$ and $\alpha=d/n$. The first estimate needed is
$$
 Z=-\alpha\Pi+E,\qquad
 \max_{i\ne j}|E_{ij}|=o(t/n^2),\qquad
 \max_i|E_{ii}|=o(t/n).
 \tag{5}
$$
To verify it, use Lemma 1 of [the unequal-degree note](precise.md) with reference degree $d$. The rates $r_i=(n-1-f_i)/d$ are all within $\eta=o(t/(n\log n))$ of one. The lemma gives, for $i\ne j$,
$$
 Z_{ij}=(1+O((\log n)/n))d r_i r_j
 \int_0^\infty e^{-(r_i+r_j)s}\prod_{w\ne i,j}(1-e^{-r_w s})\,ds.
$$
With all rates equal to one the integral is $1/(n(n-1))$. Replacing the sum of rates by $2(1\pm\eta)$ and all product rates by $1\mp\eta$ gives lower and upper bounds. Changing variables in each bound reduces to the unit-rate integral with exponent $2+O(\eta)$ and a factor $1+O(\eta)$. On $s\le 5\log n$ the relative change is $O(\eta\log n)$ and the remaining tail is $O(n^{-9})$. This gives the off-diagonal bound in (5), and the row sums give the diagonal bound.

The off-diagonal entries of $(I-L_F/n)^{-1}E$ are still $o(t/n^2)$, by (4), the bound on the diagonal of $E$ and the bounded absolute row sums of the inverse. For the first term of (5), use
$$
 (L_F^2)_{ij}=b_{ij}-(f_i+f_j)F_{ij}\quad (i\ne j).
$$
Equations (2) and (4) and $\max b_{ij}=o(t)$ now give a number $a_y=\bar p_y+\alpha/n^2$ in each column with
$$
 \begin{aligned}
 P_{iy}&=a_y+o(t/n^3)&&\text{if }iy\in E(H),\\
 P_{iy}&=a_y+(1+o(1))/n^2&&\text{if }iy\in E(F).
 \end{aligned}
 \tag{6}
$$
In particular the two scales in (6) differ by a factor tending to infinity.

Fix $x$, set $U=N_G(x)$, $D=|U|>0$ and $M=N_H(x)\setminus U$. For every $y\in M$, (3) and (6) imply
$$
 |N_F(y)\cap U|=o(tD/n).
$$
Summing over $y\in M$ counts at most $o(tD)$ edges. All other edges of $F$ from $U$ to its complement end at $x$ or in $N_F(x)$. There are at most $D+\sum_{z\in U} b_{xz}=o(tD)$ such edges. The cut bound gives $\min(D,n-D)=o(D)$ and hence $D=n-o(n)$. This is uniform in $x$. Section 2 finishes the proof in the first case.

## 4. An almost universal vertex

We give a separate probabilistic lemma, valid for graphs whose geometry away from one vertex is unknown.

**Lemma 3.** In a sequence of connected graphs $G$ let $y$ have $m=n-1-r$ neighbors $B$ with $0\le r\le n^{o(1)}$. Suppose
$$
 \frac1m\sum_{i\in B}P_G(i,y)\ge\frac1n-n^{-2+o(1)}.
 \tag{7}
$$
Then $\delta(G)=n-o(n)$.

### Tracing the walk on the neighbors

Start at a uniform $i\in B$. Use a continuous-time walk with rate one on every edge. Delete the time spent outside $B$ before the first hit of $y$. An excursion through $S=V\setminus(B\cup\{y\})$ returns to $B$ before hitting $y$. In the new clock the first hit of $y$ occurs at an independent exponential time $T$ of rate one. We retain the lists of vertices seen during the deleted excursions.

On $B$ there are direct jump rates $A_G(i,j)$ and extra rates $\psi_{ij}$ given by excursions through $S$, including possible returns to $i$. Explicitly
$$
 \psi_{ij}=\sum_{v\in S\cap N_G(i)}\Pr_v(X_{\tau_B}=j),
 \qquad \sum_{j\in B}\psi_{ij}\le r .
$$
Excursions with specified endpoints have the same rates in the two directions by reversing their jump paths. Each path has weight equal to the product of reciprocal degrees at its interior visits. Thus $\psi$ is symmetric. These rates follow by restarting the walk at each return to $B$, or by using fresh exponential clocks for all edges at each visit. In particular the trace ignoring the hit of $y$ has the uniform stationary law.

For direct jumps take independent rate-one Poisson proposals, one for each target $j\in B$. Accept a proposal if the current vertex is adjacent to $j$. Use separate clocks for the extra jumps. Let $C(s)$ be the event that by trace time $s$ every label of $B$ except the starting point has been proposed. The probability of $C(T)$ is $1/m$, since $T$ must exceed $m-1$ independent rate-one exponentials.

### How much can the extra jumps help?

Write $W$ for the event that $y$ is last. We claim
$$
 \Pr(W,\ C(T)^c)\le n^{-2+o(1)}.
 \tag{8}
$$
Put $L=(1+r)(\log n)^3$ and $s_0=\log(m/L)$. Up to time $s_0$ the expected number of labels other than the start still lacking a proposal is $(m-1)e^{-s_0}\sim L$. The count is binomial. The number of extra jumps is dominated by a Poisson variable of mean $r s_0$. Except with probability smaller than any inverse power of $n$, the first count exceeds $L/2$ while the second is below $L/2$. It is then impossible to have visited every label of $B$ by $s_0$. Here the trace and all proposals can be run without stopping at $T$.

For a fixed $s\ge s_0$, condition on the starting point being different from $j$ and no proposal for $j$ up to $s$. Until the first extra entrance to $j$, the process on $B\setminus\{j\}$ is the symmetric trace with jumps to $j$ suppressed, subject to killing at rate $\psi_{ij}$ from $i$. Without that killing the process is stationary on $B\setminus\{j\}$. Thus the probability of such an entrance is at most $s r/(m-1)$ by summing the rates into $j$. A union bound over $j$, restoring its missing proposal probability and integrating over $T$, gives at most
$$
 \int_{s_0}^\infty e^{-s}m e^{-s}\frac{sr}{m-1}\,ds
 =O\big((1+r)(1+s_0)e^{-2s_0}\big)=n^{-2+o(1)}.
$$
This proves (8). Since $1/m=1/n+n^{-2+o(1)}$, (7) and (8) imply
$$
 \Pr(C(T),\ W^c)\le n^{-2+o(1)} .
 \tag{9}
$$

### Testing one vertex at a time

Fix $z\ne y$ and let $B'=B\setminus\{z\}$. Conditional on starting in $B'$, count failure to visit $z$ by time $s$, with $T=s$. While avoiding $z$, the trace on $B'$ has the following representation. Direct proposals for labels of $B'$ are unchanged. Excursions that return to $B'$ while avoiding $z$ have symmetric rates by reversal. A killing path stops at its first hit of $z$. In addition the process is killed at rates $k_i$ corresponding to hits of $z$, including the direct edge $iz$ when present. We have
$$
 \sum_{i\in B'} k_i\le d_G(z).
 \tag{10}
$$
Indeed reversing paths to $z$ gives the rates from $z$ of reaching $B'$ before returning to $z$ and without meeting $y$. The sum is at most its total departure rate. This accounts also for $z\in S$, where avoiding $z$ affects the internal paths of the excursions.

Run the trace on $B'$ without killing from a uniform start, let $V_s=\int_0^s k_{X_u}\,du$, and require the event $C'(s)$ of all direct proposals for $B'$ except the start. Rejected proposals also count toward this event. Killing at a direct edge to $z\in B$ is implemented by an independent proposal for $z$, so the probability of $C'(s)$ and no hit of $z$ is precisely
$$
 \mathbb E[\mathbf1_{C'(s)}e^{-V_s}]
 \ \ge\ a_s\exp\!\left(-\frac{s\,d_G(z)}{|B'|a_s}\right),
 \qquad a_s=\Pr(C'(s)).
 \tag{11}
$$
Given the unkilled trajectory and its direct proposals indexed by $B'$, the independent clocks of the killing paths give the survival factor $e^{-V_s}$. We used conditional Jensen, nonnegativity and stationarity without killing to obtain $\mathbb E V_s\le s\,d_G(z)/|B'|$. For $z\in B$, subtract at most $e^{-s}$ to ensure the proposal for $z$ also occurred. For $z\in S$ there is nothing to subtract. Restoring the starting point probability costs a factor $|B'|/m$.

If $d_G(z)\le(1-\eta)n$ for a fixed $\eta>0$ on a subsequence, take $s\in[\log n+A,\log n+A+1]$ with $A$ a sufficiently large fixed constant. We have $a_s\ge1-e^{-A}$, so the lower bound in (11) is at least a fixed positive multiple of $n^{-1+\eta/2}$. The subtraction is negligible. Integrating over this interval of $T$ gives probability at least a fixed multiple of $n^{-2+\eta/2}$ for $C(T)$ and failure to visit $z$ before $y$. This contradicts (9) and proves Lemma 3. $\square$

## 5. Comparing two starts for a very sparse complement

Assume $\Delta\le n^{o(1)}$. We show that for some numbers $a_y$ and $c_n\sim\log n$,
$$
\begin{aligned}
 P_{iy}&=a_y+\frac{c_n f_i-b_{iy}}{n^3}+O(n^{-4+o(1)})
       &&\text{if }iy\in E(H),\\
 P_{iy}&=a_y+\frac1{n^2}+O(n^{-3+o(1)})
       &&\text{if }iy\in E(F),\\
 P_{iy}&=\frac1n+O(n^{-2+o(1)})&&\text{for all }i\ne y.
\end{aligned}
\tag{12}
$$
The common part of a column matters less here than a variation of order $(\log n)/n^3$ between its entries. We give the higher accuracy argument in Sections 6–7. For now we deduce Theorem 2 from (12).

Let $U$ be the minimum-degree set of $F$, of degree $f_0$. Under either alternative of the second case of Theorem 2, $U$ is a proper nonempty set for sufficiently large $n$. Connectivity of $G$ gives $x\in U$ adjacent in $G$ to a vertex outside $U$.

Suppose first that $f_0=0$. For each $y\ne x$, the entry $P_{xy}$ is minimal among starts different from $y$, with strict inequality for all starts $i\notin U$, $i\ne y$. Indeed $b_{iy}\le f_i$ and $c_n\to\infty$, while the values within $U\setminus\{y\}$ agree exactly by symmetry of $H$. If any $xy$ were absent from $G$, (3) would fail, using the neighbor outside $U$. So $x$ is universal in $G$.

Suppose next that $|U|\le n^{o(1)}$. Write $D=d_G(x)$ and $D_+=|N_G(x)\setminus U|\ge1$. For every $y\in M=N_H(x)\setminus N_G(x)$, equations (3) and (12) give
$$
 c_n D_+\le
 \sum_{z\in N_G(x)} b_{zy}+D\,n^{-1+o(1)}.
 \tag{13}
$$
Indeed multiply each difference $P_{zy}-P_{xy}$ by $n^3$. For $zy\in E(H)$ this gives at least $c_n(f_z-f_0)-b_{zy}-n^{-1+o(1)}$, and for $zy\in E(F)$ the larger contribution of order $n$ more than suffices for the same bound. Since $D\le D_++|U|$, the error in (13) is $o(D_+)$. For fixed $z$, $\sum_{y\ne z}b_{zy}\le\Delta^2$. Summing (13) gives $|M|\le 2D\Delta^2/(D_+ c_n)\le n^{o(1)}$. Thus $x$ has at most $|M|+\Delta\le n^{o(1)}$ nonneighbors in $G$ in this case as well.

The last line of (12) now verifies (7) at $x$. By Lemma 3 the minimum degree of $G$ is $n-o(n)$. This proves the second case of Theorem 2, subject to (12).

## 6. A killed walk summed over its two endpoints

In this section keep $\Delta\le n^{o(1)}$ and use rate one on every edge of $H$. Fix distinct $x,y$ and let $A$ contain $x,y$. Write $k=|A|$, $T_A=V\setminus A$ and $m=n-k$. Define
$$
 M_A(s)=\sum_{u\in T_A\cap N_H(x)}\ \sum_{v\in T_A\cap N_H(y)}
 \Pr_u(X_s=v,\ \tau_A>s),
$$
where $\tau_A$ is the first hit of $A$. By the path identity for $Z_{xy}$ and the unit rate into $y$,
$$
 Z_{xy}=\int_0^\infty W(s)\,ds,\qquad
 W(s)=\sum_{A\supseteq\{x,y\}}(-1)^{k-2}M_A(s).
 \tag{14}
$$
Indeed the alternating sum requires a walk avoiding $x,y$ to visit all other vertices. The two endpoint sums account for the first jump from $x$ and final jump into $y$. Equivalently $Z_{xy}$ is the degree of $x$ times the probability from $x$ of finishing at $y$ before returning to $x$, as in [the row identity](recovery.md).

Let $a_i=\mathbf1_{\{i\in A\}}$. All polynomials in the $a_i$ are reduced by $a_i^2=a_i$ before evaluating at any other arguments. Write $e_F(A,T_A)$ for the cut size and $f_i(T_A)=|N_F(i)\cap T_A|$. Fix $B,N>0$. For $k\le B\log n$ and $\tfrac12\log n\le s\le 10\log n$ we claim
$$
 \begin{aligned}
 e^{ks}M_A(s)
 &= n-k-f_x(T_A)-f_y(T_A)+s\,e_F(A,T_A)\\
 &\quad+R_s(a)+O(n^{-N}),
 \end{aligned}
 \tag{15}
$$
where $R_s$ is a polynomial of bounded degree, with all coefficients at most $n^{-1+o(1)}$ in absolute value. The constants in the degree bound can depend on $B,N$. We take $a_x=a_y=1$ throughout.

### Existence of a polynomial approximation

Apply (6) of [the unequal-degree note](precise.md) to $H$ with reference degree $n$. It applies since $H$ has minimum degree and Laplacian gap $n-o(n)$. In that expansion the exponential extracted from the killed kernel is
$$
 \exp\left(-ks+\frac{s}{n}\sum_i(1+f_i)a_i\right).
$$
After multiplication by $e^{ks}$ the remaining exponential has exponent $n^{-1+o(1)}$ on the indicated sets. Truncate its Taylor series to any sufficiently high fixed order. Multiply each endpoint kernel by $(1-a_u)(1-a_v)$ and sum over all admissible endpoint labels ignoring membership in $A$. For an endpoint in $A$ this factor makes the polynomial zero, so evaluation of the kernel formula is needed only when both endpoints are outside $A$. The polynomial factor in the kernel estimate is $1+o(1)$ there. Indeed the correction has fixed degree and each of its coefficients is $O((\log n)/n)$, with only a fixed power of $1+k$ terms active. Choosing the accuracy there and the Taylor order larger than $N+5$ gives a single polynomial of fixed degree approximating $e^{ks}M_A(s)$ to $O(n^{-N-2})$, including the summation cost. We can increase $N$ at will.

### Computing the low order terms

To bound the coefficients after subtracting the explicit terms in (15), it suffices to work on sets $A$ of fixed bounded size. Indeed a coefficient on a support $D$ is a signed sum of the values with free supports contained in $D$, and the degree is fixed.

On $T_A$ the killed Laplacian is
$$
 L_H[T_A,T_A]=nI-J_m-L_F[T_A,T_A].
$$
Its least eigenvalue $\nu$ is in $[0,k]$ by the constant test vector, and its second eigenvalue is at least $n-2\Delta$. Normalize the first eigenvector as $\mathbf1+w$ with $\sum w_i=0$, possible since the form on mean-zero vectors is at least $n-2\Delta$. Put $b=L_F[T_A,T_A]\mathbf1$. The nonnegative vector $b$ records $F$-neighbors in $A$, so $\|b\|_1=e_F(A,T_A)\le k\Delta$. Projecting the eigenvector equation off the constants gives
$$
 \|w\|_2\le\frac{\|b\|_2}{n-2\Delta-k}\le n^{-1+o(1)}.
$$
Summing the equation then gives
$$
 \nu=k-\frac{e_F(A,T_A)}m-\frac{b^{\mathsf T}w}{m}
     =k-\frac{e_F(A,T_A)}m+O(n^{-2+o(1)}).
$$
The sum of the eigenvector over $T_A\cap N_H(x)$ is $m-f_x(T_A)+O(n^{-1+o(1)})$, because only the omitted $F$-neighbors contribute to the deviation from the mean. The same holds for $y$. The product of the two sums divided by $m+\|w\|_2^2$ equals $m-f_x(T_A)-f_y(T_A)+O(n^{-1+o(1)})$. Multiplying by $e^{(k-\nu)s}$ gives the explicit terms of (15) with error $O(n^{-1+o(1)})$. Every other spectral term together contributes at most $n e^{-(n-2\Delta-k)s}$. This proves the required coefficient bounds and hence (15).

## 7. Completing the column expansion

Put $q=e^{-s}$, $g=q/(1-q)$ and $h=1+g$. Restrict first to
$$
  \log\!\left(\frac n{20\log n}\right)\le s\le 10\log n.
 \tag{16}
$$
At earlier times each contributing walk in (14) must have received proposals for at least the specified $n-3$ labels other than $x,y$ and its start. Using the direct rate-one proposal construction on $H$, we have $W(s)\le n(1-q)^{n-3}$. At later times $W(s)\le M_{\{x,y\}}(s)\le n e^{-3s/2}$ by the eigenvalue estimate of Section 6. Both discarded integrals are $O(n^{-10})$.

### Alternating sums

Use the two Bonferroni truncations of (14) at consecutive orders around $L\log n$ in the additional labels. They bound the same nonnegative quantity $W(s)$, by applying the inequalities to the missing-label events with endpoints fixed and then summing. Use (15) with $B>L+3$ and $N=50$. The sum of the absolute errors is bounded by
$$
 O(n^{-50})q^2(1+q)^{n-2}=O(n^{-30})q^2 .
$$
Extending just the polynomial part to all orders has error bounded by
$$
 q^2 n^{1+o(1)}
 \sum_{j\ge L\log n-2}(1+j)^C (20\log n)^j/j!
$$
for some fixed $C$. Indeed a set of $j$ free labels activates only $O((1+j)^C)$ monomials, and every coefficient is at most $n^{1+o(1)}$. Taking $L$ so large that $L>40e$ and $L\log(L/(20e))>40$ gives an error $O(n^{-30})q^2$ by $j!\ge(j/e)^j$. This works for any fixed polynomial degree subsequently obtained.

After extracting $q^2(1-q)^{n-2}$, the complete alternating sum of each multilinear polynomial substitutes $-g$ for each free indicator. Indeed forcing a monomial of degree $j$ costs $(-q)^j$ and removes $j$ factors of $1-q$. The polynomial $R_s$ contributes at most $n^{-1+o(1)}(1+nq)^C=n^{-1+o(1)}$ after extraction. For the other terms the substitutions are
$$
\begin{aligned}
 n-k&\longmapsto(n-2)h,\\
 f_x(T_A)+f_y(T_A)&\longmapsto h(f_x+f_y-2F_{xy}),\\
 e_F(A,T_A)&\longmapsto
 h(1+2g)(f_x+f_y)-2h^2F_{xy}-gh\sum_i f_i.
\end{aligned}
\tag{17}
$$
For the last line use $\sum_i f_i a_i-2\sum_{ij\in E(F)}a_i a_j$.

### Integration

Since $\int_0^\infty q^2(1-q)^{n-2}\,ds=1/(n(n-1))$, the integrated error is at most $n^{-3+o(1)}$. The explicit terms in (17) can be integrated on the full positive axis. At the early end at most two factors of $1-q$ are lost, and at the late end the factor $q^2$ absorbs the linear growth in $s$. Consequently
$$
 Z_{xy}=a+\frac{c_n(f_x+f_y)+u_n F_{xy}}{n^2}
              +O(n^{-3+o(1)}),\qquad x\ne y,
 \tag{18}
$$
where
$$
\begin{aligned}
 a &=\int_0^\infty q^2(1-q)^{n-2}
       \left((n-2)h-sgh\sum_i f_i\right)\,ds,\\
 c_n &=n^2\int_0^\infty q^2(1-q)^{n-2}
          \big(s h(1+2g)-h\big)\,ds,\\
 u_n &=n^2\int_0^\infty q^2(1-q)^{n-2}(2h-2s h^2)\,ds.
\end{aligned}
$$
Here $a=1/n+O(n^{-2+o(1)})$, $c_n\sim\log n$ and $u_n=O(\log n)$. For example with $v=nq$ the scaled weight $n^2 q^2(1-q)^{n-2}\,ds$ becomes $v(1-v/n)^{n-2}\,dv$ in increasing order of $v$. Its integral tends to one. Factors up to $h^2$ preserve the integrable upper bound $v e^{-v/2}$ for large $n$, and $s=\log n-\log v$. The extra $g$ in the second term of $a$ supplies a factor $v/n$ besides $h$.

### Returning to the finishing matrix

By row sums, $Z_{yy}=-1+O(n^{-1+o(1)})$. In (2) the term $(L_F Z)_{iy}$ for $iy\in E(H)$ is a sum of differences of off-diagonal entries and hence is $O(n^{-2+o(1)})$ by (18). For $iy\in E(F)$ one diagonal entry contributes instead, giving $1+O(n^{-1+o(1)})$. For an $H$-edge $iy$, the next term satisfies
$$
 (L_F^2 Z)_{iy}=-b_{iy}+O(n^{-1+o(1)}).
$$
Indeed the coefficient of $Z_{yy}$ is $b_{iy}$, the other entries have size $O(1/n)$ and the absolute row sum is at most $4\Delta^2$. The terms of order at least three in the inverse series have absolute row sums at most $n^{-3+o(1)}$. Thus the first two lines of (12) follow with
$$
 a_y=\bar p_y+a/n+c_n f_y/n^3.
$$
Finally the diagonal of (2) gives $n\bar p_y=1+O(n^{-1+o(1)})$ since $P_{yy}=0$. This proves the last line of (12) and completes Theorem 2. $\square$

## 8. Random complements

Take $p\to1$, write $q_0=1-p$ and $t=nq_0$. The complement of $G(n,p)$ has independent edges of probability $q_0$.

Suppose first $t\ge(\log n)^4$. With probability tending to one all degrees are within $O(\sqrt{t\log n})=o(t/\log n)$ of $t$, and all codegrees are at most $tq_0+O(\sqrt{t\log n})=o(t)$. These bounds follow by binomial concentration and union bounds. For each $j\le n/2$ the probability that some $j$-set has fewer than $tj/4$ crossing edges is bounded by $n^j e^{-tj/16}$. The sum tends to zero, so the first case of Theorem 2 applies.

Now let $t<(\log n)^4$. A binomial tail bound gives $\Delta(F)\le 3(\log n)^4$ with probability tending to one. We check the minimum-degree condition without needing uniqueness of the minimum. Set
$$
 b_k=\Pr(\operatorname{Bin}(n-1,q_0)\le k),\quad
 X_k=|\{i:f_i\le k\}|,
$$
and choose the smallest $k\ge0$ with $n b_k\ge(\log n)^2$. The indicators for a pair of vertices are independent conditional on their common edge. If $a$ and $b$ are their conditional probabilities of degree at most $k$ with that edge absent and present respectively, then $0\le b\le a\le b_k/(1-q_0)$. Their covariance equals $q_0(1-q_0)(a-b)^2$, so
$$
 \frac{\operatorname{Var}(X_k)}{(n b_k)^2}
 \le\frac1{n b_k}+\frac{q_0}{1-q_0}=o(1).
$$
Thus $X_k>0$ with probability tending to one. If $k=0$ this gives an isolated vertex. Otherwise comparison of consecutive binomial masses gives
$$
 n b_k\le\left(1+\frac{t}{1-q_0}\right)n b_{k-1}
        =O((\log n)^6).
$$
By Markov's inequality $X_k\le(\log n)^8$ with probability tending to one, bounding the multiplicity of the minimum. The second case of Theorem 2 applies whenever the complement is nonempty on these events.

This proves the assertion for $p\to1$, including the possibility that the empty complement has nonvanishing probability. For (1), every sequence of $p$ has a subsequence converging in $[0,1]$. At limit one we have just proved (1). At any smaller limit use [Theorem 1 for sparse random graphs](sparse-recovery.md), since $p$ stays bounded away from one on that subsequence. The subsequence argument proves the full assertion. The limits in Section 1 follow from the exact probability $p^{\binom n2}$ of completeness. $\square$

## 9. Nonregular complements of subpolynomial degree

**Theorem 4.** Let $F$ be any nonregular simple graph on $n$ vertices with $\Delta(F)\le n^{o(1)}$. Eventually its complement $H$ is connected and its last-discovery matrix determines $H$ among all connected simple graphs on the same labels.

We continue to use $f_i,b_{iy},P,Z$ as in Sections 1 and 2. Write $\ell(i,y)$ for the graph distance in $F$, possibly infinite, $A_F$ for its adjacency matrix and
$$
 g_i=\sum_{w\in N_F(i)}(f_w-f_i).
$$

### An extra cancellation between distant starts

For $f_i=f_j$ and $\ell(i,y),\ell(j,y)\ge3$, we have uniformly
$$
 Z_{iy}-Z_{jy}=O(n^{-4+o(1)}).
 \tag{N1}
$$
The leading terms of (18) cancel. To gain another power we only have to compare the polynomial remainders of (15) on bounded supports that stay away from the two starts.

First fix a bounded set $A$ containing $i,y$. Write $T=V\setminus A$, $m=n-|A|$, $b=L_F[T,T]\mathbf1$, $e=\mathbf1^{\mathsf T}b$, and
$$
 t_x=|N_F(x)\cap T|,\qquad u_x=\sum_{v\in N_F(x)\cap T} b_v\qquad (x=i,y).
$$
On the window (16), the endpoint expansion in Section 6 gives
$$
\begin{aligned}
 e^{|A|s}M_A(s)
 &=m-t_i-t_y+se+\frac{\mathcal E_{iy}}n+O(n^{-2+o(1)}),\\
 \mathcal E_{iy}&=t_i t_y-u_i-u_y-se(t_i+t_y)
     +s\|b\|_2^2+\tfrac12s^2e^2 .
\end{aligned}
\tag{N2}
$$
Indeed the normalized eigenvector $\mathbf1+w$ there satisfies
$$
 w=(b-e\mathbf1/m)/n+O_{\ell^2}(n^{-2+o(1)}).
$$
To see this project its equation onto the mean-zero subspace. The operator inverted there is $nI$ plus a perturbation of norm at most $2\Delta+|A|$. Thus
$$
 |A|-\nu=e/m+\|b\|_2^2/(mn)+O(n^{-3+o(1)}).
$$
The contribution from $e^2/(m^2n)$ is absorbed here. The two endpoint sums are $m-t_x-u_x/n+O(n^{-2+o(1)})$, and the denominator of the projection is $m+O(n^{-2+o(1)})$. Multiplication and the second-order Taylor expansion of $e^{(|A|-\nu)s}$ give (N2). All remaining eigenvalues still give a superpolynomially small contribution.

Compare (15) for $i,y$ and $j,y$, identifying the two free label sets by the transposition of $i,j$ and taking the same fixed $B,N$ as in Section 7. Call a free label exceptional if it has distance at most two in $F$ from $i$ or $j$. The number of exceptional labels is at most $2(1+\Delta+\Delta^2)=n^{o(1)}$.

On a bounded free support containing no exceptional label, write $A=\{i\}\cup A_0$, where $A_0$ contains $y$ and all chosen free labels. Every element of $A_0$ has distance at least three from both $i$ and $j$. All the terms in (N2) have the same values with $i$ replaced by $j$. In fact $t_i=u_i=f_i$ and the contributions of $i$ to $e$ and $\|b\|_2^2$ are both $f_i$, since its neighbors are disjoint from $A_0\cup N_F(A_0)$. The values of $t_y,u_y$ do not change. The same conclusions hold for $j$, with $f_j=f_i$.

Hence the difference of the remainder polynomials $R_s$ in (15) has coefficients $O(n^{-2+o(1)})$ on all monomials without exceptional labels, by the bounded-support Boolean differences of Section 6. On other monomials the original bound $O(n^{-1+o(1)})$ suffices. At the substitution $-q/(1-q)$ of Section 7 their **total** evaluation is $O(n^{-2+o(1)})$. Indeed writing $u=q/(1-q)$, the monomials containing an exceptional label cost at most
$$
 n^{-1+o(1)}\cdot 2(1+\Delta+\Delta^2)\,u(1+nu)^{O(1)}
 =n^{-2+o(1)}
$$
since $nu=O(\log n)$ on (16). The explicit terms of (15) have identical evaluations by (17). The two Bonferroni errors remain $O(n^{-30})q^2$. Integrating against $q^2(1-q)^{n-2}$ and restoring the early and late tails proves (N1).

### A signed fourth-order difference

For the same pair of starts the inverse formula (2) gives
$$
 P_{iy}-P_{jy}
 =\frac{c_n(g_j-g_i)+(A_F^3)_{iy}-(A_F^3)_{jy}}{n^4}
   +O(n^{-5+o(1)}).
 \tag{N3}
$$
Here $c_n\sim\log n$ is precisely the coefficient in (18). In fact, if $\ell(i,y)\ge3$ all starts in $\{i\}\cup N_F(i)$ are $H$-neighbors of $y$. From (18),
$$
 (L_F Z)_{iy}=-c_n g_i/n^2+O(n^{-3+o(1)}).
$$
Also $(L_F^2)_{iy}=0$ and the second power has row sum zero, so
$(L_F^2 Z)_{iy}=O(n^{-2+o(1)})$ by (18). Next $(L_F^3)_{iy}=-(A_F^3)_{iy}$, since any product containing a diagonal step has at most two adjacency factors. Multiplication against $Z_{yy}=-1+O(n^{-1+o(1)})$ gives
$$
 (L_F^3 Z)_{iy}=(A_F^3)_{iy}+O(n^{-1+o(1)}).
$$
The inverse series tail from the fourth power on has row norm $O(n^{-4+o(1)})$. Now use (N1) and divide once more by $n$ to get (N3).

### One vertex of almost full degree

Let $G$ be an arbitrary connected competitor with the same $P$. Write $U_0$ for the minimum-degree set in $F$, of degree $f_0$. Since $F$ is nonregular, connectivity of $G$ gives $x\in U_0$ with a $G$-neighbor outside $U_0$. Put
$$
 U=N_G(x),\quad D=|U|,\quad D_+=|U\setminus U_0|\ge1,\quad
 M=N_H(x)\setminus U .
$$

We first have
$$
 N_F(y)\cap U=\varnothing\qquad (y\in M).
 \tag{N4}
$$
Indeed keep the large contribution of each $F$-edge in (13). Equations (3) and (12) imply
$$
 \tfrac n2 |N_F(y)\cap U|+c_n\sum_{z\in U}(f_z-f_0)
 \le\sum_{z\in U}b_{zy}+D\,n^{-1+o(1)} .
$$
The right side is bounded by $\Delta^2+n^{o(1)}=o(n)$. This proves (N4) with no restriction on $|U_0|$.

Suppose $y\in M$ and $\ell(x,y)>3$. Every $z\in U$ has $\ell(z,y)\ge3$. Distance one is excluded by (N4). An intermediate vertex on a path of length two can belong neither to $U$ by (N4) at $y$, nor to $M$ by (N4) at the intermediate vertex. All other vertices belong to $\{x\}\cup N_F(x)$ and cannot neighbor $y$.

For $z\in U\setminus U_0$, the vanishing codegrees and (12) give
$$
 P_{zy}-P_{xy}\ge c_n/(2n^3).
$$
For $z\in U\cap U_0$ use (N3). Since $g_x\ge0$, $(A_F^3)_{xy}=0$ and $(A_F^3)_{zy}\ge0$, this gives
$$
 P_{zy}-P_{xy}\ge -c_n g_z/n^4-O(n^{-5+o(1)}).
$$
Any neighbor in $F$ contributing positively to such a $g_z$ lies in $(U\setminus U_0)\cup N_F(x)$ by (N4). Each contributes to at most $\Delta$ such sums, with a summand at most $\Delta$. Thus
$$
 \sum_{z\in U\cap U_0}g_z\le (D_++\Delta)\Delta^2 .
$$
It follows that
$$
 \sum_{z\in U}(P_{zy}-P_{xy})
 \ge \frac{D_+c_n}{2n^3}
    -\frac{c_n(D_++\Delta)\Delta^2}{n^4}
    -O(n^{-4+o(1)})>0
$$
eventually, contradicting (3). Every nonneighbor of $x$ in $G$ therefore belongs to the radius-three ball of $x$ in $F$. Its size is at most $1+\Delta+\Delta^2+\Delta^3=n^{o(1)}$. Equation (12) now verifies (7) at $x$. Lemma 3 and Section 2 give $G=H$, as claimed. $\square$

The complement can have any number of components. For regular complements, the [separate regular-complement results](near_complete.md) apply under additional structural assumptions.

### A numerical check of both signs

The [exact-arithmetic check](check_nonregular.py) uses a complement consisting of the paths $0,1,2,3$ and $4,5,6$, the edge $78$ and $n-9$ isolated vertices. For target $0$, the starts $3,4,7$ all have degree one in $F$, with $g_3=g_4=1$ and $g_7=0$. Only $3$ has a length-three walk in $F$ to $0$. Thus (N3) predicts
$$
n^4(P_{30}-P_{40})=1+o(1),\qquad
n^4(P_{70}-P_{40})=c_n+o(1).
$$
With $H_{n-1}$ the harmonic number, direct beta integration of (18) gives
$$
 c_n=\frac{n^2}{(n-2)(n-1)}
 \left(H_{n-1}-2+\frac{4(H_{n-1}-3/2)}{n-3}\right).
$$
The [transcript](check_nonregular.txt) gives the scaled probabilities through order $1024$. Each value is rounded from a certified interval. The program sums the alternating first-hit probabilities over all subsets of the eight other special vertices. For the $n-9$ ordinary vertices the sum is evaluated by a beta integral. The program also checks ungrouped inclusion-exclusion at orders ten and eleven.

## Checks and limitations

Run `python3 -ESB verify_dense_recovery.py` in this directory. The [rational checker](verify_dense_recovery.py) compares walks on the full graph and on the traced neighborhood with arbitrary sets of forbidden proposals. It includes the possibility of avoiding a second marked vertex, checks the reversal bounds and tests the three substitutions in (17). The test uses all labelled connected graphs of orders three through five with fixed labels for the marks.

A separate experiment deletes the edges $01,12,34$ from $K_n$. It evaluates the first column by exact inclusion-exclusion for first hits, grouping the $n-5$ interchangeable universal vertices. For the first three orders this agrees with a full ungrouped computation. Formula (12) predicts
$$
 n^2(P_{10}-P_{50})\to1,\qquad
 n^3(P_{30}-P_{50})\sim\log n,\qquad
 n^3(P_{20}-P_{30})\to-1 .
$$
For the last difference the two starts have equal complement degree but different codegrees with the target. The [results through order 512](dense-recovery.txt) display the three different scales. All finite checks are independent of the asymptotic proofs.

Theorems 1, 2 and 4 allow arbitrary connected simple competitors. They give no effective threshold on the order. For a very sparse regular complement the minimum-degree set can be the entire vertex set, and the proof in Section 5 then gives no vertex outside it. This argument leaves open general complements of that kind. A [separate paper](window-recovery.md) treats the connectivity window in the independent-edge model.
