# Regular complements through $o(n/\log n)$

**Research draft for independent review.**

**Theorem.** Let $F$ be a regular simple graph of degree $1\le t=o(n/\log n)$ and let $H$ be its complement. For all sufficiently large orders $n$, the matrix $P_H$ of last discoveries determines $H$ among all connected simple graphs on the same labels. The components of $F$ may have arbitrary sizes and structures.

Here $P_H(i,y)$ is the probability that simple random walk from $i$ discovers $y$ last, counting $i$ at time zero. We use notation and short lemmas from [the small-complement note](small-complements.md). In particular $P=P_G=P_H$ for a competitor $G$, $d_i=d_G(i)$, and $Z_G=L_GP$ has nonnegative off-diagonal entries by the path identity (1) there. The question is due to [Philip Weiss](https://mathoverflow.net/questions/519774). The exception at $t=0$ is necessary by the [complete graph and cycle example](https://doi.org/10.1002/jgt.3190170505). We have $\lambda_2(L_H)\ge n-2t$, by the quadratic form on the mean-zero subspace.

The small-complement theorem already treats $t\le n^{9/20}$. We prove the result for $n^{9/20}\le t=o(n/\log n)$. The last two sections give an independent criterion using one vertex of high degree and finite checks. We use a static inverse to separate the two endpoint contributions. At missing links, there is a gain in the comparison of passages through a part because full coverage in the first few passages is extremely unlikely. We will need this gain for degrees above the square-root range.

## 1. An exact integral

Let $S$ contain $i,y$, $i\ne y$, put $T=V\setminus S$, and abbreviate
$$
 L=L_F[T,T],\quad B_T=(nI-L)^{-1},\quad
 q=B_T\mathbf1,\quad c_a=1-\sum_{w\in T\cap N_F(a)}q_w,\quad C=\sum_{a\in S}c_a .
$$
Then $C=n(1-\mathbf1^{\mathsf T}q)$. Indeed $L\mathbf1$ counts marked neighbors at every surviving label, and contracting $(nI-L)q=\mathbf1$ gives the identity. Every $c_a$ is $1+O(t/n)$ since the absolute row sums of $L$ are at most $2t$. Write $b_a$ for the indicator of $N_F(a)\cap T$ on $T$. The integrated killed-walk term of Section 2 of the small-complement note equals
$$
 (\mathbf1-b_i)^{\mathsf T}(nI-L-J)^{-1}(\mathbf1-b_y)
 =n c_i c_y/C-1+b_i^{\mathsf T} B_T b_y .
 \tag{1}
$$
This follows by the rank-one inverse, $B_T+nqq^{\mathsf T}/C$, and also holds for $T$ empty. One can also compute the vector of the $c_a$ on $S$ directly from $K=(I-L_F/n)^{-1}$. In fact
$$
 K[S,S]\,c=\mathbf1.
$$
To see this, extend $q$ by zeros to the marks. Multiplication of the extension by $nI-L_F$ gives one on $T$ and $1-c_a$ at $a\in S$. Apply $K$, which fixes constants, and restrict to $S$. This identity and (1) apply also to nonregular $F$ whenever $H$ is connected, since $nI-L_F=L_H+J$ is then positive definite.

The first-step identity gives $Z_H(i,y)$ by summing (1) with signs $(-1)^{|S|-2}$. The constant cancels. Expand the last term in powers of $L/n$. The summand with $L^j$ is a polynomial of degree at most $j+1$ in the free membership bits, by summing over paths in $T$. Hence it cancels unless $j\ge n-3$. The remaining absolute sum is at most $2^n(t/n)\sum_{j\ge n-3}(2t/n)^j=n^{-\omega(1)}$. Thus
$$
 Z_H(i,y)= n\int_0^\infty \sum_{S\supseteq\{i,y\}}(-1)^{|S|-2} c_i c_y e^{-uC}\,du+n^{-\omega(1)}.
 \tag{2}
$$

Put $\theta=1-t/n$, $k=|S|$, $l=e_F(S)$, and $l_a=|N_F(a)\cap S|$. Write $b=L\mathbf1$, so $b_w=l_w$ on $T$. From $q=\mathbf1/n+B_T b/n$ we get
$$
 c_a=\theta+l_a/n-\delta_a,\qquad
 \delta_a=b_a^{\mathsf T}B_T b/n,\qquad
 C=\theta k+E,\qquad E=2l/n-\delta,\quad \delta=\sum_{a\in S}\delta_a .
 \tag{3}
$$
Let $q_u=e^{-\theta u}$, $p=-q_u/(1-q_u)$, $x=nq_u$. Write $\mathbb E_{iy}$ for expectation treating $i,y$ as forced marks and the other membership bits as independent signed Bernoulli variables of parameter $p$. Likewise write $\mathbb E_i$ and $\mathbb E$ when just $i$ or no label is forced. The integral in (2) becomes
$$
 n\int_0^\infty q_u^2(1-q_u)^{n-2} T_{iy}(u)\,du,\qquad
 T_{iy}=\mathbb E_{iy}\big[c_i c_y e^{-uE}\big].
 \tag{4}
$$

### Controlling the signed sums

For a function of the membership bits, expand it in square-free monomials using $a_v^2=a_v$. Write $f^\#(S)$ for the sum of the absolute coefficients whose supporting sets are contained in $S$. Products satisfy $(fg)^\#(S)\le f^\#(S)g^\#(S)$. Bounds before forcing bits still apply at sets containing the forced labels. The same construction with a factor $2^j$ on terms of degree $j$ also satisfies this inequality. All series below converge in these norms for large $n$.

To see the bounds directly, use the expansion of $B_T$ in $L/n$, representing each restriction to $T$ by $1-a_v$. In the ordinary absolute coefficient bound each restriction costs at most two, or three in the weighted version. An absolute row sum of $L$ before restriction is at most $2t$. In (3), use the expression $b_w=\sum_{v\sim_F w}a_v$ for the last vector. The resulting geometric series has ratio at most $6t/n$. Writing $u_a=\sum_{w\in T\cap N_F(a)}b_w$ and $\|b\|^2=\sum_{w\in T}b_w^2$, we obtain
$$
\begin{aligned}
 \delta_a^\#(S)&\le C_0 t\min(k,t)/n^2,\qquad
 (\delta_a-u_a/n^2)^\#(S)\le C_0 t^2 k/n^3,\\
 \delta^\#(S)&\le C_0 t k^2/n^2,\qquad
 (\delta-\|b\|^2/n^2)^\#(S)\le C_0 t^2 k^2/n^3,\\
 E^\#(S)&\le C_0 tk/n,\qquad E^\#(S)\le C_0 k^2/n .
\end{aligned}
 \tag{5}
$$
Here and below $C_0$ may increase by an absolute factor. The first-order sum uses $\sum_{a\in S}u_a=\|b\|^2$. The weighted norm at the full vertex set gives $\|c_a\|_{\rm wt}=O(1)$ and $\|E\|_{\rm wt}=O(t)$. These estimates also justify convergence of the exponential series.

Only the interval
$$
 100\log n/n\ge q_u,\qquad u\le 30\log n
 \tag{6}
$$
is needed up to error $O(n^{-12})$ in (4). Indeed for $q_u\ge1/2$, the absolute contribution of a monomial on $j$ free labels after multiplication by $(1-q_u)^{n-2}$ is $q_u^j(1-q_u)^{n-2-j}\le2^j 2^{-(n-2)}$. The weighted bound gives $O(2^{-n}e^{O(ut)})$ and $u=O(1)$ there. For $q_u\le1/2$, the absolute signed evaluation is bounded by ordinary expectation of the majorant at independent bits of parameter $|p|\le1$. By (5) the majorant of the product is at most $O(e^{C_0utk/n})$. For $u\le30\log n$ this has expectation at most $O(e^{o(1)x})$ by the binomial generating function and $ut/n=o(1)$. Multiplication by $(1-q_u)^{n-2}$ therefore gives $O(e^{-x/2})$. For $u>30\log n$, the crude pointwise bounds $c_a=O(1)$, $C\ge(1-o(1))k$ in (2) give the tail directly by summing a binomial expansion. This proves the truncation claim.

On (6) a fixed power $k^r$ multiplying $e^{C_0utk/n}$ in such expectations costs at most $C_r(1+x)^r e^{o(1)x}$, also with any fixed number of additionally forced marks. This follows by expanding into falling factorials. Any prescribed distinct free labels each cost a factor $|p|\le2x/n$. Use $\mathcal W(x)$ for a bound $C(1+x)^C e^{o(1)x}$ with fixed constants, allowed to change from line to line. Any fixed product of such factors is of the same type, is $n^{o(1)}$ on (6), and has bounded integral against $n^2 q_u^2(1-q_u)^{n-2}du$ by substituting $x=nq_u$.

## 2. Two accuracies for the endpoints

On (6), expand $c_i c_y e^{-uE}$ through degree one in $1/n$ using (3). The omitted terms in absolute signed evaluation are
$$
 O\big(((1+u)t+u^2)\mathcal W(x)/n^2\big).
$$
Indeed (5) bounds the $\delta$ terms and the remainder of the exponential is bounded in the majorant by $u^2(E^\#)^2 e^{u E^\#}$. The retained polynomial is $\theta^2+(\theta(l_i+l_y)-2u\theta^2 l)/n$. Under $\mathbb E_{iy}$ each $l_i,l_y,l$ equals $F_{iy}$ in expectation up to $O(t(x+x^2)/n)$, by counting the edges involving one or two free labels. Consequently
$$
\begin{aligned}
 Z_H(i,y)&=a+v F_{iy}+R_{iy},\qquad
 a=\frac{\theta}{n-1},\quad v=O(\log n/n^2),\\
 R_{iy}&=O((t\log n+\log^2 n)/n^3)=o(n^{-2}).
\end{aligned}
 \tag{7}
$$
Here $v$ is obtained by integrating $(2\theta-2u\theta^2)/n$ in (4) on the window, and $a$ by integrating $\theta^2$ on the full positive line. Its discarded tails lie within the indicated error.

For different components of $F$ the finer estimate is
$$
 P_{iy}=a'_y+r_i+n^{o(1)}O(t^4/n^8).
 \tag{8}
$$
To prove it set $T_i=\mathbb E_i[c_i e^{-uE}]$, $T_0=\mathbb E[e^{-uE}]$. The components contribute additively to $E$ and $c_i$ is local to its component. Thus $T_{iy}T_0=T_i T_y$ exactly for the indicated pairs, and $T_0=1+o(1)$ uniformly on (6) by (5). We claim
$$
 T_i-T_j=n^{o(1)}O(t^2/n^3)
 \tag{9}
$$
for any two labels. Under $\mathbb E_i$, one can replace $c_i e^{-uE}$ by
$$
 \theta+\frac{l_i-2u\theta l}{n}
     +\frac{-u_i+u\theta\|b\|^2}{n^2}
 \tag{10}
$$
at this accuracy. Indeed the remainders from (5) have this bound even in absolute signed evaluation. Products containing $l_i l/n^2$ or $l^2/n^2$ also do, since each contains an edge internal to the marks. With just one mark forced, the expected absolute contribution of $l$ times any fixed polynomial in $k$ and the exponential majorant is $O(t\mathcal W(x)/n)$ by the edge count. In the exponential remainder use $(E^\#)^2\le C_0(l^2/n^2+t^2 k^4/n^4)$. All other cross terms follow directly from (5).

The terms of orders zero and one in (10) have expectations independent of $i$, by regularity. In the last numerator replace $(u_i,\|b\|^2)$ by $(t,tk)$. Indeed
$$
 u_i=t-l_i+\sum_{w\in S\setminus\{i\}} b^T_{iw},\qquad
 \|b\|^2=tk-2l+2\sum_{\{a,b'\}\subset S} b^T_{ab'},
$$
where $b^T_{ab'}$ counts common neighbors in $F$ restricted to $T$. Each such count has majorant at most twice its unrestricted count. The sums of unrestricted counts on pairs involving $i$, and on all pairs, are at most $t^2$ and $nt^2/2$ respectively. They cost one and two free bits for pairs containing $i$ and pairs avoiding it. This proves (9). For one fixed reference label $o$, write
$$
 T_{iy}=(T_o T_i+T_o T_y-T_o^2)/T_0+n^{o(1)}O(t^4/n^6)
$$
by bounding the product $(T_i-T_o)(T_y-T_o)$. Equation (4) gives an additive row and column approximation for $Z_H$ with error $n^{o(1)}O(t^4/n^7)$. Finally
$$
 K=(I-L_F/n)^{-1},\qquad n(P-\mathbf1\bar p)=K Z_H,\qquad
 \bar p=\mathbf1^{\mathsf T}P/n .
 \tag{11}
$$
The matrix $K$ preserves constants, has bounded absolute row sums, and acts separately within each component of $F$. This gives (8).

## 3. Missing neighbors and the quotient

Put $R_{yy}=0$ in (7) and let $\beta_y=na+tv+\sum_i R_{iy}=1+o(1)$. Thus $Z_H=aJ+vF+R-\operatorname{diag}(\beta)$. Since $K F=nI-(n-t)K$, (11) gives
$$
 P_{iy}=a_y-w_y K_{iy}/n+o(n^{-3})\quad(i\ne y),\qquad
 w_y=\beta_y+(n-t)v=1+o(1).
 \tag{12}
$$
Here $a_y=\bar p_y+a/n\sim1/n$ by the diagonal, $P_{yy}=0$, $K_{yy}=1+O(t/n)$ and $v=o(1/n)$. The Neumann series gives $\|K-I\|_\infty=O(t/n)$ in absolute row norm and $K_{iy}=-F_{iy}/n+O(t/n^2)$ off the diagonal. For instance, the $j$th power of $L_F$ has entries off the diagonal bounded by $j(2t)^{j-1}$ by telescoping against $(tI)^j$. Moreover $\sum_{i\ne y}|K_{iy}|=O(t/n)$. In particular $P_{iy}\sim 1/n$ uniformly off the diagonal, and if $zx$ is a $G$-edge with $z,x$ in distinct $F$-components, then
$$
 Z_G(z,x)\ge1/(2n).
 \tag{13}
$$
In the row sum its $x$ term contributes $P_{zx}$, and all other terms together cost $O(t/n^2)+o(n^{-2})$ since $K_{zx}=0$.

Fix $i$ and write $U=N_G(i)$, $D=|U|$, $M=N_H(i)\setminus U$. Set $a^*=K(e_i-\mathbf1_U/D)$. For $u\in U$,
$$
 a^*_u\le-(1-o(1))/D
$$
because $K_{iu}\le O(t/n^2)=o(1/n)$ and $\sum_{z\in U}K_{uz}=1+O(t/n)$. For $y\in M$, applying $Z_G(i,y)\ge0$ to (12) gives $a^*_y\le o(n^{-2})$. In fact
$$
 a^*_v\le o(n^{-2})\qquad(v\ne i).
 \tag{14}
$$
Indeed $L_H a^*=n(e_i-\mathbf1_U/D)$ by the zero sum. At vertices of $N_F(i)\setminus U$ the function is harmonic and $i$ is not an $H$-neighbor. Apply the maximum principle on this set, using connectivity of $H-i$ by the degree bound. This proves (14).

At $y\in M$ the defining equation gives
$$
 \sum_{v\sim_F y}a^*_v=-(n-t)a^*_y\ge-o(1/n).
 \tag{15}
$$
Every term is at most $o(n^{-2})$ and any term from $U$ would be at most $-1/(2n)$, which is impossible. Therefore
$$
 y\in M\ \Longrightarrow\ N_G(i)\subseteq N_H(y).
 \tag{16}
$$
For connected $F$, apply the three-color argument of [Section 2 of the connected-complement theorem](near_complete.md). In what follows $F$ has several components. Between any two of them all links are present in $G$ or all absent by (16), since a missing link propagates along each $F$-edge at either end. The quotient of these links is connected. Thus $U$ contains at least $t+1$ vertices outside the $F$-component of $i$.

For $w\in N_F(i)\setminus U$ we now have
$$
 a^*_w=-1/n+\frac{|N_F(w)\cap U|}{nD}+O(t/n^2)\le-1/(3n)
$$
since the numerator is at most $\min(t,D-t-1)\le D/2$. Equation (15) and (14) therefore also exclude $F$-edges from $M$ to $N_F(i)$. Hence $M$ is a union of components of $F$, so every internal $H$-edge of a component is present in $G$.

Merge quotient vertices with equal closed neighborhoods, just as in Section 5 of the small-complement note. Use $Q$ for the resulting connected quotient, $s_A$ for the order of a part, $D_A=\sum_{B\sim_Q A}s_B$ and $W_A=s_A+D_A$. Present links are complete, and
$$
 d_i\ge W_A-t-1\quad(i\in A),\qquad s_A\ge t+1 .
 \tag{17}
$$
If $Q$ has no universal vertex, each $i$ has a target in a nonadjacent part. Applying $Z_G(i,x)\ge0$ to such a target with (8) gives $(L_G r)_i\ge -d_i n^{o(1)}O(t^4/n^8)$. Summing the positive parts costs only $n^{o(1)}O(t^4/n^6)$ since the coordinates sum to zero. Thus
$$
 \sum_{y\in A} Z_G(y,x)\le n^{o(1)}O(t^4/n^6)
 \quad(x\in X,\ A,X\text{ distinct and nonadjacent}).
 \tag{18}
$$

## 4. A universal part must exist

Suppose no part is universal. For $t\le n^{3/5}$ use the growing-degree argument in Section 7 of the small-complement note. Its hypotheses are exactly (13), (17), (18), complete links and no equal closed neighborhoods. In its lower bound from (23) sum over the disjoint choices of the first neighbor $z\in B$ as permitted there, gaining a factor $s_B\ge t+1$. For $W_B=O(t)$ the lower bound is $t(nt)^{-5/2-o(1)}$, contradicting (18) since $t^{11/2}/n^{7/2}$ tends to zero polynomially. For $W_B/t\to\infty$ it is $t n^{-4-o(1)}$, again a contradiction since $t^3/n^2$ tends to zero polynomially. Further subsequences cover both alternatives.

Suppose $t\ge n^{3/5}$. Choose $A$ minimizing $W_A$ and take a two-edge path $A B X$ in $Q$ with $X$ outside the closed neighborhood of $A$. Fix $z\in B$ and $x\in X$. Write $s=s_A$, $D=D_A$, $W=W_A$. A passage through $A$ starts uniformly in $A$ and stops on leaving it. Write $h_y$ for its probability of visiting $y\in A$ and $h=\max_y h_y$. The exit label is uniform on the $D$ exterior neighbors and independent of the passage record. Starting there, let $p$ be the probability of reaching $\{z,x\}$ before entering $A$, counting the start. We have $0<p<1$.

### Both stopping vertices

Put $H_0=1/s+1/D=W/(sD)$. We claim
$$
 h\le H_0,\qquad
 \frac{-\log(1-H_0)}{-\log(1-p)}\le 3/4+o(1).
 \tag{19}
$$
The first bound follows from the expected visit count $d_y/(sD)$ in Section 6 of the small-complement note. The effective resistance $R$ in $G$ between grounded $A$ and the wired pair $\{z,x\}$ satisfies $p=1/(sDR)$ by summing the current into $A$ at voltage one on the pair. Send one unit of current to $A$, with fractions $d_z/(d_z+d_x)$ and $d_x/(d_z+d_x)$ entering at $z,x$ respectively. The energy of this flow with prescribed sources bounds $R$ above since the wired problem minimizes over splits. Explicitly, for the unit wired flow and any such flow the difference has zero total source on the pair and on $A$, so its energy cross term with the wired flow vanishes by summation against the wired voltage.

As in the mean decomposition of (27) in the small-complement note, separate the part means and their orthogonal deviations. In the quotient the flow using $XB,BA$ costs at most $2/(t+1)^2$ since each link conductance is at least $(t+1)^2$. The minimal energy at those part means is at most this value by the same orthogonality argument. The internal source deviations in $B,X$ lie in distinct orthogonal blocks. Their costs are bounded by the squares of the indicated fractions times $(1+1/D_B)/d_z$ and $(1+1/D_X)/d_x$, respectively, by (27)–(28) of that note. Hence
$$
 R\le 2/(t+1)^2+\frac{1+1/(t+1)}{d_z+d_x}.
$$
Here $d_z\ge\max(2(t+1),W-t-1)$ and $d_x\ge W-t-1$ by minimality of $W$ and (17). It follows that
$$
 H_0/p=WR\le o(1)+\frac{(1+o(1))W}{\max(2(t+1),W-t-1)+W-t-1}\le 3/4+o(1),
$$
using $W\ge2(t+1)$ and $n/t^2=o(1)$. The maximum of the fraction without the $1+o(1)$ factor occurs at $W=3(t+1)$. Since $H_0=o(1)$, this proves (19).

### Discarding early covers

For $j$ independent passages let $C_j$ be the probability that their records cover $A$, and $R_y(j)$ the probability that they cover exactly $A\setminus\{y\}$. Put
$$
 j_0=\left\lfloor\frac{3\log s}{4H_0}\right\rfloor .
$$
Then $C_{j_0}=n^{-\omega(1)}$. In each passage, after the uniform initial label, use independent rate-one proposals for every label of $A$ and every exterior neighbor, accepting internal proposals along edges and exiting at the first exterior proposal. The internal records are contained in all the initial labels and proposed internal labels. Conditional on the number of these labels, they are independent and uniform. The count for $j_0$ passages is $j_0$ plus a Poisson variable of random mean $sT$, where $T$ sums $j_0$ independent rate-$D$ exponentials. Its expectation is $j_0(1+s/D)\le(3/4)s\log s$. Since $s,D\ge n^{3/5}$ we have $j_0\gg n^{1/2}$. Exponential concentration for this sum and the Poisson variable bounds the count by $(4/5)s\log s$ except with superpolynomially small probability. For clarity one may enforce $T\le1.02j_0/D$ and then bound the count by using a Poisson variable of mean $1.02s j_0/D$. Finally a Poisson sample of mean $(9/10)s\log s$ has at least that many labels with probability $1-n^{-\omega(1)}$, and covers with probability $(1-s^{-9/10})^s\le e^{-s^{1/10}}$. This proves the claim.

The comparison at the last newly visited label in Section 6 of the small-complement note, restricted to passages after $j_0$, gives
$$
 (C_k-C_{j_0})_+\le 4(1-H_0)^{-(k-j_0)}\sum_{y\in A}R_y(k)\qquad(k\ge j_0).
 \tag{20}
$$
Indeed only indices $j_0<j\le k$ remain in the geometric sum in the proof of (25) there. For $k<j_0$ the positive part vanishes.

Start at $z$ and stop at the first positive-time hit of $\{z,x\}$. Full coverage with final vertex $x$ occurs with probability at least $1/(2nd_z)$ by (13). The number $N$ of passages has $\Pr(N>k)\le(1-p)^k$, so restricting to $N\le k_0=\lceil\log(4nd_z)/[-\log(1-p)]\rceil$ retains at least $1/(4nd_z)$. Given the exterior record the independent passages have the preceding law. Subtracting $C_{j_0}$ in each conditional probability loses at most $n^{-\omega(1)}$ in total. In particular $k_0\ge j_0$. Apply (20) and prepend $yz$ to each walk omitting $y$ as in the small-complement note. The contribution to $\sum_{y\in A} Z_G(y,x)$ from that first step alone is at least
$$
 \frac{(1-H_0)^{k_0-j_0}}{32nd_z}
 \ge s^{3/4-o(1)}(nd_z)^{-7/4-o(1)}
$$
by (19). Summing over $z\in B$ gives at least $t^{7/4} n^{-7/2-o(1)}$, contradicting (18) since $t^{9/4}/n^{5/2}\le n^{-1/4}$. Thus there is a universal part.

## 5. A universal part suffices

The following deterministic observation is useful here. Suppose a connected graph $G$ on $n$ labels has combinatorial Laplacian gap $\lambda\ge n^\sigma$ for a fixed $\sigma>0$, a vertex $y$ of degree $(1-o(1))n$, and $P_G(i,j)=(1+o(1))/n$ uniformly for $i\ne j$. Then
$$
 \delta(G)\ge n/4,\qquad \lambda_2(L_G)\ge n/5
 \tag{21}
$$
for all large $n$.

Use rate one on each edge and start uniformly. For any $A$ of one to three vertices, uniformly over $0\le u\le2\log n$,
$$
 \Pr(\tau_A>u)=\left(1+O((1+\log n)/\lambda)\right)
                 \exp\left(-\frac{u}{n}\sum_{i\in A}d_i\right).
 \tag{22}
$$
Indeed the normalized constant on the surviving set has Rayleigh quotient $r=\sum_{i\in A}d_i/n+O(1/n)$ and residual norm at most three after subtracting $r$, since exit rates are between zero and three. The killed second eigenvalue is at least $\lambda$ by interlacing. The first eigenvalue $r_1\le r$ satisfies $r-r_1\le9/(\lambda-r)$ by taking the spectral mean of $(v-r_1)(v-\lambda)\ge0$ over the eigenvalues $v$. The squared projection of the test vector outside the first eigenspace is at most $9/(\lambda-r)^2$ by the residual. The survival from the uniform start is the quadratic form of the killed semigroup on this vector times $1-|A|/n$, proving (22).

Write
$$
 S=\sum_i n^{-d_i/n}.
$$
We claim $S=n^{o(1)}$. Otherwise on a subsequence $S\ge n^a$ for fixed $0<a<\min(1,\sigma)$. Put $u_\pm=(1\pm a/4)\log n$. Before $u_-$, full coverage costs at most $(1-e^{-u_-})^{n-1}=n^{-\omega(1)}$, by the required independent direct proposals. Finishing at $y$ after $u_+$ costs at most $n^{-1-a/4+o(1)}$ by (22). In the middle interval the sum of $e^{-u d_i/n}$ over $i\ne y$ is at least $n^{3a/4}-1$. Conditional on $\tau_y>u$, let $N$ count unseen vertices other than $y$. By taking ratios in (22), its mean is $(1+O(\log n/\lambda))$ times that sum, and its second factorial moment is bounded above by $(1+O(\log n/\lambda))$ times the square of the sum. Thus
$$
 \Pr(N=0\mid \tau_y>u)\le O(n^{-3a/4}+\log n/\lambda).
$$
The density of finishing at $y$ is at most this probability times $\Pr(\tau_y>u)$ since the instantaneous jump rate to $y$ is at most one. The integral on the middle interval is $o(1/n)$ by (22). We have contradicted the assumed finishing probabilities, proving the claim.

In particular all but $o(n)$ degrees are $(1-o(1))n$ in the sense that for any fixed $\eta>0$ at most $n^{1-\eta+o(1)}$ labels have $d_i\le(1-\eta)n$. Write $B=\{i:d_i\le n/3\}$, so $|B|\le n^{1/3+o(1)}$. Suppose $d_z<n/4$. At $u=2\log n$, by (22) we have $\Pr(\tau_z>u)\ge(1-o(1))n^{-1/2}$. Conditional on this survival the chance that any label outside $B$ is unseen is at most
$$
 (1+o(1))\sum_{i\notin B}n^{-2d_i/n}\le (1+o(1))n^{-1/3}S=o(1)
$$
by (22). Thus the chance of finishing in $B$ is at least $(1-o(1))n^{-1/2}$, contrary to $O(|B|/n)$. This proves the first assertion of (21). The complementary graph has maximum degree at most $3n/4$ and $o(n^2)$ edges. Its adjacency operator has norm bounded by its Frobenius norm $o(n)$, so its Laplacian has norm at most $3n/4+o(n)$. This proves (21).

To apply this observation take the universal part $A$ of $Q$. Every vertex there has degree at least $n-1-t$, and $s_A\ge t+1$. In the complement of $G$ there are no edges from $A$ to its exterior, the internal maximum degree in $A$ is at most $t$, and the exterior Laplacian has norm at most $n-s_A$. Hence $\lambda_2(L_G)\ge\min(n-2t,s_A)\ge n^{9/20}$ eventually. Equation (12) supplies the uniform finishing probabilities, so (21) applies. Now $G,H$ satisfy [Theorem 4](precise.md) with reference degree $n$ and are equal for all sufficiently large $n$. This completes the proof. $\square$

## 6. A criterion using a single vertex

**Proposition.** Let $G$ be connected with $P_G(i,j)=(1+o(1))/n$ uniformly for $i\ne j$. A vertex of degree $n-1-o(n/\log n)$ suffices to imply (21). In particular any two such graph sequences with identical matrices are eventually equal by [Theorem 4 on unequal degrees](precise.md).

Suppose the graph $G$ has a vertex $y$ with $m=n-1-r$ neighbors $B$, where $r=o(n/\log n)$. Write $S=V\setminus(B\cup\{y\})$. Start uniformly on $B$. Use the rate-one edge clocks, the trace on $B$ and the independent killing time $T$ of rate one for $y$ as in [Lemma 1 of the small-complement paper](small-complements.md). Write $C(s)$ for the event of all direct target proposals in $B$ other than the start by trace time $s$. Write $W$ for the event that $y$ is the final discovery.

In addition to independent direct rate-one proposal clocks for every label of $B$, run one independent rate-one clock for each $v\in S$. Whenever the $v$ clock rings, pre-sample a full excursion from $v$ to $B$, even if the current site is not adjacent to $v$. Execute the excursion only if the first edge is available. By independent Poisson marking the **proposed** return labels have independent Poisson clocks of rates
$$
 m_j=\sum_{v\in S}\Pr_v(X_{\tau_B}=j),\qquad j\in B,\qquad \sum_j m_j=r.
$$
They are independent of all direct target clocks. The event $W$ requires every label of $B$ other than the start to be proposed by one of the two mechanisms by $T$. This necessary event also contains $C(T)$. Thus, by concavity of $a\mapsto\log(1-e^{-as})$ for $s>0$,
$$
 \Pr(W,C(T)^c)\le
 \int_0^\infty e^{-s}\big(1-e^{-(1+r/(m-1))s}\big)^{m-1}ds-\frac1m
 =O(r\log n/n^2).
 \tag{23}
$$
For the last estimate, put $a=1/(1+r/(m-1))$ and substitute $u=e^{-s/a}$. The integral is $a\int_0^1 u^{a-1}(1-u)^{m-1}du$. Its derivative with respect to $a$ is $O(m^{-a}\log m)$ uniformly on $1/2\le a\le1$, by bounding $(1-u)^{m-1}\le e^{-mu/2}$ and scaling $u$ by $m$. Here $m^{1-a}=1+o(1)$, giving (23).

Using the assumed uniform estimate, $\Pr(C(T),W^c)=1/m-\Pr(W)+\Pr(W,C(T)^c)=o(1/n)$. The Jensen argument in that lemma shows $\delta(G)\gg n/\log n$ in the sense that $\delta(G)\log n/n\to\infty$. Indeed any label of degree $O(n/\log n)$ would make the conditional lower bound at $s\in[\log n+A,\log n+A+1]$ bounded below by a positive constant for fixed $A>1$, contradicting the preceding estimate after integration.

We claim that $o(n/\log n)$ vertices have degree $\le 3n/4$. It suffices to count the set $L$ of such labels in $B$. Fix $s$ in the same interval with $e^{-A}<1/32$. For each $j\in L$ require that it is not the start and gets just one direct proposal by $s$. Conditional on these requirements, the start is uniform on $B\setminus\{j\}$ and the proposal time is uniform. Suppress all trace entrances to $j$. The remaining trace is symmetric, hence stationary, and the probability of an extra entrance before $s$ is at most $sr/(m-1)=o(1)$ by integrating the suppressed rate. In this trace the single direct proposal is rejected with probability at least $1-d_j/(m-1)\ge 1/5$ eventually. Requiring the remaining direct proposals for $C(s)$ costs at most $e^{-A}$. Thus the event of these requirements, $C(s)$ and failure to visit $j$ has probability at least $c\log n/n$ uniformly. The sum $N$ of their indicators over $L$ has expectation at least $c|L|\log n/n$, and second moment at most $C(w+w^2)$ for $w=|L|\log n/n$ by independence of the single-proposal counts. Cauchy–Schwarz gives probability at least $c' w/(1+w)$ of at least one failure when $L$ is nonempty. Integrating against the killing density and using $\Pr(C(T),W^c)=o(1/n)$ proves the claim.

Let $H'$ be the vertices of degree above $3n/4$ and put $m'=|V\setminus H'|=o(\delta(G))$. The induced graph on $H'$ has Laplacian gap at least $|H'|-n/2$ by the complement bound. Shift a vector to have mean zero on $H'$. Its energy on the cross edges is at least
$$
 (\delta(G)-m')\sum_{i\notin H'} f_i^2/2-m'\sum_{i\in H'} f_i^2
$$
by $(a-b)^2\ge a^2/2-b^2$. Adding the internal bound and using the fact that a constant shift can only increase the squared norm of an initially mean-zero vector proves $\lambda_2(L_G)\ge\delta(G)/3$ eventually. Section 5 above now gives $\delta(G)\ge n/4$ and $\lambda_2(L_G)\ge n/5$. $\square$

## 7. Exact checks

The [checker](check_static.py) verifies (1) on every connected labelled graph of orders three through five, with arbitrary degrees. It solves both killed systems, checks $K[S,S]c=\mathbf1$ and sums with the inclusion-exclusion signs. Separately it computes $P$ from first-hit probabilities using [exact elimination](verify_cuts.py). All 59,176 instances of (1) and all 15,040 off-diagonal entries of $L_HP$ agree.

For the flow comparison in Section 4 take three parts $A,B,X$ linked along a path, of respective sizes $s,D,l$ in $\{3,4,6\}$. Give each part an empty internal graph, a path or a clique, using the same choice for all three. Pin $A$ to zero and both $z\in B,x\in X$ to one. For all choices of these terminals the program solves the harmonic equations, checks the identity $1/R=sDp$ and verifies the bound
$$
 R\le\frac{1}{sD}+\frac{1}{Dl}+
         \frac{1+1/\min(s+l,D)}{d_z+d_x}
$$
from the two internal deviations and the two links. All 1,521 comparisons use rational arithmetic. Run `python3 -ESB check_static.py` and compare [the output](check_static.txt). These checks are independent of the limiting proof.
