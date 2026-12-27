# Reconstruction near the complete graph

On a connected simple graph $X$, let $P_X(i,y)$ be the probability that ordinary simple random walk started at $i$ discovers $y$ last, counting its start as seen. All graphs below have the same $n$ labels. We study when $P_X$ determines every edge of $X$. All logarithms are natural.

**Theorem 1.** There are absolute constants $c>0$ and $n_0$ with the following property. Let $n\ge n_0$ and let $F$ be any simple graph with
$$
 1\le\Delta(F)\le c\,\frac{n\log\log n}{\log n}.
$$
Then its complement $H$ is connected. Every connected simple graph $G$ on the same labels satisfying $P_G=P_H$ equals $H$.

The [previous unequal-degree argument](missing-degrees.md), denoted **M**, covers $\Delta(F)=o(n/\log n)$. As explained there, the nonempty deletion assumption is necessary because the complete graph and the cycle have the same finishing matrix. The [regular argument](regular-full-range.md), denoted **R**, gives a comparison of passages through parts of a graph that will also be useful here. We use [Theorem 4 on unequal degrees](precise.md) in the following form. If both graphs have minimum degree and combinatorial Laplacian gap bounded below by fixed positive multiples of $n$, equality of their finishing matrices implies equality of the graphs for all sufficiently large orders. We write R(22), for instance, for equation (22) in R.

The extra factor in Theorem 1 affects both the probabilities and the argument about a competing graph. The ratios of finishing probabilities need no longer tend to one. We first show that one vertex of high degree still forces a linear gap in the competitor. In expanding the probabilities we incorporate the individual missing degrees into the weights of a signed sum. Two terms of this expansion are important even when their signs would be lost in a uniform error estimate. A harmonic equation controls the weighted neighbor sum and the codegree sum simultaneously.

Write
$$
 \ell=\log n,\quad t=\Delta(F),\quad f_i=d_F(i),\quad
 g=\min_i f_i,\quad e_i=f_i-g,\quad L_*=(1+g)t.
$$
We prove the result along every sequence with
$$
 n^{3/5}\le t=o(n\log\ell/\ell).
 \tag{1}
$$
Smaller degrees are covered by M. This suffices for the stated absolute constants. Otherwise one could choose counterexamples of strictly increasing order with $t\ell/(n\log\ell)\le1/k$ at the $k$-th order. Infinitely many would lie either below $n^{3/5}$ or in the range (1).

We write $X\lesssim_\ell Y$ if $|X|\le C_\epsilon\ell^\epsilon Y$ for every fixed $\epsilon>0$, eventually, and $X\asymp_\ell Y$ for the two inequalities on positive quantities. Thus any fixed product of the allowed losses is $\ell^{o(1)}$. All estimates are uniform over the indicated labels and sets. In particular, with
$$
 C_n=1+t\ell/n=o(\log\ell)
$$
we have $e^{O(C_n)}=\ell^{o(1)}$.

## 1. A single vertex of high degree

**Proposition 2.** Suppose a connected graph $G$ has a vertex $y$ of degree $n-1-o(n\log\ell/\ell)$ and
$$
 P_G(i,y)\gtrsim_\ell 1/n\quad(i\ne y),\qquad
 \max_{i\ne j}P_G(i,j)\le n^{-1+o(1)}.
 \tag{2}
$$
Then $\delta(G)\ge n/4$ and $\lambda_2(L_G)\ge n/5$ eventually, where $L_G$ denotes the combinatorial Laplacian.

### Coverage on removing the vertex

Run the continuous walk of rate one along each edge on $G-y$, starting uniformly on $B=N_G(y)$. Write $m=|B|$ and $r=n-1-m$. Its time spent in $B$ is the trace time. Kill the walk at an independent exponential threshold of mean one for that time. This gives the original process up to its first hit of $y$. Let $F_0(s)$ be the probability of covering $G-y$ by trace time $s$, counting excursions off $B$. Every component of $G-y$ meets $B$, so the trace runs indefinitely. At a deterministic $s$ the convention at a collapsed excursion is immaterial. The lower bound in (2) gives
$$
 \int_0^\infty e^{-s}F_0(s)\,ds\gtrsim_\ell 1/n.
 \tag{3}
$$

As in R, Section 6, propose each direct target in $B$ at rate one and each excursion through a vertex $v$ outside $B\cup\{y\}$ at rate one, all independently in trace time. Pre-sample an excursion from $v$ until its return to $B$ even for a rejected proposal. The proposed return labels have independent Poisson clocks of rates $a_j$ summing to $r$, by Poisson marking. Covering $B$ requires all labels other than the start to have been proposed. Conditional on the start, concavity of $\log(1-e^{-bs})$ in $b$ gives
$$
 F_0(s)\le (1-e^{-(1+r/(m-1))s})^{m-1}.
$$
For $s\le\ell$ this is at most $\exp(-c_0 n e^{-s})$ with $c_0=\ell^{-o(1)}$, for instance $c_0=(m-1)e^{-r\ell/(m-1)}/n$. The integral in (3) below $\ell-D$ is at most $e^{-c_0 e^D}/(c_0 n)$ and that above $\ell+D$ at most $e^{-D}/n$. Choose $D\to\infty$, $D=o(\log\ell)$, large enough that each is at most a quarter of the lower bound. This is possible since both $|\log c_0|$ and the logarithmic loss in (3) are $o(\log\ell)$. Monotonicity and the remaining integral give
$$
 F_0(\ell+D)\gtrsim_\ell1.
$$

At ordinary time $T_0=\ell+\ell^{3/4}$, expected time spent outside $B$ is at most $T_0r/m=O(1+\log\ell)$ since the symmetric semigroup preserves the upper bound $1/m$ on the starting density. The probability of trace time below $\ell+D$ is $O((1+\log\ell)/\ell^{3/4})$ by Markov's inequality. Thus the chance of covering $G-y$ by ordinary time $T_0$ is at least $\ell^{-o(1)}$.

### Consequences of a short cover

Let $X=G-y$, $N=n-1$ and $d_i=d_X(i)$ in this paragraph. At each time the marginal probability at any vertex is at most $2/N$. Hence the probability of visiting $j$ by $T_0$ is at most $2(1+T_0d_j)/N$ by counting arrivals. It follows that $\delta(X)\ge N/\ell^{1+o(1)}$. We also claim
$$
 |\{j:d_j\le(1-\eta)N\}|\le N^{1-\eta+o(1)}
 \quad(0<\eta<1\text{ fixed}).
 \tag{4}
$$
For each target $j$ use an independent rate-one Poisson clock on its accumulated exposure
$$
 A_j(T_0)=\int_0^{T_0}\mathbf1_{\{X_s\sim j\}}\,ds,
$$
where $X_s$ is the position of the walk. A ring moves the walk to the target. This generates exactly the desired process by memorylessness. Write $E_j$ for the independent first exponential thresholds. A cover requires $A_j(T_0)\ge E_j$ for all but possibly the start.

Put $a=\log N$ and $B'=\{j:E_j\ge a-\sqrt a\}$. The expected size is $e^{\sqrt a}$. Except with probability $o(\ell^{-1})$,
$$
 |B'|\sim e^{\sqrt a},\qquad
 \max_i\left|\frac{|B'\cap N_X(i)|}{|B'|}-\frac{d_i}{N}\right|=o(1).
$$
Indeed a deviation $a^{-1/4}e^{\sqrt a}$ from the mean of any of the $N+1$ counts costs at most $2\exp(-c_1 a^{-1/2}e^{\sqrt a})$ by the Bernoulli exponential moment bound. Sum the exposure requirement over $B'$. Since $T_0\sim a$, a cover on this event implies
$$
 \int_0^{T_0}(1-d_{X_s}/N)\,ds=o(a).
 \tag{5}
$$

For $h_j(i)=\mathbf1_{\{i\sim j\}}$ and generator $\mathcal L$ we have
$$
 |(\mathcal L h_j)(i)-(d_j-Nh_j(i))|\le N-d_i,
$$
by comparing with the sum over all targets. The martingale
$$
 M_j(T_0)=h_j(X_{T_0})-h_j(X_0)-
                   \int_0^{T_0}(\mathcal L h_j)(X_s)\,ds
$$
has second moment at most $NT_0$, by integrating the squared jump increments times their rates. Chebyshev and a union bound give $\max_j|M_j(T_0)|\le Na^{3/4}$ except with probability $O(a^{-1/2})$. Thus (5) gives
$$
 \max_j|A_j(T_0)-T_0d_j/N|=o(a)
$$
on successful covers outside the exceptional events, with deterministic errors tending to zero after division by $a$.

If at least $N^{1-\eta+\epsilon}$ vertices had degree at most $(1-\eta)N$ along a subsequence for fixed $\epsilon>0$, all but one of their thresholds would have to lie below $(1-\eta+o(1))a$. By independence the number exceeding that threshold has binomial mean at least $N^{\epsilon+o(1)}$, so this event has exponentially small probability in a positive power of $N$. Together with the exceptions just bounded, this contradicts the cover probability $\ell^{-o(1)}$. This proves (4) without requiring independence between the thresholds and the occupation event.

### From a polynomial gap to a linear gap

Return to $G$, with $d_i=d_G(i)$. We have $\delta(G)\ge n/\ell^{1+o(1)}$ and $|\{i:d_i\le an\}|\le n^{a+o(1)}$ for any fixed $0<a<1$ by (4), first increasing $a$ by an arbitrarily small fixed amount. Thus
$$
 \sum_i n^{-d_i/n}=n^{o(1)}
 \tag{6}
$$
by partitioning $[0,1]$ into intervals of arbitrarily small fixed width.

All but $m'\le n^{3/4+o(1)}=o(\delta(G))$ vertices have degree above $3n/4$. The graph induced on those vertices has Laplacian gap at least $n/2-m'$ by the complement bound. Shift a mean-zero vector to have mean zero there, denoting the shifted vector by $v$ and the large set by $B''$. Energy is unchanged and squared norm cannot decrease. The cross edges have energy at least
$$
 (\delta(G)-m')\sum_{i\notin B''}v_i^2/2-m'\sum_{i\in B''}v_i^2
$$
by $(a-b)^2\ge a^2/2-b^2$. Thus $\lambda_2(L_G)\ge\delta(G)/3$ eventually.

Now apply the elementary killed-walk estimate R(22), using just this gap. For a uniform start with rate one per edge and $|A|=1,2$ it gives
$$
 \Pr(\tau_A>2\ell)=(1+o(1))n^{-2\sum_{i\in A}d_i/n}.
$$
Indeed on the surviving vertices the normalized constant has Rayleigh quotient $\sum_{i\in A}d_i/n+O(1/n)$ and bounded residual norm. Interlacing places the second eigenvalue above the full gap, as required in R(22).

If $d_z<n/4$, then $z$ is unseen by $2\ell$ with probability at least $(1-o(1))n^{-1/2}$. Given this event every label outside $B_0=\{i:d_i\le n/3\}$ has been seen except with probability at most
$$
 (1+o(1))\sum_{i\notin B_0} n^{-2d_i/n}\le n^{-1/3+o(1)}
$$
by the pair estimate and (6). Thus finishing in $B_0$ has probability at least $(1-o(1))n^{-1/2}$, contradicting the upper bound $|B_0|n^{-1+o(1)}\le n^{-2/3+o(1)}$ in (2). This proves $\delta(G)\ge n/4$. The complement of $G$ now has maximum degree at most $3n/4$ and $o(n^2)$ edges by (4). Its adjacency norm is at most its Frobenius norm $o(n)$, so its Laplacian norm is at most $3n/4+o(n)$. This proves Proposition 2. $\square$

## 2. The signed sum with individual rates

Assume (1). We have $\lambda_2(L_H)\ge n-2t$ by the complement formula $L_H=nI-J-L_F$ with $J$ the all-ones matrix, so $H$ is connected. Suppose $P=P_G=P_H$ for a connected competitor and set $Z_X=L_XP$ for $X=G,H$. The first-step identity gives
$$
 Z_X(i,y)=d_X(i)\Pr_i^X(y\text{ is last and is reached before returning to }i)\ge0
 \quad(i\ne y).
 \tag{7}
$$
Indeed starting afresh at the first neighbor loses precisely the event in this formula. Also
$$
 K=(I-L_F/n)^{-1},\qquad
 n(P-\mathbf1\bar p)=KZ_H,\qquad
 \bar p=\mathbf1^{\mathsf T}P/n .
 \tag{8}
$$
Here $\bar p$ is a row vector and $\mathbf1$ is a column vector. The symmetric matrix $K$ fixes constants. In absolute row and column sum norm $K-I=O(t/n)$. Off the diagonal
$$
 K_{ij}=-F_{ij}/n+O(t/n^2)
 \tag{9}
$$
where $F_{ij}$ is the adjacency indicator. Indeed in the Neumann series the $k$-th power of $L_F$ has off-diagonal entries bounded by $k(2t)^{k-1}$ by telescoping against the diagonal degree matrix.

### Marking vertices

We recall the exact integral of R, Section 1, in the notation of M. For a set $S$ of marks write $T=V\setminus S$, $k=|S|$, $l=e_F(S)$, $l_i=|N_F(i)\cap S|$. On $T$ use
$$
 B_T=(nI-L_F[T,T])^{-1},\qquad b=(l_w)_{w\in T}.
$$
For $i\in S$ let $v_i$ indicate its $F$-neighbors in $T$. Put
$$
\begin{gathered}
 \theta_i=1-f_i/n,\quad
 \delta_i=v_i^{\mathsf T} B_T b/n,\quad
 c_i=\theta_i+l_i/n-\delta_i,\quad
 \delta=b^{\mathsf T}B_T b/n,\\
 C=\sum_{i\in S}c_i=\sum_{i\in S}\theta_i+E,\qquad E=2l/n-\delta .
\end{gathered}
 \tag{10}
$$
For $i\ne y$,
$$
 Z_H(i,y)=n\int_0^\infty
 \sum_{S\supseteq\{i,y\}}(-1)^{|S|-2}c_i c_y e^{-uC}\,du+O(n^{-20}).
 \tag{11}
$$
To see this use inclusion-exclusion on labels missing before the first hit of $y$ in (7). For $S\supseteq\{i,y\}$ the resulting term before applying the sign is
$$
 (\mathbf1-v_i)^{\mathsf T}(nI-L_F[T,T]-J)^{-1}(\mathbf1-v_y)
     =n c_i c_y/C-1+v_i^{\mathsf T} B_T v_y.
$$
The inverse counts expected occupation before hitting the marks for the walk of rate one per edge, with the first step in (7) and the final jump giving the two vectors. The equality follows from the rank-one inverse identity, using $B_T\mathbf1=\mathbf1/n+B_T b/n$ and $C=n(1-\mathbf1^{\mathsf T}B_T\mathbf1)$. The empty surviving set gives zero. The constant cancels. In the last term, power $j$ of $L_F[T,T]/n$ uses at most $j+1$ free membership bits and therefore cancels unless $j\ge n-3$. The remaining absolute sum is at most $2^n(t/n)\sum_{j\ge n-3}(2t/n)^j=O(n^{-20})$. Since each $c_i=1+O(t/n)$, the integral for $1/C$ is valid.

### Absorbing the missing degrees

For $u>0$ define $q=e^{-u}$, $r=nq$ and, for $0\le f\le t$,
$$
 q(f)=q e^{uf/n},\qquad
 p(f)=-\frac{q(f)}{1-q(f)},\qquad
 \rho(f)=\frac{e^{uf/n}}{1-q(f)} .
$$
Use subscripts $i$ for evaluation at $f_i$. Write $\mathbb E_A$ for the signed product evaluation forcing the labels in $A$ marked, with all other marks having the individual Bernoulli weights $p_i$ for presence and $1-p_i$ for absence. Put
$$
 T_A=\mathbb E_A\left[e^{-uE}\prod_{i\in A}c_i\right],\qquad
 S_A=T_A\prod_{i\in A}\rho_i.
$$
Use subscripts $0,i,iy$ for the empty set, one mark or two distinct marks. Define
$$
 I=[\log(n/(100\ell)),30\ell],\qquad d\mu=n q^2\prod_i(1-q_i)\,du .
$$
By expanding the product, for any set $A$ of forced marks,
$$
 q^{|A|}S_A\prod_j(1-q_j)
 =\sum_{S\supseteq A}(-1)^{|S\setminus A|}e^{-uC(S)}
                                    \prod_{i\in A}c_i(S).
$$
Indeed each unforced marked label contributes $-q_j$ and each absent one contributes one. Thus (11) integrates $S_{iy}$ against $d\mu$ on the full half-line, up to its stated error. We will use
$$
 \begin{gathered}
 Z_H(i,y)=\int_I S_{iy}\,d\mu+O(n^{-12})\quad(i\ne y),\\
 S_{iy} T_0=S_i S_y\quad
       \text{if }i,y\text{ lie in different components of }F .
 \end{gathered}
 \tag{12}
$$
The second equality is exact by additivity of $E$ over the components, locality of $c_i$ and the product weights.

### Coefficient bounds and moments

For a function of the membership bits use its square-free monomial expansion. Write $h^\#(S)$ for the sum of the absolute coefficients supported in $S$. This bound is submultiplicative and remains valid on sets containing any forced marks after fixing those bits. It also permits bits to be forced absent. The variant weighting a term of degree $j$ by $2^j$ is submultiplicative as well. Expand $B_T$ in powers of $L_F[T,T]/n$. In these bounds each restriction to $T$ costs at most two, or three with weights, by expanding $1-\mathbf1_{\{w\in S\}}$. The absolute row and column sums of $L_F$ are at most $2t$. Thus a geometric series of ratio at most $6t/n$ gives
$$
 \delta_i^\#\le C f_i k/n^2,\quad
 \delta^\#\le C t k^2/n^2,\quad
 E^\#\le C\min(k^2/n,tk/n).
 \tag{13}
$$
Here and below $C$ in bounds denotes a changing absolute constant. Indeed in the endpoint vectors one has $b_w\le\min(k,t)$ and $\sum_w b_w\le tk$ before imposing the restrictions. In this calculation the functions of $S$ are extended by the formulas in (10) even when a distinguished $i$ has not been forced, always taking $v_i$ to indicate its neighbors outside $S$. With weights at the full set the same calculation gives $O(1)$ for $c_i$ and $O(t)$ for $E$ and $E-\sum_{i\in S}f_i/n$.

On $I$, $|p_i|\lesssim_\ell r/n$ and $1\le\rho_i\lesssim_\ell1$. The absolute signed evaluation of $h$ is bounded by ordinary expectation of $h^\#$ with independent bits of parameters $|p_i|$ on the free labels, by evaluating monomials. Write $\mathcal W$ for a changing bound $\ell^{o(1)}(1+r)^{O(1)}$. Any fixed products of such bounds have the same form. For a bounded number of forced marks and any fixed $b,B>0$ the ordinary expectation of
$$
 (1+k)^b \exp\big(Bu\min((1+k)^2/n,t(1+k)/n)\big)
 \tag{14}
$$
is at most $\mathcal W$. Below $k=n^{1/3}$ the exponential is bounded and one can use factorial moments of the independent bits. Above it the exponential is at most $e^{O(C_n)(1+k)}$. The exponential moment at a larger argument by a fixed constant has log at most $\ell^{1+o(1)}$ by the ordinary generating function. This is negligible against the tail factor $e^{-n^{1/3}}$. Each distinct additionally prescribed free mark costs a factor $\lesssim_\ell r/n$, since (14) allows these marks to be forced.

The substitution $r=nq$ gives
$$
 \int_I d\mu\asymp_\ell \frac1n,\qquad
 \int_I\mathcal W\,d\mu\lesssim_\ell\frac1n .
 \tag{15}
$$
Indeed $d\mu$ in decreasing $r$ has density $r\prod_i(1-q_i)/n\le re^{-r}/n$. For the lower bound take $e^{-40C_n}\le r\le2e^{-40C_n}$, where $\sum q_i\le r e^{30C_n}$, so the product is bounded below by a positive constant. By (13)–(14), uniformly on $I$,
$$
 T_0=1+O(u\mathcal W/n),\quad
 T_i=\theta_i+O(u\mathcal W/n),\quad
 T_{iy}=\theta_i\theta_y+O(u\mathcal W/n).
 \tag{16}
$$
Indeed $(c_i-\theta_i)^\#\le C k/n$ there and $E^\#\le C k^2/n$ gives the linear cost of the exponential. In particular all three expressions tend uniformly to one.

### Discarding the tails

We verify the first line of (12). Above $30\ell$ use $C\ge(1-O(t/n))k$ directly in (11). Summing absolute values gives the bound
$$
 C' n e^{-2(1-o(1))u}(1+e^{-(1-o(1))u})^{n-2}
$$
on the integrand for an absolute $C'$, sufficient after integration. Below the window we have $r\ge100\ell$. Set $\delta_0=c_2/C_n$ with a sufficiently small fixed $c_2>0$. Although this cutoff can tend to zero, $e^{B C_n}\ell^B n^{-\delta_0/2}=o(1)$ for every fixed $B>0$, since $C_n=o(\log\ell)$ and $\log n=\ell$.

For $u\le\delta_0\ell$ factor the original $q^k$ out of $e^{-uC}$, leaving the exponential of $-u(E-\sum_{i\in S}f_i/n)$. The free signed weights now have common parameter $-q/(1-q)$ and the external factor is $nq^2(1-q)^{n-2}$. If $q\ge1/2$, a monomial on $j$ free bits after multiplication by $(1-q)^{n-2}$ costs at most $2^j2^{-(n-2)}$. The weighted coefficient estimate gives an exponentially small integral since $u$ is bounded and $t=o(n)$. If $q\le1/2$, use the ordinary absolute evaluation with mean free count at most $2r$. The pointwise majorant is $O(e^{C'utk/n})$ by (13). Since $ut/n\le c_2$, choosing $c_2$ small gives expectation $O(e^{r/4})$ by the binomial generating function. The outside factor then gives sufficient decay.

For $\delta_0\ell\le u<\inf I$ return to the weights $p_i$ and the exponent $-uE$. Now $r\le n^{1-\delta_0}$ and $q_i\le e^{C_n}n^{-\delta_0}$. Split the absolute evaluation at $k=n^{1-\delta_0/2}$. Below it, (13) gives the exponential majorant $\exp(O(\ell n^{-\delta_0/2})k)$, of expectation $O(e^{o(1)r})$ since the ordinary mean is at most $O(e^{C_n}(r+1))$. Above the split use $\exp(O(C_n)k)$ and an exponential moment at a larger argument. Its log is at most $e^{O(C_n)}(1+r)=o(n^{1-\delta_0/2})$. This tail is negligible. The $c_i$ factors have bounded full-set norm and $\rho_i\lesssim_\ell1$ in this region. The product $\prod_i(1-q_i)\le e^{-r}$ thus gives the required integrated bound $O(n^{-12})$. This proves (12).

## 3. Adding one mark

Denote the number of common $F$-neighbors of $i,y$ by $b_{iy}$. On $I$ put
$$
\begin{aligned}
 W(f)&=\rho(f)\left(1-f/n+(1-2u)f p(g)/n+(u-1)f/n^2\right),\\
 h_j&=\rho(g)(1-2u)(p_j-p(g))/n,\\
 E_i^{\rm err}&=\mathcal W\,u t(1+f_i+u e_i)/n^3 .
\end{aligned}
$$
We have $W(f)\asymp_\ell1$, $W'(f)\asymp_\ell u/n$ and
$$
 0\le h_j\lesssim_\ell u^2 r e_j/n^3.
$$
Indeed $\rho'(f)/\rho(f)=u/(n(1-q(f)))$, the expression in parentheses in $W(f)$ is $1+o(1)$ with derivative $O(1/n)$, and $p'(f)=-u q(f)/(n(1-q(f))^2)$.

**Lemma 3.** Uniformly for $i\ne y$,
$$
\begin{aligned}
 S_i&=T_0\left(W(f_i)+\sum_{j\sim_F i}h_j\right)+O(E_i^{\rm err}),\\
 S_{iy}&=S_y\left(W(f_i)+\sum_{j\sim_F i}h_j\right)
   +\rho(g)\rho_y(2u-2)b_{iy}/n^2\\
 &\qquad +O(E_i^{\rm err}+u\mathcal W F_{iy}/n).
\end{aligned}
 \tag{17}
$$

**Proof.** Temporarily force $i$ absent and $y$ present, with signed expectation $\mathcal E$. Stars mean evaluation after adding $i$. In the single-mark case omit $y$, taking $c_y=c_y^*=1$, $T_y=T_0$ and $\delta_y^*=\delta_y=b_{iy}=F_{iy}=0$ during the computation. Put $a=f_i$, $b=b_{iy}$, $m=l_i$ and
$$
 \Delta=\delta^*-\delta,\quad D=2m/n-\Delta,\quad
 U=c_y e^{-uE},\quad U_1=c_y^*e^{-uE-uD}.
$$
The new exponent uses $E^*=E+D$. Denote the target unscaled expectation $T_{iy}$ or $T_i$ by $T_*$. Then $T_*=\mathcal E[c_i^* U_1]$ and $T_y=(1-p_i)\mathcal E U+p_i\mathcal E U_1$. Therefore
$$
 T_*-\theta_i T_y=\theta_i(1-p_i)\mathcal E[U_1-U]
                  +\mathcal E[(c_i^*-\theta_i)U_1].
 \tag{18}
$$

For this proof write $h\preceq b'$ when the ordinary expectation of $h^\#$ times (14) is at most $b'\mathcal W$ for every fixed choice of its two positive constants. The expectation retains the forced labels for $\mathcal E$. Thus multiplying $h$ by a function whose majorant is bounded pointwise by $s$ times (14) costs at most the extra factor $s$. We use pointwise bounds for products throughout.

The case $F_{iy}=1$ follows directly from (16). In fact $T_*-\theta_i T_y=O(u\mathcal W/n)$ and all the additional terms of (17) are covered by the error allowed on such a pair. Suppose for the rest of the proof $F_{iy}=0$.

### The change in restricted inverses

For $w\in S$ write $b^{T^*}_{iw}$ for the common neighbor count restricted to $T^*=T\setminus\{i\}$, and let $B_i=\sum_{w\in S}b^{T^*}_{iw}$. Write $\Delta_y=\delta_y^*-\delta_y$. The expansion M(9), independent of the free parameters, is
$$
 \begin{aligned}
 n^2\delta_i^*&=a-m+B_i+\mathcal R_1,\\
 n^2\Delta_y&=b^{T^*}_{iy}+\mathcal R_2,\\
 n^2\Delta&=a-m-m^2+2B_i+\mathcal R_3,
 \qquad\mathcal R_j^\#\le C(1+a)t(1+k)^2/n .
 \end{aligned}
 \tag{19}
$$
In the single-mark case omit the second line. For the leading terms use the zero power of $L_F[T,T]/n$. In the sum of squared boundary counts we lose $m^2$ at $i$ and gain $2l_w+1$ at each remaining neighbor $w$ of $i$. The other two lines count the new boundary sum at $i$ and the change in that sum at $y$.

For power $j\ge1$, altering either endpoint vector of boundary counts adds an indicator supported on at most $a$ retained coordinates. Deleting the index $i$ removes products through it, with at most $j+1$ choices of its position. At such a position sum separately to the left and right, using absolute row and column sums at most $2t$, each restriction to surviving labels costing at most three, and ordinary endpoint majorants bounded by $1+k$. Equivalently telescope the $j+1$ diagonal restrictions. In the first line the initial indicator already has support at most $a$. Thus each power costs at most
$$
 C(1+a)(j+1)(1+k)^2(6t/n)^j .
$$
Summing gives (19).

For every fixed positive integer $j$ we have $m^j\preceq a/n$. Indeed on the ordinary sets the power is bounded by the product of $m$ and a fixed power of $1+|S|$, and each neighbor counted by $m$ is free. Also
$$
 B_i-b\preceq(1+a)t/n,\qquad b^{T^*}_{iy}-b\preceq(1+a)t/n.
$$
The total codegree at $i$ is at most $at$. Each additional term or lost common neighbor requires a free mark, costing $\lesssim_\ell r/n$, and restrictions cost at most a constant. It follows from (19) that
$$
 \delta_i^*-\frac{a+b}{n^2},\qquad
 \Delta_y-\frac b{n^2},\qquad
 \Delta-\frac{a+2b}{n^2}
 \quad\text{are each }\preceq\frac{(1+a)t}{n^3}.
 \tag{20}
$$
Consequently $D,\Delta_y$ and $s=c_i^*-\theta_i=m/n-\delta_i^*$ are each $\preceq(1+a)/n^2$. By (19), $\Delta^\#\le C(1+a)(1+k)^2/n^2$ pointwise, using $B_i^\#\le 2ak$. Hence the expectation of $(D^\#)^2$ times (14) is at most
$$
 C\mathcal W\left(a/n^3+(1+a)^2/n^4\right)
$$
since $(D^\#)^2\le8m^2/n^2+2(\Delta^\#)^2$.

### Keeping the weighted sum

Since $c_y^*-c_y=-\Delta_y$ for this nonadjacent pair, writing $\eta=e^{-uD}-1+uD$ gives
$$
 \begin{aligned}
 U_1-U+\Delta_y+uD
 &=-\Delta_y(e^{-uE}-1)-uD(c_y^*e^{-uE}-1)+c_y^*e^{-uE}\eta,\\
 sU_1-s&=s(c_y^*e^{-uE-uD}-1).
 \end{aligned}
$$
The multipliers of $\Delta_y,uD,s$ on the right have pointwise majorants bounded by $C(t+u)/n$ times a factor (14). This follows from (13) since $E^\#,D^\#$ are bounded by $C\min((1+k)^2/n,t(1+k)/n)$ and $(c_y^*-1)^\#\le Ct(1+k)/n$. Also $\eta^\#\le u^2(D^\#)^2 e^{uD^\#}/2$. Thus (20) and the squared bound give the common error $O(u(1+a)t\mathcal W/n^3)$ in the two signed expectations, using $u=O(\ell)\ll t$.

In (18) replace $\theta_i(1-p_i)$ by one at the same cost since its difference from one is $O((t+r\ell^{o(1)})/n)$. Now $\mathcal E m=\sum_{j\sim_F i}p_j$. The retained terms $-\Delta_y-uD+s$ give
$$
 T_*=\theta_i T_y+\frac{1-2u}{n}\sum_{j\sim_F i}p_j
   +\frac{(u-1)a+(2u-2)b}{n^2}
   +O\left(\frac{u(1+a)t\mathcal W}{n^3}\right).
 \tag{21}
$$
The neighbor sum and the term $(u-1)a/n^2$ may be multiplied by $T_y$ within this same error by (16). Split the sum at $p(g)$, multiply by $\rho_i$ and also by $\rho_y$ for a pair. In the codegree and the nonconstant part of the neighbor sum, replacing $\rho_i$ by $\rho(g)$ costs $O(u^2 a e_i\mathcal W/n^3)$ since $|\rho_i-\rho(g)|\lesssim_\ell u e_i/n$. For the neighbor term use $|p_j-p(g)|\lesssim_\ell u r e_j/n^2$ and $ut/n\lesssim_\ell1$. This proves (17). $\square$

### The integrated formula

Integrate (17) using (12) and (15). We have
$$
 Z_H(i,y)=V_y(f_i)+\sum_{j\sim_F i}w_{jy}+v_y b_{iy}+R_{iy}
                  -\beta_y\mathbf1_{\{i=y\}},
 \tag{22}
$$
where $V_y(f),w_{jy},v_y$ are the integrals against $d\mu$ over $I$ of $S_y W(f)$, $S_yh_j$ and $\rho(g)\rho_y(2u-2)/n^2$, respectively. Use $b_{yy}=f_y$, $R_{yy}=0$ and choose $\beta_y$ by the zero column sum. The estimates are
$$
 \begin{gathered}
 V_y(f)\asymp_\ell1/n,\qquad
 V_y'(f)\asymp_\ell\ell/n^2,\qquad
 0\le w_{jy}\lesssim_\ell\ell^2 e_j/n^4,\quad
 0\le v_y\lesssim_\ell\ell/n^3,\\
 |R_{iy}|\lesssim_\ell
   \ell F_{iy}/n^2+\ell L_*/n^4+\ell^2 t e_i/n^4,\\
 \beta_y=\sum_i V_y(f_i)+O(n^{-1/2})\asymp_\ell1.
 \end{gathered}
 \tag{23}
$$
For the last bound use $\sum_i b_{iy}\le t^2$, $\sum_j f_j e_j\le nt^2$ and (1) to sum the errors over the column.

In particular $Z_H(i,y)\asymp_\ell 1/n$ for $i\ne y$, and $-Z_H(y,y)\asymp_\ell1$. Since $P_{yy}=0$, (8)–(9) give $n\bar p_y=-(KZ_H)_{yy}\asymp_\ell1$ by the diagonal term. For $i\ne y$, $(K Z_H)_{iy}\lesssim_\ell1/n$ by (9) and bounded absolute row sums of $K$. Thus
$$
 P_{iy}\asymp_\ell1/n\qquad(i\ne y).
 \tag{24}
$$
Suppose for the rest of the proof that we have a counterexample sequence with $G\ne H$. By (24), Proposition 2 and Theorem 4 cited above, a vertex of degree $n-1-o(n\log\ell/\ell)$ in $G$ even along a subsequence is impossible.

## 4. A maximum principle for minimum missing degree

Write $L=\{i:f_i=g\}$, $X=V\setminus L$. Call labels in $L$ low and labels in $X$ high, referring to degrees in $F$. For a nonempty proper subset $A$ of the labels contained in $L$, define
$$
 b=L_G\mathbf1_A,\qquad a=K b,\qquad
 M=\max_{i\notin A}a_i,\qquad
 E_-=\sum_{a_i<0}|a_i|e_i.
$$
The vectors $a,b$ have sum zero, $L_H a=n b$ and
$$
 \sum_{i\sim_F j}a_i=n b_j-(n-f_j)a_j .
 \tag{25}
$$
Here $b_j\le0$ off $A$. All statements in the next lemma also hold after dividing $a,b$ by the same positive number and adjusting $M,E_-$ accordingly.

**Lemma 4.** Suppose $M\ge0$ is attained at $y\notin A$ adjacent to no member of $A$ in either $F$ or $G$. Then
$$
 M+\ell E_-/n^2\lesssim_\ell
             \ell L_* \|a\|_1/n^4 .
 \tag{26}
$$

**Proof.** By (7)–(8),
$$
 0\le n\sum_{x\in A}Z_G(x,y)=a^{\mathsf T}Z_H(\cdot,y).
$$
Also $b_y=0$ and all $F$-neighbors of $y$ lie outside $A$. Thus (25) gives $\sum_{j\sim_F y}|a_j|\le(n+2t)M$. Apply (22) and subtract $V_y(g)$ throughout the column. The contribution from $V_y$ and the diagonal correction is bounded above by
$$
 -\left(\beta_y-\sum_i(V_y(f_i)-V_y(g))\right)M
            -\ell^{-o(1)}\ell E_-/n^2 .
$$
We used $e_i=0$ on $A$ and $a_i\le M$ off $A$. By (23) the coefficient of $-M$ is $n V_y(g)+O(n^{-1/2})\gtrsim_\ell1$. Subtracting the actual column sum here is important since the relative spread of the $V_y(f_i)$ need not be small.

For the codegrees use (25) again,
$$
 \sum_i a_i b_{iy}
   =\sum_{j\sim_F y}\big(n b_j-(n-f_j)a_j\big)
   \le n\sum_{j\sim_F y}|a_j|\le n(n+2t)M .
$$
Since $v_y\ge0$, their contribution is bounded above by $\ell^{1+o(1)}M/n$. For the neighbor term use $w_{jy}=0$ on $A$ and $w_{jy}\ge0$ off $A$. The same identity gives
$$
 \sum_i a_i\sum_{j\sim_F i} w_{jy}
   \le \sum_{a_j<0}n|a_j| w_{jy}
   \le \ell^{2+o(1)}E_-/n^3 .
$$
Finally $\sum_i|a_i|e_i\le E_-+ntM$. The residuals contribute in absolute value at most
$$
 \ell^{o(1)}\left(\ell(n+2t)M/n^2+
     \ell L_*\|a\|_1/n^4+\ell^2t(E_-+ntM)/n^4\right).
$$
All upper errors except the middle term here are at most $n^{-1+o(1)}(M+\ell E_-/n^2)$, negligible against the corresponding negative terms. This proves (26). $\square$

### Individual rows

For $x\in L$ put
$$
 U_x=N_G(x),\quad D_x=|U_x|,\quad
 M_x=N_H(x)\setminus U_x,\quad
 b^x=\mathbf e_x-\mathbf1_{U_x}/D_x,\quad a^x=K b^x,
$$
where $\mathbf e_x$ is a coordinate vector. The set $M_x$ is nonempty by (1) and the degree exclusion after (24). By (9) and the absolute row norm of $K-I$,
$$
 \|a^x\|_1\le 2+o(1),\qquad
 a_i^x\le-(1-o(1))/D_x\quad(i\in U_x).
 \tag{27}
$$
Indeed $K_{ix}\le O(t/n^2)=o(1/n)$ and $\sum_{j\in U_x}K_{ij}=1+O(t/n)$ at such $i$.

The maximum of $a^x$ off $x$ is nonnegative. Otherwise (25) at any $y\in M_x$ would give $a_y^x\ge0$. On $N_F(x)\setminus U_x$ the function is harmonic in $H$ with no $H$-edge to $x$. By connectivity of $H-x$ and the maximum principle, a maximizing point therefore lies in $M_x$. Use Lemma 4 for $\{x\}$ after dividing by $D_x$. This gives
$$
 \begin{aligned}
 0\le\max_{i\ne x}a_i^x&\lesssim_\ell\ell L_*/n^4=o(n^{-2}),\\
 \sum_i |a_i^x| e_i&\lesssim_\ell L_*/n^2 .
 \end{aligned}
 \tag{28}
$$
Here $\ell L_*/n^2\le\ell^{-1+o(1)}$ and the positive part in the second bound costs at most $nt\max_{i\ne x}a_i^x$ with $t\ell/n=\ell^{o(1)}$ as an upper bound.

For $y\in M_x$ the sum of $a_i^x$ over its $F$-neighbors is $-(n-f_y)a_y^x\ge-o(1/n)$ by (25), while the positive contributions total $o(1/n)$ by (28) since $x$ is excluded. By (27) none of these neighbors can be in $U_x$. Hence, uniformly for $x\in L$,
$$
 \begin{gathered}
 E_F(U_x,M_x)=\varnothing,\qquad
 |U_x\cap X|\le\sum_{i\in U_x}e_i\le\epsilon D_x,\qquad
 \epsilon\lesssim_\ell L_*/n^2 .
 \end{gathered}
 \tag{29}
$$
The first equality means that no $F$-edge joins the indicated sets. The second estimate follows from (27)–(28). In particular $\epsilon n=o(1+g)$.

## 5. Structure when the missing degrees vary

Assume first $X\ne\varnothing$. If $g=0$, then $\epsilon n=o(1)$, so (29) excludes any $G$-edge from $L$ to $X$, contrary to connectivity. Thus $g\ge1$. We follow the combinatorial argument of M, Sections 4–5, giving the details with the new error scale.

### Summing a whole component

For a connected component $A$ of $G[L]$ let $N=N_G(A)\setminus A\subseteq X$. Every label outside $A\cup N$ is adjacent in $F$ to all of $A$ or to none, by propagating absence along $G$-edges of $A$ using (29). Denote the labels with all these adjacencies by $R$ and the others by $Y$.

Let $J_0=|\partial_G A|\ge1$ and form
$$
 a=K L_G\mathbf1_A=\sum_{x\in A}D_x a^x .
$$
The internal edges cancel before multiplication by $K$, so $\|a\|_1\le(2+o(1))J_0$. For $i\in N$ write $j_i=|N_G(i)\cap A|$. By (27)–(28), each neighbor contributes at most $-1+o(1)$ to $a_i$ and all positive terms together cost at most $n^2\max_{x\in A,z\ne x}a_z^x=o(1)$. Hence
$$
 a_i\le-(1-o(1))j_i\qquad (i\in N).
 \tag{30}
$$

If $Y$ is nonempty, the maximum of $a$ outside $A$ is nonnegative by (25) at any member of $Y$. It is attained on $Y$ by (30) and harmonicity on $R$, since $R$ has no $H$-edge to $A$ and each component of $H[R]$ has an edge leaving it. Lemma 4 then gives $E_-\lesssim_\ell L_* J_0/n^2=o(J_0)$, contradicting $E_-\ge(1-o(1))\sum_{i\in N}j_i=(1-o(1))J_0$. We conclude
$$
 Y=\varnothing,\qquad |V\setminus(A\cup N)|\le g.
 \tag{31}
$$

### Comparing neighborhoods along paths

Along a $G$-edge $xz$ in $A$, (29) at both ends gives
$$
 (N_F(x)\triangle N_F(z))\setminus A\subseteq(U_x\cup U_z)\cap X.
$$
Indeed a label outside $A$ adjacent in $F$ to just one of $x,z$ must be a $G$-neighbor of the other, and every low $G$-neighbor of either lies in $A$. On a shortest path in $G[A]$ the low $G$-neighborhoods of vertices with indices equal modulo three are disjoint, since a common neighbor would shorten the path. Hence the sum of $D_x$ along this path is at most $3|A|/(1-\epsilon)$. Fix $x_0\in A$ and $C=N_F(x_0)\setminus A$. Summing the symmetric differences gives
$$
 |(N_F(x)\setminus A)\triangle C|
     \le 6\epsilon |A|/(1-\epsilon)\qquad(x\in A).
 \tag{32}
$$
Here $|C|\le g$, and $C$ contains every vertex of $L\setminus A$ by (31) and the definition of $R$.

For $i\in N$ choose $x\in A$ joined to it in $G$. By (29),
$$
 N_F(i)\subseteq U_x\cup N_F(x)\cup\{x\}.
$$
By (29) and (32) at most $O(\epsilon n)$ of these neighbors are outside $A\cup C$. Counting incidences from the other side gives
$$
 |N|(g-O(\epsilon n))\le g|A|+t|C|\le g(|A|+t).
$$
Since $\epsilon n=o(g)$, (31) implies $|A|\ge(1/2-o(1))n$. In particular $|A|>t$, so no exterior vertex is adjacent in $F$ to all of $A$. Thus $A=L$, $G[L]$ is connected and $N=X$.

Average (32) over $x\in L$. Each vertex of $C$ has at most $t$ low neighbors in $F$, so
$$
 |C|(1-t/|L|)\le6\epsilon|L|/(1-\epsilon).
$$
Consequently $|N_F(x)\cap X|=O(\epsilon n)$ uniformly for $x\in L$. Every high vertex has a low neighbor in $G$ and so has at least $g-O(\epsilon n)$ low neighbors in $F$ by the same inclusion as above. Counting $F$-edges from $L$ to $X$ gives
$$
 |X|(g-O(\epsilon n))\le O(\epsilon n^2),\qquad
 |X|\lesssim_\ell t=o(n).
$$
Moreover a vertex of missing degree $t$ has a low $G$-neighbor, so $t-g\le\epsilon n=o(g)$ by (29). Thus $g\sim t$ and the minimum degree of $F[L]$ is at least $(1-o(1))t$.

### A missing component for every low start

If $F[L]$ is connected, the [three-color argument](near_complete.md#2-the-three-colors) on $L$ applies. Indeed $G[L]$ and $H[L]$ are connected, (29) gives the closure used there, and the argument only uses the upper bound $t$ on the red degrees. It gives at least $|L|-2t$ low $G$-neighbors at each $x\in L$. Each $i\in X$ has a low $F$-neighbor $z$. Every low $G$-neighbor $x$ of $z$ with $xi\notin E(F)$ must have $xi\in E(G)$ by (29) at $x$. Thus also $i$ has at least $|L|-3t$ low $G$-neighbors. All degrees of $G$ are $n-o(n)$, so its Laplacian gap is $n-o(n)$ by the complement formula. Theorem 4 cited at the start rules out this case.

Let $C_1,\ldots,C_k$ be the components of $F[L]$, each of size at least $(1-o(1))t$, with $k\ge2$. A missing $G$-link between two of them propagates along $F$-edges at either end by (29), so the links are complete or empty. Their quotient $Q$ is connected by connectivity of $G[L]$. If $k=2$ a label in the smaller component has degree at least $|L|/2$ in $G$. Otherwise a quotient vertex of degree at least two supplies a low $x$ with $D_x\ge(2-o(1))t$.

At any such $x$ and any $w\in N_F(x)\setminus U_x$, (9) gives
$$
 a_w^x=-1/n+\frac{|N_F(w)\cap U_x|}{nD_x}+O(t/n^2)
       \le-1/(3n).
$$
As in (29), this excludes every $F$-edge from there to $M_x$. Thus $M_x$ is a nonempty union of components of $F$, proving that $F$ is disconnected. This conclusion about $M_x$ holds in particular whenever $D_x>2t$.

For every low start $x$ at least one component of $F$ lies wholly in $M_x$. In fact any component other than that of $x$ lies wholly in $U_x$ or wholly in $M_x$ by (29). If $D_x\le2t$ and all such components lie in $U_x$, the component of $x$ has order at least $n-2t$. Any exterior component contains a low label since each high label has a low $F$-neighbor. This low label is joined to $x$ in $G$, hence to the whole component of $x$ by the same argument, violating the degree exclusion after (24).

We will also need
$$
 j_i=|N_G(i)\cap L|\ge(1-o(1))t\qquad(i\in X).
 \tag{33}
$$
If some component of $F[L]$ contains no $F$-neighbor of $i$, take a quotient edge from a component containing such a neighbor to a component containing none. Every label of the second component is joined in $G$ to that neighbor and so to $i$ by (29). If every component contains such a neighbor, use an adjacent quotient vertex for each component. Then every $z\in L\setminus N_F(i)$ is joined to $i$ in $G$ by (29) at $z$. This proves (33).

## 6. Cancellation over the low starts

Continue to assume $X\ne\varnothing$. For each $x\in L$ take $y=y(x)\in L$ in a component of $F$ contained in $M_x$, possible by Section 5. Since $K$ acts separately on each component, $a^x$ vanishes throughout that component. Fix a common low reference label $o$. Uniformly on $I$ we have
$$
 |S_y-S_o|\le\mathcal W\ell^2 L_*/n^3,\qquad
 \left|\sum_i a_i^x S_i\right|\le\mathcal W\ell L_*/n^3.
 \tag{34}
$$

For the first estimate apply (17). Both labels have missing degree $g$ and each neighbor sum costs at most $\mathcal W\ell^2 gt/n^3$. For the second subtract $T_0 W(g)$ throughout the sum and use the derivative bound and (28). The errors $E_i^{\rm err}$ against $|a_i^x|$ cost at most
$$
 \frac{\mathcal W\ell t}{n^3}
 \left((1+g)\|a^x\|_1+(1+\ell)\sum_i|a_i^x|e_i\right)
 \le\mathcal W\ell L_*/n^3
$$
by (27)–(28). For the signed neighbor sum use (25) for $a^x,b^x$. Its absolute value before multiplication by $T_0$ is bounded by
$$
 \frac{\mathcal W\ell^2}{n^2}
 \left(\sum_i|a_i^x|e_i+\sum_i|b_i^x|e_i\right)
 \le\mathcal W\ell^2 L_*/n^4
$$
by (28)–(29). This proves (34).

Define a column, independent of $x$, by
$$
 R_i^*=\int_I \frac{S_i S_o}{T_0}\,d\mu.
$$
Since the component of $y$ avoids the support of $a^x$, (12), (16) and (34) give
$$
 \begin{aligned}
 0\le n Z_G(x,y)/D_x
 &=\int_I \left(\sum_i a_i^x S_i\right) S_y/T_0\,d\mu+O(n^{-12})\\
 &=(a^x)^{\mathsf T}R^*+
     O\left(\ell^{3+o(1)}L_*^2/n^7+n^{-12}\right).
 \end{aligned}
$$
Here the cost of replacing the chosen target by the reference is an integral of a product of **both** small differences in (34). Multiply by $D_x$ and sum over $x\in L$. Thus
$$
 0\le a^{\mathsf T}R^*+O\left(\ell^{3+o(1)}L_*^2/n^5+n^{-10}\right),
 \qquad a=K L_G\mathbf1_L .
 \tag{35}
$$
Internal $G$-edges in $L$ have cancelled in the main term.

By the first line of (17), $R_i^*$ equals $V_o(f_i)+\sum_{j\sim_F i}w_{jo}$ up to the error in (23) without its $F_{iy}$ term. There is no codegree or diagonal correction. By (30) on $A=L$, all entries of $a$ on $X$ are negative with $a_i\le-(1-o(1))j_i$. Thus
$$
 E_-=\sum_{i\in X}|a_i|e_i\ge(1-o(1))|\partial_G L|
       \ge(1-o(1))t,\qquad
 \|a\|_1\le(2+o(1))|\partial_G L|
$$
by (33). Subtracting $V_o(g)$ throughout gives an upper bound $-\ell^{1-o(1)}E_-/n^2$ for the degree contribution. As in Lemma 4 the neighbor term is bounded above by $\ell^{2+o(1)}E_-/n^3$. The residual is at most
$$
 \ell^{o(1)}\left(\ell L_*\|a\|_1/n^4+\ell^2t E_-/n^4\right),
$$
whose ratio to the negative main bound in absolute value is at most $\ell^{-2+o(1)}+n^{-1+o(1)}$. The error of (35) is negligible too, since
$$
 \frac{\ell^{2+o(1)} L_*^2}{t n^3}
 \le O(\ell^{2+o(1)}t^3/n^3)\le\ell^{-1+o(1)} .
$$
This contradicts (35), proving the nonregular case.

## 7. Regular missing degrees

It remains to handle $g=t$. We give the modifications to R, Sections 3–4, including the input to the passage comparison. All starts have (27)–(29). If $F$ is connected the [three-color argument](near_complete.md#2-the-three-colors) gives degree at least $n-2t$ in $G$, contradicting (24) and Proposition 2. Hence assume that $F$ has several components. All links in $G$ between two of them are complete or empty by (29).

### The accuracy across components

For any $G$-edge $zx$ between different $F$-components we have
$$
 Z_G(z,x)\gtrsim_\ell 1/n.
 \tag{36}
$$
Indeed evaluate $n Z_G(z,x)/D_z=(a^z)^{\mathsf T}Z_H(\cdot,x)$ by (22). The constant term cancels, the neighbor coefficients vanish, and the diagonal term is at least $(1-o(1))\beta_x/D_z$ by (27). The codegree and error terms together cost at most $\ell^{1+o(1)}/n^2$ by (23) and the bounded absolute sum of $a^z$. This proves (36).

For a fixed reference $o$, (17) yields $|S_i-S_o|\le\mathcal W\ell t^2/n^3$ for all $i$. In the factorization of (12) use
$$
 S_i S_y=S_o S_i+S_o S_y-S_o^2+(S_i-S_o)(S_y-S_o).
$$
After division by $T_0$ the final term costs $\lesssim_\ell\ell^2 t^4/n^7$ upon integration. Since $K$ preserves constants and acts inside each component with bounded absolute row sums, (8) gives vectors $r,c$ with
$$
 P_{iy}=r_i+c_y+O(n^{o(1)}t^4/n^8)
 \quad\text{across different components of }F.
 \tag{37}
$$
This is the additive accuracy in R(8).

### Quotient and passage comparison

Every $U_i$ contains the labels of a neighboring component in the connected quotient, at least $t+1$ exterior labels. Hence for $w\in N_F(i)\setminus U_i$ we have
$$
 |N_F(w)\cap U_i|\le\min(t,D_i-t-1)\le D_i/2 .
$$
As in Section 5 this gives $a_w^i\le-1/(3n)$, so $M_i$ is a union of components of $F$. All internal edges of $H$ in a component therefore remain in $G$.

Use the connected quotient of $F$-components with links given by $G$. For a part $A$ put $s_A=|A|$, $D_A=\sum_{B\sim A}s_B$, $W_A=s_A+D_A$. Write $d_i=d_G(i)$ here. We have $s_A\ge t+1$ and $d_i\ge W_A-t-1$ for $i\in A$. A universal part gives a degree at least $n-t-1$, already excluded. Thus suppose no part is universal.

For each $i$ choose a label $x$ in a nonadjacent part. Both $i$ and all its neighbors lie outside the component of $x$, so (37) and $Z_G(i,x)\ge0$ give
$$
 (L_G r)_i\ge -d_i n^{o(1)}t^4/n^8.
$$
The coordinates of $L_G r$ sum to zero. Thus the sum of their positive parts is at most $n^{o(1)}t^4/n^6$. Applying (37) again gives
$$
 \sum_{y\in A} Z_G(y,x)\le n^{o(1)}t^4/n^6
 \quad\text{for }x\text{ in any nonadjacent part of }A .
 \tag{38}
$$

Choose a part $A$ minimizing $W_A$ and a two-edge path $A B X$ with $X$ nonadjacent to $A$. Fix $z\in B$, $x\in X$. Write $s=s_A$, $D=D_A$ and $H_0=1/s+1/D$. A passage starts uniformly in $A$ and stops on leaving it. The exit label is uniform among the $D$ exterior neighbors, independently of the internal record. Write $p$ for the probability from this uniform exit of reaching $\{z,x\}$ before entering $A$, counting the exit label itself. We have $0<p<1$ since an exit at $z$ succeeds immediately, while an exit at another label in $B$ permits an immediate return to $A$.

We use two estimates of R, Section 4. These estimates for $t\ge n^{3/5}$ use only the complete or absent links, the size and degree inequalities just stated, and the passage comparison in [the small-complement paper](small-complements.md). In particular they need no inequality between $t$ and $n/\ell$. The first is
$$
 \frac{-\log(1-H_0)}{-\log(1-p)}\le3/4+o(1).
 \tag{39}
$$
Indeed R(19) bounds the resistance $\mathcal R$ between $A$ and the wired pair $\{z,x\}$ by
$$
 \mathcal R\le\frac{2}{(t+1)^2}+
            \frac{1+1/(t+1)}{d_z+d_x}.
$$
The calculation uses the quotient flow on the two links and splits the sources at $z,x$ in proportion to their degrees. At unit voltage on the wired pair, the exterior voltages are the hitting probabilities defining $p$. Therefore the total current into $A$ is $sDp=1/\mathcal R$. Thus $H_0/p=W_A\mathcal R\le3/4+o(1)$ since $n/t^2=o(1)$,
$d_z\ge\max(2(t+1),W_A-t-1)$ and $d_x\ge W_A-t-1$. This gives (39).

For $k$ independent passages let $C_k$ be the probability that their records cover $A$ and $R_y(k)$ the probability that they cover exactly $A\setminus\{y\}$. For $j_0=\lfloor3\log s/(4H_0)\rfloor$, R(20) and its preceding estimate give
$$
 C_{j_0}=n^{-\omega(1)},\qquad
 (C_k-C_{j_0})_+\le4(1-H_0)^{-(k-j_0)}
               \sum_{y\in A}R_y(k)\quad(k\ge j_0).
 \tag{40}
$$
The first estimate counts all the proposed internal labels in the early passages. The expected count is at most $(3/4)s\log s$, and $s,D\ge n^{3/5}$ give the concentration used there. For the second estimate, write $h_y$ for the probability of seeing label $y$ in one passage. The expected number of visits is $d_y/(sD)$, and after a visit the chance of a further visit before exit is at most $1/(D+1)$. Since $d_y\ge W_A-t-1\ge W_A/2$, it follows that $H_0/4\le h_y\le H_0$. If the last new label is $y$ in passage $j>j_0$, replace that passage by one avoiding $y$ when $y$ was the first label. Otherwise terminate the passage by an exit in place of the step to $y$. As in the proof of (25) in the small-complement paper, the bound relative to $R_y(k)$ is
$$
 \left(\frac{1}{s(1-h_y)}+\frac1D\right)
 \sum_{j=j_0+1}^k(1-h_y)^{-(k-j)}
 \le\frac{H_0}{h_y}(1-h_y)^{-(k-j_0)} .
$$
Summing the resulting bounds gives (40).

Here one must change the cutoff used after R(20). Take a common $\eta_n=\ell^{-o(1)}>0$ such that (36) is at least $\eta_n/n$. Start at $z$ and stop at the first positive-time hit of $\{z,x\}$. Full coverage with last label $x$ has probability at least $\eta_n/(nd_z)$ by (7). The probability of more than $k$ passages is at most $(1-p)^k$, by the uniform independent exits. Restrict to at most
$$
 k_0=\left\lceil\frac{\log(2nd_z/\eta_n)}{-\log(1-p)}\right\rceil
$$
passages, retaining probability at least $\eta_n/(2nd_z)$. In the exterior record retain the exterior jump chain and the positions of the passages. Erase all internal trajectories, entry labels and passage lengths. Given this record the passages are independent, since complete links give a uniform entry and an exit label uniform even conditional on the internal trajectory. Subtracting $C_{j_0}$ from the conditional cover probability costs at most $n^{-\omega(1)}$ in total. In particular $k_0\ge j_0$.

By (40) we can now lower bound the probability of covering all but one label $y\in A$, with the same exterior requirements. Prepend the step $yz$. The resulting walks finish at $x$ before returning to $y$, and the first step probability cancels the degree in (7). As in R, this contributes to the left side of (38) at least
$$
 \frac{\eta_n}{16nd_z}(1-H_0)^{k_0-j_0}
 \ge s^{3/4-o(1)}(nd_z)^{-7/4-o(1)}
$$
by (39) and $\eta_n=n^{-o(1)}$. Indeed with $a'=-\log(1-H_0)$ and $b'=-\log(1-p)$ the rounding costs give $-a'(k_0-j_0)\ge -(a'/b')\log(2nd_z/\eta_n)+(3a'/(4H_0))\log s-2a'$. Summing over the disjoint first-step choices $z\in B$ gives at least $t^{7/4}n^{-7/2-o(1)}$. This contradicts (38) since $t^{9/4}/n^{5/2}\le n^{-1/4}$. This completes the regular case and proves Theorem 1. $\square$

## 8. Exact local checks

The [check script](check_tilt.py) uses formal variables $z$ in place of $1/n$ and $p_j=c_j' z+O(z^2)$ with independent free slopes $c_j'$. For the unscaled $T_A$ with nonadjacent forced labels the exponent has no first-order term at the empty free set. The constant term is one, so the only weight-dependent contribution through degree two comes from the change of the first-order integrand after a single additional mark. For every $i$ and $A$ empty or a singleton nonadjacent to $i$, the script checks that the quadratic coefficient of $T_{A\cup\{i\}}-(1-f_i z)T_A$ is
$$
 (1-2u)\sum_{j\sim_F i} c_j'+(u-1)(f_i+2b),
$$
where $b$ is the codegree with the singleton, or zero. This checks the coefficients retained in (21), separately for each slope at $u=0,1,3$, using integers. The [transcript](check_tilt.txt) includes 48,144 comparisons over all 1,096 labelled graphs of orders three through five.

For each disconnected $F$ the script solves the systems on $T$ with right-hand sides $\mathbf1,b$ and verifies (10) against $c_i=1-v_i^{\mathsf T}B_T\mathbf1$ and $C=n(1-\mathbf1^{\mathsf T} B_T\mathbf1)$. Write $D_A=q^{|A|}S_A\prod_j(1-q_j)$ as the finite sum in Section 2. Clearing the exponent and coefficient denominators separately allows integer polynomial multiplication to check $D_{\{i,y\}}D_\varnothing=D_{\{i\}}D_{\{y\}}$ identically in $u$. This verifies the factorization in (12) for all 1,605 pairs in distinct components over the 326 disconnected graphs.

Run `python3 -ESB check_tilt.py` with [the graph routines](check_power.py) in the same directory.
