# Last discoveries and two unvisited vertices on well-connected graphs

**Research draft.** This note gives uniform asymptotic estimates for the finishing matrix $P$ and the off-diagonal entries of $LP$, where $L$ is the combinatorial Laplacian. We use them in [a reconstruction theorem](recovery.md) for [Weiss's question](https://mathoverflow.net/questions/519774). For background on the location of the cover time in dense graphs see [Cooper, Frieze and Pegden](https://arxiv.org/abs/1810.04772). We need probabilities for specified labels, including a pair of labels. The proof here is self-contained.

## 1. Hypotheses and result

Consider a sequence of connected simple graphs with $n\to\infty$, vertex set $V$, degrees $d_i$, and Laplacian $L$. Let $d=d(n)>0$ be a reference degree. Suppose there are constants $0<a\le b<\infty$ and $\kappa>0$ such that
$$
a\le r_i:=d_i/d\le b,\qquad
\lambda_2(L)\ge\kappa d,\qquad
d/(\log n)^{2+8b/a}\longrightarrow\infty .
\tag{1}
$$
The eigenvalue is the second smallest. The power of the logarithm is only a sufficient condition. In particular (1) holds in either of the following situations, subject to the displayed spectral gap.

* $d\asymp n$ and the minimum degree is of order $n$.
* $d/(\log n)^{12}\to\infty$ and $d_i/d\to1$ uniformly. For instance take $a=0.95$, $b=1.05$.

For a simple random walk let $P_{xy}$ be the probability from $x$ of discovering $y$ last, counting $x$ at time zero. Set $Z=LP$. Define
$$
S(t)=\sum_{i\in V}e^{-r_i t},\qquad S(t_0)=1,\qquad
I(q)=\int_0^\infty \exp(-qt-S(t))\,dt.
$$
In particular $(\log n)/b\le t_0\le(\log n)/a$.

**Theorem 1.** Under (1), uniformly for $x\ne y$,
$$
P_{xy}=(1+o(1))\,r_y I(r_y),\qquad
Z_{xy}=(1+o(1))\,\frac{d_xd_y}{d} I(r_x+r_y).
\tag{2}
$$
We have $I(q)\asymp e^{-q t_0}$ uniformly for $a\le q\le2b$.

**Corollary.** Under (1), the following two conditions are equivalent.
$$
\max_{x\ne y}|nP_{xy}-1|\to0,\qquad
(\max_i r_i-\min_i r_i)\log n\to0.
\tag{3}
$$
In this case, writing $\bar d$ for the mean degree, uniformly for $x\ne y$,
$$
Z_{xy}=(1+o(1))\frac{\bar d}{n^2}.
\tag{4}
$$

We prove the estimates using the continuous-time chain with jump rate $n/d$ on each edge. The sequence of visited vertices at jump times is the given walk. For $A\subset V$ write $\tau_A$ for its hitting time, including time zero, and $r_A=\sum_{i\in A}r_i$. Let
$$
K_A(u,v,t)=\Pr_u(X_t=v,\ \tau_A>t),
$$
and let $W_A(u,v,t)$ also require every vertex outside $A$ to have been visited by time $t$. We take $u,v\notin A$. Our main estimate is
$$
\int_0^\infty W_A(u,v,t)\,dt=(1+o(1)) I(r_A)/n
\qquad (|A|=1,2)
\tag{5}
$$
uniformly over the sets and endpoints. In particular the diagonal case $u=v$ in (5) is allowed.

## 2. A killed transition estimate

Write $U=V\setminus A$. For each fixed bound on $|A|$ and each fixed $C>0$, uniformly on $h\le t\le C\log n$,
$$
K_A(u,v,t)=\frac{e^{-r_A t}}n\left(1+O\left(\frac{\log n}{d}\right)\right),
\qquad h=K\frac{\log n}n ,
\tag{6}
$$
where $K$ is a sufficiently large constant depending on $\kappa$. To see this, let $H=L[U,U]$ and let $\lambda$ denote its least eigenvalue. Testing with the all-ones vector gives $\lambda=O(d/n)$, and the second eigenvalue is at least $\kappa d$ by interlacing. Choose a nonnegative first eigenvector $v_1$, normalized to have mean one on $U$. This choice is possible by taking absolute values in the quadratic form.

The vector $H\mathbf1$ consists of the numbers of neighbors in $A$, so its Euclidean norm is $O(\sqrt d)$. Projection onto the other eigenvectors shows $\|\mathbf1-v_1\|_2=O(1/\sqrt d)$. Indeed the projection error of $\mathbf1$ is this small, and the projection has mean $1-O(1/(nd))$ by orthogonality. Using
$$
(d_i-\lambda)v_1(i)=\sum_{j\in N(i)\cap U}v_1(j)
$$
and Cauchy–Schwarz gives $v_1(i)=1+O(1/d)$ uniformly. Summing the eigenvector equation now gives
$$
(n/d)\lambda=r_A+O(1/d).
$$
The number of edges between $A$ and $U$ differs from $d r_A$ by $O(1)$. The matrix of killed probabilities is $\exp(-(n/d)tH)$. Its first spectral term uses $v_1(u)v_1(v)/\|v_1\|_2^2=(1+O(1/d))/n$ and the remainder has each entry bounded by $e^{-\kappa n t}$. This proves (6). The same proof includes $A=\varnothing$.

## 3. Conditional coverage near the last discoveries

Condition on $\tau_A>t$ and $X_t=v$ from $u$. Let $M$ count the unvisited vertices of $V\setminus(A\cup\{u,v\})$. For any fixed number of distinct such vertices forming $D$, the conditional probability that they are all unvisited is
$$
\frac{K_{A\cup D}(u,v,t)}{K_A(u,v,t)}
=\left(1+O\left(\frac{\log n}{d}\right)\right)
\prod_{i\in D} e^{-r_i t}.
\tag{7}
$$
We use (7) only for $t$ between $c\log n$ and $C\log n$ for fixed $0<c<C$.

For $|t-t_0|\le B$ with $B$ fixed, $S(t)$ is bounded and $\max_i e^{-r_i t}=o(1)$. The factorial moments from (7) therefore equal $S(t)^j+o(1)$ at every fixed order $j$. Inclusion-exclusion truncated at consecutive even and odd orders, followed by passage to large orders, gives
$$
\Pr(M=0\mid \tau_A>t,\ X_t=v)=e^{-S(t)}+o(1)
\tag{8}
$$
uniformly on such a window. Probabilities here and below use initial state $u$.

For the earlier range $1\le S(t)\le(\log n)^4$, put $\beta=2b/a+1/4$. We claim that the conditional probability in (8) is $O(S(t)^{-\beta})$. The times considered still satisfy $t\asymp\log n$, since $S(t)\ge n e^{-bt}$. Let $M'$ be a sum of independent Bernoulli variables on the same index set with probabilities $e^{-r_i t}$ and let $\mu=\mathbb E M'=S(t)-o(1)$. Fix an integer $k>\beta$. The centered $2k$-th moment of $M'$ is $O_k((1+\mu)^k)$ by expansion, since a term involving a single occurrence of an index vanishes. By (7) this centered moment about $\mu$ for $M$ differs by at most $O_k((\log n/d)(1+\mu)^{2k})$ conditionally. Indeed each raw moment of order $j$ is a fixed nonnegative combination of factorial moments up to order $j$. On $M=0$ the centered power is $\mu^{2k}$. The conditional probability is therefore
$$
O_k\left(S(t)^{-k}+(\log n)/d\right)=O_k(S(t)^{-\beta})
\tag{9}
$$
by (1), since $1+4\beta=2+8b/a$.

## 4. A bound on unusually early coverage

We prove that the probability of covering all vertices outside a prescribed set $A$ of size at most two by the time $t_-$ defined by $S(t_-)=(\log n)^4$ is smaller than every fixed inverse power of $n$, uniformly in the initial vertex. We use a small deterministic set of test vertices, chosen by sampling. No conditioning on the final state is needed in this section.

Put $p=(\log n)^{-2}$ and write $B_s=\exp(-(n/d)sL)$ for the unrestricted kernel. For the specified starting vertex $u$ choose a set $D$ disjoint from $A\cup\{u\}$ with
$$
\begin{aligned}
\sum_{i\in D} e^{-r_i t_-}&\ge \tfrac13 p(\log n)^4,\\
\sum_{z\in D} B_s(z,N(i))&\le 3b p d\quad(i\in V,\ 0\le s\le h).
\end{aligned}
\tag{10}
$$
Here $B_s(z,N(i))$ denotes the sum over the neighbors of $i$. Choose each eligible vertex independently with probability $p$. The first inequality holds with probability tending to one by the variance bound for independent summands in $[0,1]$. For each $s,i$ the second sum has mean at most $bpd$ by double stochasticity. The exponential moment at $\log 2$ gives a failure probability at threshold $2bpd$ of at most $\exp(-(2\log 2-1)bpd)$. This is smaller than every fixed inverse power by (1). Use a mesh of spacing $n^{-4}$. Each summand as a function of $s$ has derivative of absolute value at most $2bn$ by the generator. A union bound and interpolation prove (10). At $s=0$ this also bounds every vertex's number of neighbors in $D$.

Observe only the times and labels of new discoveries in $D$. If $E\subseteq D$ remains unseen just after an observation at $z$, then until the next observation the conditional location after a further time $s$ has distribution
$$
\frac{K_E(z,\cdot,s)}{\Pr_z(\tau_E>s)}.
$$
Initially take $z=u$. Thus the instantaneous rate of the next observation having label $i\in E$ is $n/d$ times the conditional probability of being in $N(i)$. In any interval of length $h$ the probability of hitting $E$ from outside is at most $3b p n h=O(1/\log n)$, by the bound on the total jump rate into $D$. Put $\varepsilon=3b p n h$.

For a gap of length at least $h$ since the previous discovery, condition first on the location $h$ units earlier, outside $E$. The probability of being in $N(i)$ at the end, conditional on avoiding $E$ throughout those $h$ units, is at most $(d_i/n+n e^{-\kappa n h})/(1-\varepsilon)$ by the unrestricted spectral bound. The same bound holds for a mixture of earlier locations. The instantaneous rate for $i$ is at most $r_i+O(1/\log n)$.

For the first $h$ units of any gap use $B_s(z,N(i))/(1-\varepsilon)$ instead as an upper bound on that probability. Each observed label starts at most one gap. Summing the rate integrals for the short portions of all gaps, including the initial gap, costs at most
$$
\frac{n}{d(1-\varepsilon)}\int_0^h
\left(1+\sum_{z\in D}B_s(z,N(i))\right)ds
=O(1/\log n).
$$
Together, up to time $t_-$ or the discovery of $i$ if earlier, the integrated conditional rate for each $i\in D$ is at most $r_i t_-+C_0$ with $C_0$ fixed.

For clarity, these rates may be realized using one independent mean-one exponential threshold for each label in $D$. Accumulate each label's conditional rate while it remains unseen and announce a discovery on reaching its threshold. Between discoveries the rates are deterministic functions of elapsed time and the observed history. The probability of no discovery over a gap is the exponential of minus the sum of the rate integrals, and the density for a specific label is this probability times that label's rate. After a discovery the remaining thresholds minus their accumulated rates are again independent mean-one exponentials by memorylessness. This proves the construction by induction. In particular coverage of every vertex outside $A$ requires all the thresholds to be at most their respective bounds, so its probability is at most
$$
\prod_{i\in D}(1-e^{-r_i t_- - C_0})
\le \exp(-e^{-C_0}(\log n)^2/3)
\tag{11}
$$
by (10).

## 5. Integration and the two probabilities

For $a\le q\le2b$ write $t=t_0+s$. For $s\le0$ we have $S(t)\ge e^{a|s|}$ and for $s\ge0$ we have $S(t)\le1$. This gives $I(q)\asymp e^{-qt_0}$ and uniform integrable bounds after division by that scale.

The range $t<t_-$ contributes $o(e^{-r_A t_0}/n)$ to the left of (5) by (11), since $n e^{r_A t_0}$ grows at most polynomially. For $t_-\le t\le t_0$ use (6) and (9). After division by $e^{-r_A t_0}/n$ the integrand is bounded by
$$
C_1 e^{2b|s|} S(t)^{-\beta}\le C_1 e^{-a|s|/4}.
$$
For $t\ge t_0$ the first spectral term and remainder in Section 2 give a bound $C_2 e^{-as/2}$ at the same scale since $r_A\ge a$. On each fixed window (6) and (8) give the integrand claimed by (5) up to an error $o(e^{-r_A t_0}/n)$. Taking larger windows proves (5).

The continuous-time process yields
$$
P_{xy}=\frac nd\sum_{v\in N(y)}
\int_0^\infty W_{\{y\}}(x,v,t)\,dt .
$$
Indeed the jump to $y$ must be the last discovery. For $Z_{xy}$ use the [path reversal identity](cuts.md) for $LP$. It counts walks starting at $x$ which discover $y$ last without returning to $x$, multiplied by $d_x$. The first step to $u$ cancels this factor. For $n\ge3$ that step cannot already hit $y$. Hence
$$
Z_{xy}=\frac nd\sum_{u\in N(x)\setminus\{y\}}
\sum_{v\in N(y)\setminus\{x\}}\int_0^\infty
W_{\{x,y\}}(u,v,t)\,dt .
$$
The number of terms is $(1+o(1))d_xd_y$. Substitution of (5) gives (2).

## 6. Consequences of near uniformity

If $nP_{xy}\to1$ uniformly off the diagonal, (2) gives $r_i t_0=\log n+O(1)$ for all $i$. Thus the spread of the $r_i$ tends to zero. When this spread tends to zero, let $\rho=\bar d/d$. Then
$$
\begin{aligned}
r_i I(r_i)&=(1+o(1))e^{-r_i t_0},\\
I(r_i+r_j)&=(1+o(1))\,e^{-(r_i+r_j)t_0}/\rho .
\end{aligned}
\tag{12}
$$
Indeed at $t_0+s$ on bounded windows,
$S(t_0+s)=\sum_i e^{-r_i t_0}e^{-r_i s}=e^{-\rho s}+o(1)$.
The two integrals in the shifted variable use
$$
\int_{\mathbb R} e^{-j\rho s}e^{-e^{-\rho s}}\,ds=1/\rho
\quad(j=1,2),
$$
by substituting $e^{-\rho s}$, with the uniform tail bounds of Section 5. The first line of (12) sharpens the previous estimate to $r_i t_0=\log n+o(1)$, proving the necessary condition in (3).

Conversely, if the spread times $\log n$ tends to zero, then all $e^{-r_i t_0}$ are $(1+o(1))/n$ by their sum. Both (3) and (4) now follow from (2) and (12).
