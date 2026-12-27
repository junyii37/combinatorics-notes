# Last discoveries determine sparse random graphs

**Research draft for independent review.** For a connected simple graph $H$ on $n\ge3$ labelled vertices, write $P_H(x,y)$ for the probability that a simple random walk starting from $x$ discovers $y$ last. The walk counts its starting point as visited. A graph is *determined* if $P_G=P_H$ implies $G=H$ for every connected simple graph $G$ on the same labels. This is the reconstruction problem of [Philip Weiss](https://mathoverflow.net/questions/519774). The cycle and complete graph have the same matrix, and [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) characterized this uniform case.

The [previous result for almost all graphs](recovery.md) uses a sharp approximation of $P_H$ by a nearly uniform matrix. Here we allow vertex probabilities of different orders, and even bounded degree. The proof uses estimates up to factors $n^{o(1)}$. A second ingredient is a potential obtained from a single row of the competing graph. This potential is almost nonnegative away from its root. Its discrete Laplacian compares the two unknown neighborhoods.

## 1. Results

**Theorem 1.** Fix $\epsilon>0$. For
$$
 (1+\epsilon)\log n\le np,\qquad p\le1-\epsilon ,
$$
the random graph $G(n,p)$ is connected and determined with probability tending to one. For each fixed integer $d\ge3$ the same holds for a uniform simple $d$-regular graph, along orders with $dn$ even.

The comparison in both conclusions is with all connected simple graphs, including those outside the model and with arbitrary degrees. We also get the corresponding unlabelled conclusions since changing labels permutes rows and columns simultaneously.

Write $L=L_H$ for the combinatorial Laplacian, $d_x$ for vertex degrees, $N(x)$ for neighborhoods and $\lambda_2$ for the second smallest eigenvalue. We use the following two deterministic settings. In both, $d=n^{o(1)}$ is a reference degree, and for fixed positive constants $a,b,\kappa$,
$$
 ad\le d_x\le bd,\qquad \lambda_2(L)\ge\kappa d .
\tag{1}
$$

* **Growing degree.** We have $d\to\infty$ and $\max_{x\ne z}|N(x)\cap N(z)|=o(d)$.
* **Fixed degree.** The graph is $d$-regular with $d\ge3$ fixed. For some $s_n\to\infty$ with $s_n=o(\log n)$, every ball of radius $s_n$ contains at most one cycle. At most $n^{o(1)}$ vertices have a cycle in their ball of this radius. Balls include all edges between their vertices.

**Theorem 2.** Every sequence in either setting consists of determined graphs for all sufficiently large $n$. In particular the fixed-degree conclusion includes regular expanders of girth tending to infinity.

**Theorem 3.** For either setting, dropping the codegree hypothesis in the growing-degree setting, a single matrix inverse with a row-dependent threshold recovers the graph for all sufficiently large $n$. Thus two graphs in this larger class with the same matrix must agree eventually, even when their parameters differ.

Here and below limits are taken along graph sequences. Constants may depend on the fixed hypotheses. The notation $u=n^{o(1)}v$ for positive quantities means $|\log(u/v)|=o(\log n)$. All bounds apply uniformly over the displayed vertex choices.

## 2. Killed walks and a local matrix formula

Run a continuous-time walk with jump rate $n/d$ on each edge. Its jump chain is the given simple random walk. For $A$ a nonempty set of at most three vertices let $\tau_A$ be its first hitting time, including time zero, and write
$$
 K_A(u,v,t)=\Pr_u(X_t=v,\ \tau_A>t),\qquad u,v\notin A.
$$
Let $T=L/d$, and let $B$ be its inverse on the orthogonal complement of constants, extended by zero on constants. Write $\Pi=I-\mathbf1\mathbf1^{\mathsf T}/n$. The operator norm of $B$ is at most $1/\kappa$. Put $\alpha_A=n\lambda_{\min}(T[V\setminus A,V\setminus A])$, and let $f_A$ be a corresponding nonnegative eigenvector extended by zero on $A$, normalized to have sum $n$. Nonnegativity follows by taking absolute values in the quadratic form. The constant test vector gives $\alpha_A=O(1)$, and interlacing bounds the second eigenvalue of the minor below by $\kappa$.

Use subscripts for submatrices, with $\mathbf1_A$ now a vector of ones indexed by $A$. We have
$$
\begin{aligned}
 \alpha_A&=\mathbf1_A^{\mathsf T} B_{AA}^{-1}\mathbf1_A+O(1/n),\\
 f_A(z)&=1-B_{zA} B_{AA}^{-1}\mathbf1_A+O(1/n),\\
 K_A(u,v,t)&= e^{-\alpha_A t}\frac{f_A(u) f_A(v)}{\|f_A\|_2^2}
                  +O(e^{-\kappa n t}),\qquad \|f_A\|_2^2=n+O(1).
\end{aligned}
\tag{2}
$$

Indeed the spectrum of $T$ on the mean-zero space lies in $[\kappa,2b]$, so $B_{AA}$ has eigenvalues at least $(1-|A|/n)/(2b)$. Write $(T-\alpha_A I/n)f_A=-h$, with $h$ supported on $A$, nonnegative, of sum $\alpha_A$. The resolvent on the mean-zero space at $\alpha_A/n$ differs from $B$ in norm by $O(1/n)$. Applying it to the projected equation gives $f_A=\mathbf1-Bh+O(1/n)$ in Euclidean norm. The prescribed zeros give the first two assertions and $\|f_A-\mathbf1\|_2=O(1)$. The last assertion follows from the spectral decomposition, since the killed kernel is the exponential of the negative scaled minor.

Set $r_i=\alpha_{\{i\}}$ and $r_{ij}=\alpha_{\{i,j\}}$. These and all $\alpha_A$ above are bounded above and away from zero by (2). For $u,v\notin A$ with $|A|\le2$, we will show $f_A(u),f_A(v)\gtrsim1$. For $z\notin A$ block inversion gives
$$
 \alpha_{A\cup\{z\}}-\alpha_A
 =\frac{(1-B_{zA}B_{AA}^{-1}\mathbf1_A)^2}
        {B_{zz}-B_{zA}B_{AA}^{-1}B_{Az}}+O(1/n).
\tag{3}
$$
Thus the increment is bounded away from zero once this eigenvector estimate holds. If $B_{zA}=o(1)$, the increment is $r_z+o(1)$.

### Growing degree

Let $D_0=\operatorname{diag}(d_x/d)$ and $W$ be adjacency divided by $d$. Since $TB=\Pi$,
$$
 B=D_0^{-1}\Pi+D_0^{-1}WB.
$$
The rows of $W$ have Euclidean norms $O(1/\sqrt d)$. In particular,
$$
 \max_i\|(B-D_0^{-1})_{i,\cdot}\|_2=O(1/\sqrt d).
\tag{4}
$$
This proves $f_A(z)=1+o(1)$ outside $A$ and $\alpha_A=\sum_{i\in A}d_i/d+o(1)$ by (2), without any codegree assumption.

## 3. What short cycles change at fixed degree

Suppose the fixed-degree hypotheses hold. Put
$$
 \rho=1/(d-1),\qquad \lambda=1-\rho.
$$
We prove the following uniform estimates.
$$
\begin{aligned}
 7/9-o(1) &\le r_i/\lambda\le1+o(1),\\
 -o(1)&\le (r_i+r_j-r_{ij})/\lambda\le3/4+o(1)\quad(i\ne j),\\
 \inf_{|A|\le2,\ 1\le |A|,\ z\notin A} f_A(z)&\gtrsim1 .
\end{aligned}
\tag{5}
$$
Also $r_i/\lambda\to1$ uniformly over vertices with a tree ball of radius $s_n$, and $B_{ij}=o(1)$ uniformly at distances tending to infinity.

### Local limits

Use the lazy transition matrix $M=I-T/2$. The identity
$$
 B=\frac12\sum_{\ell\ge0}(M^\ell-\mathbf1\mathbf1^{\mathsf T}/n)
\tag{6}
$$
has operator-norm tail at most $(1-\kappa/2)^{m}/\kappa$ from $\ell=m$ onwards, decreasing $\kappa$ if necessary. This proves the assertion about diverging distances by taking $m$ fixed, then large.

For any fixed number of marked vertices, pass to a subsequence on which each mutual distance stays fixed or tends to infinity. Each group at bounded mutual distances has a limit of its marked neighborhoods by diagonal selection, since there are only finitely many possibilities in each fixed radius. This limit is an infinite connected $d$-regular tree or an infinite connected $d$-regular graph with a single cycle. Indeed all fixed-radius balls have at most one cycle, and a finite regular graph with $d\ge3$ has more than one. Within a group the entries of $B$ converge by (6) to the Green function $G$ of ordinary simple random walk on the limit, the expected number of visits including time zero. The factor $1/2$ cancels the mean two lazy visits per ordinary step. Between different groups the limiting entries are zero. Proving (5) for every such limit suffices for uniformity.

On the tree, $G(i,j)=\rho^{\operatorname{dist}(i,j)}/\lambda$. Indeed the probability of hitting a specified vertex from distance $h$ is $\rho^h$ by one-dimensional gambler's ruin for the distance, and the return probability is $\rho$. On the graph with one cycle, unwind the cycle into a doubly infinite path with the same attached trees repeated periodically. This is the regular tree, and the projection is bijective on neighborhoods. Each walk from a fixed lift projects to a walk with the original probabilities. Hence $G(i,j)$ is the sum of the tree Green functions over all lifts of $j$. In particular, if the cycle has length $l\ge3$ and $i$ is at distance $a$ from it,
$$
 t_i:=\lambda G(i,i)=1+\frac{2\rho^{2a+l}}{1-\rho^l},
 \qquad 1\le t_i\le9/7 .
\tag{7}
$$
Use $t_i=1$ on a tree. This gives the first line of (5) by (2), including the tree-ball assertion.

For a given group of marked vertices, $G_{zA}G_{AA}^{-1}\mathbf1_A$ is the probability of ever hitting the marked set $A$, using only the marks in the group of $z$. This follows by counting visits to each mark starting at the first hit of the set. The expression is zero if there are no marks in that group. Every component after deleting at most two vertices is infinite. To check this, a finite connected component of order $m$ with no cycle would have $(d-2)m+2$ edges to the deleted vertices, and at most three such edges since the whole graph has at most one cycle. This would force $m=1$, impossible in a simple graph of degree at least three. A component containing the cycle has at least three boundary edges and can have at most two. From any point in an infinite component one can follow a finite path avoiding the marks to an infinite outward tree branch beyond them, then never return with positive probability. Thus the hitting probability is strictly below one. Applying the local limit argument to a hypothetical sequence with $f_A(z)\to0$ proves the uniform lower bound in (5).

### The interaction between two marks

In a limit with two marks let $b_{ij}=\lambda G(i,j)$, zero for different groups. By (2)–(3) the limit of $(r_i+r_j-r_{ij})/\lambda$ is
$$
 \frac1{t_j}-\frac{(1-b_{ij}/t_i)^2}{t_j-b_{ij}^2/t_i}.
\tag{8}
$$
It is nonnegative since $0\le b_{ij}\le\min(t_i,t_j)$ by the hitting formula and symmetry. If $b_{ij}/t_i\le\rho$, the expression is at most $(1-(1-\rho)^2)/t_j\le3/4$. We may interchange the two marks. Unless both lie on the unique cycle, one of the two hitting probabilities is at most $\rho$. On the tree this is immediate. In a tree attached to a cycle, take a mark farther from the cycle, breaking ties arbitrarily. To reach the other mark it must first hit its parent, which has probability $\rho$.

For two distinct cycle vertices at cyclic separation $h$, the lift sum gives
$$
 t_i=t_j=\frac{1+\rho^l}{1-\rho^l},\qquad
 u=\frac{b_{ij}}{t_i}=\frac{\rho^h+\rho^{l-h}}{1+\rho^l}.
$$
Then (8) is $2u/(t_i(1+u))$. At fixed $l$ the maximum of $u$ over $h$ is attained at $h=1$ or $l-1$ by convexity. The endpoint value increases in $\rho$ and decreases in $l$, using monotonicity of $(x+y)/(1+xy)$ in both variables on $[0,1]$. For $l\ge4$ this gives $u\le10/17$. For $d\ge4$ and $l\ge3$ it gives $u\le3/7$. Both suffice for the required bound. For $d=l=3$ we have $u=2/3$, $t_i=9/7$ and (8) is $28/45$. This completes (5).

## 4. Ruling out very early coverage

Define $t_0$ by $\sum_i e^{-r_i t_0}=1$ and put $w_i=e^{-r_i t_0}$. We have $t_0\asymp\log n$ and $\max w_i\le n^{-\gamma}$ for some $\gamma>0$. In the fixed-degree setting,
$$
 t_0\sim(\log n)/\lambda,\qquad \max w_i\le n^{-7/9+o(1)}.
\tag{9}
$$
Indeed the $n-n^{o(1)}$ vertices with tree balls have $r_i=\lambda+o(1)$, and all remaining rates are bounded below by (5). Bracket the defining sum at $(1\pm\epsilon)(\log n)/\lambda$.

**Early coverage lemma.** Fix $0<\delta<1$. From any starting point $u$, the probability of visiting all vertices outside a specified set $A$ of size at most two by $t_-=(1-\delta)t_0$ is smaller than every fixed inverse power of $n$, uniformly.

We only use (1) in proving this lemma, allowing bounded degrees. The proof modifies [the sparse test set in the earlier estimate](mixing.md#4-a-bound-on-unusually-early-coverage). Two details are important. We control time integrals for a set of retained test vertices. For long gaps we use the one-vertex killing rate $r_i$, which already accounts for returns in short cycles.

Let $U_s=\exp(-nsT)$, $h=K\log n/n$ with $K$ a sufficiently large fixed constant, and
$$
 H(z,i)=\frac nd\int_0^h\sum_{v\in N(i)} U_s(z,v)\,ds .
$$
This is the expected number of jumps to $i$ in the interval from the initial state $z$. Every row and column sum is $O(\log n)$, by (1) and double stochasticity. Also $H(z,i)=O(1)$ uniformly. Indeed $\|U_s-\mathbf1\mathbf1^{\mathsf T}/n\|\le e^{-\kappa ns}$, so the neighbor probability is at most $d_i/n+\sqrt{d_i}\,e^{-\kappa ns}$. Integrating gives $O(h+1/\sqrt d)$.

### Selecting test vertices

There exists a set $D$ disjoint from $A\cup\{u\}$ such that, for some fixed $\eta>0$,
$$
\begin{gathered}
 |D|\le 2n/(\log n)^2,\qquad
 \sum_{i\in D}e^{-r_i t_-}\ge n^\eta,\qquad
 \sum_{i\in D}H(u,i)\le1/3,\\
 \sum_{i\in D\setminus\{z\}}\big(H(z,i)+H(i,z)\big)\le1/3
 \quad(z\in D).
\end{gathered}
\tag{10}
$$
To see this, sample eligible vertices independently with probability $p=(\log n)^{-2}$. Before sampling the weight sum is at least $n^{\gamma\delta}-3$, since $e^{-r_i t_-}=w_i^{1-\delta}$. The sampled weight sum concentrates at its mean by the variance bound for independent terms in $[0,1]$. The size bound holds with high probability and the expected sum of costs from $u$ is $O(1/\log n)$. Conditional on the inclusion of $z$, its expected cost in the last line is also $O(1/\log n)$. Remove all included vertices failing that bound. The expected removed weight is at most $O(1/\log n)$ times the original sampled expectation by Markov's inequality applied conditionally. With probability tending to one these removals lose less than half the expected sampled weight, proving (10). Omitting $z$ itself in the last sum allows many short returns to a single vertex.

### Conditional rates during a gap

Observe just the times and labels of first visits to $D$. After a discovery at $z$, or initially at $z=u$, let $E\subseteq D$ be the remaining unseen labels, so $z\notin E$. Conditional on no further discovery over a gap of length $s$, the location has distribution $K_E(z,v,s)/\Pr_z(\tau_E>s)$. Thus the rate of discovering $i\in E$ at that time is $n/d$ times the conditional probability of being at one of its neighbors. For $s\le h$ the denominator is at least $2/3$ by (10) and the expected jump count. The integral of this rate up to $h$ in that gap is at most $3H(z,i)/2$. Summed over the short portions of **all** gaps before discovering $i$, this is bounded by
$$
 \tfrac32\left(H(u,i)+\sum_{z\in D\setminus\{i\}}H(z,i)\right)=O(1).
\tag{11}
$$
Each observed label starts at most one gap.

For $s\ge h$ we claim the conditional rate is at most $r_i+o(1)$. Extend the definitions of $\alpha_E$ and $f_E$ in Section 2 to this larger set. The constant test vector on the complement gives $\alpha_E\le C|E|=O(n/(\log n)^2)$. The spectral gap gives
$$
 \kappa\|f_E-\mathbf1\|_2^2\le f_E^{\mathsf T}T f_E
 =(\alpha_E/n)\|f_E\|_2^2 ,
$$
so $\|f_E\|_2^2=(1+o(1))n$. Interlacing still gives
$$
 K_E(z,v,s)=e^{-\alpha_E s}
     \frac{f_E(z)f_E(v)}{\|f_E\|_2^2}+O(e^{-\kappa ns}).
$$
At $s=h$ summing over $v$ and using survival at least $2/3$ yields $f_E(z)\gtrsim1$. For $s\ge h$ the remainder relative to the principal exponential factor is at most $e^{-(\kappa n-\alpha_E)h}$, which is $O(n^{-10})$ by choosing $K$ large. After normalization the conditional law is $f_E(v)/n+O(n^{-6})$ at each vertex.

For $i\in E$, entrywise domination by the walk killed only at $i$ gives
$$
 f_E(v)\le e^{\alpha_E h}\sum_y K_{\{i\}}(v,y,h) f_E(y)
 \le (1+o(1)) f_{\{i\}}(v)+O(n^{-6}),
$$
extending the kernels by zero on forbidden rows and columns. Here $\alpha_E h=o(1)$ and $\langle f_{\{i\}},f_E\rangle/\|f_{\{i\}}\|_2^2\le1+o(1)$ by Cauchy–Schwarz. The eigenvector equation of Section 2, summed or evaluated at $i$, gives
$$
 \frac1d\sum_{v\in N(i)} f_{\{i\}}(v)= r_i .
$$
This proves the rate bound.

### Integrating the rates

To realize the observed discoveries, start a separate independent exponential threshold of mean one for each $i\in D$. Integrate its conditional rate while it is unseen and announce the next discovery when a threshold is reached. Between observations the rates are deterministic functions of the observed history and elapsed time. The chance of no new discovery up to a given time is the exponential of minus the sum of the integrated rates, and the density of the next label equals this probability times its own rate. The residual thresholds are again independent mean-one exponentials after a discovery by memorylessness. Thus this procedure gives the required law by induction.

By (11) and the long-gap bound, each threshold reached by $t_-$ is at most $r_i t_-+o(\log n)$ with a uniform deterministic error. Coverage outside $A$ implies that every threshold has been reached. Its probability is therefore at most
$$
 \prod_{i\in D}\left(1-e^{-r_i t_- -o(\log n)}\right)
 \le\exp\left(-n^{-o(1)}\sum_{i\in D}e^{-r_i t_-}\right)
 \le\exp(-n^{\eta/2})
$$
eventually. This proves the lemma.

## 5. Last-label probabilities up to subpolynomial factors

For $|A|=1,2$ and $u,v\notin A$, let $W_A(u,v,t)$ impose on $K_A(u,v,t)$ the further condition that every vertex outside $A$ has been visited by time $t$. We claim
$$
 \int_0^\infty W_A(u,v,t)\,dt
   =\frac{n^{o(1)}}{n}e^{-\alpha_A t_0}.
\tag{12}
$$
The early coverage lemma bounds the integral below $(1-\delta)t_0$ by a superpolynomially small quantity, and integration of (2) bounds the remainder above by $O(e^{-\alpha_A(1-\delta)t_0}/n)$.

For the lower bound take $t$ between $(1+\delta)t_0$ and $(1+\delta)t_0+1$. By the eigenvector lower bound and (2), conditional on $\tau_A>t$ and $X_t=v$ from $u$, the chance of missing a vertex $z\notin A\cup\{u,v\}$ is
$$
 \frac{K_{A\cup\{z\}}(u,v,t)}{K_A(u,v,t)}
 \le C e^{-(\alpha_{A\cup\{z\}}-\alpha_A)t}.
$$
When $d$ grows, the exponent rate is $r_z+o(1)$ uniformly by (4). At fixed degree the same holds for vertices farther than $s_n$ from $A$ by (3) and (6). For all these vertices together the sum of bounds is at most $n^{o(1)}\sum_z w_z^{1+\delta}\le n^{-\gamma\delta+o(1)}$. The remaining $n^{o(1)}$ vertices in the fixed-degree case have increments bounded below by a fixed positive constant by (3) and (5), also giving total $o(1)$. Consequently $W_A=(1-o(1))K_A$ on this unit interval. Integration and then letting $\delta\downarrow0$ prove (12).

### Two matrices with complementary roles

For any connected graph $X$ use $Z_X=L_XP_X$. Multiplying the finishing probability by $d_X(x)$ and subtracting the sum starting from each neighbor gives, for $x\ne y$,
$$
 Z_X(x,y)=d_X(x)\Pr_x(y\text{ discovered last before a return to }x).
\tag{13}
$$
Indeed after the first step the difference is exactly the event where the starting vertex being marked allows the walk to finish at $y$ without first returning to $x$. If the walk returns before hitting $y$, that mark makes no difference. In particular $Z_X$ has nonnegative off-diagonal entries and row sums zero. Write $c_X(i)=-Z_X(i,i)=\sum_{j\sim_X i}P_X(j,i)$. When these entries are positive define
$$
 C_X=\operatorname{diag}(c_X(i)),\qquad
 T_X=C_X^{-1}L_X,\qquad R_X=I+T_XP_X.
\tag{14}
$$
Then $R_X$ is a stochastic matrix with zero diagonal.

Apply (12) to $H$. For $x\ne y$, integrating the intensity of jumping into $y$ last gives
$$
\begin{aligned}
 P_H(x,y)&=\frac nd\sum_{v\in N(y)}
            \int_0^\infty W_{\{y\}}(x,v,t)\,dt,\\
 Z_H(x,y)&=\frac nd\sum_{u\in N(x)\setminus\{y\}}
      \sum_{v\in N(y)\setminus\{x\}}\int_0^\infty W_{\{x,y\}}(u,v,t)\,dt .
\end{aligned}
\tag{15}
$$
In the second line take the first step to $u$ in (13), canceling the factor $d_x$, and avoid $x$ thereafter. Both sums have at least one term for large $n$ and at most $n^{o(1)}$ terms. Hence
$$
 P_H(x,y)=n^{o(1)}w_y,\qquad
 c_H(x)=n^{o(1)}w_x,\qquad
 Z_H(x,y)=n^{o(1)}e^{-r_{xy}t_0}.
\tag{16}
$$
Put $\nu=0$ for growing degree and $\nu=3/4$ at fixed degree. By (4)–(5) and (9), uniformly for $x\ne y$,
$$
 n^{-o(1)}w_y\le R_H(x,y)\le n^{\nu+o(1)}w_y,
 \qquad n^\nu\max_i w_i\le n^{-\zeta}
\tag{17}
$$
for some $\zeta>0$ in either setting. At fixed degree the strict inequality $3/4<7/9$ leaves the required margin. None of (12)–(17) requires a codegree condition for growing degree.

## 6. Inversion and a recovery rule

The matrix $P=P_H$ is invertible. Indeed $Pf=0$ implies $R_H f=f$, hence $f$ is constant by positivity off the diagonal and zero by stochasticity of $P$. For a row $b_0$ of sum zero there is a unique zero-sum row $v$ with
$$
 v(I-R_H)=b_0,\qquad
 \|v\|_1\le n^{o(1)}\|b_0\|_1,\qquad
 |v_j-(b_0)_j|\le n^{\nu+o(1)}w_j\|b_0\|_1.
\tag{18}
$$
Indeed any two rows of $R_H$ have overlap, the sum of the componentwise minima, at least $n^{-o(1)}$ by the first inequality in (17) and $\sum w_i=1$. By writing a zero-sum vector as a multiple of the difference of two probability vectors and taking mixtures of the row comparisons, multiplication by $R_H$ contracts its $\ell^1$ norm by a factor at most $1-n^{-o(1)}$. Sum the geometric series to obtain $v$. The coordinate bound follows from $v-b_0=vR_H$. The identity $T_H P=R_H-I$ gives
$$
 -b_0 P^{-1}=vT_H.
\tag{19}
$$

To prove Theorem 3 define $p_j=n^{-1}\sum_i P(i,j)$, so $p$ is a probability row and $p_j=n^{o(1)}w_j$. Form
$$
 M=-(I-\mathbf1p)P^{-1}.
$$
Use $b_0=e_x^{\mathsf T}-p$ in (18)–(19), where $e_x$ is a coordinate column vector. The difference $v-e_x^{\mathsf T}$ has entries bounded in absolute value by $n^{\nu+o(1)}w_j$. Consequently, entrywise,
$$
 |M(x,j)-T_H(x,j)|
 \le n^{\nu+o(1)}\left(\frac{w_j d_j}{c_H(j)}
                 +\sum_{i\in N(j)}\frac{w_i}{c_H(i)}\right)
 \le n^{\nu+o(1)}
\tag{20}
$$
by (16). Off the diagonal the entries of $T_H$ are zero on nonedges and $-1/c_H(x)$ on edges. The latter magnitude is at least $n^{\nu+\zeta-o(1)}$ by (17). Thus in each row the edges are exactly the positions $j\ne x$ where
$$
 -M(x,j)>\tfrac12\max_{i\ne x}(-M(x,i)).
\tag{21}
$$
This recovers the graph from $P$ alone and proves Theorem 3.

## 7. The potential of an arbitrary competitor

Let $G$ be any connected simple graph sharing $P$ with $H$. In particular $c_G(i)>0$ by (16), so $R_G$ is defined. Fix $x$, write $D=d_G(x)$ and take $Q$ to be row $x$ of $R_G$. Put $b_0=e_x^{\mathsf T}-Q$ in (18). Equation (19) now says
$$
 T_G(x,\cdot)=vT_H.
$$
With $N_G$ denoting neighborhoods in $G$, put
$$
 B_x=\frac{c_H(x)}{c_G(x)},\qquad
 k=e_x-c_H(x) C_H^{-1} v^{\mathsf T}.
$$
Here $k$ is a column vector depending on $x$, and $B_x$ is a positive scalar. For a vertex set $S$ write $\mathbf1_S$ for its indicator on the whole graph. Multiplication by the Laplacian gives the exact identity
$$
 Lk=(d_x-B_x D)e_x-\mathbf1_{N(x)}+B_x\mathbf1_{N_G(x)}.
\tag{22}
$$

**Bounds on the potential.** There exists $\xi>0$ such that
$$
 |k_x|\le n^{-\xi},\qquad k_y\ge -n^{-\xi}\quad(y\ne x),
 \qquad |\bar k|\le n^{-\xi},\qquad
 \|k-\bar k\mathbf1\|_2=O(1+B_xD/d),
\tag{23}
$$
where $\bar k$ is the mean of $k$. Also $B_xD=n^{o(1)}$.

Indeed $c_G(x)=D n^{o(1)}w_x$ by (16), without any degree restriction on $G$. This gives the bound on $B_xD$. Since $Q(x)=0$, (18) bounds $|k_x|$ by $n^{\nu+o(1)}w_x$. Away from $x$ use $Q(y)\ge0$ and $c_H(x)/c_H(y)=n^{o(1)}w_x/w_y$ to get the lower bound $-n^{\nu+o(1)}w_x$. Apply (17) to both bounds. The norm estimate follows from (22), whose right side has norm at most $2(d_x+B_xD)$, by the spectral gap.

Finally let $c$ be the vector with entries $c_H(i)$. Since $v$ has sum zero,
$$
 \langle c,k\rangle=c_H(x),\qquad
 |\bar k|\le
 \frac{c_H(x)+\|c\|_2\|k-\bar k\mathbf1\|_2}{\sum_i c_H(i)} .
$$
Here $\sum_i c_H(i)=n^{o(1)}$ and $\|c\|_2\le n^{o(1)}\sqrt{\max_i w_i}$ by (16). This proves (23) for a sufficiently small $\xi>0$. Evaluating (22) at the root gives the useful relation
$$
 B_xD=d_x(1-k_x)+\sum_{z\in N(x)} k_z.
\tag{24}
$$

## 8. Forcing the degree and expansion of a competitor

Assume now the growing-degree setting of Theorem 2. By (23) and Cauchy–Schwarz,
$$
 \left|\sum_{z\in N(x)} k_z\right|
 \le d_x n^{-\xi}+O\big(\sqrt d(1+B_xD/d)\big).
$$
Since $d\to\infty$, (24) gives $B_xD=(1+o(1))d_x$, uniformly over $x$ and $G$.

Let $m$ denote the maximum codegree and define a vector $f$ by $f_x=0$ and $f_z=|N(x)\cap N(z)|$ for $z\ne x$. Then $\|f\|_1=O(d^2)$ by summing over $N(x)$ and $\|f\|_2=O(d\sqrt m)$. Since $L^\dagger=B/d$ is the inverse on the mean-zero space extended by zero, (4) gives
$$
 \|L^\dagger f\|_\infty
 =O(m/d+\sqrt{m/d})=o(1).
$$
It follows that
$$
\begin{aligned}
 \sum_{y\in N(x)}\sum_{z\in N(y)} k_z
 &=d_x k_x+\langle k,f\rangle\\
 &=d_x k_x+\bar k\sum_z f_z+\langle Lk,L^\dagger f\rangle=o(d)
\end{aligned}
\tag{25}
$$
by (22)–(23), as $\|Lk\|_1=O(d)$ and $d=n^{o(1)}$.

Whenever $y\in N(x)\setminus N_G(x)$, equation (22) gives
$$
 \sum_{z\in N(y)} k_z=1+d_y k_y\ge1-o(1).
$$
For every other $y$ this sum is at least $-o(1)$ by (23). Hence (25) implies that $G$ misses only $o(d)$ edges at $x$. Moreover, summing (22) over $N(x)$ yields
$$
 B_x|N(x)\cap N_G(x)|
 =d_x+\sum_{y\in N(x)}d_y k_y
      -\sum_{y\in N(x)}\sum_{z\in N(y)}k_z
 \ge d_x-o(d),
$$
using $d^2 n^{-\xi}=o(d)$. Since $B_x D\sim d_x$, this gives $D\sim d_x$.

Thus every row loses only $o(d)$ edges, and the degrees in $G$ have the required uniform bounds. The Laplacian of the missing edges has operator norm at most twice their maximum degree, by the quadratic form. Additional edges can only increase the form. Therefore $\lambda_2(L_G)\ge(\kappa-o(1))d$ and Theorem 3 applies to both graphs, giving $G=H$. This proves the growing-degree case of Theorem 2.

## 9. Excluding changes at fixed degree

Suppose instead $d\ge3$ is fixed. If a different $G$ exists infinitely often, select such a sequence and a vertex $x$ at which the neighborhoods differ. Use (22)–(24) at this vertex. We pass to a rooted local limit $\mathcal T$ as in Section 3, keeping the name $x$ for its root.

Put $\theta=B_xD$ and pass to a further subsequence on which $\theta/(1+\theta)\to t\in[0,1]$. The vectors
$$
 \frac{k}{1+\theta},\qquad
 \frac{B_x}{1+\theta}\mathbf1_{N_G(x)}
$$
converge pointwise on each fixed ball, after successive subsequence choices, to functions $K,u$ on $\mathcal T$. Indeed every coordinate is bounded by (23) or by the total mass of the second vector. We have $K_x=0$, $K\ge0$, $u\ge0$ and $\sum_z u_z\le t$. Also $K\in\ell^2(\mathcal T)$, since the centered norm after division is bounded by (23) and the mean tends to zero. Writing $N$ for the neighbor set of $x$ in the limit, (22) and (24) give
$$
\begin{aligned}
 (L_{\mathcal T}K)_z&=u_z-(1-t)\mathbf1_N(z) \quad (z\ne x),\\
 \sum_{y\in N}K_y&=t-d(1-t).
\end{aligned}
\tag{26}
$$

Define $h(x)=0$, put $h=1$ on $N$, and elsewhere let $h(z)$ be the probability of ever hitting $N$ in $\mathcal T$. This function is harmonic off $\{x\}\cup N$, with $0\le h\le1$. It belongs to $\ell^2(\mathcal T)$. Outside a finite connected subgraph containing $x,N$ and the cycle if present, there are finitely many outward tree branches. On each, hitting its attachment from depth $j$ has probability $\rho^j$, and the level sizes grow like $(d-1)^j$.

Every vertex outside $\{x\}\cup N$ has $h(z)<1$. Its component after deleting this closed neighborhood is infinite. Otherwise a finite tree component would have at least three edges to the connected closed neighborhood, creating more than one cycle. A finite component containing a cycle would have at least three such edges as well. As in Section 3, from any point in an infinite component there is positive probability of escape along a tree branch. Moreover each $y\in N$ has at least one neighbor outside the closed neighborhood, since it has degree at least three and has at most one neighbor in $N$ by the single-cycle condition. Thus
$$
 (L_{\mathcal T}h)_y=1+
      \sum_{z\sim y,\ z\notin\{x\}\cup N}(1-h(z))>1
 \qquad(y\in N).
$$
The initial one comes from $h(x)=0$.

The Laplacian is bounded and self-adjoint on $\ell^2$ by bounded degree. Pairing the first equation in (26) with $h$ gives
$$
 \sum_{y\in N} K_y (L_{\mathcal T}h)_y
 =\sum_z u_z h(z)-d(1-t)
 \le t-d(1-t)=\sum_{y\in N}K_y .
$$
Hence all $K_y$ on $N$ vanish and equality holds throughout. We have $t=d/(d+1)$ and $\sum_{y\in N}u_y=t$, because only on $N$ is $h$ equal to one. No mass has escaped to unbounded distance in the limit.

In the finite graphs this says $B_xD\to d$ and $|N_G(x)\cap N(x)|/D\to1$. Thus $D$ is bounded, and eventually every $G$-neighbor of $x$ is an $H$-neighbor. For any such $y$, (22) and (23) imply
$$
 B_x-1=d k_y-\sum_{z\in N(y)}k_z\le o(1),
$$
since $K_y=0$ and there are only $d$ vertices in $N(x)$. It follows that $D=d$ eventually, contradicting the choice of $x$. This proves the fixed-degree case.

## 10. Random graphs

### Independent edges

Write $d=np$. On any subsequence where $d/(\log n)^{12}\to\infty$, the conclusion follows from [the earlier random graph theorem](recovery.md#3-graphs-with-small-codegrees). On a subsequence where this ratio is bounded, we have $d=n^{o(1)}$ and $d\ge(1+\epsilon)\log n$. We verify Theorem 2 with high probability.

The maximum codegree is at most two with high probability. Indeed for any pair the codegree is binomial with parameters $n-2,p^2$. The expected number of pairs with three or more common neighbors is $O(n^2(np^2)^3)=O(d^6/n)=o(1)$. The maximum degree is $O(d)$ by the binomial upper tail and a union bound.

For the lower degree and spectral bounds, choose $0<\delta<1/2$ small enough that $(1-\delta)(1+\epsilon)>1$. A set of $j\le\delta n$ vertices has expected boundary $\mu=pj(n-j)\ge(1-\delta)dj$. With $c>0$ small enough, the probability of fewer than $cdj$ crossing edges is at most $n^{-(1+c')j}$ for a fixed $c'>0$. Indeed the binomial lower-tail bound at $v\mu$ is $\exp[-\mu(1-v+v\log v)]$, and we may take $v=c/(1-\delta)$ with the expression in parentheses arbitrarily close to one. Sum over at most $n^j$ sets for each $j$. For $\delta n<j\le n/2$, the mean is at least $dj/2$, so by decreasing $c$ if necessary, the probability for each set is $\exp(-\Omega(dn))$, which suffices for all $2^n$ sets.

We now have a simultaneous boundary lower bound $cdj$ through size $n/2$, including singletons. For nonnegative $g$ supported on at most half the vertices, integrate over level sets of $g^2$ and apply Cauchy–Schwarz to obtain
$$
 cd\sum_i g_i^2\le\sum_{ij\in E}|g_i^2-g_j^2|
 \le\left(2\max_i d_i\cdot\|g\|_2^2\, g^{\mathsf T}Lg\right)^{1/2}.
$$
Each edge is counted once. Apply this to the positive and negative parts of a mean-zero function after subtracting a median. Their energies sum to at most the original energy and their squared norms to at least the original squared norm. This gives (1). Every subsequence has a further subsequence of one of the two types, proving the result for independent edges.

### Regular graphs

Fix $d\ge3$. By Friedman's eigenvalue theorem, in the form for uniform simple graphs in [Bordenave, Theorem 1](https://arxiv.org/abs/1502.04482), the second largest adjacency eigenvalue is at most $2\sqrt{d-1}+o(1)$ with probability tending to one. This is bounded away from $d$, giving (1).

For the local properties use the configuration model with $d$ half-edges per vertex and take $s_n=\lfloor\sqrt{\log n}\rfloor$. Expose the ball about a given vertex by successively pairing all half-edges incident to discovered vertices at distances at most $s_n$, skipping previously paired half-edges. This includes the edges within the final level. There are at most $m=O_d((d-1)^{s_n+1})=n^{o(1)}$ exposures. At each one, conditional on the history, the chance of pairing to any previously discovered vertex is $O_d(m/n)$. One such collision is required for a cycle and two for more than one cycle. Thus the chance of two or more collisions at a given root is $O_d(m^4/n^2)$ and the expected number of roots with at least one is $O_d(m^2)$ over the entire graph. A union bound and Markov's inequality give the required properties with high probability, taking for example $m^2\log n$ as the bound on exceptional roots.

The probability of simplicity is bounded below by a positive constant by [Janson's theorem](https://arxiv.org/abs/math/0609802), since the sum of squared degrees is of order the sum of the degrees. Conditioning on simplicity gives the uniform labelled simple regular graph, as each such graph has the same number of assignments of its edges to the half-edges. The local properties therefore persist with high probability.

In applying Theorem 2 to random graphs one may argue by contradiction. A failure probability bounded away from zero along any subsequence would allow choosing a sequence of counterexamples satisfying all the displayed deterministic bounds. This proves Theorem 1. The results are asymptotic and give no numerical threshold for any finite order.

## Checks and limitations

The [optional exact check](verify_sparse_recovery.py) verifies the one-cycle formulas on a range of rational examples, the Schur complement algebra of (3) on finite graphs and the potential identity (22) on several choices of rows. For the last check one can test arbitrary candidate neighborhoods algebraically by forming the candidate row of $R_G$ with $P_H$ in place of $P_G$. This synthetic row can have negative entries. Only the algebraic identities are tested on those rows.

For the recovery rule it is useful to compare [the output](sparse-recovery.txt) with [the constant threshold in the earlier paper](recovery.md#2-an-explicit-recovery-rule). The row-dependent threshold (21) succeeds on $K_{3,3}$, but already fails on many graphs of order five. Neither test gives a finite cutoff or settles the classification for general graphs. Run `python3 -ESB verify_sparse_recovery.py`. The proofs of the asymptotic theorems use no computation.
