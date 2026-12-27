# Recovering bounded-degree expanders from last discoveries

**Research draft for independent review.** For a finite connected simple graph $H$ with $n\ge3$ labelled vertices, let $P_H(x,y)$ be the probability that simple random walk starting at $x$ discovers $y$ last, counting $x$ as visited at time zero. Write $L_H$ for the combinatorial Laplacian and $\lambda_2$ for its second smallest eigenvalue.

**Theorem 1.** Fix $\Delta<\infty$ and $\kappa>0$. Suppose
$$
\max_x d_H(x)\le\Delta,\qquad \lambda_2(L_H)\ge\kappa .
\tag{1}
$$
Then for all sufficiently large $n$, every connected simple graph $G$ on the same labels with $P_G=P_H$ equals $H$. The competitor may have arbitrary degrees. The target may be irregular and may have cut vertices, separating pairs and short cycles.

**Theorem 2.** Under (1) there is a single recovery rule using only $P=P_H$, valid for all sufficiently large $n$ without knowing either constant. In the absence of cut vertices, $P$ is invertible and, writing $J=\mathbf1\mathbf1^{\mathsf T}$ and $S=P^{-1}-J/n$, we have for distinct $x,y$
$$
xy\in E(H)\quad\Longleftrightarrow\quad
S_{xy}>\tfrac12\max_{z\ne x} S_{xz}.
\tag{2}
$$
In general one inverts the principal block on the non-cut vertices and uses the correction given in Section 5.

The assertions concern exact probabilities. Relabelling simultaneously permutes the rows and columns, so the results also give uniqueness up to isomorphism. In particular, every simultaneous permutation preserving $P_H$ is a graph automorphism under Theorem 1. The proof gives no numerical bound on the order at which the conclusions begin.

## 1. Background and proof strategy

[Philip Weiss](https://mathoverflow.net/questions/519774/does-the-lov%C3%A1sz-winkler-random-walk-finishing-matrix-distinguish-graphs) asks whether different graphs can have the same finishing matrix, apart from the complete graph and the cycle. [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) characterized the graphs with the uniform off-diagonal matrix. [Buchanan, Horn and Rombach](https://arxiv.org/abs/2209.08079) treated the analogous uniformity question for directed graphs. A related probabilistic literature studies the time of the last discovery and the set of unvisited vertices. In particular, [Hartung and Klippel, Section 2](https://arxiv.org/pdf/2610.26363#page=4) relate avoidance of a bounded set to a Green matrix on regular graphs with absolute spectral gap.

This note develops the method of [Last discoveries determine sparse random graphs](sparse-recovery.md), whose bounded-degree result assumes regularity and local restrictions on cycles. We include the probabilistic argument and the needed [recovery of edges incident to cut vertices](cuts.md).

* In Section 4 we use lower bounds on avoidance probabilities only for a non-cut vertex or two distant non-cut vertices. Reversibility controls the inverse in Section 5 even when last-discovery probabilities have different orders of magnitude.
* In Sections 6 and 7 a potential for each competing row shows that every competing edge spans a bounded distance in the original graph. We control the potential at cut vertices by examining the finite components they separate.
* In Section 8 the columns of a limiting operator give the converse distance bound. This forces the competitor to have a positive Laplacian gap, so Theorem 2 applies to both graphs.

Work along any sequence with $n\to\infty$ satisfying (1). All estimates are uniform in the indicated sets and vertices. A factor $n^{o(1)}$ multiplying a positive expression denotes a ratio whose logarithm is $o(\log n)$ in absolute value. We use $n^{-\omega(1)}$ for a quantity smaller in absolute value than every fixed inverse power of $n$. Constants may depend on (1). Write $C$ for the set of cut vertices and $B=V\setminus C$. We have $|B|\ge2$ since leaves of a spanning tree belong to $B$.

## 2. Avoiding one vertex or a distant pair

For now write $L=L_H$ and $N(i)=N_H(i)$. Run a continuous-time walk with jump rate $n$ on each edge, so its jump chain is simple random walk. For a nonempty proper set $A$ let $K_A(u,v,t)$ be the probability from $u$ of being at $v$ at time $t$ without having visited $A$, with $u,v\notin A$. Set $U=V\setminus A$. This kernel on $U$ is $\exp(-nt L[U,U])$. Write
$$
\alpha_A=n\lambda_{\min}(L[U,U]),\qquad
r_i=\alpha_{\{i\}},\qquad r_{ij}=\alpha_{\{i,j\}} .
$$
Take a nonnegative first eigenvector $f_A$, extended by zero on $A$ and normalized to sum $n$. A nonnegative choice is possible by taking absolute values in the quadratic form. For $|A|\le3$ the constant test vector gives $\alpha_A\le n\Delta |A|/(n-|A|)=O(1)$. By interlacing the second eigenvalue of the minor is at least $\kappa$, so the first eigenvalue is simple eventually.

Write $M=L^\dagger$ for the inverse on the orthogonal complement of constants, extended by zero on constants. With subscripts denoting submatrices and $\mathbf1_A$ a column of ones indexed by $A$, we have
$$
\begin{aligned}
\alpha_A&=\mathbf1_A^{\mathsf T} M_{AA}^{-1}\mathbf1_A+O(1/n),\\
f_A(z)&=1-M_{zA} M_{AA}^{-1}\mathbf1_A+O(1/n),\\
K_A(u,v,t)&= e^{-\alpha_A t}\frac{f_A(u)f_A(v)}{\|f_A\|_2^2}
               +O(e^{-\kappa nt}),\qquad \|f_A\|_2^2=n+O(1).
\end{aligned}
\tag{3}
$$
Indeed $M_{AA}$ has eigenvalues in $[(1-|A|/n)/(2\Delta),1/\kappa]$, by projecting vectors supported on $A$ off constants. Write $(L-\alpha_A I/n)f_A=-b$. The vector $b$ is supported on $A$, nonnegative and of sum $\alpha_A$. The resolvent at $\alpha_A/n$ on the mean-zero space differs from $M$ there by $O(1/n)$ in norm. Projecting the equation gives $f_A=\mathbf1-Mb+O(1/n)$ in Euclidean norm. The prescribed zeros give $b_A=M_{AA}^{-1}\mathbf1_A+O(1/n)$, proving the first two formulas. The last follows by orthogonality and the spectral decomposition. In particular all these $\alpha_A$ are bounded above and away from zero, and the eigenvectors are bounded entrywise.

For $1\le |A|\le2$ and $z\notin A$, block inversion gives
$$
\alpha_{A\cup\{z\}}-\alpha_A=
\frac{(1-M_{zA}M_{AA}^{-1}\mathbf1_A)^2}
     {M_{zz}-M_{zA}M_{AA}^{-1}M_{Az}}+O(1/n).
\tag{4}
$$
The denominator is bounded above and away from zero by the minor bounds just used.

### Limits of marked neighborhoods

A rooted limit is obtained by taking a subsequence on which each fixed-radius ball about the root stabilizes up to a rooted isomorphism. Balls are induced subgraphs and carry the marks $B,C$ from the finite graphs. We keep these symbols for the two classes of vertices in the limit. The degree bound gives finitely many possibilities at each radius, so one can make consistent choices by diagonal selection. With finitely many additional distinguished vertices, first pass to a subsequence on which each mutual distance is fixed or tends to infinity. Take a marked rooted limit for each group of marks at bounded mutual distances. These limits are infinite connected graphs, since a finite limit would eventually be a whole connected component of bounded order.

Let $\mathcal T$ be any such limit. The Laplacian $L_{\mathcal T}$ is bounded on $\ell^2$, with
$$
\kappa I\le L_{\mathcal T}\le 2\Delta I .
\tag{5}
$$
To see the lower bound, transfer a finitely supported function and its neighbors to the finite graphs. The term removed on centering its squared norm is the square of its sum divided by $n$, which tends to zero. Now use density.

The two marks have useful local implications. For $i\in B$, every component of $\mathcal T-i$ is infinite. A finite component would transfer to a finite graph where deleting $i$ disconnects it from the rest. For $c\in C$, some component $F_c$ of $\mathcal T-c$ has at most
$$
m_0=\lceil 2\Delta/\kappa\rceil
$$
vertices and contains a member of $B$. Indeed in the finite graph choose a component $F_c$ of $H-c$ with $|F_c|\le n/2$. At most $\Delta$ edges leave it, and its centered indicator has squared norm at least $|F_c|/2$. Thus (1) bounds its size by $m_0$. Every component of $H-c$ contains a member of $B$, as one sees by following a rooted spanning tree from $c$ down into that component to a leaf. The property of having such a small component with a $B$ mark is witnessed within radius $m_0+1$ and persists in every limit.

For $M_0=I-L/(2\Delta)$ and $J$ the all-ones matrix of order $n$, the formula
$$
M=\frac1{2\Delta}\sum_{\ell\ge0}(M_0^\ell-J/n)
\tag{6}
$$
has operator-norm tail at most $\kappa^{-1}(1-\kappa/(2\Delta))^m$ from $\ell=m$ onwards. Thus $M_{ij}=o(1)$ at diverging distances. For marks within one group the entries converge to those of $\mathcal G=L_{\mathcal T}^{-1}$, by first taking a fixed number of powers and then bounding the tails using (5) and (6). Across groups the limiting blocks are zero.

For finite nonempty $A$ in $\mathcal T$, the function
$$
p_A(z)=\mathcal G_{zA}\mathcal G_{AA}^{-1}\mathbf1_A
\tag{7}
$$
is the probability of ever hitting $A$, including time zero. In fact $2\Delta\mathcal G$ counts expected visits for the lazy chain with transition matrix $I-L_{\mathcal T}/(2\Delta)$. Count visits to each mark after the first hit of $A$ and invert the corresponding block. The jump chain is again simple random walk. The function $p_A$ belongs to $\ell^2$ as a finite linear combination of columns of $\mathcal G$. It is one on each finite component outside $A$, by eventual exit. It is strictly below one on every infinite component outside $A$, since harmonicity would propagate equality throughout that component, contradicting square summability.

### Uniform estimates for separated marks

Put $s_n=\lfloor\sqrt{\log n}\rfloor$. Call a subset $A$ of $B$ separated if it is a singleton or a pair at distance greater than $s_n$. For all separated sets,
$$
\inf_{z\notin A} f_A(z)\ge c,\qquad
\alpha_{A\cup\{z\}}-\alpha_A\ge c\quad(z\notin A)
\tag{8}
$$
for a fixed $c>0$ and large $n$. Otherwise take a marked limit with $f_A(z)\to0$. In the group of $z$ there is at most one mark from $A$. If there is none, (3) gives limit one. With one mark, deleting it leaves only infinite components by the preceding observation for $B$ marks. Thus (3) and (7) give a strictly positive limit. The second assertion now follows from (4). For any $A$ of size one or two, when $\operatorname{dist}(z,A)>s_n$, (4) and (6) give
$$
\alpha_{A\cup\{z\}}-\alpha_A=r_z+o(1).
\tag{9}
$$
In particular $r_{ij}-r_i\ge c$ for **every** pair $i\ne j$ with $i\in B$ by applying (8) to the singleton $\{i\}$. We do not require a uniform eigenvector lower bound for a nearby pair, whose deletion can disconnect $H$.

## 3. An early-coverage bound

Define
$$
\sum_i e^{-r_i t_0}=1,\qquad w_i=e^{-r_i t_0}.
$$
The rate bounds give $t_0\asymp\log n$ and $n^{-C}\le w_i\le n^{-\gamma}$ for fixed $C,\gamma>0$. For each fixed $0<\delta<1$, write $t_-=(1-\delta)t_0$.

**Lemma.** Starting at any $u$, the probability of visiting all vertices outside any specified set $A$ of at most two vertices by $t_-$ is $n^{-\omega(1)}$.

*Proof.* We give the test-set argument from the sparse random graph note. Put $U_s=\exp(-nsL)$, $h=K\log n/n$ with $\kappa K>12$, and
$$
H_0(z,i)=n\int_0^h\sum_{v\in N(i)} U_s(z,v)\,ds .
$$
This is the expected number of jumps into $i$ from a walk started at $z$ over the indicated interval. Its row and column sums are at most $\Delta nh=O(\log n)$, by double stochasticity and the degree bound.

Choose a set $D$ disjoint from $A\cup\{u\}$ with
$$
\begin{gathered}
 |D|\le 2n/(\log n)^2,\qquad
 \sum_{i\in D}e^{-r_i t_-}\ge n^\eta,\qquad
 \sum_{i\in D}H_0(u,i)\le1/3,\\
 \sum_{i\in D\setminus\{z\}}\big(H_0(z,i)+H_0(i,z)\big)\le1/3
 \quad(z\in D)
\end{gathered}
\tag{10}
$$
for some fixed $\eta>0$. Indeed sample eligible vertices independently with probability $(\log n)^{-2}$. Their weight before sampling is at least $n^{\gamma\delta}-3$, by $w_i^{1-\delta}\ge n^{\gamma\delta}w_i$. The sampled weight concentrates at its mean because each summand is in $[0,1]$ and the mean diverges. The size bound holds with high probability. The expected cost from $u$ is $O(1/\log n)$, as is the expected last-line cost conditional on the inclusion of $z$. Remove every sampled label violating the last bound. By conditional Markov inequality the expected weight removed is $O(1/\log n)$ times the initial expected sampled weight. With probability tending to one this loses less than half that expectation, proving (10) for $0<\eta<\gamma\delta$.

Observe only the times and labels of first visits to $D$. A gap begins at $z=u$ initially, or at the just discovered label $z$. Let $E\subseteq D\setminus\{z\}$ be the unseen set. After an elapsed gap of length $s$, conditional on no new label, the location law is $K_E(z,\cdot,s)/\Pr_z(\tau_E>s)$, with $\tau_E$ the hitting time of $E$. The discovery rate of $i\in E$ is $n$ times the conditional probability of lying in $N(i)$. For $s\le h$ the denominator is at least $2/3$ by (10) and the expected number of jumps into $E$. Each observed label begins at most one gap. Thus the integrals of the rate of $i$ over the short portions of all gaps while $i$ is unseen total at most
$$
\tfrac32\left(H_0(u,i)+\sum_{z\in D\setminus\{i\}}H_0(z,i)\right)=O(1).
$$

For $s\ge h$ use the first eigenvector for this possibly larger $E$. The constant test gives $\alpha_E=O(n/(\log n)^2)$, and the gap gives
$$
\kappa(\|f_E\|_2^2-n)\le(\alpha_E/n)\|f_E\|_2^2 .
$$
Thus $\|f_E\|_2^2=n(1+O(1/(\log n)^2))$. Interlacing again bounds the spectral remainder of $K_E$ by $e^{-\kappa ns}$. Summing at $s=h$, the survival lower bound $2/3$ gives $f_E(z)\gtrsim1$ at all admissible gap starts. At $s\ge h$ division by the principal exponential gives entrywise remainder at most $e^{-(\kappa n-\alpha_E)h}\le n^{-10}$. After conditioning, the location law is $f_E(v)/n+O(n^{-6})$ at each $v$, since the principal denominator is $n f_E(z)/\|f_E\|_2^2\gtrsim1$.

For $i\in E$ the killed kernels, extended by zeros, give
$$
f_E(v)\le e^{\alpha_E h}\sum_y K_{\{i\}}(v,y,h) f_E(y)
\le (1+O(1/\log n)) f_{\{i\}}(v)+O(n^{-6}).
$$
The first inequality uses the eigenvector identity and entrywise domination. For the second use (3), $\alpha_E h=O(1/\log n)$, and $\langle f_{\{i\}},f_E\rangle/\|f_{\{i\}}\|_2^2\le 1+O(1/(\log n)^2)$ by Cauchy–Schwarz. The defect equation for a singleton gives $\sum_{v\in N(i)}f_{\{i\}}(v)=r_i$. Thus the long-gap rate is at most $r_i+O(1/\log n)$.

These observations can be generated with independent exponential thresholds of mean one for the labels of $D$. While a label is unseen, accumulate its conditional rate and announce its discovery when this reaches its threshold. Between discoveries the rates are deterministic given the observed history. The no-discovery probability is the exponential of minus the combined rate integral, and each label's density is this probability times its own rate. Memorylessness makes the residual thresholds independent exponentials again after a discovery. This proves the construction by induction.

Each integrated rate up to $t_-$ or discovery is at most $r_i t_-+C_0$ for a fixed $C_0$. Coverage requires all thresholds to be reached. Its probability is at most
$$
\prod_{i\in D}(1-e^{-r_i t_- - C_0})
\le\exp(-e^{-C_0}n^\eta)
$$
by (10), proving the lemma. $\square$

## 4. The finishing probabilities and a reversible matrix

Let $W_A(u,v,t)$ impose on $K_A(u,v,t)$ the additional requirement that every vertex outside $A$ has been visited by time $t$. For singleton or pair $A$,
$$
\int_0^\infty W_A(u,v,t)\,dt
\le n^{-1+o(1)}e^{-\alpha_A t_0}.
\tag{11}
$$
For separated $A$ there is also the matching lower bound $n^{-1-o(1)}e^{-\alpha_A t_0}$, uniformly for $u,v\notin A$, even if $u=v$.

Indeed the early-coverage lemma controls the integral before $(1-\delta)t_0$, and integrating (3) gives an upper bound $O(e^{-\alpha_A(1-\delta)t_0}/n)$ thereafter. For the lower bound use the interval from $(1+\delta)t_0$ to $(1+\delta)t_0+1$. For separated $A$, (3) and (8) bound the probability, conditional on avoiding $A$ and ending at $v$, of missing any specified $z\notin A\cup\{u,v\}$ by
$$
\frac{K_{A\cup\{z\}}(u,v,t)}{K_A(u,v,t)}
\le C_1 e^{-(\alpha_{A\cup\{z\}}-\alpha_A)t}.
$$
For $z$ farther than $s_n$ from $A$, these bounds sum to at most $n^{o(1)}\sum_z w_z^{1+\delta}\le n^{-\gamma\delta+o(1)}$ by (9). There are at most $n^{o(1)}$ remaining labels by bounded degree, and (8) bounds their sum by $o(1)$. Hence $W_A=(1-o(1))K_A$ on this interval. Integrate and then let the fixed $\delta$ decrease to zero to obtain the assertions.

For any connected simple graph $X$ use $Z_X=L_XP_X$. For $i\ne j$,
$$
Z_X(i,j)=d_X(i)\Pr_i(j\text{ is the last discovery and occurs before the first return to }i).
\tag{12}
$$
Condition on the first step, comparing a walk with $i$ already marked to a fresh walk from that neighbor. The extra event allowed by the mark is exactly the event on the right. After cancellation of the initial degree, each path contributing to (12) has weight equal to the product of reciprocal degrees at its internal visits, with multiplicity. It covers every vertex and neither endpoint appears in its interior. Reversal therefore gives $Z_X=Z_X^{\mathsf T}$, an identity also noted by Brendan McKay in the [discussion of Weiss's question](https://mathoverflow.net/questions/519774#comment1357447_519774).

Put $c_X(i)=-Z_X(i,i)=\sum_{z\sim_X i}P_X(z,i)$. A column $i$ of $P_X$ is zero exactly when $i$ is a cut vertex, since a walk discovering $i$ last must traverse $X-i$, and conversely a connected $X-i$ can be traversed from any start there before the final step.
Consequently $c_X(i)>0$ precisely on the non-cut set $B$ of $X$. Both rows and columns of $Z_X$ on $C$ vanish. Define on $B$
$$
 \Gamma_X=\operatorname{diag}(c_X(i):i\in B),\qquad
 R_X=I+\Gamma_X^{-1} Z_X[B,B].
$$
The matrix $R_X$ is stochastic with zero diagonal by (12) and the row sums of $Z_X$. It is reversible with weights $c_X(i)$ by symmetry.

Return to $H$, omitting its subscripts when unambiguous. Integrating the rate of the last jump, and in the second identity also conditioning on the first step in (12), gives for $i\ne j$
$$
\begin{aligned}
 P(i,j)&=n\sum_{v\in N(j)}\int_0^\infty W_{\{j\}}(i,v,t)\,dt,\\
 Z(i,j)&=n\sum_{u\in N(i)\setminus\{j\}}
             \sum_{v\in N(j)\setminus\{i\}}\int_0^\infty W_{\{i,j\}}(u,v,t)\,dt .
\end{aligned}
$$
The first step in the second line cancels the factor $d_H(i)$ and cannot already hit $j$ since $n\ge3$. By (11) we have
$$
\begin{aligned}
 P(i,j)&=n^{o(1)}w_j &&(j\in B,\ i\in V\setminus\{j\}),\\
 c(i)&=n^{o(1)}w_i &&(i\in B),\\
 Z(i,j)&\le n^{o(1)}e^{-r_{ij}t_0} &&(i\ne j).
\end{aligned}
\tag{13}
$$
The last estimate is two-sided for separated pairs, since both neighbor sets in the sum are then nonempty. Thus (8) for singletons and (9) imply for $i,j\in B$
$$
 q_n:=\max_{i,j\in B}R(i,j)\le n^{-\eta_1},\qquad
 R(i,j)=n^{o(1)}w_j\quad(\operatorname{dist}_H(i,j)>s_n)
\tag{14}
$$
for some $\eta_1>0$. A nearby pair may have $Z(i,j)=0$.

## 5. Inversion and the recovery rule

### The non-cut block

For a connected simple graph $X$ let $U_{ib}$ be the probability from $i$ of first entering $B$ at $b$, including time zero. Then $U[B,B]=I$. Write $P_*=P_X[B,B]$. The last discovery belongs to $B$, and no vertex in $B$ has been seen before the first entrance. Applying the strong Markov property to the order of discoveries in $B$ gives
$$
P_X[V,B]=U P_* .
$$
Write $A_X$ for adjacency. Harmonicity of $U$ on $C$ gives
$$
\begin{aligned}
 U[C,B]&=L_X[C,C]^{-1}A_X[C,B],\\
 (L_X U)[B,B]&=\widehat L_X=L_X[B,B]-K,\qquad K=A_X[B,C]U[C,B].
\end{aligned}
$$
The principal minor is positive definite by extending vectors by zero on $B$ and using the graph energy. When $C$ is empty, omit its blocks and take $K=0$. The matrix $\widehat L_X$ is symmetric, has row sums zero and has off-diagonal entries $-A_X(i,j)-K_{ij}\le0$. Its absolute column sums are at most $2\max_i d_X(i)$. Put $T_X=\Gamma_X^{-1}\widehat L_X$. Then
$$
 Z_X[B,B]=\widehat L_X P_*,\qquad R_X=I+T_X P_* .
$$

For $H$, (13) and a row sum of $P$ give $\sum_{i\in B} w_i\ge n^{-o(1)}$. Let $a_n$ be the least overlap of two rows of $R$, where overlap means the sum of the coordinatewise minima. Outside their two $s_n$-balls, (14) gives overlap at least $n^{-o(1)}$ times the total $w$-mass there on $B$. The excluded balls have $n^{o(1)}$ vertices and $\max w_i\le n^{-\gamma}$, so $a_n\ge n^{-o(1)}$. Multiplication by $R$ on zero-sum rows contracts the $\ell^1$ norm by a factor at most $1-a_n$. Indeed compare the images of the positive and negative parts as mixtures of rows of $R$. Also $P_* f=0$ implies $Rf=f$. A column fixed by $R$ is constant because the difference between its maximum and minimum contracts by the same factor. Thus $P_*$ is invertible since it fixes constants.

For any probability row $Q$ on $B$ and $x\in B$, take $b=e_x^{\mathsf T}-Q$, where $e_x$ is a coordinate column. The unique zero-sum solution of $v(I-R)=b$ satisfies
$$
\begin{aligned}
 -bP_*^{-1}&=vT_H,\\
 v&=\sum_{m=0}^{m_n} bR^m+\varepsilon,\qquad
 m_n=\left\lceil(\log n)^2/a_n\right\rceil=n^{o(1)},\\
 \|\varepsilon\|_1&\le 2a_n^{-1} e^{-(\log n)^2}.
\end{aligned}
\tag{15}
$$
This follows from $T_HP_*=R-I$ and the geometric series. The remainder is superpolynomially small even after multiplication by any $c(x)/c(j)$ for $x,j\in B$ by (13). All entries of $R^m$ are at most $q_n$ for $m\ge1$, since its rows are mixtures of rows of $R$.

Take $Q=p=|B|^{-1}\mathbf1^{\mathsf T}P_*$. By (13), $p_j\le n^{o(1)}c(j)$, so stationarity gives $(pR^m)_j\le n^{o(1)}c(j)$ uniformly in $m$. Reversing the terms from $e_x$ in (15) yields
$$
\frac{c(x)}{c(j)}|v_j-\mathbf1_{\{j=x\}}|
\le \sum_{m=1}^{m_n} R^m(j,x)+(m_n+1)n^{o(1)}c(x)+n^{-\omega(1)}
\le n^{-\xi}
\tag{16}
$$
for some fixed $\xi>0$ by (13)–(14). Write $S=P_*^{-1}-J/|B|$, with $J$ here of order $|B|$. Then $bP_*^{-1}$ is row $x$ of $S$. By (15)–(16) and the absolute column bound on $\widehat L_H$,
$$
 |c(x)S_{xj}+\widehat L_H(x,j)|\le 2\Delta n^{-\xi}\qquad(x,j\in B).
\tag{17}
$$

### Recovering the edges incident to cuts

The zero columns determine $C$, and $U=P[V,B]P_*^{-1}$ is now known. If $C$ is nonempty, use the argument of [the cut-vertex note](cuts.md). On $C$ define
$$
 F_{ic}=\min_{b\in B:\ U_{cb}>0}\frac{U_{ib}}{U_{cb}}
       =\Pr_i(\tau_{\{c\}}<\tau_B).
$$
For the equality, the case $i=c$ is immediate. Otherwise split at the first hit of $c$ or $B$. Each ratio is at least the probability on the right. A component of $X-c$ avoiding $i$ contains a vertex in $B$. Follow a path from $c$ into this component up to its first member $b$ of $B$. We have $U_{cb}>0$, and a walk from $i$ cannot hit this $b$ without first visiting $c$. Hence that ratio gives equality.

Let $D$ be the diagonal of $L_X[C,C]^{-1}$ as a diagonal matrix. The columns of this inverse normalized at their own roots and extended by zero on $B$ solve the corresponding hitting problems. Thus $F=L_X[C,C]^{-1}D^{-1}$ and
$$
 F^{-1}=D L_X[C,C],\qquad F^{-1}U[C,B]=D A_X[C,B].
\tag{18}
$$
The negative off-diagonal entries of the first matrix give edges within $C$, and positive entries of the second give edges from $C$ to $B$. This applies to **every** $X$ with $P_X=P$, since the needed invertibility holds for their common $P_*$. In particular $K$ is known and common to all such graphs.

### Calibrating the individual rows

Let $H^\circ$ consist of the known edges incident to $C$ on the full vertex set. For $x\in B$ adjacent to a cut vertex, form a set $J_x$ of candidates as follows. For every cut neighbor $c$ of $x$ and every neighbor $d$ of $c$, take all vertices of $B$ nearest to $d$ in $H^\circ-c$. Take their union and discard $x$. If $d\in B$ its only nearest vertex is itself.

**Lemma.** Every required distance to $B$ is finite. For $y\in J_x$, $K_{xy}\ge\Delta^{-(2m_0+2)}$. Also $J_x$ contains some $y$ with $A_H(x,y)=0$.

*Proof.* For any cut vertex $d$, every component of $H-d$ contains a vertex in $B$ within distance $2m_0+1$ of $d$. Indeed if the whole component is within distance $m_0$, use any member of $B$ there. Otherwise take a vertex $z$ at distance $m_0+1$ in that component. If $z\in C$, its small component $F_z$ from Section 2 avoids $d$ by distance. This component contains a vertex in $B$ within distance $m_0$ of $z$ and lies in the required component of $H-d$. If $z\in B$ use $z$ itself.

For a cut neighbor $d$ of $c$, apply this observation to a component of $H-d$ avoiding $c$, and follow a shortest path from $d$ as far as the first member of $B$. This path survives in $H^\circ-c$. Thus each selected $y$ is reached from $c$ via $d$ by a path of length at most $2m_0+2$ with all internal vertices in $C$. Hence $K_{xy}\ge U_{cy}\ge\Delta^{-(2m_0+2)}$. Finally, choose $d$ in a component of $H-c$ avoiding $x$. Every candidate obtained via this $d$ lies in that component and cannot be adjacent to $x$. $\square$

*Proof of Theorem 2.* For each $x\in B$ define
$$
 t_x=\begin{cases}
  \max_{j\in B\setminus\{x\}}S_{xj} &\text{if }x\text{ has no cut neighbor},\\
  \min_{j\in J_x}S_{xj}/K_{xj} &\text{otherwise}.
 \end{cases}
$$
In the first case the $x$ row of $K$ vanishes and some $B$ vertex is adjacent to $x$. In the second case the lemma provides a nonedge in the minimum and a positive uniform lower bound on every denominator. Thus by (17), $c(x)t_x=1+O(n^{-\xi})$ in either case. Since $0\le K_{xy}\le\Delta$, for all distinct $x,y\in B$ we have eventually
$$
 xy\in E(H)\quad\Longleftrightarrow\quad S_{xy}>(K_{xy}+\tfrac12)t_x.
\tag{19}
$$
Together with (18) this proves Theorem 2, including (2). $\square$

## 6. The potential of a competing row

Suppose $G$ is an arbitrary connected simple graph with $P_G=P$. By (18) the difference $L_G-L_H$ is zero outside the block on $B$, and on that block equals $\widehat L_G-\widehat L_H$. Fix $x\in B$, put $D_x=d_G(x)$, and take $Q=R_G(x,\cdot)$ in (15). Since $R_G-I=T_G P_*$, this gives
$$
 T_G(x,\cdot)=vT_H.
$$
Write $e_x^B$ for the restriction of the full coordinate column $e_x$ to $B$. Form a column on all vertices by setting
$$
 a^x=e_x+U\big(c_G(x)\Gamma_H^{-1}v^{\mathsf T}-e_x^B\big).
$$
By transposing the row identity we get $\widehat L_H c_G(x)\Gamma_H^{-1}v^{\mathsf T}=\widehat L_G e_x^B$. Using the formula for $L_H U$ then gives
$$
 L_H a^x=L_G e_x,\qquad
 a^x_j=c_G(x)v_j/c(j)\quad(j\in B),\qquad
 \langle c,a^x\rangle=0 ,
\tag{20}
$$
where $c=c_H$ vanishes on $C$ and the last equality uses the zero sum of $v$.

Normalize by the possibly large degree, setting $W_n=a^x/D_x$ and $\mu_n=\mathbf1_{N_G(x)}/D_x$. Then
$$
\begin{aligned}
 L_H W_n&=e_x-\mu_n,\qquad
 \|W_n-\bar W_n\mathbf1\|_2\le 2/\kappa,\\
 |\bar W_n|&\le n^{-\xi'},\qquad
 W_n(j)\le n^{-\xi'}\quad(j\in B\setminus\{x\})
\end{aligned}
\tag{21}
$$
for some fixed $\xi'>0$, where the bar denotes the arithmetic mean. Indeed (1) gives the centered norm bound, and (20) gives
$$
 |\bar W_n|\le
 \frac{\|c\|_2\|W_n-\bar W_n\mathbf1\|_2}{\sum_i c(i)}.
$$
By (13) the denominator is at least $n^{-o(1)}$ and $\|c\|_2\le n^{o(1)}\sqrt{\max_i w_i}$. For $j\in B\setminus\{x\}$, dropping all nonpositive contributions of $-Q$ in the finite sum of (15) and reversing the others yields
$$
 \frac{c(x)}{c(j)}v_j
 \le\sum_{m=1}^{m_n}R^m(j,x)+n^{-\omega(1)}
 \le m_nq_n+n^{-\omega(1)} .
$$
Since $c_G(x)/D_x$ is an average of $P(i,x)$ over neighbors in $G$, (13) gives $c_G(x)/(D_x c(x))=n^{o(1)}$ uniformly, proving (21).

## 7. No loss of mass at infinity

**Lemma.** For all sufficiently large orders, the degrees in every competitor $G$ are bounded by a constant, and each edge of $G$ has endpoints at bounded distance in $H$. The bounds may depend on (1).

*Proof.* The only roots to consider are $x\in B$, since every edge incident to $C$ is known. Along any sequence of competitors and roots, take a marked rooted limit $\mathcal T$ of $H$, retaining the name $x$ for its root. By (21), $W_n$ and $\mu_n$ are bounded pointwise. Extract a subsequence converging on every fixed ball to functions $W,\mu$. We have
$$
 L_{\mathcal T} W=e_x-\mu,\qquad
 W_j\le0\quad(j\in B\setminus\{x\}),\qquad
 \mu\ge0,\qquad\sum_j\mu_j\le1.
\tag{22}
$$
Also $W\in\ell^2$, by applying the centered norm bound to each fixed ball and using $\bar W_n\to0$.

The positive part $W^+$ is summable. To see this, choose for each $c\in C$ a component $F_c$ of $\mathcal T-c$ of size at most $m_0$ containing a $B$ vertex $y$, as in Section 2. If $x\notin F_c$, all edges out of $F_c$ go to $c$, so
$$
 L_{\mathcal T}[F_c,F_c] (W_{F_c}-W_c\mathbf1)=-\mu_{F_c}.
$$
By (5) the inverse of this minor has norm at most $1/\kappa$. Hence
$$
 W_c\le W_y+\kappa^{-1}\sum_{z\in F_c}\mu_z
       \le\kappa^{-1}\sum_{z\in F_c}\mu_z .
$$
Each $z$ lies in boundedly many of the sets $F_c$, since then $c$ is within distance $m_0$ of $z$. This also bounds the number of exceptions with $x\in F_c$. Together with (22) this proves summability.

Let $h_R$ be the probability from each vertex of ever hitting the ball of radius $R$ about $x$ in $\mathcal T$. It belongs to $\ell^2$ by (7). It equals one on the ball and is harmonic outside. Thus $0\le L_{\mathcal T}h_R\le\Delta$ pointwise and its support lies on the sphere of radius $R$. By (22) and self-adjointness,
$$
 0\le 1-\sum_z\mu_z
 \le 1-\sum_z\mu_z h_R(z)
 =\langle W,L_{\mathcal T}h_R\rangle
 \le\Delta\sum_{\operatorname{dist}(x,z)\ge R}W_z^+\longrightarrow0.
\tag{23}
$$
Therefore $\mu$ has mass one.

In particular some fixed coordinate has positive limiting mass. All positive entries of $\mu_n$ equal $1/D_x$, so $D_x$ is bounded along the subsequence. Take a further subsequence with constant degree $D_x$. The limit now has exactly $D_x$ positive entries of size $1/D_x$. These fix all the neighbors eventually within a single finite ball. A sequence of roots violating either claimed bound by amounts tending to infinity is therefore impossible. $\square$

## 8. The competing graph in a rooted limit

Along any sequence of competitors take a marked rooted limit $\mathcal T$ of $H$. By Section 7 the edges of $G$ have bounded length in $H$. We may thus stabilize the $G$-edges on each fixed ball by a further diagonal selection. This gives a graph $\mathcal D$ of bounded degree on the same vertex set as $\mathcal T$. The full $G$-neighborhood of each fixed vertex stabilizes, since it is visible in a larger fixed ball. Every component of $\mathcal D$ is infinite, as a finite component would transfer with all its incident edges to the finite graphs, contradicting their connectedness for large orders. Every edge incident to $C$ is the same in $\mathcal T$ and $\mathcal D$.

Consider the bounded operator on $\ell^2$
$$
 \mathcal A=L_{\mathcal D}L_{\mathcal T}^{-1}.
$$
It is injective. Indeed an $\ell^2$ vector in the kernel of $L_{\mathcal D}$ has zero energy and so is constant on each infinite component, hence zero. The row of $\mathcal A$ at $c\in C$ is the coordinate row at $c$. For each fixed $x\in B$ the entries of $a^x$ in (20) converge to the corresponding entries of row $x$ of $\mathcal A$. To see this, take $x$ in the finite graphs via the stabilizing balls. By (21) and bounded $D_x$ every subsequence has a further pointwise limit in $\ell^2$, as in Section 7. The equation in (20) forces this limit to be $L_{\mathcal T}^{-1}L_{\mathcal D}e_x$, which proves convergence and identifies the row.

### Column bounds

For $x,y\in B$ the exact finite identity
$$
 \frac{Z_G(x,y)}{c(y)}
 =-a^x_y+\sum_{z\in B}R(y,z)a^x_z
\tag{24}
$$
follows by multiplying (20) against column $y$ of $P$ and using symmetry of $Z_H$. The sum is $o(1)$ uniformly. Its centered part is bounded by $\sqrt{q_n}\|a^x-\bar a^x\mathbf1\|_2$ since $\|R(y,\cdot)\|_2\le\sqrt{q_n}$, and the mean is $o(1)$ by (21) and the degree bound. The left side therefore tends to $-\mathcal A_{xy}$ for fixed limit vertices.

The off-diagonal entries of $Z_G$ are nonnegative, and each column sums to zero. For any finite list of distinct $x\in B$ different from $y$, sum (24) over that list and compare to the negative diagonal term for $y$. Passing to the limit, then taking the supremum over finite lists, gives
$$
 \mathcal A_{xy}\le0\quad(x\ne y,\ x,y\in B),\qquad
 \sum_{x\in B\setminus\{y\}}|\mathcal A_{xy}|\le\mathcal A_{yy}
 \quad(y\in B).
\tag{25}
$$
In particular the sums of absolute values on these columns are at most $2\|\mathcal A\|$.

### Connectivity

**Lemma.** The graph $\mathcal D$ is connected.

*Proof.* Let $\Omega$ be any component of $\mathcal D$. For $x\in\Omega\cap B$, the row function $f_x(y)=\mathcal A_{xy}$ is harmonic on $\mathcal T$ outside $\Omega$, since $L_{\mathcal T} f_x=L_{\mathcal D}e_x$ with $f_x$ viewed as a column. For $y\notin\Omega$, let $p_y(z)$ be the probability that the lazy walk on $\mathcal T$ started at $y$ enters $\Omega$ for the first time at $z$. Every entrance is at a $B$ vertex since edges incident to $C$ are shared. Then
$$
 \mathcal A_{xy}=\sum_{z\in\Omega\cap B}p_y(z)\mathcal A_{xz}.
\tag{26}
$$
Indeed stop at the first entrance or at step $m$, whichever is earlier. The contribution on no entrance by $m$ is bounded in absolute value by the expectation of $|f_x|$ at step $m$ of the unrestricted walk. By (5) this is at most $(1-\kappa/(2\Delta))^m\|f_x\|_2$. The entrance sum converges since $f_x$ is bounded.

Now take $y\in B\setminus\Omega$ and sum (26) over $x\in\Omega\cap B$. The column bound in (25) justifies interchanging the sums, since $\sum_z p_y(z)\le1$. We obtain
$$
 0\ge\sum_{x\in\Omega\cap B}\mathcal A_{xy}
 =\sum_{z\in\Omega\cap B}p_y(z)
     \sum_{x\in\Omega\cap B}\mathcal A_{xz}\ge0.
$$
The last inequality holds because each inner sum contains its diagonal and (25) bounds all negative terms. Thus every term on the left vanishes.

For fixed $x\in\Omega\cap B$, restrict $f_x$ to $C\setminus\Omega$ and extend this restriction by zero elsewhere. Each vertex there has all its $\mathcal T$-neighbors outside $\Omega$, and $f_x$ already vanishes on $B\setminus\Omega$. The extension is therefore harmonic wherever it can be nonzero. Its energy is zero, so it vanishes by (5). Rows at cut vertices are coordinate rows. This proves that all entries between different components of $\mathcal D$ vanish, in both directions.

Consequently $\mathcal A$ commutes with the coordinate projection $\Pi_\Omega$ onto each component. For $y\notin\Omega$,
$$
 \mathcal A\Pi_\Omega L_{\mathcal T}e_y
 =\Pi_\Omega L_{\mathcal D}e_y=0 .
$$
Injectivity implies $\Pi_\Omega L_{\mathcal T}e_y=0$, so no edge of $\mathcal T$ joins $y$ to $\Omega$. Connectedness of $\mathcal T$ forces $\Omega$ to be the entire vertex set. $\square$

*Proof of Theorem 1.* Every $H$-edge has endpoints at bounded distance in $G$. Otherwise take a sequence of such edges of diverging $G$-distance, rooting at one endpoint and marking the other. In the resulting limit these endpoints are joined by a finite path in $\mathcal D$, which transfers to a path in the finite graphs, a contradiction.

Choose an integer $r$ bounding both the maximum degree in $G$ and these distances, and choose one simple $G$-path of length at most $r$ for each $H$-edge. A fixed edge of $G$ occurs on at most $\Delta\sum_{j=0}^r r^j$ chosen paths, since a starting point of such a path lies in the $G$-ball of radius $r$ about a fixed endpoint of the edge. Cauchy–Schwarz along the paths gives, for every real column $f$,
$$
 f^{\mathsf T}L_H f
 \le r\Delta\Big(\sum_{j=0}^r r^j\Big) f^{\mathsf T}L_G f .
$$
Thus $G$ also has a fixed positive Laplacian gap and bounded degree. Theorem 2 applies to both sequences with the same recovery rule, giving $G=H$ eventually. Any infinite family of exceptions for fixed $\Delta,\kappa$ would allow selection of a contradicting sequence, proving Theorem 1. $\square$

## 9. Applications and finite checks

### Expansion with cut vertices and separating pairs

Start with any bounded-degree expander sequence without cut vertices. Keep its edges and for every edge $ij$ add a new vertex $w_{ij}$ adjacent to both endpoints. In addition attach a leaf to each vertex of an arbitrary subset of the original vertices. The leaves can create linearly many cut vertices. Among the old edges $ij$ with both endpoints still non-cut, deleting $i,j$ isolates $w_{ij}$, so $Z(i,j)=0$ for large orders despite $i,j\in B$.

The new graphs still have a fixed positive gap. For any real function $f$ take its mean $a$ on the old vertices. For each new vertex $w$ choose an old neighbor $i$ and use
$$
 (f(w)-a)^2\le 2(f(w)-f(i))^2+2(f(i)-a)^2.
$$
The old degree bound and gap control the total squared deviations from $a$ by a constant times the new energy. Centering at the true mean can only decrease these deviations. Thus Theorems 1 and 2 apply to this irregular family.

### Two cycles joined by a random matching

A [comment on Weiss's question](https://mathoverflow.net/questions/519774/does-the-lov%C3%A1sz-winkler-random-walk-finishing-matrix-distinguish-graphs) suggests examining two disjoint cycles of length $m$ joined by a perfect matching. For a uniformly random bijection between the cycles, Theorem 1 shows that the resulting graph is determined with probability tending to one. This concerns random matchings and allows exceptional choices.

Here is the needed expansion bound. Fix $\delta=10^{-3}$. A set of $k\le m$ vertices with fewer than $\delta k$ edges leaving it has at most $\delta k$ crossing cycle edges. A choice of these edges and one membership bit per cycle determines the set. Thus there are at most $4(2em/(\delta k))^{\delta k}$ candidates for each $k\ge1$, using $\sum_{j\le t}\binom Nj\le(eN/t)^t$ for $0<t<N$, by weighting the binomial sum with $(t/N)^j$.

The two portions of a candidate must have sizes $a,b\le(1+\delta)k/2$, since at least $|a-b|$ matching edges leave the set. At least $(1-\delta)k/2$ pairs must be internal. Choose at most $\delta k$ exceptions from the first portion, in at most $(e/\delta)^{\delta k}$ ways. For each such choice leaving at least $(1-\delta)k/2$ vertices, the probability that all remaining vertices match into the second portion is at most $(b/m)^{(1-\delta)k/2}$ by sampling without replacement. Hence the probability of any bad set of size $k$ is at most
$$
 4\left[u(k/m)^{(1-3\delta)/2}\right]^k,\qquad
 u=(2e^2/\delta^2)^\delta\big((1+\delta)/2\big)^{(1-\delta)/2}<0.8.
$$
Summing gives $o(1)$ by geometric domination and convergence for each fixed $k$.

On the resulting expansion event, integrate the edge boundary over level sets of $g^2$ for any nonnegative $g$ supported on at most $m$ vertices. By Cauchy–Schwarz and degree three,
$$
 \delta\|g\|_2^2\le\sum_{ij\in E}|g_i^2-g_j^2|
 \le\big(6\|g\|_2^2\,g^{\mathsf T}L g\big)^{1/2}.
$$
Apply this to the positive and negative parts of a mean-zero function after subtracting a median. Their squared norms sum to at least the original squared norm and their energies sum to at most the original energy. Thus $\lambda_2(L)\ge\delta^2/6$, as required.

### Finite checks

Run the [exact checker](verify_bounded_recovery.py) with Python 3.10 or later.

~~~sh
python3 -ESB verify_bounded_recovery.py
~~~

The checker solves the Markov equations indexed by visited sets on all 770 connected labelled graphs of orders three through five, then examines eight selected examples. It checks the support and symmetry of $Z$, reversibility, the algebra of (15), (18), (20) and (24), and the candidate sets used in (19). The [output](bounded-recovery.txt) records the recovery decisions. For example the rule succeeds on two copies of $K_4$ sharing an edge and fails on $K_4$ with one subdivided edge.

For (20) and (24) the checker also substitutes synthetic competing rows which preserve the cut incidences. The corresponding $Q$ may have negative entries, so these tests check only the algebra. A separate test with grounded Laplacians checks the finite version of (26) and the connectivity conclusion under (25) in 14,754 comparisons. Each component must touch ground to ensure injectivity, and the compared graphs have the same edges at the ground and at the marked cut vertices.

The proofs use no computation. They give no finite-order guarantee for the displayed recovery rules and leave open the general classification of collisions outside the hypotheses of Theorem 1.
