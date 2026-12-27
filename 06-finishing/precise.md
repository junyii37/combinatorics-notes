# Reconstruction with unequal degrees and an application to edge-transitive graphs

**Research draft.** This note extends [the reconstruction argument](recovery.md) to well-connected graphs whose finishing probabilities can be very far from uniform. A more accurate estimate is needed when some vertices are much more likely to be last than others.

**Theorem 4.** Consider two sequences $G,H$ of connected simple graphs on the same $n$ labels. For each sequence $X$ assume a reference degree $d=d_X$ and fixed positive constants $a,b,\kappa$ with
$$
d/(\log n)^3\to\infty,\qquad ad\le d_i\le bd,\qquad
\lambda_2(L)\ge\kappa d .
\tag{1}
$$
Here $d_i$ are the degrees of $X$ and $L$ is its combinatorial Laplacian. The parameters for $G$ and $H$ may differ. If their finishing matrices agree, then $G=H$ for all sufficiently large $n$.

**Theorem 5.** Suppose $H$ is a sequence of connected noncomplete edge-transitive simple graphs satisfying (1). Then for all sufficiently large $n$, its finishing matrix determines $H$ among **all** connected simple graphs on the same labels. In particular for every fixed $\epsilon>0$ this applies to all sufficiently large such graphs with minimum degree at least $\epsilon n$, including $K_{s,t}$ with $s,t\ge\epsilon(s+t)$ and without requiring $s=t$.

Theorem 4 requires estimates on both graphs. Theorem 5 needs an additional argument showing that the competing graph itself satisfies (1). In both statements equality up to simultaneous permutation gives the corresponding unlabelled assertion.

## 1. A more accurate probability estimate

We prove the estimates from first principles. We use the same continuous-time walk as in [the basic estimates](mixing.md) with jump rate $n/d$ on every edge. Write $r_i=d_i/d$, $x_i(t)=e^{-r_i t}$,
$$
S(t)=\sum_i x_i(t),\qquad S(t_0)=1,\qquad F(t)=\prod_i(1-x_i(t)).
$$
For a set $A$ put $x_A=\prod_{i\in A}x_i$, $F_A=\prod_{i\notin A}(1-x_i)$ and $r_A=\sum_{i\in A}r_i$. Write $\zeta=(\log n)/d$. All errors below are uniform over the indicated vertices. Define
$$
w_i=r_i\int_0^\infty x_i F_{\{i\}}\,dt,\qquad
b_{ij}=r_i r_j \int_0^\infty x_i x_j F_{\{i,j\}}\,dt\quad(i\ne j).
\tag{2}
$$
Thus $w_i$ is the probability that $i$ is last among independent exponentials of rates $r_i$. In particular $\sum_i w_i=1$. Let $P$ be the finishing matrix of the walk and $Z=LP$.

**Lemma 1.** Under (1), for $i\ne j$,
$$
P_{ij}=\left(1+O(\zeta)\right)r_j\int_0^\infty x_j F_{\{i,j\}}\,dt,\qquad
Z_{ij}=\left(1+O(\zeta)\right)d\, b_{ij}.
\tag{3}
$$
In particular the off-diagonal column averages and averages over the neighbors of $i$ satisfy
$$
\frac1{n-1}\sum_{z\ne i}P_{zi}=(1+O(\zeta))w_i,\qquad
\frac1{d_i}\sum_{z\sim i}P_{zi}=(1+O(\zeta))w_i .
\tag{4}
$$

First note the elementary bounds
$$
w_i\asymp x_i(t_0),\qquad b_{ij}\asymp w_iw_j,\qquad
\frac{\log n}b\le t_0\le\frac{\log n}a .
\tag{5}
$$
Indeed for any fixed $|A|\le3$ we have $F_A\le \exp(-S+3)$ and $S(t_0-s)\ge e^{as}$ for $s\ge0$ in the domain. The integrals to the right of $t_0$ have exponential decay relative to the indicated scale, and $F$ is bounded away from zero on $[t_0,t_0+1]$ since $\max_i x_i(t_0)\le n^{-a/b}$. The same estimates hold for (2) with an extra fixed number of factors deleted from $F$ and, if the integrand includes $t$, a factor $\log n$ on the resulting scale.

The proof of Lemma 1 uses an expansion in the set of forbidden vertices. A pointwise relative error for each set alone could be amplified by the cancellations of inclusion-exclusion. We ensure that all errors above an arbitrarily high inverse power of $d$ are polynomials of bounded degree in membership indicators. Their alternating sums retain the factor $F_A$.

## 2. The killed kernel as a polynomial in membership indicators

Write $K_A(u,v,t)$ for the probability of being at $v$ at time $t$ without having hit $A$, starting at $u$. Let $m$ be the column vector of indicators of $A$. Fix positive constants $c,C,B,N$. Uniformly for $u,v\notin A$, $|A|\le B\log d$ and $c\log n\le t\le C\log n$, there is an expansion
$$
nK_A(u,v,t)=x_A(t)\left(1+p_{u,v,t}(m)+O(d^{-N})\right).
\tag{6}
$$
The multilinear polynomial $p_{u,v,t}$ has bounded degree independent of $n$, and every coefficient is $O(\zeta)$. The polynomial is the same for all the sets in this range with $u,v$ fixed.

To prove (6), put $D=\operatorname{diag}(r_i)$, $T=L/d$ and $B_0=T^\dagger$, the inverse on the orthogonal complement of constants and zero on constants. Then
$$
\|B_0\|_{2\to2}\le1/\kappa,\qquad
(B_0-D^{-1})_{ij}=O(1/d).
\tag{7}
$$
For the second estimate let $W$ be the adjacency matrix divided by $d$ and $\Pi=I-J/n$. The identity
$$
B_0=\Pi D^{-1}\Pi+\Pi D^{-1}W D^{-1}\Pi
+\Pi D^{-1}W B_0 W D^{-1}\Pi
$$
follows by applying $TB_0=B_0T=\Pi$ on both sides in succession, using $\Pi D^{-1}W\mathbf1=0$. The first term differs from $D^{-1}$ by $O(1/n)$ entrywise. The entries of $W$ are $O(1/d)$ and its row and column Euclidean norms are $O(1/\sqrt d)$. This proves (7).

Let $\alpha/n$ be the smallest eigenvalue of $T[V\setminus A,V\setminus A]$. Testing with the constant vector gives $0\le\alpha=O(|A|)$. By interlacing the next eigenvalue is at least $\kappa$. Extend a nonnegative first eigenvector $f$ by zeros on $A$ and normalize it to sum $n$. A nonnegative choice is possible by taking absolute values in the quadratic form. Then
$$
(T-\alpha I/n)f=-h,\qquad \operatorname{supp}(h)\subseteq A,
\qquad \sum_i h_i=\alpha.
$$
Here $h$ is nonnegative, by looking at rows in $A$. On the orthogonal complement of the constants use the resolvent
$$
B_\alpha=B_0+\sum_{\ell\ge1}(\alpha/n)^\ell B_0^{\ell+1},
\qquad E_\alpha=B_\alpha-D^{-1}.
$$
This gives the exact equations
$$
f=\mathbf1-B_\alpha h,\qquad
h_i=m_i r_i\left(1-(E_\alpha h)_i\right),\qquad
\|f\|_2^2=n+h^{\mathsf T} B_\alpha^2 h.
\tag{8}
$$
The second equation uses $f_i=0$ on $A$. Write $O_*(u)$ in this section for $O((\log d)^C u)$ with some fixed $C$. For $|\alpha|=O(\log d)$, (7) shows $\max_{ij}|(E_\alpha)_{ij}|=O(\log d/d)$. Since $\|h\|_1=\alpha=O(\log d)$ we have
$$
h_i=m_i r_i+O_*(1/d),\qquad \alpha=r_A+O_*(1/d).
\tag{9}
$$

Here are details that ensure the approximation by a bounded-degree polynomial is uniform. Fix a positive integer $M$ and truncate $B_\beta,E_\beta$ at powers through $(\beta/n)^M$, writing the results as $\widehat B_\beta,\widehat E_\beta$. Starting at $h^{(0)}_i=m_i r_i$, iterate $M$ times
$$
h^{(k+1)}_i=m_i r_i\left(1-(\widehat E_{\sum_j h^{(k)}_j}h^{(k)})_i\right).
\tag{10}
$$
Each iterate is polynomial in $m$ of bounded degree depending only on $M$. On vectors supported on $A$ with sup norm at most $2b$, the map in (10) has sup norm at most $2b$ and Lipschitz constant $O_*(1/d)$ for large $n$. Indeed its matrix correction has entries $O(\log d/d)$, their derivatives with respect to $\beta$ are $O(1/n)$ by the norm bound in (7), and summing coordinates costs at most $|A|$. Replacing the exact resolvent by the truncation costs at most $O((C_M\log d/n)^{M+1})$ in operator norm. From (8)–(10),
$$
\|h^{(M)}-h\|_\infty\le C'_M(\log d)^{C'_M}d^{-(M+1)} .
\tag{11}
$$
The constants here and below may depend on the fixed bounds in (1) and (6).

For $u,v\notin A$ the first spectral term of $nK_A(u,v,t)/x_A(t)$ equals
$$
\frac{(1-(E_\alpha h)_u)(1-(E_\alpha h)_v)}
{1+h^{\mathsf T}B_\alpha^2 h/n}\,
\exp(-(\alpha-r_A)t).
\tag{12}
$$
The remaining terms are bounded in absolute value by $n\exp(-\kappa n t+r_A t)$, smaller than every fixed inverse power of $n$ here. Replace $h,\alpha$ in (12) by $h^{(M)},\sum_i h^{(M)}_i$, replace the resolvents by their truncations, and expand the reciprocal and exponential through order $M$ about zero in their small arguments. These arguments are $O_*(\zeta)$ by (7)–(11), as the exponent includes one additional factor $t=O(\log n)$. Each replacement costs $O_*(\zeta^{M+1})$ in (12). Since $\zeta\le d^{-2/3}$ eventually, taking $M$ sufficiently large gives (6), with $1+p$ the polynomial just constructed. Its degree is bounded because the number of iterations and Taylor degrees are fixed. Replace powers $m_i^k$ for $k\ge1$ by $m_i$ and set $m_u=m_v=0$. For sets of fixed bounded size, $\alpha=O(1)$, the bounds in (9) are $O(1/d)$ without logarithmic factors, and $p=O(\zeta)$ by (12). Each coefficient is a finite difference of these values on sets of bounded size, with at most $2^{\deg p}$ terms. Thus each coefficient is $O(\zeta)$, proving (6).

## 3. Summing the expansion and integrating

Fix $|A|=1$ or $2$ and $u,v\notin A$. For $U\subseteq V\setminus(A\cup\{u,v\})$ let $W_{A,U}(u,v,t)$ be the probability defining $K_A(u,v,t)$ with the additional requirement that every vertex of $U$ has been visited. Write $S_U=\sum_{i\in U}x_i$ and $F^U=\prod_{i\in U}(1-x_i)$. For any fixed $D_0>0$, uniformly for $t\asymp\log n$ with $S_U(t)\le D_0\log d$, we claim that for some fixed exponent $C_0$
$$
n W_{A,U}(u,v,t)=x_A F^U\left(1+O\left(\zeta (1+S_U)^{C_0}\right)\right).
\tag{13}
$$

Apply the two Bonferroni bounds for no unvisited vertices of $U$, truncating inclusion-exclusion at consecutive orders near $L_0\log d$. In these sums the terms for $D'\subseteq U$ are $(-1)^{|D'|}nK_{A\cup D'}(u,v,t)$. Use (6) with $B>L_0+2$. After division by $x_A$, the sum of the absolute contributions from the remainders is $O(d^{-N}\prod_{i\in U}(1+x_i))=O(d^{-N+D_0})$. For large enough fixed $N$ this is negligible relative to $F^U/d^3$, since $\max_i x_i=o(1)$ and $F^U\ge e^{-2S_U}\ge d^{-2D_0}$.

The polynomial parts may be summed over **all** $D'\subseteq U$. Indeed their absolute tail beyond either truncation is bounded by
$$
C_1\sum_{k\ge L_0\log d-2} (1+k)^{C_1}(D_0\log d)^k/k!,
$$
using the bounded degree and coefficient bound of (6). For large enough $L_0$ this is $o(d^{-2D_0-3})$ by $k!\ge(k/e)^k$. The polynomial degree depends only on the fixed truncation parameter $M$ in Section 2. Even an arbitrarily large fixed polynomial factor does not change this tail exponent.

For explicit choices covering the time tails below as well, first take $D_0/2>3+(8b/a+1)/3$. Next choose $N>3D_0+3$ and $L_0>2eD_0$ with $L_0\log(L_0/(eD_0))>2D_0+3$. Fix $B>L_0+2$ before selecting the fixed $M$ in (6). The first term in the tail is then at most $d^{-L_0\log(L_0/(eD_0))+o(1)}$ and subsequent ratios are bounded away from one.

On setting the indicators in $A$ equal to one, the coefficients of $p$ remain $O(\zeta)$ because $|A|\le2$. For a monomial supported on $J'\subseteq U$, the full signed sum of $(-1)^{|D'|}x_{D'}$ over $D'\supseteq J'$ equals
$$
F^U\,\prod_{i\in J'}\frac{-x_i}{1-x_i}.
$$
Summing over monomials of bounded degree costs at most a fixed power of $1+S_U(t)$, since $x_i=o(1)$. The constant one in (6) gives $F^U$, so the coefficient bounds give (13), also when $u=v$. The proof retains the stronger fact that each polynomial correction can be summed by this same rule up to errors $O(F^U/d^3)$, after division by $x_A$.

Take $U=V\setminus(A\cup\{u,v\})$ to recover $W_A$ of [the basic estimates](mixing.md). We now justify integration and the restriction to $S(t)\le D_0\log d$. At times $t<t_-$ with $S(t_-)=(\log n)^4$ the probability of covering $V\setminus A$ is smaller than every inverse power of $n$ by [Section 4 of the basic estimates](mixing.md). That proof needs only (1), since $d/(\log n)^2$ grows faster than $\log n$. At times $t>C\log n$, the first spectral term for fixed $A$ and (9) give $K_A(u,v,t)\le C_2 e^{-at/2}/n+e^{-\kappa n t}$. The two extreme tails can therefore be made smaller than any prescribed inverse power of $n$ by choosing $C$ large enough.

In the intermediate range $(\log n)^4\ge S(t)> D_0\log d$, apply (13) to a subset $U'$ of $U$ with
$$
\tfrac12 D_0\log d\le S_{U'}(t)\le D_0\log d .
$$
Such a subset exists since omitting at most four vertices loses at most four in the sum, and all summands are at most one. Coverage of $U$ implies coverage of $U'$. Thus $nW_A(u,v,t)\le C_3 x_A(t)d^{-D_0/2}$, since $\zeta(1+\log d)^{C_0}=o(1)$. In this range
$$
x_A(t)\le x_A(t_0) S(t)^{2b/a}\le x_A(t_0) (\log n)^{8b/a}.
$$
As $\log n\le d^{1/3}$ eventually, a sufficiently large fixed $D_0$ makes the integrated contribution $o(x_A(t_0)/d^3)$ to the integral of $nW_A$. The same bounds apply to the corresponding product integrals with at most four factors omitted, using $F_{A\cup\{u,v\}}\le e^{-S+4}$ and $x_A\le e^{-at}$.

In the central range integrate (13). The error term $(1+S_U)^{C_0}$ is harmless under the integral, as the bound $F^U\le e^{-S+4}$ absorbs every fixed power of $S$ in the estimates of (5). For the final jump into $j$ sum the integrated $W_{\{j\}}(i,v,t)$ over $v\sim j$ with factor $n/d$. For $Z_{ij}$ sum the integrated $W_{\{i,j\}}(u,v,t)$ over $u\sim i$, $v\sim j$, $u,v\notin\{i,j\}$ with the same factor. These identities follow by conditioning on the last jump, and for $Z_{ij}$ first conditioning on the first step from $i$ and forbidding the return to $i$ as in [Section 5 of the basic estimates](mixing.md).

For $P_{ij}$ omitting the extra factor indexed by $v$ changes the average product $F_{\{i,j\}}$ by a relative $O(S/d)$ in the central range. Indeed $1/(1-x_v)\le1+2x_v$ and $\sum_{v\sim j}x_v\le S$. There is no change when $v=i$. For $Z_{ij}$ averaging over both endpoints gives the same bound, with at most one neighbor excluded from each list. Again (5) absorbs the extra factor $S$ after integration. Thus (13) gives (3). For (4) use the exact identity
$$
r_j\int_0^\infty x_j F_{\{i,j\}}\,dt=w_j+b_{ij}/r_i.
$$
Averaging over $i$ in a set of order at least $ad$ with $j$ excluded makes the last term $O(w_j/d)$ by (5) and $\sum_i w_i=1$. $\square$

**Consequence for the degree threshold.** Lemma 1 implies [Theorem 1 and its corollary in the basic estimates](mixing.md) with the growth assumption relaxed to $d/(\log n)^3\to\infty$. Indeed on fixed windows about $t_0$ the products $F_A=(1+o(1))e^{-S}$ for fixed $|A|$ since $\max_i x_i=o(1)$ and $S$ is bounded. The tail bounds of (5) then identify the integrals to relative error $o(1)$. Consequently all three growth conditions $d/(\log n)^{12}\to\infty$, $np/(\log n)^{12}\to\infty$ and $d/(\log n)^{28}\to\infty$ in [the reconstruction note](recovery.md) can be weakened to the corresponding conditions with exponent $3$. In the random case this still gives $\sqrt{\log n/(np)}=o(1/\log n)$ for degree concentration.


## 4. Recovering relative rates from last-place probabilities

The independent exponential model in (2) is insensitive to common scaling of its rates. Its relative rates are stable under small relative changes in the $w_i$.

**Lemma 2.** Let $r_i,\widetilde r_i$ be two lists of rates in a common fixed compact subinterval of $(0,\infty)$. If $\max_i|\log(\widetilde w_i/w_i)|\le\eta$ for $\eta=o(1)$, then
$$
\max_{i,j}\left|\log\frac{\widetilde r_i/r_i}{\widetilde r_j/r_j}\right|
=O(\eta/\log n),\qquad
\max_{i\ne j}\left|\log\frac{\widetilde b_{ij}/\widetilde r_i}{b_{ij}/r_i}\right|
=O(\eta).
\tag{14}
$$

*Proof.* Write $h_i=\log(\widetilde r_i/r_i)$, and vary the rates as $r_i(s)=r_i e^{s h_i}$, $0\le s\le1$. Quantities below are evaluated at $s$. Differentiating (2) gives
$$
\frac{dw_i}{ds}=\sum_{j\ne i}(h_j-h_i) Q_{ij},
\qquad Q_{ij}=r_i r_j\int_0^\infty t x_i x_j F_{\{i,j\}}\,dt
\asymp (\log n) w_i w_j .
\tag{15}
$$
For $j\ne i$ the formula follows from differentiating the $j$-factor, and the own-rate derivative follows by scale invariance. All differentiations are justified for each $n$ by exponential decay, and the bounds are uniform by (5). Choose $i,k$ with $h_i$ largest and $h_k$ smallest. Then
$$
\frac d{ds}\log\frac{w_k}{w_i}
\ge c_0(\log n)\sum_j w_j\big((h_j-h_k)+(h_i-h_j)\big)
=c_0(\log n)(h_i-h_k).
$$
Integration gives the first conclusion of (14).

Subtract a common constant from the $h_i$ so that $\max_i|h_i|=O(\eta/\log n)$. This changes all endpoint rates by one common factor and preserves $b_{ij}/r_i$ as well as $w_i$. On differentiating $b_{ij}/r_i=r_j\int x_i x_j F_{\{i,j\}}\,dt$, the prefactor and the two exponentials contribute in absolute value at most
$$
O\left((\log n)\max_\ell |h_\ell|\,w_iw_j\right).
$$
The absolute contribution from each remaining label $\ell$ is $O((\log n)|h_\ell|\, w_i w_j w_\ell)$, by the same integral estimate as in (5) with three specified labels. Summing over $\ell$ and dividing by $b_{ij}/r_i\asymp w_iw_j$ gives a logarithmic derivative $O(\eta)$. This proves the second conclusion. $\square$

## 5. Comparing two graphs

*Proof of Theorem 4.* Use $d_G,d_H$ for the two reference degrees and put $d_{\min}=\min(d_G,d_H)$. For graph $X$ write $d_X(i)$ for its actual degrees, and use the matrices
$$
Z_X=L_XP,\quad c_X(i)=\sum_{z\sim_X i}P_{zi},\quad
T_X=\operatorname{diag}(c_X(i))^{-1}L_X,\quad R_X=I+T_XP .
$$
In particular $R_X$ has zero diagonal. Its row sums are one. Write $p_i$ for the common off-diagonal average of column $i$ of $P$. Write $\eta=(\log n)/d_{\min}$ for a common relative error scale by Lemma 1. Then
$$
p_i=(1+O(\eta))w_i^X,\quad
c_X(i)=(1+O(\eta))d_X(i)p_i,\quad
R_X(i,j)=(1+O(\eta))\frac{b_{ij}^X}{r_i^X p_i}
\quad(i\ne j).
\tag{16}
$$
In particular $R_X(i,j)\asymp p_j$ off the diagonal by (5). Lemma 2 gives
$$
|R_G(i,j)-R_H(i,j)|\le C_4\eta p_j
\tag{17}
$$
for every pair. We have $\sum_i p_i=n/(n-1)$ and $\max_i p_i=O(n^{-\gamma})$ for some fixed $\gamma>0$ from (5).

To use (17), first observe that $P$ is invertible. Indeed $Pf=0$ implies $R_H f=f$, so $f$ is constant by the strict positivity off the diagonal of $R_H$, then zero as $P$ is stochastic. Moreover multiplication of a zero-sum row by $R_H$ contracts its $\ell^1$ norm by a fixed factor smaller than one. Two rows have overlap, the sum of their pointwise minima, at least $c_1\sum_{j\notin\{i,k\}}p_j\ge c_2>0$ by (16). Thus their $\ell^1$ distance is at most $2(1-c_2)$. Writing a zero-sum row as a multiple of the difference of two probability distributions and taking mixtures of these row comparisons proves the contraction.

For any row $b$ of $R_H-R_G$, solve $z(I-R_H)=b$ with $z$ of sum zero. The geometric series gives $\|z\|_1\le \|b\|_1/c_2=O(\eta)$, and $z=b+zR_H$ yields $|z_j|\le C_5\eta p_j$. Since $T_XP=R_X-I$, the corresponding row of $T_G-T_H$ is $zT_H$. Its $j$-th entry has absolute value at most
$$
C_5\eta\left(p_j\frac{d_H(j)}{c_H(j)}
+\sum_{i\sim_H j}\frac{p_i}{c_H(i)}\right)=O(\eta)
\tag{18}
$$
by (1) and (16).

Take $X$ to be the graph of smaller reference degree. At each row $i$, every nonzero off-diagonal entry of $T_X$ has magnitude
$$
1/c_X(i)\ge c_3 n^\gamma/d_{\min}.
$$
This is asymptotically larger than $\eta$. Each such edge is therefore present in the other graph by (18). In every row there is at least one edge, so comparing the entries there shows that the other graph also has all its nonzero off-diagonal magnitudes much larger than $\eta$. Thus it cannot have any further edge by (18). This proves Theorem 4. $\square$

## 6. A containment lemma for edge-transitive graphs

**Lemma 3.** If $H$ is a 3-connected noncomplete edge-transitive simple graph and $P_G=P_H$ for a connected simple graph $G$, then $H\subseteq G$.

*Proof.* Form a directed graph on the vertices of $H$. Write $x\to y$ if $x\ne y$ and $P_{xy}$ is minimal in column $y$ off the diagonal. Every such arc lies on an $H$-edge. Indeed a minimizing nonneighbor would have $(L_H P_H)_{xy}\le0$, contradicting strict positivity from connectivity after deletion of $x,y$.

This directed graph is strongly connected. It is invariant under every automorphism, and edge transitivity shows that every undirected edge supports at least one arc. If $H$ is vertex-transitive, all outdegrees are equal, all indegrees are equal, and hence indegree equals outdegree at each vertex. In a balanced directed graph with connected underlying graph the vertices reachable from any vertex have no leaving arc, hence no entering arc by balance, proving the assertion. If $H$ is not vertex-transitive, the endpoints of an edge occupy distinct orbits since all edges are equivalent. An automorphism taking an incident edge at $y$ to any other must fix $y$, so all neighbors of $y$ attain the minimum. Both directions of every edge occur, and $H$ is bipartite with the two orbits as parts.

If an arc $x\to y$ is missing as an undirected edge of $G$, then
$$
0\le (L_G P)_{xy}=d_G(x) P_{xy}-\sum_{z\in N_G(x)}P_{zy}\le0 .
$$
The first inequality is the path identity for $L_G P$, and the second holds by minimality since $y\notin N_G(x)$. Thus
$$
N_G(x)\subseteq N^-(y)
\tag{19}
$$
where $N^-,N^+$ are neighborhoods in the directed graph. Furthermore $G-\{x,y\}$ is disconnected by the path identity, since $P$ is positive off the diagonal.

If $H$ is bipartite, (19) shows that every $G$-neighbor of $x$ lies on the same side as $x$. Thus **all** $H$-edges at $x$ are missing. Every incoming arc $z\to x$ is then missing, and the same reasoning applies to $z$. Strong connectivity propagates the property to the whole graph. This would leave no $G$-edge across the bipartition, a contradiction.

We may now assume $H$ is vertex-transitive, hence regular. If both directions of every edge occur, the [containment proof for arc-transitive graphs](recovery.md) applies unchanged. It uses arc transitivity only to establish regularity, constancy of common-neighbor counts on edges and the column minimum property for both directions. These hold here by vertex and edge transitivity and the definition of our directed graph.

Otherwise every edge has a single direction by edge transitivity. The oriented graph has constant indegree and outdegree $k$ and is transitive on its directed edges. Thus
$$
|N^+(x)\cap N^+(y)|=\alpha
$$
is constant on adjacent pairs. For any $x$, the directed graph induced by the $k$ outneighbors of $x$ has outdegree $\alpha$ at every vertex and also indegree $\alpha$ by transitivity of the stabilizer of $x$ on these outneighbors. In particular $2\alpha\le k-1$.

Suppose $x\to y$ is missing. By (19) the surviving outgoing edges from $x$ can go only to $N^+(x)\cap N^-(y)$, which has size $\alpha$ by the induced indegree calculation. Thus at least $k-\alpha>\alpha$ outgoing edges from $x$ are missing. For every $z\in N_G(x)$, (19) on all the missing outgoing edges implies that their endpoints lie in $N^+(x)\cap N^+(z)$. Hence $z$ cannot be adjacent to $x$ in $H$. Again all $H$-edges at $x$ are missing, which propagates backwards along arcs to the whole graph. For each $G$-edge $xz$, (19) now gives $N^+(x)\subseteq N^+(z)$, hence equality. By connectivity of $G$ all outneighborhoods are identical, impossible in a loopless graph with $k>0$. This proves Lemma 3. $\square$

## 7. Bounding the degrees of a competing graph

*Proof of Theorem 5.* The eigenvalue bound implies 3-connectivity of $H$ for large $n$. A nonzero mean-zero vector constant on each component after deleting one or two vertices and zero on the deleted vertices would have Rayleigh quotient at most two. Hence $G$ sharing $P$ contains $H$ by Lemma 3. This gives $\lambda_2(L_G)\ge\kappa d$ and minimum degree at least $ad$. We will show that all degrees of $G$ are $O(d)$.

Let $p_i$ again denote the off-diagonal average of column $i$. Every vertex orbit of $H$ has order $\Omega(n)$. There is one orbit in the vertex-transitive case. Otherwise there are two, the two sides of a bipartite graph, each with its own degree. Counting edges from the two sides and using the degree ratio gives the bound. Consequently $p_i=O(1/n)$ by invariance and $\sum_i p_i=n/(n-1)$. Write $\mathcal O_x$ for the orbit of $x$. For all distinct $x,y$ we have
$$
P_{xy}=(1+o(1))p_y .
\tag{20}
$$
Indeed in (3) the extra removed factor indexed by $x$ changes the integral for $w_y$ by $O(w_xw_y)$, and $w_x=(1+o(1))p_x$ by (4). Thus for both graphs $X$ we have $c_X(i)=(1+o(1))d_X(i)p_i$, including for $G$ without any upper bound on its degrees. As a further consequence of (16) for $H$ alone, for two rows indexed by vertices in the same orbit the off-diagonal approximations to $R_H$ agree. More precisely, for $x,z$ in the same orbit,
$$
|R_H(x,j)-R_H(z,j)|=o(p_j)\quad(j\notin\{x,z\}).
\tag{21}
$$
This follows since the rates $r_x,r_z$ are equal and the integrals in (2) are invariant under their exchange.

Write $D_x=d_G(x)$ and let $Q_x$ be row $x$ of $R_G$. It is a probability distribution with $Q_x(x)=0$. For $b=e_x^{\mathsf T}-Q_x$ solve $v(I-R_H)=b$ on zero-sum rows by the contraction in Section 5. Then
$$
T_G(x,\cdot)=vT_H,\qquad v=b+e,\qquad e=vR_H,
\qquad |e_j|\le C_7 p_j.
\tag{22}
$$
Indeed $\|v\|_1=O(1)$, and the first identity follows by right multiplication by $P$. As in (18), $|(eT_H)_y|=O(1)$ for each $y$.

If some $D_x/d$ were unbounded, pass to a subsequence with $D_x/d\to\infty$. In particular $d=o(n)$. For any $y\in N_H(x)$, expansion of (22) gives
$$
\frac1{c_G(x)}
=\frac1{c_H(x)}+Q_x(y)\frac{d_H(y)}{c_H(y)}
-\sum_{z\in N_H(y)}\frac{Q_x(z)}{c_H(z)}
-(eT_H)_y .
\tag{23}
$$
All vertices in $N_H(y)$ lie in $\mathcal O_x$ by the orbit description. In particular $c_H(z)=c_H(x)$ there. Multiplying by $c_H(x)$, we have $c_H(x)/c_G(x)=o(1)$ and $c_H(x)=O(d/n)=o(1)$. Dropping the nonnegative term proves
$$
Q_x(N_H(y))=1-o(1),\qquad Q_x(\mathcal O_x)=1-o(1).
\tag{24}
$$

For rows with $D_x/d\to\infty$, (21) and (24) imply
$$
|(bR_H)_j|\le (o(1)+C_8\mathbf1_{\{j=x\}}+C_8 Q_x(j))p_j.
$$
The two exceptional terms account for the diagonal zeros of $R_H$. In particular $\|bR_H\|_1=o(1)$ since $\max_j p_j=O(1/n)$. From $e(I-R_H)=bR_H$ and the contraction, $\|e\|_1=o(1)$. Thus $e=bR_H+eR_H$ satisfies the same displayed bound as $bR_H$. By (18) applied to the resulting coordinate estimates, for $y\ne x$,
$$
|(eT_H)_y|\le o(1)+O(Q_x(y)).
\tag{25}
$$
Indeed the term at $j=y$ in this product contributes $o(1)+O(Q_x(y))$, and the sum over $j\in N_H(y)$ is $o(1)+O(1/d)$ because the exceptional weights sum to at most two.

It follows that along any sequence with $d=o(n)$, on **every** extra edge $xy\in E(G)\setminus E(H)$,
$$
Q_x(y)\ge (1-o(1))\frac{p_y}{D_x p_x}.
\tag{26}
$$
To check uniformity one may take a subsequence where $D_x/d$ is bounded or tends to infinity. Equation (23) holds for the extra edge with $1/c_H(x)$ omitted. In the bounded case the original $O(1)$ error is negligible compared with $1/c_G(x)$ since $c_G(x)=O(d/n)=o(1)$. In the other case use (25). The $o(1)$ term is negligible since $c_G(x)=O(1)$, and the $O(Q_x(y))$ term is absorbed into $(1+o(1))Q_x(y)/p_y$ because $p_y=o(1)$. The term involving the sum in (23) is nonpositive, proving (26).

Now $Z_G=L_GP$ is symmetric by [reversal of the path contributing to each off-diagonal entry](cuts.md). Explicitly, after cancellation of the initial degree the weight is the product of reciprocal degrees of all internal vertices of a path that visits every vertex, with both endpoints absent from its interior. Thus
$$
c_G(x) Q_x(y)=c_G(y) Q_y(x).
$$
Applying (26) in the reverse direction yields
$$
Q_x(y)\ge (1-o(1))/D_x
\quad\text{on every extra edge}.
\tag{27}
$$
For the chosen row with $D_x/d\to\infty$, there are $D_x-O(d)$ extra edges, so (27) reserves all but $o(1)$ of the mass in portions of size $(1-o(1))/D_x$ at distinct labels. No set of size $O(d)$ can then have mass bounded away from zero. This contradicts (24). Thus $G$ has maximum degree $O(d)$ and Theorem 4 gives equality of the graphs.

Finally if the minimum degree of $H$ is at least $\epsilon n$, the diameter is at most $3/\epsilon$ by disjoint closed neighborhoods along a shortest path. For each ordered pair choose a uniform shortest path. Edge transitivity makes expected loads equal, each at most $n^2\operatorname{diam}(H)/|E(H)|=O(1)$. Summing Cauchy–Schwarz along the paths gives
$$
2n\|f\|_2^2=\sum_{u,v}(f_u-f_v)^2
\le C_9 f^{\mathsf T}L_H f
$$
for mean-zero $f$. Hence (1) holds with reference degree $n$, proving the last assertion. $\square$
