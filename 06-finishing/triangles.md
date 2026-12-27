# Recovering regular graphs with few triangles per edge

**Research draft.** The column minima argument for [edge-transitive graphs](precise.md) relies on symmetry. Here we remove that hypothesis for regular graphs with a spectral gap and few triangles per edge. Distinct vertices may have identical neighborhoods or neighborhoods that differ by very few labels. There is no restriction on common neighbors of nonadjacent vertices.

**Theorem 6.** Let $H$ range over a sequence of $d$-regular simple graphs on $n$ vertices with $n\to\infty$ and a fixed $\kappa>0$ satisfying
$$
d/(\log n)^3\longrightarrow\infty,\qquad \lambda_2(L_H)\ge\kappa d .
$$
Assume that the maximum number $\lambda$ of triangles containing any one edge satisfies
$$
\lambda=o\left(\frac{d}{(\log n)^2}\right).
$$
Then for all sufficiently large $n$, the finishing matrix of $H$ determines $H$ among **all** connected simple graphs on the same labels. For example the theorem applies to a dense regular bipartite graph satisfying the spectral hypothesis whether or not it has any nontrivial automorphisms.

The proof uses the basic inverse from [the reconstruction note](recovery.md) and the polynomial expansion of [the unequal-degree note](precise.md). Write $\zeta=(\log n)/d$. In particular $d\zeta^2=o(1)$ here.

## 1. A local comparison for regular graphs

This section does not require the triangle bound. Write $A=A_H$, $W=A/d$, $Z_H=L_HP$, $c_x=-Z_H(x,x)$ and $R_H=I+\operatorname{diag}(c_x)^{-1}Z_H$. Put
$$
\rho(x,z)=\frac{|N_H(x)\setminus N_H(z)|}{d},
\qquad R_0=(J-I)/(n-1),\qquad E=R_H-R_0 .
$$
For arbitrary distinct $x,z$ and $y\notin\{x,z\}$ we will prove
$$
\begin{aligned}
P_{xy}&=(1+O(\zeta))/n,\qquad
c_x=(1+O(\zeta))d/n,\qquad \max_{ij}|E_{ij}|=O(\zeta/n),\\
|c_x/c_z-1|&=O\big(\zeta\rho(x,z)+\zeta^2\big),\\
|E_{xy}-E_{zy}|&=O\left(
\frac{\zeta(\rho(x,z)+|A_{xy}-A_{zy}|)+\zeta^2}{n}\right).
\end{aligned}
\tag{1}
$$
The first line follows immediately from (3) of [the unequal-degree note](precise.md), since for unit rates the two integrals there are $1/(n-1)$ and $1/(n(n-1))$. The remaining statements compare rows more accurately when $\rho$ is small.

Let $B_0=(I-W)^\dagger$ act as zero on constants and put $U=B_0-I$, $\Pi=I-J/n$. Then
$$
U=WB_0-J/n=W-2J/n+WB_0W,\qquad
WU=WB_0W-J/n .
\tag{2}
$$
The matrix $B_0$ commutes with $W$ and has operator norm at most $1/\kappa$. Thus $U$ has entries $O(1/d)$ and row Euclidean norms $O(1/\sqrt d)$, and $B_0^2=I+O(1/d)$ entrywise by $B_0^2=I+2U+U^2$.

We claim there are numbers $a_0,\ldots,a_4=O(\log n)$ independent of $x,y$ such that for $x\ne y$,
$$
\begin{aligned}
\frac{n^2}d Z_H(x,y)
={}&a_0+a_1 A_{xy}/d+a_2(U_{xx}+U_{yy})+a_3 U_{xy}\\
 &+a_4\big((WU)_{xx}+(WU)_{yy}+2(WU)_{xy}\big)+O(\zeta^2).
\end{aligned}
\tag{3}
$$

Here are details of the expansion. For a forbidden set $S$ with $k=|S|=O(\log d)$ and $u,v\notin S$, take the polynomial for the killed kernel in (6) of [the unequal-degree note](precise.md). The time range is the central interval of Section 3 there, where $t\asymp\log n$ and $n e^{-t}\le D_0\log d$. The constant polynomial one plus its correction equals
$$
1-\sum_{i\in S}(U_{ui}+U_{vi})-\frac{k}{n}
+t\left(\sum_{i,j\in S}U_{ij}+\frac{k^2}{n}\right)
\tag{4}
$$
up to a polynomial of bounded degree whose coefficients are $O(\zeta^2)$. To verify coefficient bounds by finite differences, it suffices to evaluate on sets of fixed bounded size, since the degree is fixed. On such sets the resolvent there is
$$
B_\alpha=B_0+(\alpha/n) I+O(1/d^2)
$$
entrywise by $B_0^2=I+O(1/d)$. Substituting in (8) of that note gives
$$
\begin{aligned}
\alpha&=k-\sum_{i,j\in S}U_{ij}-k^2/n+O(1/d^2),\\
f_u&=1-\sum_{i\in S}U_{ui}+O(1/d^2),\\
\|f\|_2^2/n&=1+k/n+O(1/d^2).
\end{aligned}
$$
Here $h_i=1+O(1/d)$ on $S$ and $h_i=0$ outside, with $\alpha=k+O(1/d)$ in the correction terms. Formula (12) of that note now gives (4) up to $O(\zeta^2)$, accounting for the time factors in the exponential. Since the original approximation is polynomial to arbitrarily high inverse power accuracy, the residual polynomial has every coefficient $O(\zeta^2)$ by the finite difference argument there. All polynomials in set indicators are understood to be multilinear.

To obtain $Z_H(x,y)$ start with $S$ containing $\{x,y\}$ and sum over further unvisited labels by inclusion-exclusion as in Section 3 of the same note. Put $q=e^{-t}$, $g=q/(1-q)$. After factoring out
$$
q^2(1-q)^{n-|\{x,y,u,v\}|},
$$
the effect on each polynomial is to set the indicators of $x,y$ to one, those of $u,v$ to zero and all others to $-g$. This follows by the monomial identity there. The residual polynomial contributes $O(\zeta^2(1+nq)^C)$ because the sum of absolute substituted indicators is $O(1+nq)$. The same truncations as in that proof work with this smaller error by choosing their fixed constants sufficiently large. For (4) alone we may set the indicators of $u,v$ to $-g$ as well, at a cost $O(\zeta q(1+nq)^C)$ since $g=O(q)$ and each nonconstant coefficient in (4) is $O(\zeta)$. Here and below $C$ denotes a fixed exponent.

The result of this substitution in (4) is a constant plus a linear combination, with coefficients $O((\log n)(1+nq)^C)$ independent of the four labels, of
$$
U_{xx}+U_{yy},\qquad U_{xy},\qquad
U_{ux}+U_{uy}+U_{vx}+U_{vy}.
$$
Put $h=1+g$ and $\xi=-g\mathbf 1+h(e_x+e_y)$ after allowing the two endpoint indicators to have value $-g$ in the leading polynomial only. Then
$$
k\mapsto K=2h-ng,\qquad
k^2\mapsto K^2-(n-2)gh,
$$
and
$$
\sum_{i,j\in S} U_{ij}
\mapsto
-ng^2+4gh+h^2(U_{xx}+U_{yy}+2U_{xy})
-gh(\operatorname{tr}U-U_{xx}-U_{yy}).
$$
Here $m_i$ denotes the indicator of $i\in S$. The two diagonal corrections come from reducing $m_i^2=m_i$ before substitution. For instance the quadratic sum is $\xi^{\mathsf T}U\xi+\sum_i U_{ii}(\xi_i-\xi_i^2)$, with $U\mathbf1=-\mathbf1$. Thus the whole expression (4) becomes
$$
\begin{aligned}
&1-g-2h/n
+t\{4h^2/n-(1-2/n)gh-gh\operatorname{tr}U\}\\
&\quad+t(h^2+gh)(U_{xx}+U_{yy})+2th^2U_{xy}\\
&\quad-h(U_{ux}+U_{uy}+U_{vx}+U_{vy}).
\end{aligned}
$$
This expression remains valid for $u=v$.

Finally sum over $u\in N_H(x)\setminus\{y\}$ and $v\in N_H(y)\setminus\{x\}$ and divide by $d^2$. A fraction at most $1/d$ of the pairs have $u=v$, so replacing the product factor above by $q^2(1-q)^{n-4}$ costs a relative $O(q/d)$. On the constant one in (4) the restriction to admissible endpoints produces $1-2A_{xy}/d+O(1/d^2)$. On the other terms of (4), which after substitution are $O(\zeta(1+nq)^C)$, dropping the endpoint restrictions costs $O(\zeta(1+nq)^C/d)$. Averaging the last linear combination over all neighbors gives precisely the entries of $WU$ in (3). The jump-rate identity for $Z_H$ from [the basic estimates](mixing.md) and integration now give (3), since
$$
n^2\int_0^\infty q^2(1-q)^{n-4}\,dt=\frac{n^2}{(n-3)(n-2)}=O(1).
$$
Under this integral a fixed power of $1+nq$ still gives a bounded result by the exponential bound on $(1-q)^{n-4}$, and an additional $q$ costs a factor $O(1/n)$. The constant and linear combination in the substitution above have coefficients $O((\log n)(1+nq)^C)$ before integration, by (4), the indicator sums and $|\operatorname{tr}U|=O(n/d)$. The discarded tails are negligible at the required scale as in the proof of (13) of [the unequal-degree note](precise.md).

For the matrix $WB_0W$, differences between rows $x,z$ are bounded entrywise by $C\rho(x,z)/d$. This follows because $B_0W=U+J/n$ has entries $O(1/d)$ and the $\ell^1$ distance between rows $x,z$ of $W$ equals $2\rho(x,z)$. The diagonal difference has the same bound by symmetry. Now (2) and (3) give the last line of (1) for the differences of $n Z_H/d$ before division by the row normalizer $nc_x/d$. On summing the off-diagonal entries to compare $c_x,c_z$, the two exceptional terms $Z_H(x,z)$ and $Z_H(z,x)$ cancel by symmetry, and $\sum_y |A_{xy}-A_{zy}|=2d\rho(x,z)$. This gives the second line of (1) and hence the last line after normalization. This proves (1).

## 2. What a missing edge would force

Let $G$ be any connected simple graph with $P_G=P_H=P$. Write $c_G(x)=\sum_{z\sim_G x}P_{zx}$, $T_G=\operatorname{diag}(c_G(x))^{-1}L_G$, $R_G=I+T_GP$ and $T_H=\operatorname{diag}(c_x)^{-1}L_H$. Fix a row $x$ and put $Q=R_G(x,\cdot)$, $D=d_G(x)$. As in [Section 1 of the reconstruction note](recovery.md), $Q$ is a probability distribution with $Q(x)=0$ and $P$ is invertible.

Let $\gamma=(n-1)/n$ and $b=e_x^{\mathsf T}-Q$. Write $v$ for the unique zero-sum row with $v(I-R_H)=b$. Using (1) or the proof of (3) of the reconstruction note gives
$$
T_G(x,\cdot)=vT_H,\qquad v=\gamma(b+h),\qquad h=vE,\qquad
\|v\|_1=O(1),\quad \|h\|_\infty=O(\zeta/n).
\tag{5}
$$
Put $m_z=c_x/c_z$ and $\alpha=c_x/(\gamma c_G(x))=(1+O(\zeta))d/D$. For every $w\ne x$, (5) gives the exact identity
$$
\begin{aligned}
\alpha A_G(x,w)
&=A_{xw}+d m_w Q(w)-\sum_{z\in N_H(w)}m_z Q(z)+e_w,\\
e_w&=-d m_w h_w+\sum_{z\in N_H(w)}m_z h_z .
\end{aligned}
\tag{6}
$$
In particular $|e_w|=O((\log n)/n)$ and $\sum_{w\ne x}|e_w|=O(\log n)$. The upper degree argument in (13) of [the reconstruction note](recovery.md) applies since the first line of (1) gives its hypotheses. The upper bound is immediate for $D<d$, so assume $D\ge d$. For $w\in N_G(x)\setminus N_H(x)$ we have $Q(w)\ge(1-o(1))/D$ by (6) since $(\log n)/n$ is $o(d/D)$. After reserving that much mass on each extra edge, every set of size $d$ has mass at most $2d/D+o(1)$. Substituting any $w\in N_H(x)$ in (6) gives $d/D\ge1-2d/D-o(1)$. Thus $D\le(3+o(1))d$ and $\alpha$ is bounded away from zero.

Suppose $xy$ is an $H$-edge missing from $G$. Define
$$
B=N_H(y),\qquad J_x=N_H(x),\qquad
\tau=Q(V\setminus B),\qquad
\sigma=\sum_z Q(z)\rho(x,z).
$$
Put $M=J_x\setminus N_G(x)$ and $S=J_x\cap N_G(x)$. The choice of $y\in M$ is arbitrary. At $w=y$ we can rewrite (6) as
$$
\tau+d m_y Q(y)=\sum_{z\in B}(m_z-1)Q(z)-e_y.
$$
Both terms on the left are nonnegative. Since $m_z=1+O(\zeta)$, this gives
$$
\tau=O(\zeta).
\tag{7}
$$
For $C=V\setminus(B\cup J_x)$, sum (6) over $w\in C$. There $A_{xw}=0$, and $x\in B$ is excluded. Nonnegativity of the left hand side yields
$$
\sum_{z\in B} m_z Q(z)|N_H(z)\cap C|
\le d\sum_{w\in C}m_w Q(w)+\sum_{w\in C}|e_w|=O(\log n).
$$
For $z\in B$, the edge $zy$ is contained in at most $\lambda$ triangles, so $|N_H(z)\cap B|\le\lambda$. Thus $|N_H(z)\cap C|\ge d\rho(x,z)-\lambda$. The contribution to $\sigma$ from outside $B$ is at most $\tau$. It follows that
$$
\sigma=O(\lambda/d+\zeta)=o(1/(\log n)^2).
\tag{8}
$$

## 3. Using the local comparison a second time

Put $\theta=\zeta(\sigma+\zeta)$, so $d\theta=o(1)$. Equation (1) gives
$$
\sum_z Q(z)|m_z-1|=O(\theta).
\tag{9}
$$
We also have
$$
\|bE\|_1=O(\theta),\qquad |(bE)_y|=O(\theta/n).
\tag{10}
$$
For the first bound average the differences of rows $x,z$ of $E$ using weights $Q(z)$. By (1) their $\ell^1$ distances are bounded by
$$
O\left(\zeta\rho(x,z)+\zeta^2+\zeta/n\right),
$$
using $\sum_j|A_{xj}-A_{zj}|=2d\rho(x,z)$ and allowing two diagonal exceptions. For the second bound, when $z\in B\setminus\{x\}$ both $A_{xy}$ and $A_{zy}$ are one, so the adjacency difference in (1) vanishes. The other vertices have total mass $\tau=O(\zeta)$, to which the initial bound $\max |E_{ij}|=O(\zeta/n)$ applies. This proves (10).

The relation $h=\gamma(b+h)E$ in (5) and the initial norm bounds show $\|hE\|_\infty=O(\zeta^2/n)$. Thus (10) holds also for $h$ in place of $bE$, giving
$$
|e_y|=O(\theta),\qquad
\sum_{w\ne x}|e_w|\le 2d\max_z m_z\,\|h\|_1=O(d\theta)=o(1).
\tag{11}
$$
For the first inequality use $d|h_y|+\|h\|_1$ times a fixed constant. Repeating (7) at $w=y$ with (9) and (11) improves it to $\tau=O(\theta)$. This holds for every $y\in M$, with $\theta$ independent of $y$. Repeating the sum over $C$ gives
$$
\sum_{z\in B} Q(z)|N_H(z)\cap C|=O(d\theta).
\tag{12}
$$

If $u$ is an extra neighbor, that is, $u\in U_x=N_G(x)\setminus J_x$, then $u$ belongs to $N_H(y)$ for every $y\in M$. Indeed if $u\notin B$ then (6) gives $\alpha\le d m_u Q(u)+|e_u|=O(d\theta)=o(1)$, contrary to the lower bound on $\alpha$. In particular
$$
M\subseteq N_H(u)\quad(u\in U_x).
\tag{13}
$$

## 4. Excluding a mixture of missing and shared edges

Let $r=|S|$. Summing (6) over $w\in J_x$ gives
$$
\alpha r=d\sigma+d\sum_{w\in J_x}m_w Q(w)+O(d\theta),
\tag{14}
$$
because the double sum equals $d\sum_z m_z Q(z)(1-\rho(x,z))$ and (9) controls the difference from $d(1-\sigma)$. For $w\in J_x$ we have $\rho(x,w)\ge1-\lambda/d$ by the triangle bound. Hence $Q(J_x)\le\sigma/(1-\lambda/d)=o(1)$, so $r=o(d)$ by (14). In particular $|M|=d-r>\lambda$. By (13) the vertices of $U_x$ form an independent set in $H$, since two adjacent vertices cannot share all of $M$.

Suppose for a contradiction that $r\ge1$ along some subsequence. For each $w\in S$ there exists $y'\in M$ nonadjacent in $H$ to $w$, as $|N_H(w)\cap J_x|\le\lambda<|M|$. Thus $Q(w)=O(\theta)$ by the improved (7) for $y'$. By (6) at any such $w$ and (11) we obtain
$$
\alpha\le1+O(d\theta).
$$
From (14) it follows that $d\sigma=O(r)$, so
$$
d\theta=O\left(\frac{r\log n+(\log n)^2}{d}\right).
$$
Recall $\alpha=(1+O(\zeta))d/D$. Since $U_x\subseteq B$ and $|U_x|=D-r$, we have
$$
|B\setminus U_x|=d-D+r=O\big(r(\log n)^2\big).
\tag{15}
$$
Equation (6) with $\alpha=O(1)$ also gives $\max_z Q(z)=O(1/d)$, using $Q(x)=0$.

The small set $B\setminus U_x$ cannot carry much mass. For $z$ in that set other than $x$ or a member of $S$, we have $A_G(x,z)=0$. Since $|N_H(z)\cap B|\le\lambda$ and $Q(V\setminus B)=O(\theta)$, (6) gives
$$
d Q(z)\le O\left(\lambda/d+\theta+|e_z|\right).
$$
For vertices of $S$ we already have $Q(z)=O(\theta)$. Using (11), (15) and $\lambda/d=o(1/(\log n)^2)$ therefore gives
$$
d Q(V\setminus U_x)
\le O\big(d\theta+rd\theta+(\lambda/d)|B\setminus U_x|\big)=o(r).
\tag{16}
$$

Now $d\sigma=\sum_z Q(z)|N_H(z)\setminus J_x|$. The contribution from outside $U_x$ is $o(r)$ by (16). For $z\in U_x$, its neighbors outside $J_x$ belong to $C$ or to $B\setminus U_x$ since $U_x$ is independent. Formula (12) bounds the contribution from $C$ by $O(d\theta)=o(1)$. The remaining contribution is at most
$$
\max_z Q(z)\sum_{w\in B\setminus U_x}|N_H(w)\cap U_x|
\le O\big(\lambda |B\setminus U_x|/d\big)=o(r)
$$
by the triangle bound at $wy$ and (15). Thus $d\sigma=o(r)$ and $dQ(J_x)=o(r)$ by (16). Equation (14) contradicts the positive lower bound on $\alpha$.

Consequently if $x$ has any missing $H$-edge then it has no shared $H$-edge. This propagates to all vertices by connectivity of $H$, so every $H$-edge would be missing. For each $G$-edge $xu$, (13) would give $N_H(x)\subseteq N_H(u)$ and thus equality. By connectivity of $G$ all $H$-neighborhoods would be identical, impossible in a loopless graph with positive degree. Thus $H\subseteq G$.

We have proved $d\le d_G(x)\le(3+o(1))d$ for all $x$ and $\lambda_2(L_G)\ge\kappa d$ by containment. Both graphs now satisfy the hypotheses of [Theorem 4](precise.md). Hence $G=H$ for all sufficiently large $n$, proving Theorem 6. $\square$

## 5. Small exact checks

The [checker](verify_precise.py) tests the resolvent identity (2), the multilinear substitution in (4) and the row identity (6) in rational arithmetic on four small regular graphs. It also checks the derivative in (15) of [the unequal-degree note](precise.md) and computes the independent exponential winner probabilities by two methods. Run `python3 -B verify_precise.py` alongside [verify_cuts.py](verify_cuts.py) to reproduce the [output](precise.txt). The proofs of Theorems 4–6 use no finite computation.
