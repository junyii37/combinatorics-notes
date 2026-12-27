# Sharp constants with a degree bound

This completes the [all-tree argument](all-trees.md) for maximum degree at most $d$, with a fixed integer $d\ge3$. We first optimize a four-point count on a tree. A root with $d$ equal branches followed by $d-1$ equal branches at all later splits minimizes the relevant cost. In the construction the number of long arms depends on the distance threshold.

## 9. The constants

Use $n,k,A,B,L,R,V$ from (1) and write $q=d-1\ge2$. Define
$$
 S=\frac{q(q^4+q^3+3q^2+q+1)}
 {(q-1)(q+1)^3(q^2+q+1)},\qquad
 T_0=\frac{q^2+1}{2(q+1)^2(q^2+q+1)} .
\tag{30}
$$
Take the finite sequence of coefficients
$$
(w_0,\ldots,w_k)=
\begin{cases}
(1,1),& k=1,\\
(2,\underbrace{4,\ldots,4}_{k-2},3,1),& k\ge2 .
\end{cases}
$$
Set
$$
a_k=\sum_{j=0}^k w_j q^{-j},\qquad
b_k=\sum_{j=1}^k j w_j q^{1-j},\qquad
C_{d,k}=B+2(a_k S+b_k T_0).
\tag{31}
$$
For example $C_{3,1}=146/63$, $C_{3,2}=530/63$ and $C_{3,3}=635/36$.

**Theorem 2.** For $1\le k=o(\sqrt n)$,
$$
\min_{\Delta(T)\le d}D_k(T)
\ \sim\ V(C_{d,k}/B)^{1/3}
=(3 A^2 C_{d,k})^{1/3}(\log L/n)^{2/3}.
\tag{32}
$$
The minimum is over all trees with $n$ edges and maximum degree at most $d$. In particular the minimum collision probability for maximum degree three is asymptotic to $(146/21)^{1/3}(\log n/n)^{2/3}$. Since $C_{d,k}=B+O_d(1)$, the degree restriction does not change the leading term when $k\to\infty$.

**Theorem 3.** At an integer $1\le m=o(\sqrt n)$ evaluate $A,B,L,R,V$ at $k=m$. Then
$$
\min_{\Delta(T)\le d}\max_{1\le k\le m}\frac{D_k(T)}{D_k(P_{n+1})}
\ \sim\ \frac{\sqrt{\pi n}}{A}\,V(C_{d,m}/B)^{1/3}.
\tag{33}
$$
Thus optimizing at the largest threshold alone gives the sharp simultaneous leading ratio. In both theorems the construction works for every sufficiently large $n$.

## 10. The four-point cost in edge coordinates

On a finite tree sample four independent vertices according to a probability measure $\mu$. Let $J_4$ be the number of edges whose removal puts two samples on each side, counted with multiplicity among samples. These edges form a segment. Indeed after attaching a separate new ray to each of the four samples even at coincidences, they form exactly the middle segment between the two junctions, of length zero when there is only one junction. With $B_0=0$, the calculation in Section 6 gives the additional cost beyond $B$ for middle length $h$ as
$$
\Psi_k(h)=\frac{2Ah-B+B_{(k-h)_+}}3
=\frac{w_0 h+\sum_{j=1}^k w_j(h-j)_+}{3}.
\tag{34}
$$
The second equality follows by taking first and second forward differences, or by using $3\Psi_k(h)=2h^2$ for $0\le h<k$ and $3\Psi_k(h)=2Ah-B$ thereafter.

Write $p_e$ for the mass on either side of an edge $e$. For two edges $e,f$, let $p_{e|f}$ be the mass on the side of $e$ away from $f$. Use distance between edges in the line graph, so adjacent edges have distance one. Define
$$
S_0=\sum_e p_e^2(1-p_e)^2,\qquad
S_j=\sum_{\{e,f\}:\,\operatorname{dist}(e,f)=j}
              p_{e|f}^2p_{f|e}^2\quad(j\ge1),
$$
with unordered pairs. We have
$$
\mathbb E\Psi_k(J_4)=2\sum_{j=0}^k w_j S_j .
\tag{35}
$$
A given edge separates the samples two and two with probability $6p_e^2(1-p_e)^2$. For two edges to do so, there must be two samples on each of the two outer sides, an event of probability $6p_{e|f}^2p_{f|e}^2$. On a segment of length $h$ there are $(h-j)_+$ such edge pairs at distance $j$. This proves (35). It holds also when counting only separating edges in a connected subtree and restricting all sums to those edges, since the intersection of the segment and the subtree is connected or empty.

### A regular reference tree

Consider a root with $d=q+1$ children and $q$ children per later vertex. Send unit mass down the tree by equal splitting at each vertex. A vertex at depth $j\ge1$ receives $m_j=1/((q+1)q^{j-1})$. In this reference tree $S$ in (30) is the sum of $p_e^2(1-p_e)^2$ with $p_e$ the mass entering the lower endpoint. Also $T_0$ is the sum over all vertices of $\sum_{i<j}x_i^2 x_j^2$, with $x_i$ the child masses. Indeed
$$
S=\sum_{j\ge1}m_j(1-m_j)^2,\qquad
T_0=\frac{q}{2(q+1)^3}+
       \frac{q-1}{2q^3}\sum_{j\ge1}m_j^3 ,
$$
which give (30) by geometric summation.

### Ancestors and distinct child branches

Root a tree of maximum degree at most $d$ at a median of $\mu$. In an initial region without atoms, the entering mass $p$ at a vertex equals the sum of the child masses $x_i$. Every nonroot vertex receives mass at most $1/2$. Supply zero child masses as needed to have $d$ children at the root and $q$ elsewhere. Write
$$
U=\sum_e p_e^2(1-p_e)^2,\qquad
W=\sum_v\sum_{i<j}x_i^2 x_j^2 .
$$
For a calculation restricted to levels, take edges in $U$ whose lower endpoint has depth $<s$, and vertices in $W$ of depth $<s$. Suppose the levels through $s+k$ are free of atoms, and count $S_j$ on the larger ball through $s+k$. Then
$$
S_0\ge U,\qquad S_j\ge q^{-j}U+jq^{1-j}W\quad(1\le j\le k).
\tag{36}
$$

For an edge entering a subtree of mass $p$, its descendant edges $j$ steps farther down carry masses summing to $p$ in at most $q^j$ slots. Their squared sum is at least $p^2/q^j$. Multiplying by $(1-p)^2$ and summing proves the first term for nested pairs. Any other edge pair descends from two different child branches of a common vertex. For fixed branches of masses $x_i,x_l$, take one edge $a$ steps down the first branch and one $j+1-a$ steps down the second, $1\le a\le j$. The two squared sums are at least $x_i^2/q^{a-1}$ and $x_l^2/q^{j-a}$. Their product, summed over $a$, gives the second term. The classes of pairs used are disjoint. In the infinite regular reference tree every Cauchy–Schwarz inequality here is an equality, and summation over all levels gives $S_j=q^{-j} S+jq^{1-j}T_0$.

## 11. Optimizing the split at every vertex

Let $\theta=b_k/a_k$. Then
$$
0\le\theta\le \frac{2q^2}{q^2-1}=b_* .
\tag{37}
$$
Indeed $\theta/q$ is the mean of $j$ under weights $w_j q^{-j}$. Compared with weights $2,4/q,4/q^2,\ldots$, the ratios are nonincreasing, extending $w_j$ by zero. Thus the mean cannot increase, by the nonpositive covariance of an increasing and a decreasing function. The geometric sums for the comparison give the upper bound in (37).

Set
$$
a_*=\frac{q}{q-1},\qquad
c_*=\frac{q^3+\theta(q-1)/2}{q^3-1},\qquad
P(p)=a_*p^2-b_*p^3+c_*p^4 .
$$
The choice gives the recursion
$$
P(p)=p^2(1-p)^2+qP(p/q)+\theta\binom q2(p/q)^4 .
\tag{38}
$$
For a split into nonnegative entries $x_1,\ldots,x_m$ of sum $p$ put
$$
G(x)=\sum_i P(x_i)+\theta\sum_{i<j}x_i^2 x_j^2.
$$

**Splitting lemma.** Among splits into $m=q$ entries when $p\le1/2$, and among splits into $m=q+1$ entries when $p=1$, $G$ is minimized by the equal split. In the second case the equal split is the unique minimizer subject to $x_i\le1/2$.

**Proof.** Write $u=p/m$, $z_i=x_i-u$, and $M_j=\sum_i z_i^j$. If $M_2=0$ the split is equal. Otherwise put $\tau=M_3/M_2$. We use
$$
|\tau|\le\kappa_m\sqrt{M_2},\quad
\kappa_m=\frac{m-2}{\sqrt{m(m-1)}},\qquad
M_4\ge M_2^2/m+\tau^2 M_2.
\tag{39}
$$
For the first inequality normalize $M_2=1$. At an extremum of $M_3$ under $\sum z_i=0$ and $\sum z_i^2=1$, the coordinates solve a common quadratic by Lagrange multipliers. If $a$ coordinates are positive and the others negative, solving the two constraints gives $M_3=(m-2a)/\sqrt{m a(m-a)}$. The largest absolute value occurs at $a=1,m-1$. The second inequality follows from $\sum_i(z_i^2-M_2/m-\tau z_i)^2\ge0$.

Set $c'=c_*-\theta/2$, so $0\le c'\le q^3/(q^3-1)<b_*/2$ by (37). Expanding in the $z_i$ gives
$$
\begin{aligned}
\frac{G(x)-G(u,\ldots,u)}{M_2}
={}& a_*-3b_*u+(6c'+m\theta)u^2\\
 &+(4c'u-b_*)\tau+c'M_4/M_2+\theta M_2/2.
\end{aligned}
\tag{40}
$$

For $m=q$ and $p\le1/2$, the coefficient of $\tau$ is negative. Also $M_2\le p^2(1-1/q)$, so (39) gives $\tau\le p(q-2)/q$. Keeping the nonnegative quadratic term in $u$ and dropping the last two terms, (40) is at least
$$
a_*-\frac{b_*(q+1)}q p+(6c'+q\theta)u^2
=a_*(1-2p)+(6c'+q\theta)u^2>0 .
$$
This covers every nonequal split in the first case.

For $m=q+1$, $p=1$, use both bounds in (39). The expression in (40) is at least
$$
\begin{aligned}
&a_*-3b_*u+(6c'+m\theta)u^2+
(4c'u-b_*)\tau+
\left(c'+\frac{c'/m+\theta/2}{\kappa_m^2}\right)\tau^2\\
&\qquad=\left(c'+\frac{c'/m+\theta/2}{\kappa_m^2}\right)
(\tau-\kappa_m^2)^2 .
\end{aligned}
\tag{41}
$$
The identity follows on substituting $u=1/(q+1)$ and the displayed coefficients. Equality for a nonequal split would require equality in the first part of (39) with $\tau=\kappa_m^2>0$, hence one large entry and $q$ equal smaller ones with $M_2=\kappa_m^2$. The large entry would be $q/(q+1)>1/2$. This proves the lemma.

By (38), at every nonroot vertex in the atom-free levels, $p^2(1-p)^2+G(x)\ge P(p)$. At the root $G(x)\ge S+\theta T_0$. To see the latter value, expand the equal split recursively by (38) in the reference tree. The sum of $P$ at depth $j$ tends to zero since $P(p)=O_d(p^2)$ and $m_j\to0$. Adding the inequalities through depths $<s$ now yields
$$
U+\theta W\ \ge\ S+\theta T_0-\sum_{\operatorname{depth}(v)=s}P(p_v^{\rm in}),
\tag{42}
$$
where $p_v^{\rm in}$ denotes mass entering a subtree.

## 12. Sharp lower bounds with a degree restriction

First fix $k$. Apply Sections 2–7 to any sequence with $D_k(T)=O(V)$ and $\Delta(T)\le d$. Fix the window $[l,r]$ used to construct $\mu$. From (23), by counting diagonal pairs,
$$
\sum_{|v|\le D/2}c_v^2=O_{k,l,r}(1).
\tag{43}
$$
Root $T'$ temporarily at a median of $\mu$. This has original depth less than $\lfloor D/4\rfloor$, since the descendant masses there are uniformly $o(1)$. Thus the first $\lfloor D/8\rfloor$ levels from the new root lie within the region of (43) and contain no atoms of $\mu$. At a nonroot vertex in these levels $c_v\ge2p(1-p)\ge p$ for its entering mass $p\le1/2$.

Let $\epsilon_n=o(1)$ be the probability that four independent cut labels fail the distinct-ancestor condition in Section 6. Choose integers $t\to\infty$ with $t\le D/8$ and $t\epsilon_n\to0$. Count separating edges only in the ball of radius $t$ about the new root, and denote their number by $J^{(t)}$. It is at most $2t$. By monotonicity in (34), on the distinct-ancestor event the conditional pairing average of Section 6 is at least $B+\Psi_k(J^{(t)})$. On its complement the cost of discarding this lower comparison in expectation is $O_k((1+t)\epsilon_n)=o(1)$. Consequently the inner count satisfies
$$
\sum_{\substack{|v|,|w|\le D/2\\ d(v,w)<k}} c_v c_w
\ \ge\ B+2\sum_{j=0}^k w_j S_j-o(1),
$$
where now $S_j$ is counted in that ball. The depths $|v|,|w|$ on the left are still from the original root.

By averaging (43), a level $1\le s\le t-k$ from the new root has sum of squared entering masses $o(1)$, hence boundary term $o(1)$ in (42). Combining (36), (37) and (42) gives
$$
\sum_{j=0}^k w_j S_j\ge a_k U+b_k W
\ge a_k S+b_k T_0-o(1).
$$
Using (23) and then expanding the window as in (24), the inner contribution is at least $(C_{d,k}-o(1))\beta^2$. Together with the outer contribution (27) this proves
$$
D_k(T)/V\ge C_{d,k}/(3Bx)+2\sqrt x/3-o(1)
\ge (C_{d,k}/B)^{1/3}-o(1).
\tag{44}
$$
The minimum in the first bound occurs at $x=(C_{d,k}/B)^{2/3}$.

For $k\to\infty$, (31) gives $C_{d,k}/B\to1$ since both coefficient sums are bounded for fixed $q\ge2$. Equation (28) then gives (44) up to $o(1)$. These two cases suffice for arbitrary sequences by extraction of subsequences. Evaluating the lower bound at $m$ alone gives the lower bound in (33).

## 13. Attainment

It suffices to give the upper bound in (33), since we can use $m=k$ in that bound. Put $A_j=2j-1$, $B_j=2j^2-2j+1$ for $j\ge1$. Evaluate the scales (1) at $m$ and choose an integer
$$
r\sim R(B_m/C_{d,m})^{2/3}.
$$
Use the [balanced recursive construction](degree_tree.py). Divide $r$ arm labels as evenly as possible among $d$ child groups at the root. A singleton group represents an arm attached here. Each larger group creates a new core child where the labels in that group are divided as evenly as possible among $q$ slots, ignoring empty slots. Continue until all labels have become arms. Each core vertex produces at least two groups, so the core has at most $r-1$ vertices. Its diameter is $O_d(\log r)$, since after $j$ splits each group size is at most $\lceil r/(d q^{j-1})\rceil$. Give the $r$ arms positive lengths differing by at most one and totaling $n$ minus the number of core edges.

Let $c$ denote the shortest arm length and put $\eta=\sqrt{2\log r/c}$. We use the following [local limit for this construction](balanced-core.md), with $\mu_*$ the probability measure on the core given by the attachment of a uniformly chosen arm and $J_4$ computed using this measure. Uniformly for $1\le j\le m$,
$$
D_j(T)\le (1+o(1))\left(
 A_j\eta/r+\eta^2(B_j+\mathbb E\Psi_j(J_4))\right).
\tag{45}
$$

For this construction, $\mathbb E J_4=O_d(1)$ uniformly. Indeed for the entering masses at level $i$ we have $\sum p\le1$ and $\max p\lesssim_d q^{-i}+1/r$. The expected number of separating edges entering vertices of depth $>H$ is therefore $O_d(q^{-H}+(\log r)/r)$ by summing $6p^2(1-p)^2$ over those edges. At each fixed depth the masses converge to the equal splits of the regular reference tree. Since $\Psi_j$ is Lipschitz on nonnegative integers with constant $2A_j/3$, we may pass to that tree for fixed $j$ by truncating at depth $H$ and then sending $H$ to infinity. Equation (35) and equality in the infinite version of (36) give
$$
B_j+\mathbb E\Psi_j(J_4)\longrightarrow C_{d,j}
\quad\text{for each fixed }j.
$$
For $j\to\infty$ both sides are asymptotic to $B_j$ by the bound on $\mathbb E J_4$ and (34). Thus we may replace the parenthesis $B_j+\mathbb E\Psi_j(J_4)$ in (45) by $C_{d,j}$ with uniform relative error $o(1)$.

For each integer $h\ge0$ the quantity
$$
\frac{B_j+\Psi_j(h)}{A_j}
=\frac13\left(\frac{2B_j}{A_j}+2h+\frac{B_{(j-h)_+}}{A_j}\right)
$$
is nondecreasing in $j$. Indeed $B_j/A_j=(A_j+1/A_j)/2$ increases, and for $j>h$ we can multiply $B_{j-h}/A_{j-h}$ by the increasing ratio $A_{j-h}/A_j$. Taking expectations and then limits gives monotonicity of $C_{d,j}/A_j$. Divide (45) by the path probability $\sim A_j/\sqrt{\pi n}$ uniformly over the range. The largest resulting upper bound is at $j=m$. Finally $\eta\sim\rho\sqrt{r/R}$, so
$$
\frac{A_m\eta/r+C_{d,m}\eta^2}{V}
=\frac{2}{3}\sqrt{R/r}+\frac{C_{d,m}}{3B_m}\frac{r}{R}+o(1)
=(C_{d,m}/B_m)^{1/3}+o(1).
$$
This proves both theorems. The same conclusions apply if the integer degree bound $d\ge3$ varies with $n$. On a subsequence where it tends to infinity use the unrestricted lower bound and then allow a fixed degree bound in the construction to tend to infinity. Formula (31) gives $C_{d,j}/B_j\to1$ uniformly in $j$ as $d\to\infty$.

[Sections 14–18](tree-stability.md) describe the geometry and the survivor distribution in every sequence attaining the asymptotic bound.
