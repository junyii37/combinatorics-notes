# Recognizing almost all graphs by last-visited probabilities

**Research draft.** Let $P=P_H$ be the matrix of probabilities that simple random walk on a connected simple graph $H$ discovers $y$ last when it starts from $x$. The starting point counts as visited. [Philip Weiss](https://mathoverflow.net/questions/519774) asks which graphs have identical matrices. [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) characterized the graphs with a uniform last vertex for each starting point. Those graphs are the cycles and complete graphs. The [cut-vertex results](cuts.md) in this directory give another case of reconstruction, including all trees.

We show the following.

* Almost every labelled graph is determined by $P$ among **all connected simple graphs**. More generally the result holds with probability tending to one in $G(n,p)$ if $np/(\log n)^{12}\to\infty$ and $p\le1-\epsilon$ for a fixed $\epsilon>0$.
* For each fixed $\epsilon>0$, every sufficiently large connected, noncomplete arc-transitive graph of degree at least $\epsilon n$ has the same reconstruction property. This includes the complete balanced multipartite graphs with at least two parts of size at least two.
* In both cases a single matrix inverse and a threshold recover the edges. An entrywise error $o(n^{-2})$ in $P$ is allowed.

All results refer to equality on a fixed labelled vertex set. Conjugation by a permutation then gives the unlabelled versions. The proof uses the estimates in [Last discoveries and two unvisited vertices](mixing.md). A key issue is that the competing graph is initially arbitrary. The estimates cannot be applied to it until suitable degree and expansion bounds have been established.

## 1. A row identity and an inverse

For a graph $X$ with matrix $P$ use its adjacency matrix $A_X$, combinatorial Laplacian $L_X$, neighborhoods $N_X(x)$ and degrees $d_X(x)$. Write $Z_X=L_X P$. For $x\ne y$ the quantity $Z_X(x,y)$ is nonnegative. It equals $d_X(x)$ times the probability of discovering $y$ last before returning to $x$. Indeed conditioning on the first step gives the difference between starting with $x$ already visited and requiring a new visit to $x$. For $n\ge3$ this difference is positive exactly when $X-\{x,y\}$ is connected and both $x$ and $y$ have neighbors there. A walk through the remaining connected graph certifies sufficiency.

Suppose $P$ has all off-diagonal entries positive. This is equivalent to $X$ having no cut vertex when $n\ge3$, since $y$ can be last exactly when $X-y$ can be traversed from the given starting point. Define
$$
c_X(x)=-Z_X(x,x)=\sum_{z\in N_X(x)}P_{zx},\qquad
C_X=\operatorname{diag}(c_X(x)),\qquad T_X=C_X^{-1}L_X.
$$
Then $R_X=I+T_X P$ is a stochastic matrix with zero diagonal, since $Z_X$ has row sums zero.

Consider a sequence of graphs $H$ satisfying hypothesis (1) of [the probability estimates](mixing.md) and
$$
\max_{x\ne y}|nP_{xy}-1|=o(1).
\tag{1}
$$
For every graph $X$ sharing $P$, we have $c_X(x)=(1+o(1))d_X(x)/n$, uniformly. Write $d$ for the mean degree of $H$. From (3) and (4) of the probability estimates, $d_H(x)=(1+o(1))d$ and
$$
R_H=R_0+E,\qquad R_0=\frac{J-I}{n-1},\qquad \max_{ij}|E_{ij}|=o(1/n)
\tag{2}
$$
where $J$ is all ones. In particular $P$ is invertible. If $Pf=0$ then $R_H f=f$, so $f$ is constant by positivity off the diagonal, hence zero.

For any row $b$ with sum zero there is a unique row $v$ of sum zero satisfying $v(I-R_H)=b$. In fact
$$
v=\frac{n-1}n b+e,\qquad \|e\|_\infty=o(1/n)\|b\|_1.
\tag{3}
$$
To see this use $v(I-R_H)=\tfrac{n}{n-1}v-vE$. We have $\|vE\|_\infty\le\|v\|_1\max_{ij}|E_{ij}|$ and $\|vE\|_1=o(1)\|v\|_1$. These give injectivity on the zero-sum subspace, hence invertibility there, as well as (3).

The absolute sums in columns and rows of $T_H$ are $O(n)$, by the estimates for $c_H$ and the degrees. Therefore
$$
-bP^{-1}=vT_H=\frac{n-1}n bT_H+o(1)\|b\|_1
\tag{4}
$$
entrywise. For a competing graph $G$ let $Q$ be row $x$ of $R_G$. Put $b=e_x^{\mathsf T}-Q$, where $e_x$ is the coordinate vector. We get the uniform identity
$$
T_G(x,\cdot)=\frac{n-1}n(e_x^{\mathsf T}-Q)T_H+o(1).
\tag{5}
$$
This only uses that $Q$ is a probability distribution with $Q(x)=0$. It requires no expansion or degree hypotheses on $G$.

## 2. An explicit recovery rule

In (4) take the rows of $I-R_0$. By (2), comparison to $T_H=-(I-R_H)P^{-1}$ gives
$$
-(I-R_0)P^{-1}=T_H+o(1)
\tag{6}
$$
entrywise. Indeed $R_H-R_0$ has rows of $\ell^1$ norm $o(1)$ with entries $o(1/n)$, so its product with $P^{-1}$ has entries $o(1)$ by (4). The off-diagonal entries of $T_H$ equal $0$ on nonedges and $-1/c_H(x)\le-1+o(1)$ on edges.

**Inverse rule.** Under the hypotheses of Section 1, for all sufficiently large $n$ and all distinct $x,y$,
$$
xy\in E(H)\quad\Longleftrightarrow\quad
\big[(I-R_0)P^{-1}\big]_{xy}>1/2.
\tag{7}
$$
Consequently two sequences satisfying the probability estimates and sharing a matrix with (1) must coincide eventually, even if their parameters differ.

The rule is stable under replacing $P$ by $P+F$ with $\max_{ij}|F_{ij}|=o(n^{-2})$. To check this, set $B=(I-J/n)P^{-1}$. Its row and column absolute sums are $O(n)$ by (6). Writing $P^{-1}=B+\mathbf1 w$ gives $PB=I-\mathbf1 w$. Since every entry of $P$ is $O(1/n)$, each entry of $w$ is $O(1)$. Hence $P^{-1}$ itself has row and column absolute sums $O(n)$. The maximum row sum norm of $FP^{-1}$ is $o(1)$ and its largest absolute entry is $o(1/n)$. Thus $P+F$ is invertible and
$$
(P+F)^{-1}-P^{-1}=-P^{-1}(I+FP^{-1})^{-1}FP^{-1}
$$
has largest absolute entry $o(1)$ by the geometric series. Left multiplication by $I-R_0$ preserves this bound.


## 3. Graphs with small codegrees

**Theorem 2.** Suppose $H$ has mean degree $d$ and $\theta=d/n$. Fix $\epsilon,\kappa>0$. Assume
$$
\begin{gathered}
d/(\log n)^{12}\to\infty,\qquad
\max_x|d_H(x)/d-1|=o(1/\log n),\\
\lambda_2(L_H)\ge\kappa d,\qquad
\theta\le1-\epsilon,\qquad
\max_{x\ne z}|N_H(x)\cap N_H(z)|\le(\theta+o(1))d .
\end{gathered}
\tag{8}
$$
Then, for all sufficiently large $n$, no other connected simple graph $G$ on the same vertices has the same $P$.

*Proof.* We may work along any subsequence on which competitors $G$ exist. Conditions (8) imply the hypotheses of Section 1. Let $x$ be arbitrary and $Q$ as in (5). Set
$$
s_y=\sum_z Q(z)A_H(z,y),\qquad M_x=N_H(x)\setminus N_G(x).
$$
For $y\ne x$, multiplying (5) by $-d/n$ gives
$$
(1+o(1))\frac{d}{d_G(x)}A_G(x,y)
=A_H(x,y)+(1+o(1))dQ(y)-s_y+o(1).
\tag{9}
$$
All errors are uniform. In particular the relative errors on the left and on $dQ(y)$ do not require those terms to be bounded. For the last sum on the right we used $0\le s_y\le1$.

Every $y\in M_x$ has $s_y\ge1-o(1)$. Since $Q(x)=0$,
$$
\sum_{y\in N_H(x)}s_y
=\sum_{z\ne x}Q(z)|N_H(x)\cap N_H(z)|\le(\theta+o(1))d .
\tag{10}
$$
Thus $|M_x|\le(\theta+o(1))d$ and $d_G(x)\ge(1-\theta-o(1))d$. Also summing (9) over $N_H(x)$ and dropping the nonnegative term involving $Q(y)$ yields
$$
(1+o(1))d\,\frac{|N_G(x)\cap N_H(x)|}{d_G(x)}\ge (1-\theta-o(1))d.
$$
In particular $d_G(x)\le (1+o(1))d/(1-\theta)$.

If $\theta\to0$ these bounds give $d_G(x)=(1+o(1))d$ and $|M_x|=o(d)$. In the other case, passing to a subsequence with $\theta$ bounded below, we have $d_G(x)\asymp n$. Then (9) gives $\max_y Q(y)=O(1/d)$. We have $\sum_y s_y=(1+o(1))d$ and
$$
\sum_y s_y^2=\sum_{z,w}Q(z)Q(w)|N_H(z)\cap N_H(w)|
\le(\theta+o(1))d+O(d)\sum_z Q(z)^2=(\theta+o(1))d .
$$
It follows that $\sum_y(s_y-\theta)^2=o(n)$. Since $\theta\le1-\epsilon$ and $s_y\ge1-o(1)$ on $M_x$, this gives $|M_x|=o(n)=o(d)$ uniformly.

In both cases $G$ contains all but $o(d)$ edges at each vertex of $H$. The Laplacian of the deleted edges has norm at most $2\max_x|M_x|$ by the quadratic form, whereas extra edges can only increase the form. Consequently $\lambda_2(L_G)\ge (\kappa-o(1))d$. The degree bounds just proved place $G$ under hypothesis (1) of the probability estimates, in either its nearly regular or its dense regime. Its matrix satisfies (1) of this note, as it is shared with $H$. Applying (7) to both gives $G=H$. Any infinite sequence of counterexamples has a subsequence of one of the two types considered, which proves the claim. $\square$

**Corollary.** Let $p=p_n\le1-\epsilon$ with $np/(\log n)^{12}\to\infty$. With probability tending to one, $G(n,p)$ is connected and determined among all connected simple graphs by its matrix. In particular taking $p=1/2$ proves the assertion for almost every labelled graph.

*Proof.* Put $d_0=np$. Degrees concentrate within $O(\sqrt{d_0\log n})$ of $d_0$ and codegrees within the same error of $p d_0$, simultaneously with probability tending to one. These are binomial variables with parameters $(n-1,p)$ and $(n-2,p^2)$ respectively, so the bounds follow by the Chernoff inequality and a union bound. Replacing $d_0$ by the realized mean degree gives the degree and codegree hypotheses in (8), decreasing $\epsilon$ by a factor of two if necessary.

Each $S\subset V$ with $1\le |S|\le n/2$ has at least $d_0 |S|/4$ crossing edges with probability tending to one simultaneously. Indeed, the expected count is at least $d_0 |S|/2$, and the sum of failure probabilities is bounded by $\sum_{j=1}^{\lfloor n/2\rfloor}n^j\exp(-d_0j/16)=o(1)$. For nonnegative $g$ supported on at most half the vertices, integrating this bound over level sets of $g^2$ gives
$$
\frac{d_0}4\sum_i g_i^2
\le\sum_{ij\in E(H)}|g_i^2-g_j^2|
\le\left((g^{\mathsf T}L_Hg)\,2\max_i d_H(i)\sum_i g_i^2\right)^{1/2}.
$$
Each edge is counted once. Apply this to the positive and negative parts of a mean-zero vector minus its median. Their energies sum to at most the original energy, and their squared norms sum to at least the original squared norm. Thus $\lambda_2(L_H)\ge c d_0$ for a fixed $c>0$. If the conclusion failed with probability bounded below along some subsequence, one could select counterexamples there satisfying these simultaneous bounds. This contradicts Theorem 2. $\square$

## 4. Arc-transitive graphs

Repeated neighborhoods may violate the codegree assumption badly. A different argument handles graphs with enough symmetry. Arc transitivity means transitivity of automorphisms on ordered adjacent pairs.

**Containment lemma.** If $H$ is a 3-connected noncomplete arc-transitive simple graph, any connected simple graph $G$ having the same $P$ contains $H$ as a spanning subgraph.

*Proof.* The graph $H$ is regular of some degree $d\ge3$. By 3-connectivity $P$ is positive off-diagonal and $Z_H(x,y)>0$ whenever $x\ne y$. For each $y$ the minimum of $P_{xy}$ over $x\ne y$ is attained exactly on $N_H(y)$. A nonneighbor attaining that minimum would have $Z_H(x,y)\le0$. All neighbors have the same value by arc transitivity.

Suppose $P_G=P_H$ for a connected simple graph $G$. It has no cut vertex. If $xy$ is an edge of $H$ missing from $G$, the minimum property gives $Z_G(x,y)\le0$, hence equality. All $G$-neighbors of $x$ attain the same minimum, and the same reasoning applies with $x,y$ reversed. By Section 1,
$$
N_G(x)\subseteq N_H(y),\qquad N_G(y)\subseteq N_H(x),
\qquad G-\{x,y\}\ \text{is disconnected}.
\tag{11}
$$

Every vertex has at least one common incident edge of $G$ and $H$. Otherwise for some $x$ all its $H$-neighbors are missing in $G$. For every $z\in N_G(x)$, (11) implies $N_H(x)\subseteq N_H(z)$ and hence equality by regularity. If $z$ has a common incident edge $zw$, then $xw$ is missing from $G$ and (11) forces $z\in N_H(x)$, a contradiction. Consequently absence of any common incident edge propagates along every $G$-edge, as does equality of $H$-neighborhoods. This is impossible since $G$ is connected and $H$ has edges.

Write $\lambda$ for the number of common neighbors of the endpoints of any $H$-edge. For each $y$ put
$$
S_y=N_H(y)\cap N_G(y),\qquad M_y=N_H(y)\setminus N_G(y).
$$
If $z\in S_y$, then $M_y\subseteq N_H(y)\cap N_H(z)$ by (11). Thus
$$
d_G(y)\ge |S_y|\ge d-\lambda.
\tag{12}
$$
The case $\lambda=d-1$ would make closed neighborhoods identical along every edge of $H$, contradicting noncompleteness.

First suppose $\lambda\le d-3$, so $G$ has minimum degree at least three. Fix $y$ and $p\in M_y$. We claim $p$ is adjacent in $G$ to every vertex of $S_y$. If $w\in S_y$ is not so adjacent, (11) for $py$ implies $pw\in E(H)$, so (11) for $pw$ gives a component $C$ of $G-\{p,w\}$ not containing $y$. The component has neighbors at both $p,w$ since $G$ has no cut vertex. Its vertices have no $G$-edge to $y$ and all belong to $M_y$. Indeed starting at $p$, membership in $M_y$ propagates along any path into $C$ by (11).

In the connected graph $G-y$ every vertex $v\in C$ is a cut vertex by (11) for $vy$. It must separate $p$ from $w$ in $G-y$. Otherwise any component after its removal missing $p,w$ and meeting $C$ would be contained in $C$, with no neighbor of $y$, contradicting connectivity of $G-v$. A component missing $p,w$ outside $C$ cannot be separated by $v$, as $v$ has no neighbors there. Thus every vertex of $C$ lies on every $p$ to $w$ path in $G-y$. A simple such path through $C$ must contain all of $C$ and has no chords, since a chord would bypass a vertex of $C$. Hence every vertex of $C$ has degree two in $G$, a contradiction.

If $|M_y|\ge2$, take distinct $p,q\in M_y$. All vertices of $S_y$ lie in one component of $G-\{p,y\}$ since $q$ joins all of them. Every other component must contain a $G$-neighbor of $p$, which by (11) must lie in $S_y$ or $M_y\setminus\{p\}$. Both sets are already in the first component, contradicting (11). If $M_y=\{p\}$ then $p$ has all $d-1$ other $H$-neighbors of $y$ as $H$-neighbors by (11), contradicting the value of $\lambda$.

It remains to treat $\lambda=d-2$. The graph induced by $N_H(x)$ at any vertex $x$ is a complete graph minus a perfect matching, so $d$ is even and at least four. Each neighbor $z$ has exactly one neighbor outside the closed neighborhood of $x$. For adjacent $z,z'$ in $N_H(x)$, they have $d-3$ common neighbors in the closed neighborhood of $x$, hence share their unique outside neighbor. The induced graph is connected, so this outside neighbor is the same for all $z$. Regularity and connectivity give $n=d+2$ and $H$ is complete multipartite with parts of size two.

In fact for any complete multipartite $H$ with all part sizes equal and at least two, (11) implies containment immediately. Between any two parts the $G$-edges are either all present or all absent. If $xz$ is such an edge, every $y$ in the part of $z$ must be adjacent in $G$ to $x$, for otherwise $z\notin N_H(y)$ contradicts (11). Repeating this from each $y$ towards the part of $x$ proves the assertion. The quotient on the parts is connected since $G$ is connected. Deleting one vertex from each of two different parts leaves all parts occupied and the graph connected, by completeness between adjacent parts of the quotient. This contradicts (11) for any missing edge, so $H\subseteq G$. $\square$

**Theorem 3.** Let $H$ range over a sequence of connected noncomplete arc-transitive simple graphs of degree $d$ with $\lambda_2(L_H)\ge\kappa d$ and $d/(\log n)^{28}\to\infty$, for a fixed $\kappa>0$. Then for all sufficiently large $n$, $H$ is determined by $P$ among all connected simple graphs. In particular this holds for each fixed $\epsilon>0$ under the single degree condition $d\ge\epsilon n$.

*Proof.* The hypotheses of Section 1 hold for $H$. Also $\lambda_2(L_H)>2$ implies 3-connectivity. Otherwise a nonzero mean-zero vector constant on each remaining component and zero on a cut of size at most two has Rayleigh quotient at most two. For $G$ sharing $P$, the containment lemma gives $H\subseteq G$. Thus $\lambda_2(L_G)\ge\lambda_2(L_H)$ and $\min_x d_G(x)\ge d$.

We claim $d_G(x)\le(3+o(1))d$ uniformly. Put $D=d_G(x)$ and use (5) with $Q=R_G(x,\cdot)$. The equation (9) remains valid, and the error terms admit the following slightly more precise form
$$
(1+o(1))\frac{d}{D}A_G(x,y)
=(1+o(1))A_H(x,y)+(1+o(1))dQ(y)
-(1+o(1))s_y+o(d/n).
\tag{13}
$$
Indeed the final term comes from multiplying the uniform additive error of (5) by $-d/n$, and each summand of $s_y$ is nonnegative. For every $z\in N_G(x)\setminus N_H(x)$ we have $Q(z)\ge (1-o(1))/D$, since $d/n\le d/D$. There are $D-d$ such vertices. The total remaining mass after reserving this lower bound for them is at most $d/D+o(1)$. Consequently every $s_y$ is at most $2d/D+o(1)$, since $|N_H(y)|=d$. For any $y\in N_H(x)$ equation (13) now gives $d/D\ge 1-2d/D-o(1)$ as claimed.

With reference degree $d$, bounds $a=1$, $b=3.1$ are valid for $G$ eventually. Since $2+8b/a<28$, the probability estimates apply also to $G$. The common matrix satisfies (1) of this note, so (7) yields $G=H$.

Finally the dense case implies the spectral condition. If $d\ge\epsilon n$ then the diameter $D_H$ is bounded since the closed neighborhoods of every third vertex along a shortest path are disjoint, giving $D_H\le3n/(d+1)$. For each ordered pair of vertices choose a uniformly random shortest path. In expectation the load on each undirected edge is the same by transitivity and at most $2nD_H/d$ by summing all lengths. Cauchy–Schwarz along the paths, summed over all pairs, gives for mean-zero $f$
$$
2n\|f\|_2^2=\sum_{i,j}(f_i-f_j)^2
\le (2nD_H^2/d)f^{\mathsf T}L_H f .
$$
Thus $\lambda_2(L_H)\ge d/D_H^2$, as required. $\square$

## Scope

The competing graph is unrestricted beyond being simple and connected. The hypotheses in Theorems 2 and 3 are on the target graph alone. The inverse rule on its own assumes a class of targets, and other graphs can agree with its input outside those classes. In particular the complete graph and the cycle have the same $P$ for each order at least four. The proofs do not settle the general classification or give effective numerical thresholds for the asymptotic conclusions.

## Small exact checks

Run `python3 -B verify_recovery.py` in this directory. The [checker](verify_recovery.py) evaluates the occupation formulas for $P$ and $LP$ by integrating killed kernels over time using rational inverse minors. It then compares the results with direct inclusion-exclusion for hitting probabilities as implemented in [verify_cuts.py](verify_cuts.py). It also tests the threshold (7) on selected small examples. As the [output](recovery.txt) shows, the rule already works for $K_{4,4}$, but fails for $K_{3,3}$. The checks illustrate the formulas and the need for a size qualification. The asymptotic results require no finite computation.
