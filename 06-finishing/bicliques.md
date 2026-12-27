# Large nearly complete bipartite subgraphs as an obstruction

**Theorem 8.** Fix $0<\epsilon,\kappa\le1$ and $\eta>0$, and put $\beta=\min(\kappa/8,\epsilon/100)$. Let $H$ range over a sequence of $d$-regular simple graphs with $n\to\infty$ satisfying
$$
d/(\log n)^3\to\infty,\qquad \lambda_2(L_H)\ge\kappa d.
$$
Assume both of the following.

* The endpoints of each edge have at most $(1-\epsilon)d$ common neighbors.
* For all sets $U,V'$ of vertices with $|U|,|V'|\ge\beta d$ we have
$$
\sum_{u\in U}|N_H(u)\cap V'|\le(1-\eta)|U|\,|V'|.
\tag{1}
$$

Then for all sufficiently large $n$, $H$ is determined by its finishing matrix among **all** connected simple graphs on the same labels.

The sets in (1) are allowed to overlap. Unlike [the small-codegree theorem](recovery.md), the first assumption only concerns adjacent pairs. Nonadjacent vertices may have identical neighborhoods. For example the hypotheses allow replacing every vertex of a regular graph satisfying strong spectral and codegree bounds by an independent set of identical copies, joining the sets completely along each original edge. We give a precise version below.

## 1. A low-degree row would have only identical-neighborhood neighbors

Let $G$ be connected and share $P$ with $H$. Use the notation and estimates of [Sections 1–3 of the few-triangles note](triangles.md) with $\zeta=(\log n)/d$. The following consequences do not use its small-triangle assumption. Fix $x$, write $D=d_G(x)$, $Q=R_G(x,\cdot)$, $J_x=N_H(x)$, $M=J_x\setminus N_G(x)$, $r=d-|M|$. Put
$$
\rho(x,z)=|J_x\setminus N_H(z)|/d,\qquad
\sigma=\sum_z Q(z)\rho(x,z),\qquad \theta=\zeta(\sigma+\zeta).
$$
We have $D\le(3+o(1))d$. For $w\ne x$ the row identity is
$$
\alpha A_G(x,w)=A_H(x,w)+d m_w Q(w)
-\sum_{z\sim_H w}m_z Q(z)+e_w,
\tag{2}
$$
where $m_z=1+O(\zeta)$, $\alpha=(1+O(\zeta))d/D$, and $\max |e_w|=O((\log n)/n)$. For each $y\in M$ we have
$$
Q(V\setminus N_H(y))=O(\theta),\qquad
\alpha r=d\sigma+d\sum_{w\in J_x}m_w Q(w)+O(d\theta).
\tag{3}
$$
For clarity, (2) first gives $Q(V\setminus N_H(y))=O(\zeta)$ using $Q(y)\ge0$. In the proof of (9)–(11) of the few-triangles note, retain $\sigma$ as a variable, using only this initial bound and the definition of $\theta$. This gives
$$
\sum_z Q(z)|m_z-1|=O(\theta),\quad
|e_y|=O(\theta),\quad \sum_{w\ne x}|e_w|=O(d\theta).
$$
The proof of these bounds does not need $d\theta=o(1)$. Applying (2) again at $y$ and summing (2) over $J_x$ gives precisely (3).

Call $x$ low if $D<\epsilon d/8$, and high otherwise. For a low vertex $M$ is nonempty, and by summing the first inequality of (3) over $M$,
$$
d\sigma=\sum_{y\in J_x}Q(V\setminus N_H(y))\le r+O(d\theta).
$$
It follows that $\sigma\le(1+O(\zeta))r/d+O(\zeta^2)$. The first hypothesis of the theorem gives $\rho(x,w)\ge\epsilon$ for all $w\in J_x$, so $Q(J_x)\le\sigma/\epsilon$. Thus the second estimate in (3) yields
$$
\alpha r\le(1+1/\epsilon+o(1))r+O(d\zeta^2).
$$
Since $\alpha\ge(1-o(1))8/\epsilon$ and $d\zeta^2=o(1)$, we have $r=0$ eventually. In particular $\theta=O(\zeta^2)$, so $d\theta=o(1)$.

For any low vertex $x$, each $z\in N_G(x)$ must now belong to $N_H(y)$ for every $y\in J_x$. Otherwise $Q(z)=O(\theta)$ by (3), so (2) at $w=z$ would give $\alpha\le O(d\theta)+o(1)=o(1)$, a contradiction. Thus $J_x\subseteq N_H(z)$, and equality follows by regularity. We have proved
$$
N_G(x)\subseteq T_x:=\{z:N_H(z)=N_H(x)\}
\quad\text{whenever }x\text{ is low}.
\tag{4}
$$
The set $T_x$ has size less than $\beta d$ by (1) with $V'=J_x$.

## 2. High vertices retain most edges

If $x$ is high then $\alpha\le9/\epsilon$ for large $n$. By (2) and $Q(x)=0$, we have $\max_z Q(z)\le 12/(\epsilon d)$. Suppose $|M|\ge\beta d$. Define
$$
U=\{z: |M\setminus N_H(z)|\le\sqrt\zeta\, |M|\}.
$$
By the initial estimate before (3),
$$
\sum_z Q(z)|M\setminus N_H(z)|=\sum_{y\in M}Q(V\setminus N_H(y))=O(\zeta |M|).
$$
Thus $Q(U)=1-O(\sqrt\zeta)$, so $|U|\ge \epsilon d/24>\beta d$ for large $n$. The sets $U,M$ contradict (1), since $\sqrt\zeta<\eta$. We have shown that each high vertex has fewer than $\beta d$ missing edges and hence more than $(1-\beta)d$ shared edges.

## 3. Excluding low vertices by a cycle

If every vertex were low, (4) and connectivity of $G$ would make all $H$-neighborhoods identical. Thus at least one high vertex exists. No low vertex has any shared edge. The graph of shared edges induced on the high vertices consequently has minimum degree at least $(1-\beta)d$. It contains a simple cycle $C$ of length at least $(1-\beta)d$. Indeed an endpoint of a longest path has all its neighbors on the path, and the farthest such neighbor closes a cycle.

Suppose that $x$ is low. Every permutation of $T_x$ fixing its complement preserves $H$ since the vertices have identical neighborhoods and are pairwise nonadjacent. Hence for each $y\notin T_x$, the value $P_{zy}$ is constant as $z$ ranges over $T_x$. By (4) this gives $(L_G P)_{xy}=0$. Since the off-diagonal entries of $P$ are positive, $G-x$ is connected and the [path identity](cuts.md) implies that $y$ is a cut vertex of $G-x$.

For each $y\in C\setminus T_x$ choose a component of $G-\{x,y\}$ disjoint from $C\setminus\{y\}$. This is possible since the latter set is connected. The chosen component contains some $z_y\in N_G(x)$, by connectivity of $G-y$. All paths in $G-x$ from $z_y$ to the cycle first meet it at $y$. Therefore the vertices $z_y$ for distinct $y$ are distinct. This gives
$$
d_G(x)\ge |C|-|T_x|\ge (1-2\beta)d,
$$
contrary to the definition of a low vertex.

Thus all vertices are high. The maximum degree of the deleted-edge graph is less than $\beta d$, so $\lambda_2(L_G)\ge(\kappa-2\beta)d$ by its quadratic form. The degrees of $G$ are between $(1-\beta)d$ and $(3+o(1))d$. [Theorem 4](precise.md) now gives $G=H$ eventually. $\square$

## 4. An example with many repeated neighborhoods

Take a sequence of $D$-regular graphs on $m$ vertices with $D/m\le1-c$ for a fixed $0<c<1$, with the adjacency operator having norm $o(D)$ on $\mathbf1^\perp$ and all adjacent codegrees at most $(1-c/2)D$. Replace each vertex by $s$ independent copies as described above, where $s$ may grow with $m$. Suppose $d=sD$ satisfies the growth assumption for $n=sm$. The new adjacency matrix is the original adjacency matrix tensored with the $s$ by $s$ all-ones matrix. Its restriction to $\mathbf1^\perp$ has norm $o(d)$ and its adjacent codegrees are at most $(1-c/2)d$. Thus one may take $\kappa=1/2$ and $\epsilon=c/2$ for large $m$.

For $|U|,|V'|\ge\beta d$ the edge sum in (1) is at most
$$
\frac{d}{n}|U|\,|V'|+o(d)\sqrt{|U|\,|V'|}
\le (1-c/2)|U|\,|V'|
$$
by projecting the two set indicators off the constant eigenvector. This verifies (1), even though two distinct copies of the same vertex have the maximum possible codegree $d$.
