# A connected sparse complement

**Theorem 7.** Let $H$ be the complement of a connected $t$-regular simple graph $F$ on $n$ vertices with
$$
t=o(n/\log n),\qquad n\to\infty .
$$
For all sufficiently large $n$, the finishing matrix of $H$ determines $H$ among **all** connected simple graphs on the same labels.

The complement need not be an expander. For instance it may be a cycle, a connected cubic graph, or a connected regular graph of degree $\lfloor n^{2/3}\rfloor$ when the parameters admit one. An argument with three edge colors will turn a local probability estimate into a global degree bound.

## 1. A missing edge forces a neighborhood inclusion

Write $d=n-1-t$. On the subspace orthogonal to the constants we have $L_H=nI-L_F$, so $\lambda_2(L_H)\ge n-2t$ by the quadratic form. Thus $H$ is connected and satisfies the hypotheses for the local comparison in [Section 1 of the few-triangles note](triangles.md). That section uses no restriction on triangles.

Let $G$ be a connected graph sharing $P$ with $H$. We use (1), (5) and (6) of that note with $\zeta=(\log n)/d$. Recall the notation for a fixed row $x$. Put $c_i=-(L_H P)_{ii}$, $m_i=c_x/c_i$, $E=R_H-(J-I)/(n-1)$, $Q=R_G(x,\cdot)$ and $D=d_G(x)$. For each $w\ne x$,
$$
\alpha A_G(x,w)=A_H(x,w)+d m_w Q(w)
-\sum_{z\in N_H(w)}m_z Q(z)+e_w,\quad
\alpha=(1+O(\zeta))d/D .
\tag{1}
$$
Here $Q$ is a probability distribution with $Q(x)=0$, all $m_z=1+O(\zeta)$, and $e_w=O((\log n)/n)$.

We first show that $Q(w)\ge c/D$ on **every** $G$-edge $xw$, for some fixed $c>0$. If $D\le d/2$ this follows from $\alpha-1-O((\log n)/n)\ge d/(3D)$ for large $n$, using (1). If $D>d/2$, the same equation gives $\max Q=O(1/d)$. Since each $N_H(w)$ omits only $t+1=o(d)$ vertices, the sum over $N_H(w)$ on the right hand side is $1+o(1)$ uniformly. Thus $d m_w Q(w)\ge\alpha-o(1)$ on $G$-edges, proving the lower bound.

Suppose now that $xy$ is an $H$-edge missing from $G$. Set
$$
B=N_H(y),\qquad \tau=Q(V\setminus B),\qquad
\rho(x,z)=|N_H(x)\setminus N_H(z)|/d.
$$
Equation (1) gives $\tau=O(\zeta)$. We have $\rho(x,z)\le(t+1)/d=o(1/\log n)$ for all $z$. Thus for
$$
\sigma=\sum_z Q(z)\rho(x,z),\qquad \theta=\zeta(\sigma+\zeta)
$$
we have $d\theta=o(1)$. The estimates (9)–(11) in [Section 3 of the few-triangles note](triangles.md) only require $\tau=O(\zeta)$ and the stated definition of $\sigma$. They give
$$
\sum_z Q(z)|m_z-1|=O(\theta),\qquad |e_y|=O(\theta).
$$
For clarity, the second bound uses that for $z\in B\setminus\{x\}$ both $A_H(x,y)$ and $A_H(z,y)$ equal one. Hence the adjacency difference drops out of the local comparison at column $y$. The other vertices have total mass at most $\tau$. No estimate on common neighbors is otherwise used here. Applying (1) again at $w=y$ gives $\tau=O(\theta)=o(1/d)$. Since every $G$-neighbor has $Q$-mass at least $c/D$ and $D\le n-1$, we have proved
$$
xy\in E(H)\setminus E(G)\quad\Longrightarrow\quad
N_G(x)\subseteq N_H(y),\qquad N_G(y)\subseteq N_H(x).
\tag{2}
$$

## 2. The three colors

Color the edges of the complete graph as follows.

* Red consists of the edges of $F$, including any that also belong to $G$.
* Blue consists of the edges shared by $G$ and $H$.
* Green consists of the edges of $H$ missing from $G$.

There is no triangle with all three colors by (2). Also (2) applies to red edges of $G$ as well as blue edges when considering the neighbors of an endpoint of a green edge.

We give the short special case of [Gallai's coloring principle](https://mathworld.wolfram.com/GallaiColoring.html) needed here. In a complete graph on at least two vertices with three available colors and no triangle of three colors, some color has a disconnected spanning graph. To prove this, observe first that every component of a single color has all edges to any fixed outside vertex in one common color. Indeed that outside vertex sees the same color at the two ends of each edge of the component, and one may follow paths. In particular edges between two distinct components of the same color all have one color.

Use induction on the order, starting at two vertices. If all three colors are connected, remove a vertex $v$. By induction some color, say red, has at least two components on the remaining vertices. Every component must have a red neighbor of $v$. A blue neighbor of $v$ forces all edges from its component to the other components to be blue, by using one red neighbor of $v$ in each other component. A green neighbor of $v$ forces the analogous green edges. These requirements conflict whether the two neighbors lie in the same component or in distinct ones. This proves the principle.

We next show that blue is connected. If it has several components, the edges between any two of them are all red or all green. In the quotient on blue components, join two components when there is an actual $G$-edge between them. This quotient is connected. Any such edge is red. For two components $C,D$ joined in the quotient, the colors of their edges to every third component must be identical. Otherwise a red edge of $G$ between $C,D$ and a vertex in the third component give a green edge and a red edge contradicting (2). Thus $C,D$ have equal closed neighborhoods in the graph of red pairs of components. By connectivity of the quotient, all these closed neighborhoods are identical. Every pair of components is then red, contradicting connectivity of $H$.

Red is connected by hypothesis. The coloring principle therefore shows that green is disconnected. For any green component $C$, connectivity of red gives an exterior vertex with a red edge to $C$. All its edges to $C$ are red by the component observation, so $|C|\le t$. Consequently at most $t-1$ edges at any vertex of $H$ are missing from $G$.

In particular $G$ has minimum degree at least $n-2t$ and
$$
\lambda_2(L_G)\ge\lambda_2(L_H)-2(t-1)\ge n-4t+2
$$
by bounding the norm of the Laplacian of the deleted edges. Now $G$ and $H$ both satisfy [Theorem 4](precise.md) with reference degree $n$. They coincide for all sufficiently large $n$, proving Theorem 7. $\square$

## 3. Disconnected cases

**Corollary.** Theorem 7 also holds when $F$ has at least one edge and its connected components are all isomorphic to one another. This includes disjoint unions of identical connected regular graphs even if their vertices are in different automorphism orbits.

*Proof.* We may assume there are at least two components. Every component has size at least two by regularity and the presence of an edge. The argument for (2) and the absence of a triangle of three colors did not require connectivity of $F$. Consequently $G$ has either all edges or no edges between each pair of components of $F$, by the single-color component observation. The quotient on those components is connected since $G$ is connected.

Fix a vertex $y$ in component $B$. Because the components are isomorphic and can be exchanged by automorphisms of $H$ fixing $B$ pointwise, the minimum of $P_{xy}$ over $x\notin B$ is attained in every component outside $B$. Suppose a component $A$ has no $G$-edge to $B$. Choose $x\in A$ attaining that minimum. All its $G$-neighbors are outside $B$, giving $(L_GP)_{xy}\le0$. On the other hand $G-\{x,y\}$ is connected since all components remain occupied and the connected quotient has complete links. Therefore $(L_GP)_{xy}>0$ by the path identity. This contradiction proves that every cross-component edge is present.

In particular $G$ contains the complete balanced multipartite graph on these components as parts. Its minimum degree and Laplacian gap are at least $n/2$, since the largest part has size at most $n/2$ and the complement consists of disjoint cliques. Theorem 4 again gives $G=H$ eventually. $\square$

The exclusion of an edgeless $F$ matters. An edgeless complement gives a complete target, whose finishing matrix agrees with that of the cycle.

**Corollary.** The same conclusion holds for disconnected regular $F$ of degree $t=o(n/\log n)$ if every component has order at least $\epsilon n$ for a fixed $\epsilon>0$, even when the components are not isomorphic.

*Proof.* As above, the components of $F$ give a connected quotient $Q$ for $G$ with complete links on every quotient edge. Write $C_i$ for its parts and $s_i=|C_i|$. For a vector $f$ of sum zero let $a_i$ be its mean on $C_i$. Summing over the complete links gives
$$
f^{\mathsf T}L_G f\ge
\sum_{ij\in E(Q)}s_i s_j(a_i-a_j)^2
+\sum_i\Big(\sum_{j\sim_Q i}s_j\Big)\sum_{x\in C_i}(f_x-a_i)^2 .
$$
The second term bounds the squared within-part deviations times $\epsilon n$. The first term is at least $\epsilon^2 n^2\sum_{ij\in E(Q)}(a_i-a_j)^2$. The quotient has at most $1/\epsilon$ vertices. Cauchy–Schwarz along a path joining the largest and smallest means therefore gives
$$
\sum_i s_i a_i^2\le n(\max_i a_i-\min_i a_i)^2
\le(n/\epsilon)\sum_{ij\in E(Q)}(a_i-a_j)^2,
$$
since the weighted mean is zero. Combining the inequalities yields $\lambda_2(L_G)\ge\epsilon^3 n$, and the minimum degree is at least $\epsilon n$. Theorem 4 applies again. $\square$

## 4. Small exact check

Run `python3 -B verify_closure.py` to test the combinatorial implication in Section 2. The [checker](verify_closure.py) examines every labelled pair $H,G$ of connected graphs through order five satisfying (2), without any regularity assumption and without requiring that the finishing matrices agree. It verifies connectivity of the blue graph and, whenever $F$ is connected, the bound $\Delta(F)$ on the size of each green component. The [output](closure.txt) includes cases with nonempty green edge sets. The proof uses no finite computation.
