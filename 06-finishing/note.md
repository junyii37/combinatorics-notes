# Reconstructing a tree from its random-walk finishing matrix

Philip Weiss asks in [MathOverflow 519774](https://mathoverflow.net/questions/519774)
whether two nonisomorphic finite connected simple graphs can have the same
finishing matrix, apart from complete graphs and cycles. The latter two
families give the uniform off-diagonal case characterized by
[Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505).
The following result concerns the class of trees. All walks below are
simple random walks. A starting vertex counts as visited at time zero.

The [DA36 discussion](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8087306350) and [Ranbaixin](https://github.com/Ranbaixin/lean-m519774-14660680) also give tree-against-tree reconstruction. The [later argument here](README.md) considers general connected competitors as well.

**Theorem.** Given the labelled matrix $P$ of a tree $T$ on $n\ge 2$
vertices, where $`P_{xy}`$ is the probability that $y$ is the last vertex
discovered by a walk from $x$, one can recover the labelled edge set of
$T$. In particular two trees with the same matrix up to simultaneous
permutation are isomorphic, and $\operatorname{Aut}(P)=\operatorname{Aut}(T)$.

The proof reconstructs the components of every single-vertex deletion
directly from ratios of hitting probabilities. It does not need branch
lengths or an assumption that degree-two vertices have been suppressed.

The first-step comparison below is related to the last and penultimate
visit decomposition in [Buchanan, Horn and Rombach, Lemma 1](https://arxiv.org/pdf/2209.08079#page=2).
[Gernandt and Rohleder, Theorem 3.4](https://arxiv.org/pdf/2002.03670#page=5)
study tree recovery from boundary Dirichlet-to-Neumann data. Here the
observations are last-visit probabilities for every starting vertex.

## 1. Recovering first hits from last hits

The case $n=2$ has only one possible edge. Assume $n\ge 3$.
Write $B$ for the leaves and $C$ for the other vertices.
An internal vertex cannot be last because visiting all the other
vertices requires crossing between different components of its deletion.
For any leaf $b$ and start $x\ne b$, the walk can follow a prescribed
walk covering the connected tree $T-b$ and then enter $b$, with positive
probability. Thus $B$ is exactly the set of nonzero columns of $P$.

Let $Q=P[B,B]$, write $`\tau_D`$ for the first hitting time of $D$,
and put $`H_{xb}=\Pr_x(X_{\tau_B}=b)`$. Every $`H_{cb}`$ for $c\in C$,
$b\in B$ is positive by the simple path from $c$ to $b$.
Before $`\tau_B`$ no leaf has been visited, and the order of leaf
discoveries alone determines the final vertex. The strong Markov property
therefore gives

```math
P[V,B]=H Q.
```

**Invertibility of $Q$.** For each leaf $a$ let $`u_a`$ be its neighbour
and take the difference of two rows, restricted to $B$,

```math
D_{a,*}=P_{a,B}-P_{u_a,B}.
```

A walk started at $a$ immediately steps to $`u_a`$. Couple the remaining
walk with one started at $`u_a`$. The first walk simply has $a$ already
marked, so for $b\ne a$, $`D_{ab}`$ is the probability from $`u_a`$ that
$a$ is last and $b$ is penultimate **among the leaves**, in order of
first visits. This probability is positive. Cover $`T-\{a,b\}`$, then
go to $b$ and finally to $a$. The initial tree here can be a single
vertex.

The rows of $D$ sum to zero and all off-diagonals are strictly positive.
If $Dv=0$ for a real vector $v$, a maximum coordinate is a strictly
weighted average of the others, so $v$ is constant. If $Qv=0$, the
factorization gives $P[V,B]v=0$, hence $Dv=0$. But $Q$ fixes the
all-ones vector, so $v=0$. This proves invertibility and gives the
explicit recovery formula

```math
H=P[V,B]Q^{-1}.
```

## 2. Recovering every vertex cut

Fix $c\in C$ and $`x\in C\setminus\{c\}`$. Split the first-leaf
distribution at the first hit of $c$. With $`\tau_c=\tau_{\{c\}}`$,

```math
\frac{H_{xb}}{H_{cb}}
=\Pr_x(\tau_c<\tau_B)
+\frac{\Pr_x(\tau_B<\tau_c,\ X_{\tau_B}=b)}{H_{cb}}.
```

The second term is positive precisely when $x$ and $b$ lie in the same
component of $T-c$. In that case the path from $x$ to $b$ avoids $c$
and has no leaf before its endpoint. Every component of $T-c$ contains
a leaf of $T$, and there are at least two components. Consequently
the minimum over $b$ equals the first term, and

```math
\left\{b\in B:
\frac{H_{xb}}{H_{cb}}>\min_{a\in B}\frac{H_{xa}}{H_{ca}}\right\}
```

is exactly the set of leaves in the component of $x$.

On $`V\setminus\{c\}`$, join each internal $x\ne c$ to the leaves in
this displayed set in an auxiliary graph. Each component of $T-c$
containing internal vertices becomes a connected complete bipartite
graph. A component consisting of a single leaf remains isolated.
Thus the auxiliary connected components recover the whole partition,
including when $c$ is the only internal vertex.

## 3. Recovering the edges

Two different vertices $x,y$ are adjacent if and only if no third
vertex $c\in C$ separates them. Indeed, the edge itself survives any
such deletion, whereas a path of length at least two has a separating
internal vertex. This proves the theorem. All operations commute with
relabeling, so every simultaneous row and column symmetry preserves
edges. The reverse inclusion follows by relabeling the walk.

## 4. Finite check and scope

Run `python3 verify.py` (standard library only). The script builds the
unlabelled trees successively by adding one leaf and identifying equal
rooted-parenthesis minima. It computes $P$ **without** the leaf reduction.
For each connected proper visited set $S$, the first-step equations use
the full degree matrix minus the adjacency matrix restricted to $S$.
A step outside $S$ either completes the cover or leads to a known larger
visited set. These systems are nonsingular since the walk exits every
proper subset almost surely. Exact rational elimination and the
reconstruction above recover every labelled edge on all 200 unlabelled
trees of orders 2 through 10. The finite run is a check on the argument.

The theorem assumes both graphs being compared are trees. By itself it
does not preclude a graph containing a cycle from sharing a tree's
matrix, and it does not settle the general MathOverflow question.

For an arbitrary comparison graph, [recovery of edges incident to cut
vertices](cuts.md) reduces the problem to adding edges between leaves.
[Restrictions on such additions](extension.md) give uniqueness among
all connected simple graphs for trees with at most fifteen leaves.
