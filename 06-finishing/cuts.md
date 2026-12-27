# What a finishing matrix determines beyond trees

Let $`P_{xy}`$ denote the probability that the last new vertex seen by a
simple random walk from $x$ is $y$. The walk visits $x$ at time zero.
We address [Philip Weiss's MathOverflow question 519774](https://mathoverflow.net/questions/519774)
about this matrix for finite connected simple graphs on at least two
vertices. [Brendan McKay’s comment](https://mathoverflow.net/questions/519774#comment1357447_519774) records the symmetry
$LP=P^T L$ for the graph Laplacian $L$. The proof below also identifies
the off-diagonal support of this product.

**Earlier public results.** McKay credits the symmetry to Astra. The DA36 discussion records the [off-diagonal support](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8085889961), [rank](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086454346), [first entrance law](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086910027) and [cut-edge formula](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099449801). See also [Ranbaixin's harmonic-extension argument](https://github.com/Ranbaixin/lean-m519774-14660680). We retain the derivations for the results that depend on them.

**Reconstruction theorem.** From the labelled matrix $P$ alone one can recover

1. the set $C$ of cut vertices and its complement $B$,
2. all edges with at least one endpoint in $C$, and
3. the entire graph if $|B|\le 3$, even when the competing graph is arbitrary.

In particular, any two connected graphs with the same labelled matrix
can differ only in edges internal to $B$. The algorithm commutes with
relabeling, so it applies to equality up to simultaneous row and column
permutation. Within the class where $B$ is independent, the second conclusion
already gives full reconstruction. This class contains all trees of order
at least three as well as graphs with cycles, such as a cycle with one
leaf at each vertex.

## 1. From finishing probabilities to hitting probabilities

A walk covering all vertices except $y$ without entering $y$ is possible
exactly when the deletion of $y$ is connected. In particular the zero
columns of $P$ are exactly $C$. We will use the fact that **every component
of $G-c$ contains a member of $B$**, for each $c\in C$. Indeed, root a
spanning tree at $c$. Starting from a vertex of the component and moving
down the tree leads to a leaf in that component, and a spanning-tree leaf
is not a cut vertex of $G$.

Write $Q=P[B,B]$. For $b\in B$ let
$`H_{vb}=\Pr_v(X_{\tau_B}=b)`$, where $`\tau_S`$ is the first hitting time of
a set $S$, including time zero. The last new vertex belongs to $B$, and
no element of $B$ has been seen before $`\tau_B`$. Hence the strong Markov
property yields

```math
P[V,B]=H Q.
```

To see why $Q$ is invertible, let $Z=LP$, with $L$ the degree matrix
minus the adjacency matrix. For distinct $x,y$,

```math
Z_{xy}=d_x\Pr_x\big(\text{the walk visits all of }V\setminus\{x\}
\text{ before returning to }x,\text{ with }y\text{ last}\big).
```

Indeed, couple the walk after its first step with a fresh walk from that
neighbour. The only difference is that $x$ is already marked in the
original walk. The extra event that gives a finish at $y$ occurs exactly
when the fresh walk sees every other vertex, ending with $y$, before
hitting $x$. Summing over paths stopped at the first $y$ gives symmetry
by reversal, since after multiplying by $`d_x`$ the weight of each path
is the product of reciprocal degrees at its internal visits, with
multiplicity. The row sums vanish. For order at least three,

```math
Z_{xy}>0\quad\Longleftrightarrow\quad
x,y\in B\ \text{ and }\ G-\{x,y\}\text{ is connected}.
```

Necessity follows from the interior of the path and from reversal.
For sufficiency, each endpoint has a neighbour in the remaining graph,
since it is connected after deleting the other endpoint. Use a walk in
the remaining graph covering all its vertices between those neighbours.
For order two the only off-diagonal pair has positive weight directly.

The positive off-diagonal entries connect $B$. When $C$ is nonempty,
fix $c\in C$. Any two vertices of $B$ in different components of $G-c$
give such an entry. Removing one non-cut vertex from either component
leaves every other vertex there connected to $c$. Thus removing both
still leaves a connected graph.

For completeness the same connectivity assertion holds if $C$ is empty.
The leaves of any spanning tree form a clique in the positive support,
and every $b\in B$ is a leaf of some spanning tree, by taking a tree of
$G-b$ and attaching $b$. Any two spanning trees can be joined by successive
edge exchanges, adding a desired edge and deleting a non-desired edge
on the resulting cycle. In one exchange only the two endpoints of the
added edge can cease to be leaves. If two consecutive leaf sets are
disjoint, the first tree therefore has just two leaves and is a path.
The added edge closes a spanning cycle, whose consecutive pairs all
belong to the positive support. Otherwise consecutive cliques overlap.

Consequently $Z[B,B]$ has only constant vectors in its kernel, by the
maximum principle. If $Qv=0$ then $P[V,B]v=0$, so $Z[B,B]v=0$ as well.
Since $Q$ has row sums one, this forces $v=0$. We have recovered

```math
H=P[V,B]Q^{-1}.
```

## 2. Recovering every edge incident to a cut vertex

Suppose $C$ is nonempty. Define a matrix indexed by $C$ by

```math
T_{vc}=\min_{b\in B:\ H_{cb}>0}\frac{H_{vb}}{H_{cb}}.
```

We claim that $`T_{vc}=\Pr_v(\tau_{\{c\}}<\tau_B)`$. For $v=c$ both
sides equal one. Otherwise split the walk at the first visit to $c$ or
$B$. For every $b$,

```math
H_{vb}=\Pr_v(\tau_{\{c\}}<\tau_B) H_{cb}
+\Pr_v(\tau_B<\tau_{\{c\}}, X_{\tau_B}=b).
```

This gives a lower bound for each ratio. Choose a component of $G-c$
not containing $v$ and take a path from $c$ into it up to the first
vertex $b$ in $B$. Then $`H_{cb}>0`$ and the second term vanishes.
This is why taking the minimum works even if some hitting probabilities
are zero.

Let $`R=(L[C,C])^{-1}`$ and $`D=\operatorname{diag}(R_{cc}:c\in C)`$.
The inverse exists since the energy of any nonzero vector supported on
$C$ is positive. The column $`R_{*,c}/R_{cc}`$, extended by zero on $B$,
is harmonic on $`C\setminus\{c\}`$ with value one at $c$. Uniqueness
for the Dirichlet problem gives $`T=RD^{-1}`$. The first-hit functions
also solve $L[C,C] H[C,B]=A[C,B]$, with $A$ the adjacency matrix.
Therefore

```math
T^{-1}=D L[C,C],\qquad T^{-1} H[C,B]=D A[C,B].
```

The off-diagonal **negative** entries of the first matrix recover the
edges within $C$. The **positive** entries of the second recover all
edges from $C$ to $B$. No normalization is required.

## 3. The residual problem and the case of at most three non-cut vertices

Observe the successive distinct vertices of $B$ visited by the walk,
suppressing immediate repeats. This gives a chain on $B$ whose transition
probabilities are proportional in each row to the symmetric conductances

```math
w_{ij}=A_{ij}+k_{ij},\qquad
k_{ij}=\sum_{c\in C} A_{ic}H_{cj},\qquad i\ne j.
```

Indeed, on leaving $i$ one attempt reaches $j$ as the next member of $B$
with probability $`w_{ij}/d_i`$. Attempts that return to $i$ are repeated.
The indirect term is known by Section 2 and symmetric since
$H[C,B]=R A[C,B]$. The support of $w$ is connected, by tracing paths in
$G$. This chain has finishing matrix $Q$.

For $|B|=2$ its next distinct state is forced. For $|B|=3$, the probability
of jumping from $i$ to $j$ is precisely $`Q_{i\ell}`$, with $\ell$ the
third state. Thus in both cases we recover the transition matrix $J$.
Symmetry determines $w$ up to a single positive factor. In fact, if
$`r_i=\sum_{j\ne i}w_{ij}`$, then
$`r_j/r_i=J_{ij}/J_{ji}`$ along every support edge.

If $C$ is empty in these cases, the graph is just an edge or triangle.
Otherwise $G[B]$ is disconnected, since $B$ meets every component of
$G-c$ for a cut vertex $c$. At least one positive trace edge is
therefore absent in $G[B]$. Choose any proportional copy $w^0$ of the
recovered conductances. From $`w_{ij}\ge k_{ij}`$ and equality at that
absent edge we get the exact scale

```math
w=\left(\max_{i<j:\ w^0_{ij}>0} \frac{k_{ij}}{w^0_{ij}}\right)w^0 .
```

Subtracting $k$ now recovers every remaining edge. This proves the theorem.

For larger $B$ the argument still reduces the question to recovering
the unknown zero-one terms in $w$ from $Q$. Determining that reduced
chain up to scale would suffice whenever $C$ is nonempty. The general
uniqueness question remains open here.

## 4. Exact check

Run `python3 verify_cuts.py`. It uses rational arithmetic and the Python
standard library. It obtains $P$ independently via inclusion-exclusion,
summing the probabilities of hitting $y$ first in $S$ with signs
$`(-1)^{|S|-1}`$ over sets $S$ containing $y$. On each trajectory the sum
is one if no vertex is discovered later than $y$ and zero otherwise.
First-hit probabilities are computed by solving Dirichlet systems.

The test checks symmetry and support of $LP$, recovery of the cut vertices
and their incident edges, and full recovery when $|B|\le3$. The default
run covers all 771 connected labelled simple graphs of orders two through
five, including 273 full recoveries in the small-boundary regime. Four
additional examples of order seven exercise disconnected cut subgraphs
and cycles. The optional flag `--max-n 6` also runs all 26,704 connected
labelled graphs of order six. The extended run passed on 27,475 graphs in
all, with 2,553 full recoveries in the small-boundary regime.

The [extended verification log](verification_long.txt) gives the counts by order. When one of the graphs is a tree, [the analysis of added edges](extension.md) gives further restrictions.
