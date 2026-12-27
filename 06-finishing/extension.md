# Restrictions on adding edges between leaves

**Update.** The [full tree theorem](README.md) uses the seven-vertex check in Section 5 below. The [separate enumeration](certificate.md) extends that check to order ten.

This supplementary argument concerns a tree $T$ of order at least three
with leaves $B$, and a graph $G=T+F$ obtained by adding a simple graph
$F$ on $B$. In this note $F$ includes its isolated vertices. We assume
$`P_G=P_T=P`$ and derive necessary conditions. The [cut-vertex reconstruction theorem](cuts.md) shows why this covers
every connected simple graph with the same matrix as $T$. Every
internal vertex of $T$ is a cut vertex, and every tree edge has an
internal endpoint. Thus $G$ has exactly the same edges incident to
internal vertices. The remaining pairs are pairs of leaves, all
nonadjacent in $T$. This gives $G=T+F$.

**Proposition.** Every added edge must join leaves with the same parent.
If $F$ has any edges, then every leaf must be incident to an added edge.
Moreover no connected component of $F$ of size at least two can have
a vertex adjacent to all the other vertices of that component.

The first assertion uses that each internal vertex $c$ of $T$ is still
a cut vertex of $G$. This follows from the common matrix, since in any
connected graph a column vanishes exactly at a cut vertex. A non-cut
vertex can be left to the end by covering its connected complement
first.

## 1. An identity and a constancy test

For a finite connected graph with Laplacian $L$ the matrix $LP$ is
symmetric, an identity reported by Brendan McKay in a comment to
[MathOverflow 519774](https://mathoverflow.net/questions/519774).
Here is a proof. For each nonempty $A\subseteq V$, let $`U_A(x,y)`$ be
the probability that the first member of $A$ seen from $x$ is $y$,
with zero columns off $A$. Inclusion-exclusion gives

```math
P=\sum_{\varnothing\ne A\subseteq V}(-1)^{|A|-1}U_A .
```

Indeed for a fixed $y$ one excludes the events that some other vertex
first appears after $y$. The matrix $`LU_A`$ is zero outside $A\times A$,
by harmonicity and the zero columns. On that block it is the symmetric
Schur complement $`L_{AA}-L_{AD}L_{DD}^{-1}L_{DA}`$ for $D=V\setminus A$,
with the second term omitted for empty $D$. The inverse exists because
a vector vanishing on $A$ can have zero Dirichlet energy only if it
vanishes everywhere.

Subtract the identities for $T$ and $G$. With $`L_F`$ extended by zero
on internal vertices, $`L_F P`$ is symmetric. For every union $E$ of
components of $F$, $`L_F\mathbf 1_E=0`$, hence $`L_F P\mathbf 1_E=0`$.
Consequently

```math
p_x(E)=\sum_{y\in E} P_{xy}
```

is constant for $x$ in any one component of $F$.

## 2. Edges between different parents are impossible

Suppose $ab$ is added and the parent $c$ of $a$ is not the parent of
$b$. Since $G-c$ is disconnected, take $E$ to be the leaves in a
component of $G-c$ disjoint from $a,b$. This is a nonempty union of
components of $F$, and also a union of the leaf sets of branches of
$T-c$. In the tree, the branch through $a$ consists of $a$ alone.
Write $D$ for the branch through $b$, with neighbour $d$ of $c$, and
$R$ for all remaining branches outside $`E,D,\{a\}`$.

Run the walk on $T$ by independent rate-one Poisson clocks on the
outgoing edges at $c$. Each ring triggers an independent excursion
along its edge and back to $c$, with the clocks frozen during the
excursion. Reading rings in order gives exactly the simple walk,
because the next edge is uniform. In this artificial time, let
$`F_E,F_D,F_R`$ denote the distribution functions of the times to
cover the respective leaf sets from $c$. They are independent across
the three sets, and an empty set has distribution function one for
$t\ge 0$. Let $`F_D^b`$ include an additional initial walk from $b$ to
$c$ before the clocks start. Then

```math
p_a(E)=\int_0^\infty F_R(t)F_D(t)\,dF_E(t),
\qquad
p_b(E)=\int_0^\infty F_R(t)(1-e^{-t})F_D^b(t)\,dF_E(t).
```

The completion time of the nonempty set $E$ is finite, positive and
continuous in distribution, so there are no ties across branches.

For $t>0$ we have $`F_D(t)<(1-e^{-t})F_D^b(t)`$. To see this, put
$N\sim\mathrm{Poisson}(t)$. Covering $D$ requires $N\ge 1$. The
initial walk from $b$ necessarily hits $d$ before $c$, so its suffix
from $d$ supplies a full independent excursion in $D$. The number
$1+N$ strictly stochastically dominates $N$ conditioned on $N\ge 1$.
Indeed on $k=1,2,\ldots$ the ratio of their probability masses is
$`k(1-e^{-t})/t`$, strictly increasing from below one to above one.
The chance of covering $D$ in $k$ excursions is nondecreasing in
$k$, is less than one at $k=1$ because $d$ can step straight back,
and tends to one. This proves the strict inequality.

Since $`F_R(t)>0`$ for every $t>0$, we obtain $`p_b(E)>p_a(E)`$, contradicting
Section 1.

## 3. A single unchanged leaf suffices

Now all added edges join siblings. Couple the walk on $G$ to the walk
on $T$ by expanding each visit to a leaf $x$ into a walk among its
siblings, starting at $x$ and ending at the first return to their
common parent. All such visits return almost surely. After collapsing
these extra steps, the original walk on $T$ remains.

If $z$ has no added edge, the event that $z$ is last in $T$ implies
that $z$ is last in $G$. The inclusion is strict in probability if
$ab$ is an added edge. Start at their parent, cover
$`T-\{a,z\}`$, then visit $z$ and finally $a$. During the earlier
visit to $b$, the expanded walk can jump to $a$ and back to the
parent, and all other expansions can be immediate returns. This
positive-probability event finishes at $z$ in $G$ but at $a$ in $T$.
Thus a nonempty $F$ cannot have any isolated vertex.

## 4. Excluding components with a universal vertex

Suppose $S$ is a component of $F$ of size at least two with a vertex
$x$ adjacent to every other member of $S$. Let $c$ be their parent and
choose $`y\in S\setminus\{x\}`$. Some outside leaf exists, since $c$ is
still a cut vertex. Consider the induced graph $`J=G[S\cup\{c\}]`$.
The vertices $c$ and $x$ are interchangeable in $J$.

The zero columns of $P$ ensure that only leaves of $T$ can be last in $G$.
Run independent rate-one clocks at $c$, this time in $G$. A clock
along an edge into $S$ produces an excursion entirely inside $J$.
Condition on the completion time $t$ of all leaves outside $S$ in
the clocks from $c$. It is positive and independent of the clocks
and excursions into $S$. Let $K$ be the set of leaves of $S$
covered by those excursions before $t$. For a walk starting at $x$,
$K$ excludes the additional initial segment from $x$ to the first hit
of $c$. This segment is independent of the clocks and has precisely
the law of a walk on $J$ from $x$ stopped on hitting $c$.

If $y\in K$ then neither walk can finish at $y$. Otherwise condition
on $t,K$ and put $U=S\setminus K$. After $t$ one can ignore all
excursions outside $J$. For the start at $c$, the conditional chance
of finishing at $y$ is the probability that a walk on $J$ from $c$
visits all of $`U\setminus\{y\}`$ before $y$. For the start at $x$,
concatenate its extra initial segment with the future walk on $J$
from $c$. Its conditional chance is the probability that a walk on
$J$ from $x$ visits all of $`(U\setminus\{y\})\cup\{c\}`$ before $y$.
The requirement to hit $c$ rules out a premature hit of $y$ in the
initial segment, while all its other discoveries can be credited
regardless of their order relative to the discoveries of $K$.

Swapping $x$ and $c$ in this last probability gives a walk from $c$
required to visit $`(U\setminus\{y\})\cup\{x\}`$ before $y$. This is
at least as demanding as the first event, so $`P_G(x,y)\le P_G(c,y)`$.
The tree has the opposite strict inequality, by the leaf-row
difference in the [tree reconstruction proof](note.md). This proves the proposition.

In particular, a nonempty $F$ requires every leaf to belong to a group
of at least four siblings, counting that leaf itself. Indeed every
connected graph on two or three vertices has a universal vertex. The
argument leaves open larger sibling components without such a vertex.

## 5. Optional exact certificate for components of order up to seven

**Additional conclusion.** If $F$ is nonempty, every component has
at least eight vertices. In particular a tree with some parent of one
through seven leaves cannot have such an impostor. The same holds for
any tree with at most fifteen leaves. Indeed, $F$ must have at least
two components. If all leaves belonged to one component, they would
have one common parent, the tree would be a star, and deleting its
centre in $G$ would leave a connected graph.

This step uses a finite check on **components**, with no bound on the
order of the rest of the graph. The earlier conclusion for one through
three leaves at a parent is independent of this computation.

### The local formula

Use $S,c,J$ and the outside completion time $t$ from Section 4,
without assuming there is a universal vertex in $S$. Write $s=|S|$
and let $`q_{xy}(t)`$ denote the conditional probability of finishing
at $y$ from $x$, for distinct $x,y\in S$. We certify for every
remaining component type of order at most seven that some distinct
$x,z,y\in S$ satisfy

```math
q_{xy}(t)>q_{zy}(t)\qquad\text{for all }t>0.
```

Integrating over the same outside completion time gives
$`P_G(x,y)>P_G(z,y)`$, impossible for sibling leaves in $T$.

For nonempty $A\subseteq S$, define $`r_A(v)`$ as the probability
on $J$ of hitting $c$ before $A$, starting at $v\in S$, with
$`r_A=0`$ on $A$. With $R=S\setminus A$ and $`M=I+L_{F[S]}`$, first-step
equations give $`M[R,R]r_A[R]=\mathbf 1`$. In the excursion process
from $c$ into $S$, let $`h_A(y)`$ be the rate at which an excursion
first meets $A$ at $y\in A$. Then

```math
h_A(y)=1+\sum_{v\in R,\ v\sim y} r_A(v),
\qquad
\mu_A=\sum_{v\in S}r_A(v),
\qquad
\lambda_A=\sum_{y\in A}h_A(y)=s-\mu_A .
```

The unit term comes from the clock to $y$. For clocks to $R$, the
vector of probabilities of first hitting $A$ at $y$ before returning
to $c$ is $`M[R,R]^{-1}\mathbf 1_{N(y)\cap R}`$. Sum its entries and
use symmetry of the inverse to get the formula. The total rate of
all excursions is $s$, of which $`\mu_A`$ avoid $A$.

The event that all of $A$ remain unvisited at outside completion and
the first future hit of $A$ is at $y$ has probability
$`r_A(x)e^{-\lambda_A t}h_A(y)/\lambda_A`$. The three factors account
for the initial segment from $x$, the clocks before $t$, and the first
successful excursion afterwards. Inclusion-exclusion over the other
vertices still undiscovered at the first hit of $y$ now gives

```math
q_{xy}(t)=\sum_{A\ni y}(-1)^{|A|-1}
r_A(x)e^{-\lambda_A t}\frac{h_A(y)}{\lambda_A}.
```

In fact, for a realization with $y$ unvisited at time $t$, a set $A$
contributes precisely when every member of $`A\setminus\{y\}`$ is
first seen later than $y$. If $y$ was already seen, every term is zero.

### Exact separation and completeness

After multiplying the difference by $`e^{st}`$ and collecting equal
$`\mu_A`$, we have a finite sum with rational coefficients

```math
e^{st}(q_{xy}(t)-q_{zy}(t))=\sum_\mu a_\mu e^{\mu t}.
```

For a candidate triple, drop zero coefficients and let $m$ be the
largest remaining exponent. All surviving exponents are positive
because $A=S$ contributes zero. Check, by exact rational arithmetic,
that for some integer $K\ge 0$,

```math
\sum_\mu a_\mu\mu^k\ge 0\quad(0\le k<K),
\qquad
a_m m^K>\sum_{a_\mu<0}|a_\mu|\mu^K.
```

The second inequality persists at every larger exponent $k$ since
all bases are at most $m$. Thus every Taylor coefficient is
nonnegative and those from order $K$ onward are positive, proving
strict separation on the entire positive half-line.

Run `python3 verify_siblings.py` using only the standard library.
It generates connected graphs from the singleton by adding a vertex
with each nonempty possible neighbourhood. This is exhaustive because
a leaf of a spanning tree can be deleted while preserving connectivity.
It identifies isomorphic graphs using the least adjacency bit string
among all orders of vertices sorted by degree, with every permutation
inside each degree class tried. A universal vertex invokes Section 4.
For every other component it searches for a triple and checks the
rational inequalities above, raising an error if it cannot certify one.

| Order | Connected types | Types certified by separation | Largest $K$ used |
|---:|---:|---:|---:|
| 4 | 6 | 2 | 1 |
| 5 | 21 | 10 | 2 |
| 6 | 112 | 78 | 4 |
| 7 | 853 | 697 | 6 |

There are 787 certified types. The search limit in the code only
bounds how long it tries to find a certificate. It imposes no cutoff
on $t$ or on the Taylor series. Larger components without a universal
vertex are left unsettled by this argument.
