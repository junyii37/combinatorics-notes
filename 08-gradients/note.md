# Arbitrarily many edges with identical harmonic gradients

[Xin Nie, *On the asymptotic enumeration of simple perfect squared rectangles*,
Conjecture 2](https://arxiv.org/pdf/2612.40591v1#page=19) asks for
a 3-connected disk map with $m$ distinct oriented edges on which every
interior-harmonic function has the same gradient. We give a construction
for every $m$. We use Nie's [Figure 4.1(B)](https://arxiv.org/pdf/2612.40591v1#page=16)
as the first level. The key point is that filling four particular faces
preserves the equality even though it changes the harmonic extension.

**Theorem.** For $k\ge1$ there is a simple 3-connected plane graph
$`G_k`$ with outer triangle $ABC$ and

```math
|V(G_k)|=3+4(4^k-1)/3,\qquad |M_k|=2\cdot 4^{k-1},
```

where $`M_k`$ consists of distinct oriented edges with both ends interior.
There is a number $`\lambda_k>0`$ such that for every real function $h$
equal to the average of its neighbours at each interior vertex,

```math
h(v)-h(u)=\lambda_k\big(h(B)-h(C)\big)
\quad\text{for all }(u,v)\in M_k.
```

The graph with all its bounded faces is a disk map. Choose $k$ large
enough and take any $m$ of the indicated edges. This answers Conjecture 2
and makes no assertion about Conjecture 1.

The [standalone paper](gradients.pdf) gives a different construction with $2m+6$ vertices for every $m$ and a fixed gradient ratio $1/3$. Its [guide](README.md) also describes the counting consequence for simple squared rectangles.

## The construction

![A seven-vertex patch. The two marked edges point from y to x and from w to z. Each touches two shaded triangular faces.](patch.svg)

Take a wheel with hub $A$ and rim $B,x,y,z,w,C$ in cyclic order. Add
the chords $By$ and $Cz$ on the side of the rim opposite the hub.
Choose $ABC$ as the outer face. This is $`G_1`$, with arrows
$y\to x$ and $w\to z$.

To make $`G_{k+1}`$, start afresh with this seven-vertex graph. Into each
of the four shaded faces insert a copy of $`G_k`$, identifying its ordered
boundary $(A,B,C)$ with, respectively,

```math
(A,x,y),\quad (B,x,y),\quad (A,z,w),\quad (C,z,w).
```

Reflect a copy if necessary. Retain each shared edge only once.
The new marked edges are the marked edges of all four copies.
They cannot overlap because both endpoints are internal to their copy.
This proves the counts by induction.

The wheel stays connected after deleting at most two vertices. Either
the hub survives or at most one rim vertex is deleted along with it.
The chords preserve this property. Gluing two such graphs along an entire
triangle preserves it as well, since at least one shared vertex survives.
This also gives a plane embedding with no new multiple edges. Each $`G_k`$
has a symmetry interchanging $B,C$, fixing $A$ and swapping $x,w$ and
$y,z$. Indeed the four faces are paired by this reflection with their
last two labels interchanged, so the symmetry extends into their copies.

## Why a filled patch works

Use unit conductances. A boundary assignment has a unique harmonic
extension, as seen by minimizing the sum of squared edge differences.
The quadratic form with zero boundary values is positive definite by
connectivity. Write $a,b,c$ for $h(A),h(B),h(C)$, and use $x,y,z,w$
also for the values on the four outer-level interior vertices.

Eliminate the interior of each inserted copy, first excluding its three
boundary edges because the original wheel with chords already counts
them. Eliminating a vertex with incident conductances $`g_i`$ adds
$`g_i g_j/\sum_\ell g_\ell`$ between neighbours $i,j$, by substitution
of its weighted average. Thus each copy contributes nonnegative
conductances on its three boundary pairs. These contributions are
uniquely determined by the resulting boundary currents as functions of
boundary values. The reflection just proved makes the two contributions
from the first terminal to the others equal, say $r$, and we call the
third contribution $s$.

Write $q=1+r$ and $t=1+2s$, taking $r=s=0$ if there are no insertions.
The edges from $A,B$ to $x,y$ all have conductance $q$, as do those
from $A,C$ to $z,w$. Both $xy$ and $zw$ have conductance $t$, and
$yz$ still has conductance one. The two left equations are

```math
\begin{aligned}
(2q+t)x-ty&=q(a+b),\\
(2q+t)y-tx+(y-z)&=q(a+b).
\end{aligned}
```

Subtract and do the same on the right to obtain

```math
2(q+t)(x-y)=y-z=2(q+t)(z-w).
```

So $D=x-y=z-w$. Subtracting the equation at $w$ from that at $x$
and using $x-w=2D+y-z$ gives

```math
D=\frac{q}{4q+2t+4q(q+t)}(b-c).
```

The multiplier is strictly positive. At level one it is $1/14$.
At the next level the restriction to every inserted copy remains
harmonic at all its interior vertices. In the two left copies the
boundary difference is $x-y$ and in the two right copies it is $z-w$.
By induction all four sets of arrows therefore have gradient
$`\lambda_k D`$. This proves the theorem.

## Exact checks

[verify.py](verify.py) builds the **unweighted** graph directly, solves
the three Dirichlet problems over the rationals and substitutes the
solutions into the original equations. It checks every marked gradient
and, through level three, every two-vertex deletion. These finite
checks do not enter the induction.

| Level | Vertices | Marked edges | Common multiplier |
|---:|---:|---:|---:|
| 1 | 7 | 2 | $1/14$ |
| 2 | 23 | 8 | $1/258$ |
| 3 | 87 | 32 | $3/17284$ |
| 4 | 343 | 128 | $3/453806$ |
