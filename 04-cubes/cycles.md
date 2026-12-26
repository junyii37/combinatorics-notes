# Consecutive slab tilings of a cube through ten slabs

**Result (computer-assisted).** Take exactly one box with edge lengths
$`k, i_k k, j_k k`$ for each $k=1,\ldots,n$, where $`i_k,j_k`$ are arbitrary
positive integers. For $1\le n\le 10$ the only possible pairs of slab
count and cube side are $(1,1)$ and $(3,6)$. Both are realized. In
particular there is no seven-, eight-, nine- or ten-slab tiling.

This is [problem 6 on Erich Friedman's list](https://erich-friedman.github.io/mathmagic/unsolved.html).
The [original December 2001 page](https://erich-friedman.github.io/mathmagic/1201.html)
credits [Vamshi Jandhyala](https://vamshij.com/research/math-magic-problems/)
with the classification through six slabs. A cube of **side** seven, also
mentioned there, is a different question from a cube made of seven slabs.
The conjecture of infinitely many tileable cubes remains open in this note.

The argument below searches only oriented dimensions. A periodic coloring
of each layer makes most slabs disappear. The remaining projected lengths
must satisfy signed sum relations, independently of where the slabs sit.

## Geometry and the finite range

First, finite tilings of a cube by rectangular boxes are axis-aligned,
even if arbitrary rotations were allowed. To see this, process the distinct
minimum heights of the boxes in increasing order. Suppose that all boxes
starting below height $h$ have already been aligned. For sufficiently
small $\epsilon>0$, the section at $h+\epsilon$ meets a fixed collection
of old boxes and the boxes starting at $h$. The former have constant
section area. Each new box with a horizontal bottom face also contributes
a constant area. Any other new box touches height $h$ only along an edge
or at a point, so its section area is positive and tends to zero with
$\epsilon$. Since the total area is constant, taking the limit rules out
all such boxes.

The whole section is therefore a square tiled by rectangles. Its
rectangles have a common pair of edge directions. Indeed, their adjacency
graph through shared segments of positive length is connected, as a
generic polygonal path between interior points can avoid every vertex.
Directions agree across each such segment and at the outer boundary.
This aligns every new box and completes the induction.

A generic line parallel to an axis crosses a partition into intervals
of integral lengths. This makes the cube side $s$ integral, and by
taking such lines through the interiors of individual boxes, all their
endpoint coordinates are integral as measured from the corresponding
cube face.

For $n\ge 2$, the two largest labels must be separated on some axis,
so $s\ge n+(n-1)$. Also each slab has volume at most $ks^2$, which gives

```math
s^3\le s^2\sum_{k=1}^n k,
\qquad 2n-1\le s\le n(n+1)/2.
```

The same range includes $n=1$. The equality cases are retained in the
enumeration. The unit cube works, and for $s=6$ one can simply stack
the three boxes $6\times6\times k$ for $k=1,2,3$.

## A cycle condition from two periodic colors

Fix any ordered pair of distinct axes $x,y$ and write $z$ for the remaining
axis. For an integer $p\ge 2$, let $`f_p(t)`$ be $1-p$ at multiples of $p$
and $1$ elsewhere. A consecutive block of $d$ integer indices has sum
$d-pm$, where $m$ is the number of multiples of $p$ it contains. The
sum vanishes exactly when $p$ divides $d$.

Color the unit cell at lower corner $(x,y,z)$ with the signed integer
$`f_p(x) f_q(y)`$ for any $p,q\ge2$. In each horizontal unit layer met
by a fixed box $B$, its contribution is the product of the two block
sums, a constant $`c_B`$ independent of the layer. Include the entire
cube as one more box with its contribution negated. In each layer the
sum is zero because of the tiling. Keep only the terms with $`c_B\ne 0`$.
These are exactly the boxes whose dimensions satisfy

```math
p\nmid d_x(B),\qquad q\nmid d_y(B).
```

**Lemma.** For each retained term $B$, its length $`d_z(B)`$ is a signed
subset sum of the other retained lengths, with coefficients in
$`\{-1,0,1\}`$.

**Proof.** Make an edge from each retained box's bottom coordinate to
its top coordinate on the $z$-axis, with signed weight $`c_B`$.
The vertices are the distinct endpoint coordinates. Parallel edges are
allowed. Taking the difference between consecutive layer totals, using
zero outside the cube, gives conservation of weight at every vertex.
No edge can be a bridge of the underlying undirected multigraph. If it
were, summing conservation over one side of the cut would force its
nonzero weight to vanish. Remove the chosen edge. There is still a
simple path from its lower to its upper endpoint. Telescoping the
coordinate changes along that path gives the desired signed sum. $\square$

For instance, with $p=2$, $q=3$, and $7\le n\le10$, the only slab
labels that could survive are $1,5,7$. The cube survives only when $s$
is coprime to $6$. The test can thus run as soon as the first three
slab dimensions have been chosen. A single surviving term is impossible,
and two survivors must have equal lengths on the third axis.

## Exhaustive check

The standalone [C++17 verifier](cycles.cpp) works as follows.

1. For each side in the proved range, list all triples $(k,a,b)$ with
   $k\le a\le b\le s$ and $k\mid a,b$. Visit labels in order
   $1,5,7,9,3,10,2,8,4,6$, omitting labels greater than $n$.
2. Precompute all volume sums for each suffix of this order. The empty
   suffix has just zero. Prepending a slab takes the union of the old
   set shifted by each possible volume of the slab. Discarding sums
   above $55^3$ is safe since $s\le55$ and all volumes are positive.
   At each branch the unfilled volume must be a reachable suffix sum.
3. Globally permute axes so the first box has sorted dimensions. For
   every other box try every distinct permutation. Reject a pair if
   its two lengths sum to more than $s$ on **each** axis, since the
   two interiors would necessarily intersect.
4. Use the lemma on all six ordered axis pairs, with period pairs
   $(2,3),(2,5),(2,7),(2,2),(2,4),(2,9),(3,4),(3,5),(3,7),(3,3),(3,8),(3,9)$.
   Each test runs immediately after the last label divisible by neither
   period. Every unassigned slab then has zero weight regardless of its
   orientation. The function `signed_sum` tries all three coefficients
   recursively for each other retained length.

Every genuine tiling supplies a branch passing all these necessary tests.
Conversely, survival alone would not certify a tiling. The implementation
flags a complete surviving branch separately from the progress counters.

From this directory run

```sh
c++ -std=c++17 -O3 cycles.cpp -o cycles
./cycles > run.txt && diff -u cycles.txt run.txt
```

The [full transcript](cycles.txt) includes every side with a feasible
volume sum. The following rows aggregate over sides. Each entry counts
the oriented prefixes left after adding the corresponding label,
including all checks due by that stage. Parent prefixes can have several
children. A dash indicates that a label is absent.

| $n$ | 1 | 5 | 7 | 9 | 3 | 10 | 2 | 8 | 4 | 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1,152 | 10,718 | 5 | – | 0 | – | 0 | – | 0 | 0 |
| 8 | 3,135 | 71,109 | 12 | – | 1 | – | 0 | 0 | 0 | 0 |
| 9 | 7,646 | 385,258 | 95 | 433 | 1 | – | 6 | 30 | 0 | 0 |
| 10 | 15,404 | 1,332,034 | 1,749 | 15,445 | 21 | 116 | 33 | 143 | 0 | 0 |

In the seven-slab case, the five surviving prefixes after labels $1,5,7$
have sides $13,13,14,16,21$. None admits a choice for label $3$ passing
the next tests. The run also reproduces the cases through six slabs,
including one surviving oriented assignment for each of the two explicit
constructions. All other final counts are zero.

This is a finite computer-assisted argument. The source and counts are
provided for review. It does not establish a bound for larger $n$.

An [independent argument using plane sections](note.md) checks the range through nine slabs and includes a second check through seven using only axis projections.
