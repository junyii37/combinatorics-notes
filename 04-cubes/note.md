# Ruling out slab cubes with seven, eight and nine pieces

**Result (computer-assisted).** Suppose that for each $k=1,\ldots,n$ we use exactly one rectangular box with dimensions $k,ik,jk$, where $i,j$ are positive integers chosen separately for each box. Among $1\le n\le 9$, the only possible pairs $(n,s)$ for a tiling of a cube of side $s$ are $(1,1)$ and $(3,6)$. For the second pair, stack $6\times6$ layers of thicknesses $1,2,3$.

Erich Friedman posed the three-dimensional problem in [Math Magic, December 2001](https://erich-friedman.github.io/mathmagic/1201.html) and lists the infinitude conjecture as [open problem 6](https://erich-friedman.github.io/mathmagic/unsolved.html). [Vamshi Jandhyala's 2026 account](https://vamshij.com/research/math-magic-problems/) gives the upper bound on $s$ and excludes $n=4,5,6$. The computation below extends that finite range. The independent [periodic colouring argument](cycles.md) extends the exclusion to ten pieces. Infinitude remains open here.

## Why two-dimensional sections suffice for this exclusion

Take a box of dimensions $a,b,c$. A plane parallel to its $a\times b$ face and passing through its interior cuts the cube in a square. Choose a plane avoiding the finitely many parallel box boundaries. Each other box contributes either nothing or a rectangle congruent to one of its faces. Thus **each face of every proposed box must extend to a square tiling by at most one face from each other box**. Different target faces may use unrelated choices of helpers, positions and orientations. Even this relaxation rules out every size tuple in the three new cases.

Here are the details needed to make the search exhaustive.

### 1. Coordinates and side lengths

Axis alignment follows even if rotations are permitted. Fix a coordinate direction and pass a generic line in that direction through the interior of a chosen tile. It can avoid all tile edges and vertices, since their projections onto the perpendicular plane form a finite union of segments and points. Starting at the exterior of the cube, the first tile has a face perpendicular to this line. The line exits through the opposite parallel face. At every internal crossing the two faces have a common tangent plane, since they meet in their relative interiors and the tile interiors are disjoint. Induction along the line proves alignment in this direction. Apply this argument in all three directions to every tile.

Each box coordinate measured from a cube wall is consequently a sum of whole integer lengths along such a line. In particular $s$ is integral. For $n\ge2$ the two largest labels must be separated along some axis, so $s\ge n+(n-1)$. The same lower bound equals $1$ at $n=1$. A $k$-slab has volume at most $ks^2$. Summing gives

```math
2n-1\le s\le \frac{n(n+1)}2.
```

For each such $s$, let the options at label $k$ be all $(k,a,b)$ with $a,b$ multiples of $k$ and $k\le a\le b\le s$. Retain all tuples with total volume $s^3$. For efficient enumeration, record the reachable volume sums after each label and backtrack in descending label order. Equal volumes from different shapes are kept distinct.

### 2. Gap and section tests

* **Gap volume.** A box with normal extent $d$ and perpendicular area $A$ leaves volume $A(s-d)$ in the column over its footprint. On each line in that column every other encountered box has length at most $s-d$, hence label at most $s-d$. Their total volumes, excluding the target box, must sum to at least $A(s-d)$. Test all three choices of $d$.
* **Candidate sections.** For each target face, enumerate choices of zero or one face from every other label, with total area including the target equal to $s^2$. Any two selected rectangles must have shorter sides summing to at most $s$, since their interiors must be separated horizontally or vertically. If the current largest shorter side is $u$, all remaining labels larger than $s-u$ can be skipped. Congruent faces on the same box need only be tried once.
* **Line sums.** For every selected rectangle of sides $w,h$, a horizontal or vertical line through its interior must complete the two lengths to $s$. Hence both $s-w$ and $s-h$ must be achievable by selecting zero or one side length from each other selected rectangle. For an additional rectangle $p\times q$, the attainable set $D$ becomes $D\cup(D+p)\cup(D+q)$, starting with $`D=\{0\}`$. The checker uses a 64-bit unsigned bit set. All queries are at most $45$ and larger sums can never decrease.
* **Square tiling.** For each target, at least one candidate section passing these tests must tile the square. This last step is a separate search for each target. Its enumeration is justified below.

### 3. Exact square search

Store the occupied height in each of the $s$ unit columns. Start with all heights zero. Pick the leftmost column attaining the minimum height $y$, call its index $x$, and let $g$ be the length of the run of height $y$ beginning there. In any completion the rectangle covering the unit cell at $(x,y)$ must have its lower left corner there. Cells below it are already occupied or outside the square, as are cells immediately to its left. Its width is at most $g$, since a taller column blocks further extension. Try every remaining rectangle in both distinct orientations fitting these bounds and the top wall, raise the appropriate heights, recurse, then undo the placement.

Before branching one may require $g$ and each column's unfilled height to be attainable as line sums of the remaining rectangles. The run is an entire free horizontal interval at height $y+1/2$, and each unfilled column is an entire free vertical interval. Reaching zero remaining rectangles proves a tiling by the area equality. Thus failure after all choices proves that this section is impossible.

## Computation

Each entry counts **dimension tuples** summed over all allowed cube sides. The last three columns are cumulative filters. A tuple passes the line or square stage only when *every* target face has a witness of that type.

| $n$ | Total volume correct | Gap test | Line test | Square test |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 0 | 0 | 0 | 0 |
| 3 | 1 | 1 | 1 | 1 |
| 4 | 1 | 1 | 0 | 0 |
| 5 | 45 | 22 | 0 | 0 |
| 6 | 861 | 459 | 0 | 0 |
| 7 | 16,361 | 6,965 | 19 | 0 |
| 8 | 821,214 | 491,262 | 3,309 | 0 |
| 9 | 33,857,400 | 19,654,738 | 367,278 | 0 |

For seven slabs the 19 tuples reaching the square search split as 18 for side 14 and one for side 15. All fail. The surviving tuples for $n=1,3$ are exactly the explicit constructions above.

## Reproduction and a second check

Run the following commands from this directory. Only the C++17 and Python 3.8+ standard libraries are used.

```sh
c++ -O3 -std=c++17 verify.cpp -o /tmp/slab-sections
/tmp/slab-sections
python3 verify.py
```

[`verify.cpp`](verify.cpp) prints counts for every side. An optional label count restricts the run, for example `/tmp/slab-sections 7`. Two more arguments select an inclusive interval of sides. See [the recorded counts](sections.txt).

[`verify.py`](verify.py) independently checks $n\le7$ using a different obstruction. Fix an axis, choose an extent $`d_i`$ for each box $i$, and write $`A_i=V_i/d_i`$ for the corresponding normal area. Every $`d_i`$ must occur in a subset of the extents summing to $s$ (a line through the box), and every $`A_i`$ must occur in a subset of the areas summing to $s^2$ (a plane through the box). A preliminary area check permits arbitrary orientations of the other boxes. Enumerate all vectors satisfying both fixed-axis conditions. A genuine tiling would give three such vectors whose three entries at each box reproduce its dimensions with multiplicities. No such triple exists for $4\le n\le7$. This second calculation uses neither square tiling nor the gap inequality.

These are finite exhaustive computations with a mathematical reduction and inspectable source. The general reasoning and implementations remain open to independent review.
