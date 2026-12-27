# A single probability for small connected graphs

**Research draft for independent review.** Choose a starting vertex uniformly from a connected simple graph $G$ of order $n\ge2$. Run two independent simple random walks from this **same** start until each has visited every vertex. What is the probability that the last new vertices agree?

Write $P_{xy}$ for the probability that a walk from $x$ visits $y$ last, counting $x$ at time zero. The answer to the experiment is
$$
 h(G)=\frac1n\sum_{x,y}P_{xy}^2.
 \tag{1}
$$
In particular $h$ forgets the order of the entries of the finishing matrix, even their division into rows. We compare graphs of the same given order and use exact probabilities throughout.

## 1. Results and scope

**Theorem 1 (computer-assisted).** Let $G,H$ be connected simple graphs of the same order $2\le n\le10$. Then $h(G)=h(H)$ if and only if $G$ and $H$ are isomorphic or they are the cycle and the complete graph in either order.

**Theorem 2 (computer-assisted).** For $2\le n\le10$, every simultaneous permutation of rows and columns preserving $P$ is an automorphism of $G$, except for the cycles of order at least four. Consequently for **labelled** graphs in this range, equality of finishing matrices forces equality of the edge sets unless both graphs have the uniform off-diagonal matrix.

**Theorem 3 (computer-assisted).** For $3\le n\le1000$, if each graph has exactly three noncut vertices, the single number $h$ distinguishes its isomorphism type among graphs of this order with three noncut vertices.

The first two results concern different losses of information. A scalar invariant cannot distinguish relabellings of one graph. For Theorem 2 use Theorem 1 to get an isomorphism and then use the permutation assertion to conclude that it preserves the labelled edge set.

[Philip Weiss](https://mathoverflow.net/questions/519774) asked about determination from the entire matrix up to simultaneous permutation and reported comparisons through order nine. In comments on that question, Brendan McKay reported full-matrix comparisons through order eleven and permutation checks through order ten, with further checks on regular graphs. Thus the full-matrix conclusions here are independent checks in a range already reported. The distinct question in Theorems 1 and 3 is what happens after compression to (1). These finite computations give no assertion for all orders.

As a normalization check, $h\ge1/(n-1)$ by Cauchy–Schwarz on each row. Equality requires uniformity on the off-diagonal in every row. The classification of this equality case as cycles and complete graphs is due to [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505). For the small-order results one can verify directly that these graphs attain equality. On the cycle, starting at 0 with target $j\ne0$, the probability of visiting both neighbors of $j$ before $j$ itself is $1/(n-1)$ by gambler's ruin on the path cut open at $j$. Indeed after the first of the neighbors is reached, reaching the other before $j$ requires crossing to the opposite end of the remaining path. For the complete graph use symmetry.

## 2. A sum over grounded Laplacians

Let $V$ be the vertex set and $L$ the combinatorial Laplacian. For every proper subset $R$ write $D_R$ for the inverse of $L[R,R]$ padded with zeros on all other entries. Use $D_\varnothing=0$. Every nonempty proper block is positive definite, by extending a test vector by zero and using the connectedness of $G$.

**Lemma 4.** The whole matrix is given by
$$
 P=I+\left(\sum_{R\subsetneq V}(-1)^{n-|R|}D_R\right)L.
 \tag{2}
$$

**Proof.** Put $S=V\setminus R$. The matrix $I-D_R L$ is the distribution of the first hit on $S$ from each start. It gives the boundary values at $S$, and multiplying by $L$ on the left gives zero rows on $R$. For a fixed target $y$, sum its column with signs $(-1)^{|S|-1}$ over sets $S$ containing $y$. On any realized discovery order this counts
$$
 \sum_{T\subseteq\{v:\ v\text{ discovered after }y\}}(-1)^{|T|},
$$
the indicator of $y$ being last. The omitted terms with $y\notin S$ already have zero column. Summing the identity contributions over all nonempty $S$ gives $I$. This proves (2). $\square$

For fast evaluation, fix a last label $z$ and put $W=V\setminus\{z\}$. Pair $R\subsetneq W$ with $R\cup\{z\}$. For a general vertex $x\notin R$ with $R\cup\{x\}\ne V$, let $b$ be its column of adjacency indicators towards $R$, and $B=L[R,R]^{-1}$ in the selected order. Put
$$
 s=d_x-b^{\mathsf T}Bb,\qquad u=(Bb,1)^{\mathsf T},
$$
where the last coordinate is at $x$. Block inversion, with padding understood, gives
$$
 D_{R\cup\{x\}}-D_R=s^{-1}uu^{\mathsf T},\qquad
 \det L[R\cup\{x\},R\cup\{x\}]=s\det L[R,R].
 \tag{3}
$$
Use determinant one on the empty set. Visit the subsets of $W$ by appending a label larger than all previously selected labels, using (3) to form the next inverse. At each proper subset of $W$ add just the rank-one difference at $x=z$ with sign $(-1)^{n-|R|-1}$. At $R=W$ add $-D_W$ alone. This takes $O(n^2 2^n)$ arithmetic operations per graph with $O(n^3)$ working storage apart from shared tables.


## 3. What the finite calculation certifies

The [C++ program](verify_finishing.cpp) uses (2) twice if necessary, with moduli
$$
 p_1=2\,147\,483\,647,\qquad p_2=1\,000\,000\,007.
$$
Both exceed $10^8$. For $r=|R|\ge1$, the matrix $L[R,R]$ is bounded above in positive semidefinite order by the same principal block of the complete graph. The latter is $nI_r-J_r$, so
$$
 1\le\det L[R,R]\le(n-r)n^{r-1}\le n^{n-2}\le 10^8 .
$$
The determinant comparison follows by conjugating by the inverse square root of the larger positive definite matrix. The code checks a multiplicative inverse for **every** positive integer through the bound required at the requested order. Each determinant lookup is range checked. In (3) the reciprocal of $s$ is the parent determinant times the inverse child determinant. Thus reductions of all fractions are well defined, and a difference of residues at either modulus certifies a difference of exact rational numbers.

All products of two reduced entries fit in an unsigned 64-bit word. Subset accumulation sums at most $2^9$ terms bounded by the modulus, before reduction. Sums of two reduced entries fit in an unsigned 32-bit word. For $p_1$ the high part of a product above bit 30 can be added to the low 31 bits because $2^{31}\equiv1$. The sum is below $2p_1$. The secondary computation uses integer remainder directly.

### Exhausting the graphs

The [generator](small_graphs.hpp) starts at order one. Given all types of order $m-1$, adjoin a new vertex with every neighborhood making it a minimum-degree vertex. Disconnected parents are retained. Every graph arises, since one can delete a minimum-degree vertex. If the old minimum degree is $\delta$, the new vertex must have degree at most $\delta+1$, and at equality it must meet every vertex of the old minimum degree. These are exactly the generator's restrictions.

For each child, partition the vertices by degree and histogram of neighbor degrees. Recursively select a vertex from the first class, then split all remaining classes by adjacency to that vertex. Minimize the resulting bit string of lower triangular adjacency entries. Prefixes larger than the current best at that length cannot improve it. Within the same class it suffices to try one of two vertices whose neighborhoods away from each other coincide, since their transposition is an automorphism fixing the selected prefix. The procedure is invariant under relabelling, and the complete string decodes the graph. Retain one copy of each string. Test connectivity before evaluating the matrix.

There is a separate count check. The program computes the number of automorphisms of each connected graph by extending partial permutations that preserve adjacency. Summing $n!/|\operatorname{Aut}(G)|$ over the representatives must give the number $a_n$ of labelled connected graphs. Exposing the component of a fixed vertex gives the independent recurrence
$$
 a_n=2^{\binom n2}-\sum_{k=1}^{n-1}
        \binom{n-1}{k-1}a_k\,2^{\binom{n-k}2}.
 \tag{4}
$$
All these counts and the terms in (4) fit in 64 bits through order ten.

### Distinguishing scores and permutations

Keep the complete graph and omit the cycle when they are different. The list is sorted by $nh$ modulo $p_1$. Recompute **every pair** tied in the sorted list modulo $p_2$, stopping with failure if any tie survives. A class with $k$ occurrences contributes $\binom k2$ comparisons. The two exceptional types are checked for uniformity separately. The [transcript](finite.txt) gives the following counts.

| Order | Connected types | Distinct scores | Pairs tied at the first modulus |
|---:|---:|---:|---:|
| 2 | 1 | 1 | 0 |
| 3 | 2 | 2 | 0 |
| 4 | 6 | 5 | 0 |
| 5 | 21 | 20 | 0 |
| 6 | 112 | 111 | 0 |
| 7 | 853 | 852 | 0 |
| 8 | 11,117 | 11,116 | 1 |
| 9 | 261,080 | 261,079 | 16 |
| 10 | 11,716,571 | 11,716,570 | 31,599 |

There are no unresolved ties. For order ten the orbit sum in (4) is $34\,496\,488\,594\,816$.

For the permutation test consider each graph outside the two uniform families. An extra permutation of its matrix must map some edge to a nonedge. Try all choices, including both orientations of the image. Extend the mapping to unused vertices one at a time, requiring equality of the directed entries in both directions to each already assigned vertex. A preliminary vertex label depends only on the multiset of pairs $(P_{ij},P_{ji})$ over $j$ at the first modulus. All operations for this label use unsigned arithmetic. Equal multisets always receive equal labels. A collision of two such labels merely allows extra branches. There is no extension to a full permutation in any of the tests. Every actual graph automorphism preserves $P$ by transporting the walk, and on a uniform matrix all permutations are allowed. This proves the first two claims subject to the stated computation.

The [independent rational check](verify_finite.py) solves the first-hit systems directly, without (3), for all 995 connected types of orders two through seven. It compares every entry against both modular evaluations, checks the scores as fractions, and through order six tests every permutation outside the uniform cases. See the [second transcript](finite-rational.txt).


## 4. Three noncut vertices

We give the reduction used for Theorem 3. A cut vertex is a vertex whose removal disconnects the graph. Every component left on deleting a cut vertex contains a noncut vertex of the original graph. For example take spanning trees of the components, attach each by one edge to the deleted vertex and take a leaf of the resulting spanning tree in each component. Consequently the last new vertex is always noncut. The target in the experiment is the last of the three noncut vertices to be seen.

### The two shapes

A cycle of length $r$ requires at least $r$ noncut vertices. Each of its cut vertices has a component away from the rest of the cycle, which contains a noncut vertex. These components for different cycle vertices are disjoint since each connects to the rest only through its own vertex. Thus any cycle here is a triangle. Two triangles sharing an edge would give a four-cycle. Two triangles sharing only a vertex or joined by a shortest path give at least four noncut vertices. Indeed use the two vertices of each triangle away from the junction or path, with the same separate-component argument applied to their connected union with the path.

If there is a triangle, the remaining edges therefore form trees each attached to one triangle vertex. Each triangle vertex must contribute exactly one noncut vertex, either itself or the end of a single attached path. A tree with exactly three noncut vertices has three leaves, so by the degree sum it consists of three positive-length paths from a single center. The types are precisely the following sorted triples of arm lengths, in edges.

* For a tree take $1\le a_1\le a_2\le a_3$ with $\sum_i a_i=n-1$.
* For a triangle take $0\le a_1\le a_2\le a_3$ with $\sum_i a_i=n-3$.

Write $t=0$ in the tree case and $t=1$ for the triangle. No two different triples within a type give isomorphic graphs since their central vertex or triangle and the three lengths are intrinsic.

### Three-dimensional rows

Put $\ell_i=a_i+t/3$. For first-hit calculations replace the triangle by a virtual star with resistance $1/3$ on each edge. This follows directly from harmonicity. If the three values are $v_i$, the hub has value $\bar v=(v_1+v_2+v_3)/3$, and the outgoing current $3(v_i-\bar v)$ agrees with $\sum_{j\ne i}(v_i-v_j)$. Thus the original values for any prescribed terminal boundary data are unchanged. The virtual center is excluded from the average over vertices.

Restrict all rows of $P$ to its three nonzero columns. Let $r_i$ be the row when starting at terminal $i$. Then $(r_i)_i=0$ and
$$
 (r_i)_j=\frac{\ell_j}{\ell_j+\ell_k},
 \qquad \{i,j,k\}=\{1,2,3\}.
 \tag{5}
$$
Indeed the last terminal is $j$ if $k$ is hit before $j$. With the third arm ending at a free endpoint, this is the gambler's ruin probability at the center between arms $j,k$. At each nonterminal the row is harmonic by conditioning on the first terminal hit. Hence the row at the real or virtual center is
$$
 u=\frac{\sum_i r_i/\ell_i}{\sum_i1/\ell_i}.
$$
The actual vertices of arm $i$, excluding the center, lie at distances $j=0,\ldots,b_i$ from its terminal, with $b_i=a_i-1+t$. Their rows are $r_i-jv_i$, where $v_i=(r_i-u)/\ell_i$. Summing the quadratics gives
$$
 \begin{aligned}
 nh(G)={}&(1-t)\|u\|^2\\
 &+\sum_{i=1}^3\left((b_i+1)\|r_i\|^2-b_i(b_i+1)r_i\cdot v_i
       +\frac{b_i(b_i+1)(2b_i+1)}6\|v_i\|^2\right).
 \end{aligned}
 \tag{6}
$$

The [enumerator](verify_three.cpp) evaluates (6) at the first modulus for each triple in both lists together at each order. It works with $l_i=3\ell_i$. Apart from fixed constants the inverses used are those of $l_i$, $l_j+l_k$ and $l_1l_2+l_1l_3+l_2l_3$. All lie between one and $3n^2$, since $\sum_i l_i\le3n$. The inverse table is checked by multiplication. All products in the program fit in 64 bits. In particular the integer sum of squares through $b_i$ is evaluated before multiplying in the residue ring.

The [rational verifier](verify_three.py) checks the number of triples at each order against
$$
 \left\lfloor\frac{(n-1)^2+3}{12}\right\rfloor+
 \left\lfloor\frac{n^2+3}{12}\right\rfloor .
$$
For positive parts of sum $m$ the count is $\sum_{x=1}^{\lfloor m/3\rfloor}(\lfloor(m-x)/2\rfloor-x+1)$, giving $\lfloor(m^2+3)/12\rfloor$ by the six residues of $m$ modulo six. For the triangle add one to each part. The verifier computes both scores in every tied pair as rational numbers and also compares (6) with the full first-hit procedure for all 54 types through order ten. The [transcript](three.txt) reports $55\,555\,389$ types over all orders and $1\,310$ tied pairs at the first modulus. No pair ties over the rationals. This completes the check for Theorem 3.

## Reproduction

Use a C++17 compiler with the integer built-ins used in [the generator](small_graphs.hpp), and Python 3.10 or later with assertions enabled. The programs do not use a graph database or third-party Python packages. Run the commands inside `06-finishing`.

~~~sh
g++ -O3 -std=c++17 -fopenmp verify_finishing.cpp -o verify_finishing
export OMP_NUM_THREADS=2
./verify_finishing 10 | diff -u finite.txt -
python3 -ESB verify_finite.py ./verify_finishing 7 | diff -u finite-rational.txt -
g++ -O3 -std=c++17 verify_three.cpp -o verify_three
python3 -ESB verify_three.py ./verify_three 1000 | diff -u three.txt -
~~~

For a shorter run use `./verify_finishing 8`. OpenMP is optional. At order ten the inverse tables alone require about 800 MB and the graph and score lists require additional memory. The routine `--dump` writes both complete residue matrices for the small-order rational check.

The number $h$ here is exact. The calculation gives no bound on the accuracy needed to separate these graphs using empirical estimates from a finite sample of walks.
