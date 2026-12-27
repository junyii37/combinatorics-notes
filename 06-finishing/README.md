# Finishing matrices and last discoveries

[Repository index](../README.md) · [Related work](../RELATED-WORK.md) · [Tree proof](#a-tree-is-determined-by-its-finishing-matrix) · [Exact search](#an-exact-search-for-small-labelled-inputs)

For a connected simple graph, $P_{xy}$ is the probability that a simple random walk from $x$ discovers $y$ last. The start counts as visited. [Weiss](https://mathoverflow.net/questions/519774) asks whether this matrix determines the graph. A cycle and a complete graph of the same order give identical matrices. The general question beyond this exception remains open here.

## Reconstruction results

Unless indicated otherwise, the competitor can be any connected simple graph on the same labels.

| Input graph | Conclusion and proof |
| --- | --- |
| [Tree](finishing.pdf) | Unique at every order. The [proof guide](#proof-and-reading-order) separates the structural argument from the finite certificates. |
| [Bounded-degree expander](bounded-recovery.pdf) | Unique for sufficiently large order with fixed maximum-degree bound and positive Laplacian gap bound. [Proof](bounded-recovery.md) · [Algorithm](reconstruct_bounded.py) |
| [Near-complete graph](constant-complements.pdf) | For large $n$, deleting a nonempty graph of maximum degree at most $c n\log\log n/\log n$ from $K_n$ gives uniqueness for sufficiently small $c>0$. [Proof](constant-complements.md) · [Exact checks](check_tilt.py) |
| [Random regular graph](sparse-recovery.pdf) | Unique with high probability at any fixed degree at least three. [Proof](sparse-recovery.md) · [Checks](verify_sparse_recovery.py) |
| [Dense symmetric graph](recovery.pdf) | Includes all sufficiently large connected noncomplete arc-transitive graphs of linear degree. [Mixing estimates](mixing.md) · [Proof](recovery.md) |
| [Unequal degrees](extensions.pdf) and [neighborhood structure](structure.pdf) | The [comparison table](#expanding-graphs-with-unequal-degrees-and-graph-symmetries) specifies which results restrict competitors. |

The near-complete proof uses [dense graph estimates](dense-recovery.md), [passage comparisons](small-complements.md), [regular deletion graphs](regular-full-range.md) and [unequal missing degrees](missing-degrees.md).

## Independent-edge random graphs

[Research draft (18 pages)](window-recovery.pdf) · [LaTeX](window-recovery.tex) · [Proof](window-recovery.md) · [Algorithm](reconstruct_random.py) · [Example results](random-rule.txt)

For each start vertex, the finishing matrix gives the distribution of the last new vertex discovered by simple random walk. In the independent-edge model, for **every** sequence $p=p_n$ of edge probabilities,
$$
 \Pr(G(n,p)\text{ is connected and determined})
 =\Pr(G(n,p)\text{ is connected})-p^{\binom n2}+o(1).
$$
Here determination is among all connected simple graphs on the same labels. For $np=\log n+c+o(1)$ with $c$ fixed, the joint probability tends to $\exp(-e^{-c})$, and conditional on connectivity the probability of determination tends to one. The error term is additive. See the next subsection for conditional results when connectivity is rare.

### Conditional on connectivity

[Large fixed mean degree with cycles (22 pages)](fixed-recovery.pdf) · [LaTeX](fixed-recovery.tex) · [Proof](fixed-recovery.md) · [Program](reconstruct_fixed.py) · [Checks](verify_fixed.py) · [Output](fixed-recovery.txt)

For $G(n,p)$ conditioned on connectivity, [Corollary 3](fixed-recovery.md#one-rule-across-the-two-degree-ranges) gives determination probability $1-p^{\binom n2}+o(1)$ whenever $np\ge D_0$ for a sufficiently large absolute constant. No numerical value for $D_0$ is known from this proof. One rule recovers the sampled graph with probability tending to one by choosing the complete graph on uniform input. The polynomial time bound assumes polynomial-time linear programming. The small-example implementation uses exact simplex.

The proof uses [random walk bridges](all-diverging.md) and [decorated paths](decorated.md). Faster reconstruction rules apply in specific ranges of $d=np$.

| Degree range | Algorithm | Proof |
| --- | --- | --- |
| $d\ge(1/2+\sigma)\log n$ for fixed $\sigma>0$ | [One inverse](reconstruct_conditioned.py) | [Separated low degrees](conditional-recovery.pdf) |
| $d^2/(\log n\log\log n)\to\infty$ | [Two inverses](reconstruct_forest.py) | [Low-degree forests](forest-recovery.pdf) and [growing lengths](sublog-recovery.md) |
| $d\ge M\log\log n$ for sufficiently large $M$ | [At most four inverses](reconstruct_terminal.py) | [Pruning](pruned-recovery.md), [terminal hits](terminal-recovery.md) and [uniform estimates](constant-loglog.md) |

### Small inputs and limitations

Run the examples below from this directory using the [matrix of a four-vertex clique with a leaf at 0](fixed-example.json). With retries disabled the inverse returns the star centered at 0. The default rule and the linear programming branch both return the input graph.

The implementation supplements the checks in Section 10 of the paper with [two necessary conditions on pairs of vertices](exact.md#two-additional-tests-before-recomputing-the-matrix). In the [six-vertex example](six-example.json) the unfiltered guess adds edge $12$. Removing vertices 1 and 2 isolates vertex 5, in conflict with the positive flux of the guess. The default now retries and recovers the correct graph. For a guaranteed comparison on small inputs use the exhaustive search below.

~~~sh
python3 -ESB reconstruct_fixed.py --no-retry < fixed-example.json
python3 -ESB reconstruct_fixed.py < fixed-example.json
python3 -ESB reconstruct_fixed.py --lp-only < fixed-example.json
python3 -ESB verify_fixed.py | diff -u fixed-recovery.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf fixed-recovery.tex
~~~

## One probability from two walks

[Research draft (6 pages)](finite.pdf) · [LaTeX](finite.tex) · [Proof and algorithm](finite.md) · [All connected graphs through order ten](finite.txt) · [Rational cross-check](finite-rational.txt) · [Three noncut vertices](three.txt)

Start two independent walks at the **same** uniformly chosen vertex. The probability that they finish at the same vertex is $h(G)=\sum_{x,y}P_{xy}^2/n$. For each fixed order through ten this single probability separates all connected simple graphs up to isomorphism except the cycle and complete graph. At order ten the [program](verify_finishing.cpp) checks 11,716,571 types. After checking uniformity, the program keeps the complete graph and sets aside the known cycle exception. Of the remaining types, 31,599 pairs tie at the first modulus. The second modulus separates every one of those pairs. The sum of the orbit sizes agrees with the independent count of labelled connected graphs.

For graphs with exactly three noncut vertices, a [short formula](finite.md#4-three-noncut-vertices) proves the same distinction **within that class** by computation through order 1,000. The [enumerator](verify_three.cpp) and [rational verifier](verify_three.py) cover 55,555,389 types. This gives no all-order classification.

The [original discussion](https://mathoverflow.net/questions/519774) already reports experiments with the full matrix through order eleven and its symmetries through order ten. We check the symmetry assertion independently and study the coarser statistic $h$. See the [reproduction instructions](finite.md#reproduction). For all three transcripts run the following from the repository root with a C++17 compiler supporting OpenMP. Omit the environment variable for a serial build.

~~~sh
OMP_NUM_THREADS=2 python3 -B verify_all.py --finishing-ten
~~~

### An exact search for small labelled inputs

[Method and example](exact.md) · [Inverse search](reconstruct_exact.py) · [Cross-check](verify_exact.py) · [Output](exact.txt)

The exact search enumerates compatible neighborhoods and recomputes each surviving matrix by inclusion-exclusion with rational arithmetic. It returns the first match or, with `--all`, every labelled solution. The algorithm can be exponential. For the [six-vertex example](six-example.json), the pair tests reduce four preliminary candidates to one. Exact recomputation confirms it. The [independent census](exact.md#checks) compares complete lists of labelled solutions on one input per connected isomorphism type through order six.

~~~sh
python3 -ESB reconstruct_exact.py --all < six-example.json
python3 -ESB verify_exact.py | diff -u exact.txt -
~~~

## How often can walks finish together?

[Research draft (11 pages)](collision.pdf) · [LaTeX](collision.tex) · [Proof](collision.md) · [Exact checks](verify_collision.py) · [Results](collision.txt)

Start two walks independently at the same uniform vertex. Let $h$ be the probability that the two last discoveries agree. Over all connected simple graphs on $n$ vertices,
$$
 \min_G (1-h(G))=\left(\frac4{\sqrt3}+o(1)\right)\frac{\sqrt{\log n}}n.
$$
A complete graph with a path of about $\sqrt{3\log n}$ edges attached to one vertex attains this leading term. [Theorem 2](collision.md#8-a-pendant-path-is-necessary) shows that every sequence attaining the same leading term contains a pendant path of asymptotically this length.

[The refinement (8 pages)](fine-collision.pdf) · [LaTeX](fine-collision.tex) · [Proof](fine-collision.md) · [Rational checks](verify_fine.py) · [Results](fine-collision.txt)

The [real-power theorem](real-powers.pdf) treats every fixed exponent above one, including the [transition](real-powers.md#15-the-exact-transition) and [integer correction](real-powers.md#18-integer-lengths-and-random-time-requirements). The [Shannon theorem](shannon.pdf) treats exponents approaching one and conditional entropy.

Choose the starting vertex $U$ uniformly and write $Z$ for the last discovery. The smallest conditional entropy over all connected simple graphs is
$$
 \min_G H(Z\mid U)\sim\sqrt{2J}\frac{\log n}n,
 \qquad 5.5<J<10.43375,
$$
in nats. The [constant](real-powers.md#26-the-limiting-entropy-problem) is the minimum of $\mathbb E[X]\,(1+H(I))$ over admissible countable lists of independent exponential clocks, with maximum $X$ and winning index $I$.

## Late discoveries and independent clocks

[Decorated paths (14 pages)](decorated.pdf) · [LaTeX](decorated.tex) · [Proof](decorated.md) · [Checks](verify_decorated.py) · [Output](decorated.txt)

For $G(n,p)$ conditioned on connectivity with $1\ll d=np\ll\log n$, the final fixed number of discoveries have a joint limit. The label comparison holds in total variation, and the times in jump counts couple on the scale of the fluctuations. At $d=\log\log n+c$ with fixed $c$ the number of side branches along the final path tends to a Poisson variable of mean $e^{-c}/2$. Using $nd$ for the time normalization in place of the corrected volume shifts the limiting Gumbel variable by $e^{-c}$. The [connectivity estimate](decorated.md#2-connectivity-on-a-slightly-smaller-vertex-set) and the high-degree subgraph estimates also enter the recognition proof. See the [length and time estimates](lengths.md) for the underlying comparison.

[Research draft (16 pages)](late-clocks.pdf) · [LaTeX](late-clocks.tex) · [Proof](late-clocks.md) · [Rates](late_parameters.py) · [Checks](verify_late.py) · [Output](late-clocks.txt)

Suppose $1\ll d=np\ll\log n$ and condition on connectivity. For each vertex $i$ take an independent geometric clock with success probability equal to its stationary mass times the chance of no return within $\lceil(\log n)^{10}\rceil$ steps. Compare the last $r$ rings to the last $r$ discoveries, including labels and **exact integer step numbers**, from any start. The total variation distance given the graph is
$$
 1-\exp\!\left(-\frac{rd}{e^d-1}\right)+o(1)
$$
in probability, for every sequence $1\le r\le n$. The scale of the transition is $e^d/d$. An independent clock may leave a parent undiscovered after its only child is seen. [Section 6](late-clocks.md#6-the-exceptional-labels-and-the-total-variation-cost) shows how this one constraint accounts for the limiting distance.

The following papers vary what the observer records and which sampling rules are permitted.

| Model | Result |
| --- | --- |
| [Sampling from a common law](many-lengths.pdf) | [Repeated draws](many-lengths.md) use one distribution for every label and a separate sequence of times. |
| [Mixtures of independent scores](mixtures.pdf) | [Component counts and shared entropy](mixtures.md) depend on whether the observer records sets, order or step numbers. |
| [Critical mixture sizes](critical-mixtures.pdf) | The [transition](critical-mixtures.md) is Gaussian for $d=o(\sqrt{\log n})$. Integer depths can matter outside that regime. |
| [One dominant depth](set-window.pdf) | The [finite optimization](set-window.md) treats unordered sets and mutually independent scores inside each component. Some lattice cases for ordered samples remain open. |

## Expanding graphs with unequal degrees and graph symmetries

[Finishing matrices of well-connected graphs (15 pages)](extensions.pdf) · [LaTeX](extensions.tex) · [Neighborhoods and the finishing matrix (8 pages)](structure.pdf) · [LaTeX](structure.tex)

These two supplements continue the numbering of [the first random graph paper](recovery.pdf). Here $d/(\log n)^3\to\infty$, the degrees are between fixed positive multiples of $d$ and the second smallest eigenvalue of the combinatorial Laplacian is at least a fixed positive multiple of $d$. The following distinctions matter.

| Result | Restrictions on a graph with the same matrix |
| --- | --- |
| [Theorem 4](precise.md) allows unequal degrees and polynomial differences in the probabilities of finishing last. [Theorem 9](estimator.md) gives a convex fit of exponential rates followed by a matrix inverse. | Both graphs satisfy the degree and spectral hypotheses, with possibly different parameters. |
| [Theorem 5](precise.md) covers noncomplete edge-transitive targets, including sufficiently large such targets of linear minimum degree. | Any connected simple graph. At every size an edge-transitive, 3-connected noncomplete target must be a spanning subgraph of its competitor. |
| [Theorem 6](triangles.md) covers regular targets with $o(d/(\log n)^2)$ triangles per edge. This includes regular bipartite expanders of the stated degree scale. | Any connected simple graph. |
| [Theorem 7](near_complete.md) covers complements of connected regular graphs of degree $o(n/\log n)$. The corollaries give two disconnected cases. | Any connected simple graph. |
| [Theorem 8](bicliques.md) allows repeated neighborhoods, under bounds on adjacent codegrees and the density between large vertex sets. | Any connected simple graph. |

## A tree is determined by its finishing matrix

[Complete paper, 16 pages (PDF)](finishing.pdf) · [LaTeX source](finishing.tex) · [Reproduction](#reproduction)

**Computer-assisted proof draft for independent review.** For a finite connected simple graph on at least two vertices, let $P_{xy}$ be the probability that a simple random walk starting at $x$ discovers $y$ last. The starting vertex counts as visited.

**Theorem.** If a labelled tree $T$ and a connected simple graph $G$ on the same labels satisfy $P_G=P_T$, then $G=T$. The conclusion is unchanged up to isomorphism if the matrices agree after simultaneous permutation of rows and columns.

This covers the tree case of [Philip Weiss's question](https://mathoverflow.net/questions/519774/does-the-lov%C3%A1sz-winkler-random-walk-finishing-matrix-distinguish-graphs). The question for arbitrary pairs of graphs, apart from the known complete graph and cycle coincidence, remains open here. The proof uses three finite checks, all with exact arithmetic. There is no upper bound on the order of the input tree.

## Proof and reading order

The two-vertex case is immediate. Assume at least three vertices.

1. [Cut reconstruction](cuts.md), Sections 1–2, recovers every edge incident to a cut vertex. The cut vertices of the tree are its internal vertices. Thus $G$ can differ only by adding edges on the leaves.
2. [The sibling argument](extension.md) shows that all added edges join leaves with the same parent. If any are added, every leaf belongs to a nontrivial component of the added graph. No such component has a universal vertex. Section 5 and [its rational checker](verify_siblings.py) exclude orders through seven. The [degree argument](sparse.md) rules out degree one, so each component has minimum degree at least two.
3. At a parent $c$, give its outgoing edges independent rate-one clocks and pause them during each excursion. [The clock identities](clocks.md), Sections 1–2, express the observed finishing probabilities by integrals of the coverage densities of different groups of leaves.
4. If the tree has at least two internal vertices, an outside leaf can be reached only via a particular internal edge out of $c$. This gives a lower bound for the logarithmic derivative of the outside coverage distribution. [The two-segment argument](nonstar.md) uses that bound to exclude every nontrivial component. Its [integer certificate](verify_nonstar.py) checks 673 parameter boxes.
5. If the tree is a star, the next argument finishes the proof. It uses a [differential inequality for covering a cone](covariance.md) and an [overlap inequality for two independent times](geometry.md).

## The star case

Suppose there are $N$ leaves, and write $c$ for the centre. A nonempty addition must have at least two components, since $c$ remains a cut vertex. Each component has at least eight leaves, so $N\ge16$.

Fix any one component $S$ of order $s$. Take $F$ and $G_0$ to be the distribution functions of the times at which $S$ and the remaining leaves are covered in the clock at $c$, respectively. They are independent. Their densities $f$ and $g$ are continuous and positive for all positive times. For example, a prescribed finite sequence of single-leaf excursions can cover all but one target, which is then covered by the next ring. Each group together with the centre is a cone over a simple graph of minimum degree at least two. The graph on the remaining leaves may be disconnected.

In the tree, $P_{ci}=1/N$ for a leaf $i$, and $P_{ij}=1/(N-1)$ for distinct leaves. Hence, using (3) of [the clock identities](clocks.md) and summing over $i\in S$,

$$
q=\int_0^\infty fG_0\,dt=\frac{s}{N},\qquad
p=\int_0^\infty Fg\,dt=1-q,\qquad
\int_0^\infty fg\,dt=s\left(\frac{s}{N}-\frac{s-1}{N-1}\right)
=\frac{N}{N-1}pq .
$$

By [the shared-excursion calculation](covariance.md) both $F(1-F)\le(29/50)f$ and $G_0(1-G_0)\le(29/50)g$. The only finite step here is [a bound in three real variables](verify_covariance.py) on 1,909 boxes. By [the overlap lemma](geometry.md),

$$
\int_0^\infty fg\,dt\ge \frac{5/8}{29/50}\,pq
=\frac{125}{116}pq>\frac{16}{15}pq\ge\frac{N}{N-1}pq.
$$

Since $pq>0$, this is a contradiction. This proves the theorem.

## Reproduction

To rebuild the paper run `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf finishing.tex` in this directory. To reproduce the three finite checks use Python 3.10 or later. All three checks use only the standard library. The checks use exact rational or outward-rounded integer bounds throughout.

~~~sh
set -e
python3 -B verify_siblings.py > siblings.run
diff -u check_siblings.txt siblings.run
python3 -B verify_nonstar.py > nonstar.run
diff -u nonstar.txt nonstar.run
python3 -B verify_covariance.py > covariance.run
diff -u covariance.txt covariance.run
~~~

[Component log](check_siblings.txt) · [Two-segment log](nonstar.txt) · [Covariance log](covariance.txt)

## Alternate proof and independent checks

* [A shorter overlap proof](geometry_short.md) strengthens the integral bound by an explicit term. On a star it permits the same covariance constant with as few as eight leaves.
* [A proof without graph enumeration](no_enumeration.md) treats the four-cycle by hand, then uses stronger estimates on graphs of order at least five. Its two integer checks require [598 boxes](nonstar_tight.txt) and [1,081 polynomials](covariance_small.txt).
* [A polynomial certificate](covariance_poly.md) independently proves the scalar bound $29/50$ above. Bernstein subdivision checks all positive times, including the unbounded tail.
* [Fixed excursion counts](excursions.md) test the probabilistic comparisons directly on 36 base graphs. They give 34,040 tests of the endpoint comparison and 180 tests of the two-copy bound.

The reproduction commands for each variant are in its linked note. All are included in the repository's extended run.

## Additional checks

The [direct reconstruction algorithm](note.md) handles a tree promised as input. The [clock check](verify_clocks.py) compares the integral identities with 296 full finishing matrices. The [absolute bound](clocks.md), [cycle exclusion](cycles.md), [dense component bound](dense.md) and [order-ten enumeration](certificate.md) give additional routes to partial results. Their larger checks are optional for the theorem above.

~~~sh
python3 -B verify_clocks.py > clocks.run
diff -u clocks.txt clocks.run
python3 -B verify_cycles.py > cycles.run
diff -u cycles.txt cycles.run
g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
OMP_NUM_THREADS=3 ./verify_components 10 > components.run
diff -u components10.txt components.run
~~~
