# Combinatorics notes

[Original three notes (PDF)](combinatorics-notes.pdf) · [Download all notes and interactive boards (ZIP)](https://github.com/junyii37/combinatorics-notes/archive/refs/heads/main.zip) · [Verification log](verification.txt)

[12 月 27 日研究导读（中文）](RESEARCH-2026-12-27.zh.md) · [已有工作与结论范围](PRIOR-WORK-2026-12-27.zh.md)

## Research manuscripts · 26–27 December 2026

**[Sharp survivor distances on all trees](12-leaf-deletion/trees.pdf)** · [LaTeX](12-leaf-deletion/trees.tex) · [Proof guide](12-leaf-deletion/README.md) · [Checks](12-leaf-deletion/check_trees.txt)

For two independent runs of uniform leaf deletion, the minimum probability of coincidence over **all trees** with $n$ edges is asymptotic to $3^{1/3}(\log n/n)^{2/3}$. With maximum degree three the constant becomes $(146/21)^{1/3}$. The [all-tree argument](12-leaf-deletion/all-trees.md) gives the sharp leading term at every distance threshold $k=o(\sqrt n)$. The [degree bounds](12-leaf-deletion/degree-distance.md) also give the sharp simultaneous comparison with the path. [Stability](12-leaf-deletion/tree-stability.md) describes the geometry and survivor law at near equality. This is a research draft for independent review.

**[The entire distance profile](12-leaf-deletion/all-tree-profile.pdf)** · [Proof](12-leaf-deletion/all-tree-profile.md) · [Shorter argument](12-leaf-deletion/simultaneous-short.md) · [Rare common paths](12-leaf-deletion/common-tail.md)

Asymptotic optimality at one short distance determines all the other thresholds. The height from a median and the expected common path length give a [converse criterion](12-leaf-deletion/all-tree-profile.md#24-a-converse-from-height-and-common-path-length).

**[Several survivors under uniform leaf deletion](12-leaf-deletion/powers.pdf)** · [Proof](12-leaf-deletion/powers.md) · [Rational checks](12-leaf-deletion/check_powers.py) · [Independent full scan](12-leaf-deletion/check_powers_direct.md)

The sharp asymptotic for $\sum_v\Pr(X=v)^s$ changes at $s=2$. Balanced spiders attain the unrestricted leading constant for $1<s\le2$. For $s>2$ even [the best spider](12-leaf-deletion/powers.md#8-further-consequences-for-degrees-and-spiders) falls short. The minimum probability that three independent survivors agree is asymptotic to $\lambda(\log n/n)^{6/5}$ with $0.687911027<\lambda<0.687911039$.

**[Weighted pendant extensions](11-pendants/mixed-ordinary.pdf)** · [Proof guide and checks](11-pendants/README.md) · [All-order determinant theorem](11-pendants/laurent-minors.pdf)

A log-concave strong independence sequence becomes strictly log-concave after attaching a common list of pendant edges of arbitrary sizes at every vertex. The numerical theorem assumes a deletion bound and allows positive weights with geometric mean at least one. [Corollary 3](11-pendants/mixed-ordinary.pdf#page=2) covers additional lists with arbitrarily small product. A rational certificate covers the continuous parameters. A [separate argument](11-pendants/mixed-lc.pdf) handles equal sizes without enumeration.

**[How often can two walks finish together?](06-finishing/collision.pdf)** · [Proof](06-finishing/collision.md) · [Exact checks](06-finishing/verify_collision.py) · [More walks and prediction](06-finishing/collision.md#9-more-walks-and-two-prediction-problems)

For walks from the same uniform start, the smallest possible probability of different last vertices on a connected $n$-vertex graph is asymptotic to $(4/\sqrt3)\sqrt{\log n}/n$. Attaching a path to a clique attains the leading term. Every sequence attaining it must contain a [pendant path](06-finishing/collision.md#8-a-pendant-path-is-necessary) of length asymptotic to $\sqrt{3\log n}$. The [refinement](06-finishing/fine-collision.pdf) gives the next term $1/(2n)$, an explicit integer correction and a [two-integer restriction](06-finishing/fine-collision.md#1-integer-lengths-and-the-first-correction) on the path length in every exact maximizer for sufficiently large $n$.

**[Real powers of finishing probabilities](06-finishing/real-powers.pdf)** · [Proof](06-finishing/real-powers.md) · [Six checks](06-finishing/README.md#all-real-powers-above-one)

For every real $s>1$ the minimum of $n-\sum_{x,z}P_{xz}^s$ over connected simple graphs is given to a polynomially small error by an integer length and a finite list of exponential rates. A clique with a pendant path achieves the leading constant exactly for $s\ge s_*$, where $1.28837950<s_*<1.28837951$. At equality the next term favors one extra vertex of degree proportional to $n/\log n$.

**[The minimum entropy of the last discovery](06-finishing/shannon.pdf)** · [Proof](06-finishing/shannon.md) · [Checks](06-finishing/README.md#the-shannon-minimum-and-exponents-tending-to-one)

Let $U$ be the uniform start and $Z$ the last vertex discovered. The smallest $H(Z\mid U)$ over connected simple graphs is asymptotic to $\sqrt{2J}(\log n)/n$ nats. The [variational constant](06-finishing/real-powers.md#26-the-limiting-entropy-problem) satisfies $5.5<J<10.43375$. The result covers arbitrary exponents tending to one from above. Near equality forces a pendant path and a remaining graph of density tending to one.

**[A single probability for small connected graphs](06-finishing/finite.pdf)** · [Proof](06-finishing/finite.md) · [Full enumeration](06-finishing/finite.txt) · [Three noncut vertices](06-finishing/three.txt)

Start two simple random walks independently from the same uniformly chosen vertex. At each order through ten, the probability that their last new vertices agree distinguishes connected graphs up to isomorphism, with the sole exception of the cycle and complete graph. This covers 11,716,571 types at order ten. Within the class with exactly three noncut vertices the [calculation](06-finishing/finite.md#4-three-noncut-vertices) goes through order 1,000. Run `python3 -B verify_all.py --finishing-ten` for these checks. The [exact inverse search](06-finishing/exact.md) takes the full matrix as input and lists matching labelled graphs at small orders.

**[Last discoveries at the connectivity threshold](06-finishing/window-recovery.pdf)** · [LaTeX](06-finishing/window-recovery.tex) · [Proof](06-finishing/window-recovery.md) · [Reconstruction program](06-finishing/reconstruct_random.py) · [Examples](06-finishing/random-rule.txt)

For every edge probability $p=p_n$, the chance that $G(n,p)$ is connected and determined by its finishing matrix among all connected simple graphs is
$$
 \Pr(G(n,p)\text{ is connected})-p^{\binom n2}+o(1).
$$
The complete graph shares its matrix with the cycle. At $np=\log n+c$ the expression tends to $\exp(-e^{-c})$. [Two reconstruction rules](06-finishing/window-recovery.md#10-an-algorithm-that-does-not-use-the-edge-probability) work across these regimes without knowing $p$. The [second](06-finishing/window-recovery.md#11-a-reconstruction-rule-with-one-inverse) needs only one matrix inversion and $O(n^3)$ further arithmetic operations and comparisons. This estimate is additive. [Conditional on connectivity](06-finishing/all-diverging.pdf), the probability of determination is $1-p^{\binom n2}+o(1)$ for **every** $np\to\infty$, even when connectivity is rare. A [reconstruction algorithm](06-finishing/README.md#all-diverging-mean-degrees) takes polynomial time in the length of the exact rational input. For $np\ge M\log\log n$ with a sufficiently large constant $M$, [at most four inverses](06-finishing/README.md#recovery-down-to-an-iterated-logarithm) suffice. See also [the law of the last few discoveries](06-finishing/decorated.pdf). The proof also uses the [almost complete case](06-finishing/dense-recovery.pdf) and the two papers below. A [deterministic result](06-finishing/dense-recovery.md#9-nonregular-complements-of-subpolynomial-degree) covers every nonregular complement of subpolynomial maximum degree.

**[Conditional reconstruction at large fixed mean degree](06-finishing/fixed-recovery.pdf)** · [Proof](06-finishing/fixed-recovery.md) · [Recovery program](06-finishing/reconstruct_fixed.py) · [Checks](06-finishing/fixed-recovery.txt)

[Corollary 3](06-finishing/fixed-recovery.md#one-rule-across-the-two-degree-ranges) extends the conditional probability $1-p^{\binom n2}+o(1)$ to all sequences with $np\ge D_0$ for some absolute constant $D_0$. A single polynomial-time rule given the exact rational matrix recovers the sampled graph with probability $1-o(1)$, choosing the complete graph in the uniform case. The proof gives no numerical value of $D_0$. The example code uses a simplex solver, whose running time can be exponential.

**[Independent clocks for the final discoveries](06-finishing/late-clocks.pdf)** · [Proof](06-finishing/late-clocks.md) · [Clock parameters](06-finishing/late_parameters.py) · [Checks](06-finishing/verify_late.py)

For a connected $G(n,p)$ with $1\ll d=np\ll\log n$, compare the last $r$ discoveries of a simple random walk to independent geometric clocks based on return probabilities. For the joint list of labels and **integer discovery steps**, the total variation distance is $1-\exp(-rd/(e^d-1))+o(1)$ in probability over the graph, uniformly in the start. [The proof](06-finishing/late-clocks.md#6-the-exceptional-labels-and-the-total-variation-cost) identifies the order of parents and leaves as the source of the transition. The [optimal approximation theorem](06-finishing/mixtures.pdf) gives the same limiting error even when every independent score law is free to vary. It also gives the sharp leading entropy cost of adding shared randomness.

[At the critical mixture sizes](06-finishing/critical-mixtures.pdf) the error shows a Gaussian transition when $d=o(\sqrt{\log n})$. For larger $d$ the integer path lengths matter. The [bounds](06-finishing/critical-mixtures.md) can leave an interval of bounded width in the logarithm of the component count unresolved at a lattice mass. The [single-depth result](06-finishing/set-window.pdf) resolves this window for unordered sets with mutually independent scores inside each component when one depth dominates. A [separate comparison](06-finishing/many-lengths.pdf) treats sampling all the labels from one common distribution.

**[Last discoveries and arbitrary sparse complements](06-finishing/constant-complements.pdf)** · [Proof](06-finishing/constant-complements.md) · [Finite checks](06-finishing/check_tilt.txt)

For some absolute $c>0$ and all sufficiently large $n$, delete at least one edge from $K_n$ and at most $c\,n\log\log n/\log n$ edges at each vertex. The finishing matrix determines the graph among all connected simple graphs. The proof covers arbitrary components and unequal degrees, extending the [earlier bound](06-finishing/missing-degrees.pdf) of $o(n/\log n)$ and using the [regular case](06-finishing/regular-full-range.pdf).

**[Last discoveries on bounded-degree expanders](06-finishing/bounded-recovery.pdf)** · [Proof](06-finishing/bounded-recovery.md) · [Recovery rule](06-finishing/reconstruct_bounded.py) · [Checks](06-finishing/bounded-recovery.txt)

Fix a maximum degree bound and a positive lower bound on the combinatorial Laplacian gap. Every sufficiently large graph satisfying these two bounds is determined among all connected simple graphs. The graph can have many cut vertices and short cycles. This covers [two cycles joined by a uniformly random matching](06-finishing/bounded-recovery.md#two-cycles-joined-by-a-random-matching) with probability tending to one.

**[Last discoveries determine sparse random graphs](06-finishing/sparse-recovery.pdf)** · [LaTeX](06-finishing/sparse-recovery.tex) · [Proof](06-finishing/sparse-recovery.md) · [Examples](06-finishing/sparse-recovery.txt)

The distribution of the last vertex discovered by a simple random walk from each start determines a uniform random $d$-regular graph for every fixed $d\ge3$ with probability tending to one. The [same conclusion](06-finishing/sparse-recovery.md#10-random-graphs) holds in $G(n,p)$ when $np\ge(1+\epsilon)\log n$ and $p\le1-\epsilon$. Competing graphs can be arbitrary connected simple graphs.

**[Recognizing almost all graphs by last-visited probabilities](06-finishing/recovery.pdf)** · [LaTeX](06-finishing/recovery.tex) · [Probability estimates](06-finishing/mixing.md) · [Reconstruction](06-finishing/recovery.md)

For almost every labelled graph, the probabilities of discovering each vertex last from each starting point determine the graph among **all connected simple graphs**. This also holds for sufficiently large dense noncomplete arc-transitive graphs. For these targets an inverse matrix and a threshold recover every edge even with entrywise errors $o(n^{-2})$.

**[Finishing matrices of well-connected graphs](06-finishing/extensions.pdf)** · [Neighborhoods and the finishing matrix](06-finishing/structure.pdf) · [Hypotheses and checks](06-finishing/README.md#expanding-graphs-with-unequal-degrees-and-graph-symmetries)

For expanders of comparable degrees at scale $d/(\log n)^3\to\infty$, a [convex fit of independent exponential rates](06-finishing/estimator.md) and a matrix inverse reconstruct the graph. The uniqueness proof permits arbitrary connected simple competitors for noncomplete edge-transitive targets and for several classes of regular targets including those with few triangles per edge.

**[Finishing matrices and tree reconstruction](06-finishing/finishing.pdf)** · [LaTeX](06-finishing/finishing.tex) · [Proof guide and checks](06-finishing/README.md) · [Alternative proof](06-finishing/no_enumeration.md)

A labelled tree is determined among **all connected simple graphs** by the distribution of the last new vertex of a random walk from each starting point. The proof covers all tree sizes. It uses [a covariance estimate](06-finishing/covariance.md) and [a calculus lemma](06-finishing/geometry.md) for stars. The full classification of pairs of non-tree graphs remains open here. These are computer-assisted research drafts for independent review. The extended run includes the new Python checks for topics 05, 06 and 11.

**[Entropy with few count relations](05-entropy/relations.pdf)** · [LaTeX](05-entropy/relations.tex) · [Three results](05-entropy/README.md#few-count-relations) · [Rational certificate](05-entropy/check_all_lines.py)

Group the equal weights of a positive Bernoulli sum into $k$ counts. If all differences between count vectors giving the same sum span at most one dimension, then $-p(1-p)H''(p)\ge1/50$ for arbitrary multiplicities and common probability $p$. Two [analytic estimates](05-entropy/low-rank.md) also give strict concavity in higher ranks, including [rank $o(\sqrt k)$](05-entropy/leverage.md) for sufficiently large $k$.

**[Entropy of weighted Bernoulli sums](05-entropy/multiplicities.pdf)** · [LaTeX](05-entropy/multiplicities.tex) · [Four results](05-entropy/README.md#repeated-weights) · [Rational certificate](05-entropy/verify_two_weights_exact.cpp)

For independent counts $I\sim\mathrm{Bin}(n,p)$ and $J\sim\mathrm{Bin}(m,p)$ with $n,m\ge1$ and any $a,b>0$, the entropy in nats of $aI+bJ$ satisfies $-p(1-p)H''(p)>1/100$. With $k\ge3$ distinct positive weight values, [an analytic bound](05-entropy/many-repetitions.md) gives strict concavity if every multiplicity is at least $256k^2$. Other cases follow from [relations between count vectors](05-entropy/unit-relation.md).

**[Entropy increments for Fibonacci recurrences](05-entropy/entropy.pdf)** · [LaTeX](05-entropy/entropy.tex) · [Variable orders](05-entropy/chains.md) · [Initial values](05-entropy/chains-initial.md)

Each entropy increment is strictly concave when the new weight equals the sum of the last two or more weights, or exceeds the preceding total. The order may vary at each step. For $a_1=2$, $a_2>2$ and $a_{j+1}=a_j+a_{j-1}+1$, the entropy in [Neunhäuserer's question](https://mathoverflow.net/questions/514729) is strictly concave for every length. The entropy rate is strictly concave at the golden ratio and [all higher multinacci bases](05-entropy/multinacci.md). [Independent integer checks](05-entropy/fib-integer.md) cover the fixed Fibonacci case.

**[Entropy with separate success probabilities](05-entropy/README.md)** · [One relation](05-entropy/heterogeneous.md) · [Overlapping relations](05-entropy/separated.md)

For three distinct weights $u,v,u+v$ the entropy of the weighted sum has a negative definite Hessian in the open cube. For the existing solutions of Case 2 see [the earlier public proofs](05-entropy/README.md#separate-success-probabilities). The [five-weight example](05-entropy/distinct.md) fails joint concavity. With one common probability, strict concavity holds for [two blocks of arbitrary size](05-entropy/two-blocks.md). [Adding a block of large weights](05-entropy/large-block.md) also preserves concavity under an explicit size condition. The unrestricted common-parameter problem remains open here.

**[Survivor distances under uniform leaf deletion](12-leaf-deletion/spiders.pdf)** · [LaTeX](12-leaf-deletion/spiders.tex) · [Proof guide](12-leaf-deletion/README.md)

With $N$ edges and arbitrary positive arm lengths, the minimum collision probability under uniform leaf deletion is asymptotic to $3^{1/3}(\log N/N)^{2/3}$. The [proof](12-leaf-deletion/arbitrary.md) also gives sharp short-distance constants and [a criterion for optimality](12-leaf-deletion/profile.md). [Splitting the hub](12-leaf-deletion/core.md) into a tree of bounded size preserves the minimum. A four-point formula also gives a [criterion for growing central trees](12-leaf-deletion/growing.md).

**[Maximum degree three suffices to beat the path](12-leaf-deletion/degree.md)** · [Construction](12-leaf-deletion/degree_tree.py) · [Proof from page 19](12-leaf-deletion/spiders.pdf#page=19)

For every sufficiently large number $n$ of edges there are trees of maximum degree three with collision probability asymptotic to $(146/21)^{1/3}(\log n/n)^{2/3}$, of smaller order than on a path. [One subcubic tree](12-leaf-deletion/degree.md#21-one-subcubic-tree-for-a-growing-range-of-thresholds) also beats the path simultaneously at every threshold up to a growing $m=o(\sqrt n)$. The matching collision lower bound assumes the size and diameter conditions (39) on the central subtree. The [all-tree draft](12-leaf-deletion/degree-distance.md) removes those conditions.

**[The smallest balanced spider to beat the path](12-leaf-deletion/balanced.md)** · [Exact bounds](12-leaf-deletion/note.md) · [Two-sided comparison across 32 sizes](12-leaf-deletion/window.md)

Under uniform leaf deletion, exactly one balanced spider on at most 277,809 vertices has survivor collision probability below that of a path of the same order. It has 16 arms of length 17,363. The [integer scan](12-leaf-deletion/balanced.txt) handles 7,500,410 other spiders with up to 29 arms. A [separate bound](12-leaf-deletion/hubs.md) treats all larger arm counts.

**[Minimal rules for three-move subtraction games](07-subtraction/subtraction.pdf)** · [LaTeX](07-subtraction/subtraction.tex) · [Proof guide and checks](07-subtraction/README.md)

Every three-move game has only inclusion-minimal realizations of size at most five, even with a positive preperiod. This gives a negative answer to [Liu's question](https://arxiv.org/pdf/2612.40476v1#page=4). The paper classifies these tables, counts them by size and proves a sharp worst-case bound of $(8/25)C^2+O(C)$ on the heap index needed to recover them from initial data, for largest move at most $C$.

**[Real zeros of independence polynomials under coning and coronas](13-corona/corona.pdf)** · GPT-6.3 Astra · [LaTeX](13-corona/corona.tex) · [Lean proof](13-corona/Corona.lean) · [All 203 smallest examples](13-corona/examples.tsv)

Adding a universal vertex can turn a nonreal pair into two simple real roots. An eight-vertex planar bipartite graph refutes [Levit and Mandrescu, Conjecture 6.2](https://doi.org/10.1016/j.dam.2015.09.021). The [proof and checks](13-corona/README.md) give sharp minima for order and independence number, two infinite families, and a real-rootedness criterion for general coronas in Problem 6.3.

**[Strict log-concavity for pendant extensions of hypergraphs](11-pendants/pendants.pdf)** · GPT-6.3 Astra · [LaTeX](11-pendants/pendants.tex) · [Proof guide and checks](11-pendants/README.md)

Given a hypergraph with a real-rooted strong independence polynomial, attach the same list of pendant edges at every vertex. The new coefficients are strictly log-concave even when the sizes within the list differ. For equal sizes, log-concavity of $p_j/\binom nj$ suffices. [Section 7](11-pendants/pendants.pdf#page=9) gives further results under ordinary log-concavity, including an integer certificate through 30 vertices and ten equal-sized attachments per vertex. Strict unimodality by itself can be lost.

**[Equal harmonic gradients in a ladder and repeated square sizes](08-gradients/gradients.pdf)** · GPT-6.3 Astra · [LaTeX](08-gradients/gradients.tex) · [Proof guide and checks](08-gradients/README.md)

An explicit disk map on $2m+6$ vertices gives $m$ disjoint interior edges with a common gradient equal to one third of a boundary difference. This answers [Nie’s Conjecture 2](https://arxiv.org/pdf/2612.40591v1#page=19) and yields a counting bound for simple squared rectangles with few repeated tile sizes.

## Research notes · 26 December 2026

These working proofs and computational certificates await independent mathematical review. Each note states which part of the source question it addresses. No claim of priority is intended.

| Problem | Result | Further reading |
|---|---|---|
| [04 · Cubes built from slabs](04-cubes/cycles.md) | For $n\le 10$ the only feasible pairs of slab count and cube side are $(1,1)$ and $(3,6)$. | [An independent section argument through nine](04-cubes/note.md). Whether infinitely many sizes work remains open here. |
| [05 · Entropy of weighted Bernoulli sums](05-entropy/README.md) | For arbitrary positive real weights and independent Bernoulli variables with common parameter $0<p<1$, exact rational bounds give $-p(1-p)H''(p)>1$ in nats for $2\le n\le6$. | [Joint concavity for one relation](05-entropy/heterogeneous.md) includes the [previously settled Case 2](05-entropy/README.md#separate-success-probabilities). [Five distinct weights](05-entropy/distinct.md) can fail joint concavity. |
| [06 · Last vertex of a random walk](06-finishing/note.md) | The finishing matrix reconstructs a labelled tree within the class of trees. In any connected simple graph it determines [every edge incident to a cut vertex](06-finishing/cuts.md). | [The tree theorem](06-finishing/README.md) covers every tree among arbitrary connected simple graphs, including stars. |
| [07 · Subtraction games](07-subtraction/README.md) | All three-move tables, including positive preperiods, have the same minimal realizations for outcomes and for nim values. The sharp maximum size is five. | [Original pure-period proof](07-subtraction/note.md) and [exact counts](07-subtraction/counts.md). |
| [08 · Equal harmonic gradients](08-gradients/note.md) | The recursively constructed 3-connected disk map has $`2\cdot4^{k-1}`$ marked edges with identical oriented gradients for every boundary assignment. | [Nie, Conjecture 2](https://arxiv.org/pdf/2612.40591v1#page=19) and the [four insertion faces](08-gradients/patch.svg). |
| [09 · Nonattacking teams](09-chess-teams/note.md) | Four teams can place exactly $\lfloor n^2/6\rfloor$ bishops per team at optimum. Five teams on a $5\times5$ board can place exactly three knights each. | The [bishop conjecture on Friedman's page](https://erich-friedman.github.io/mathmagic/0305.html) predicts 22 on side 12. The [illustrated construction](09-chess-teams/teams.svg) places 24. |

## Three further problems · 26 December 2026

| Problem | Result | Scope and checks |
|---|---|---|
| [10 · Normal magic squares and Sidon sets](10-magic/note.md) | We enumerated 208,606 admissible lines at order ten. In a counterexample, both the row and column partitions would have to contain a doubling pair, a gap-two pair and [several other patterns](10-magic/patterns.md). | Ten restricted searches exclude specific classes of partitions. The unrestricted order-ten case remains open here. |
| [11 · Pendant hyperedges](11-pendants/README.md) | The [paper](11-pendants/pendants.pdf) proves strict log-concavity for a fixed list of sizes at each vertex and a real-rooted input. An [alternative proof](11-pendants/note.md) treats equal sizes. | For $b\ge3$ even strict unimodality of the input is insufficient for output unimodality. The [companion proof](11-pendants/joins.md) includes an explicit example with 47,556 original vertices. |
| [12 · Uniform leaf deletion](12-leaf-deletion/note.md) | A spider with 16 arms of 17,363 edges each has lower survivor collision probability than a path of the same order. | The [comparison across 32 sizes](12-leaf-deletion/window.md) changes sign three times. This example is [minimal among balanced spiders](12-leaf-deletion/balanced.md). Global minimality remains open here. |

## Original notes · 20 December 2026

The illustrated PDF covers the three topics below. The repository ZIP includes all thirteen topics and their offline checks.

<img align="right" width="224" src="03-chess/queens.png" alt="Ten teal queens and six orange queens. Five lines connect the orange queen at row 5, column 2 to its targets.">

Each teal queen sees three orange queens. Each orange queen sees five teal queens. No queen sees another of its own color.

Counting visible pairs shows that the two populations must be in the ratio 5 to 3. Could eight queens suffice? The [geometric argument](03-chess/README.md) rules out eight, so the sixteen queens shown here are optimal.

To explore the seven boards, extract the ZIP and open `03-chess/atlas.html` in a browser. Select a piece to see its targets, then follow a target to see what it attacks.

<br clear="all">

### [Permutation Penney games](01-penney/rotation.md)

[Roy Choudhury, Question 7.1](https://arxiv.org/pdf/2611.28063#page=11)

Suppose a game on permutations of length $k \ge 3$ ends on draw $n>k$. The right rotation $B$ of the first player's pattern satisfies

```math
(k+1)\left(\Pr(B\text{ wins}\mid T=n)-\frac12\right)\ge\frac{1174}{11127}.
```

The constant is sharp. Equality occurs on draw nine for the starting patterns 132 and 312. For 132 against 213, independent enumeration reproduces the counts 5,270 and 5,857 in [Roy Choudhury’s data](https://github.com/bvrtoverfitprimes/penney-rotation/blob/ec1bc1ab45be08ddd6130aa330d1a3af2f1d6fac/data/finite_horizon.json#L152-L161).

### [Distinct pairwise unions](02-set-unions/mo487716-en.md)

[Wiesner, MathOverflow 487716](https://mathoverflow.net/questions/487716/lower-bound-for-a-family-of-set-unions)

Suppose each pair of the $h$ families shares at least $h$ sets, no set belongs to three families, and choosing one set from each family always gives an empty intersection. The minimum number of distinct unions of two different sets is

```math
M(h)=\frac{3^{2/3}}2h^2+O(h^{5/3}).
```

The lower bound uses a basis of incidence vectors and a projection inequality. The upper bound uses triples and disjoint pools of auxiliary points. An [alternative finite-field construction](02-set-unions/affine-construction.md) also gives the leading constant.

### [Chessboard visibility](03-chess/README.md)

[Friedman, Math Magic, February 2007](https://erich-friedman.github.io/mathmagic/0207.html)

Seven [explicit boards](03-chess/found) give existence results. The queen cases $(4,6)$, $(4,7)$ and $(4,8)$ are impossible. The proof of minimality for $(3,5)$ concerns the number of queens. The six other constructions carry no optimality claim.

## Reproducing the checks

Run the following command from the repository root with Python 3.10 or later. The scripts use only the standard library and work offline.

```sh
python3 verify_all.py
```

| Note | What the code checks |
| --- | --- |
| Permutations | Two implementations check the finite part for lengths 3 and 4. Direct enumeration of all $9!$ orderings verifies the example. Additional tests cover the overlap bounds. |
| Set unions | All 65,536 families on a four-point ground set are screened for the covering hypothesis. The checker enumerates intersections in five small instances, constructs all 135,200 sets at $h=65$, and tests the affine blocks in the appendix. |
| Chessboards | A separate checker tests visibility for all seven boards, totaling 608 pieces and 2,396 directed attacks. |
| Slab cubes | The Python check uses three consistent axis projections through seven slabs. The C++17 checks are needed to reproduce the two longer exclusions. |
| Entropy | The checker enumerates all equality patterns and certifies every parameter interval by rational arithmetic. It also checks the sparse examples. |
| Finishing matrices | The programs reconstruct 200 trees through order ten, test recovery of edges incident to cut vertices on 771 connected labelled graphs through order five and exclude 787 candidate types of sibling components. |
| Subtraction games | The default run checks local certificates through maximum move 40, enumerates prefix fits through 20 and compares 7,658 minimal tables across 168 two-part words. The older pure-period test runs through 36. |
| Gradients | Exact Dirichlet solves verify all ladder rungs for 36 choices of $m$ through 512. The earlier recursive construction is checked through level four. Vertex deletions test connectivity for $m\le32$ and through level three, respectively. |
| Chess teams | The verifier checks the illustration, all 53,130 five-hole patterns for knights, and the four-team optima for bishops through side 12. |
| Magic squares | The Python check generates all lines through order seven by pair sums and verifies four sample partitions at order nine. The C++17 suite reproduces the order-ten restrictions. |
| Pendant hyperedges | Exact checks include 412,300 polynomial certificates for log-concave inputs, the marked-factor proof for unequal edge sizes, direct hypergraph counts, bounds for prescribed orders and a graph with 47,556 vertices whose sequence loses unimodality after adding three leaves per vertex. |
| Leaf deletion | Two independent quadrature certificates compare spiders to paths. A third program certifies the lower bound for at least 30 arms by checking 9,260 possible minimum arm lengths. |
| Cones and coronas | A nine-column discriminant sieve checks the order bound. The independent census generates all 12,346 simple graphs of order eight up to isomorphism and checks the 203 representatives. |

For the slab enumerations, magic-square searches and [balanced-spider scan](12-leaf-deletion/balanced.md) use `python3 verify_all.py --cpp`. Use a C++17 compiler with unsigned 128-bit integer support such as GCC or Clang (`c++` or the executable named by `CXX`). The runner builds in a temporary directory, checks the [colouring](04-cubes/cycles.txt) and [section](04-cubes/sections.txt) enumerations, generates magic-square lines through order ten, enumerates partitions through order eight, compares the ten restricted searches with [their recorded counts](10-magic/obstructions.txt) and checks the [spider bounds](12-leaf-deletion/balanced.txt). The tests can take several minutes.

The [multiplicity paper](05-entropy/multiplicities.pdf) also has a GMP certificate and a separate arithmetic replay. Use `python3 -B verify_all.py --entropy-exact` for that paper alone or add `--entropy-exact` to the extended run. See the [requirements](05-entropy/README.md#verifying-the-multiplicity-results).

For the full run use `python3 verify_all.py --extended`. This includes both suites above and checks the larger transcripts for [341,376 local certificates](07-subtraction/rigidity-128.txt), [17,296 prefix enumerations](07-subtraction/prefix-48.txt), [34,220 periodicity checks](07-subtraction/verification-60.txt), [296 full finishing matrices](06-finishing/clocks.txt), [673 two-segment boxes](06-finishing/nonstar.txt), [1,909 covariance boxes](06-finishing/covariance.txt) and [27,475 connected graphs](06-finishing/verification_long.txt). It also certifies [7,644 gap lists](05-entropy/chains.txt) for entropy increments using IEEE 754 binary64 arithmetic with gradual underflow and separate operations. The default Python run is recorded in [verification.txt](verification.txt).

The general arguments, including the asymptotic estimates and the geometric impossibility proofs, are in the notes. Passing the scripts certifies only the stated finite checks.

## Related work on the original three topics

Roy Choudhury's [Theorem 1.3 and Table 5](https://arxiv.org/pdf/2611.28063) give the unconditional advantage and finite comparisons through draw 11. The [analysis of Question 7.2](https://isitsolved.com/journal/2611.00128/the-minimum-rotation-advantage-in-permutation-penney-games) concerns the unconditional minimum. A [Lean verification](https://github.com/rainwangphy/aftd/blob/efd9143ab7db0b28f6039b4f6875ce26d68bb5d5/lean/AFTD/Kb/Tcs/PenneyRotationAdvantageK3N4Direct.lean) covers the case $k=3$, $n=4$ of Question 7.1.

On 20 December 2026, MathOverflow question 487716 showed no posted answer and the ten chess entries were marked with question marks in the table dated 12 December 2026. A search of the original sources, arXiv, public problem discussions and GitHub found no equivalent general proofs or matching set of chess results. The search was limited to publicly accessible material and does not establish priority.

OpenAI Codex helped develop the arguments, write the notes and implement the checks. These are working notes awaiting independent mathematical review. Corrections and references to earlier work are welcome.
