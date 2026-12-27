# Which graphs are determined by the finishing matrix?

[Guide to the 27 December results (Chinese)](../RESEARCH-2026-12-27.zh.md) · [Comparison with earlier work (Chinese)](../PRIOR-WORK-2026-12-27.zh.md)

For the inverse problem see [Weiss](https://mathoverflow.net/questions/519774) and [McKay's comments on the matrix identity due to Astra and on finite computations](https://mathoverflow.net/questions/519774#comment1357447_519774). The public discussion includes the [entrance law](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086910027), [tree-against-tree recovery](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8087306350), and [cut incidences](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099449801). We retain these inputs here with proofs. The graph classes, competitors and data given in each result below are part of its statement.

## How often can walks finish together?

[Research draft (11 pages)](collision.pdf) · [LaTeX](collision.tex) · [Proof](collision.md) · [Exact checks](verify_collision.py) · [Results](collision.txt)

Start two walks independently at the same uniform vertex. Let $h$ be the probability that the two last discoveries agree. Over all connected simple graphs on $n$ vertices,
$$
 \min_G (1-h(G))=\left(\frac4{\sqrt3}+o(1)\right)\frac{\sqrt{\log n}}n.
$$
A complete graph with a path of about $\sqrt{3\log n}$ edges attached to one vertex attains this leading term. [Theorem 2](collision.md#8-a-pendant-path-is-necessary) shows that every sequence attaining the same leading term contains a pendant path of asymptotically this length.

[The refinement (8 pages)](fine-collision.pdf) · [LaTeX](fine-collision.tex) · [Proof](fine-collision.md) · [Rational checks](verify_fine.py) · [Results](fine-collision.txt)

Writing $H_n=\sum_{j=1}^n1/j$, we obtain the integer comparison
$$
 \min_G n(1-h(G))=\min_{k\in\mathbb Z_{\ge1}}\left(\frac{2k}3+\frac12+\frac{2H_n-1/6}k\right)+O(n^{-1/100}).
$$
For sufficiently large $n$, each maximizer has a pendant path from its most likely last discovery to the first branch point. Its length is a floor or ceiling of $\sqrt{3H_n-1/4}$. This leaves open which graph is exactly extremal at each large finite order.

For $s\ge2$ independent walks from a common uniform start, [Theorem 3](collision.md#9-more-walks-and-two-prediction-problems) gives the constant $2s/\sqrt{s+1}$ and the necessary length $\sqrt{(s+1)\log n}$ to first order. It also gives the sharp prediction error for guessing the last vertex, both with and without the starting label. [Section 10](collision.md#10-an-exact-formula-on-the-construction) gives a product formula on the construction.

~~~sh
python3 -ESB verify_collision.py | diff -u collision.txt -
python3 -ESB verify_fine.py | diff -u fine-collision.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf collision.tex fine-collision.tex
~~~

### All real powers above one

[Research draft (43 pages)](real-powers.pdf) · [LaTeX](real-powers.tex) · [Proof](real-powers.md) · [Threshold](real-powers.md#15-the-exact-transition) · [Integer correction](real-powers.md#18-integer-lengths-and-random-time-requirements)

Let $D_s=n-\sum_{x,z}P_{xz}^s$. For every fixed $s>1$,
$$
 \min_G D_s(G)\sim 2\sqrt{\frac{sI_s}{s+1}}\sqrt{\log n}.
$$
The [finite minimum](real-powers.md#1-a-finite-optimization) defining $I_s$ uses independent exponential arrivals competing with a deadline of one. Its value equals $s$ precisely for $s\ge s_*$, where
$$
 \sup_{t>0}(t+e^{-t})e^{-(s_*-1)t}=s_*,
 \qquad 1.28837950<s_*<1.28837951.
$$
Below this threshold a clique with a single pendant path misses the leading constant. At $s=1.1$ even one extra vertex is insufficient. At $s=s_*$ the first correction selects one extra vertex, and [Theorem 5](real-powers.md#24-integer-rounding-at-the-transition) gives a shift between $0.29286$ and $0.29287$ in the length used for rounding. For every fixed $s>1$, [Theorem 3](real-powers.md#18-integer-lengths-and-random-time-requirements) estimates the minimum to error $O_s(n^{-\min(1,s-1)/100})$ by using a random deadline. [Theorem 6](real-powers.md#26-the-limiting-entropy-problem) describes the limit as $s$ decreases to one after the limit in graph order.

The six scripts below need only the Python standard library. The first four certify scalar inequalities used in the proofs. The other two compare identities against exact small examples, including 45 graphs, 248 checks of the random deadline and 2,325 checks of integer interpolation.

~~~sh
set -e -o pipefail
for name in check_powers check_one_state check_threshold expand_threshold check_models check_rounding
do
    python3 -ESB "$name.py" | diff -u "$name.txt" -
done
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf real-powers.tex
~~~

### The Shannon minimum and exponents tending to one

[Research draft (18 pages)](shannon.pdf) · [LaTeX](shannon.tex) · [Proof](shannon.md) · [Stability](shannon.md#8-what-must-an-asymptotically-optimal-core-look-like) · [Rare outcomes](shannon.md#9-rare-outcomes-and-the-small-degrees)

Choose the starting vertex $U$ uniformly and write $Z$ for the last discovery. The smallest conditional entropy over all connected simple graphs is
$$
 \min_G H(Z\mid U)\sim\sqrt{2J}\frac{\log n}n,
 \qquad 5.5<J<10.43375,
$$
in nats. The [constant](real-powers.md#26-the-limiting-entropy-problem) is the minimum of $\mathbb E[X]\,(1+H(I))$ over admissible countable lists of independent exponential clocks, with maximum $X$ and winning index $I$.

For every sequence $g>0$ tending to zero, the minimum of $(n-\sum_{x,y}P_{xy}^{1+g})/g$ is asymptotic to $\sqrt{2J(\log n)(1-n^{-g})/g}$. This joint limit requires a separate argument from the fixed-power comparison. Near equality forces the density of the remaining graph after removing a pendant path to tend to one.

~~~sh
set -e -o pipefail
for name in check_shannon_core check_shannon_upper check_shannon_rare
do
    python3 -ESB "$name.py" | diff -u "$name.txt" -
done
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf shannon.tex
~~~

## One probability from two walks

[Research draft (6 pages)](finite.pdf) · [LaTeX](finite.tex) · [Proof and algorithm](finite.md) · [All connected graphs through order ten](finite.txt) · [Rational cross-check](finite-rational.txt) · [Three noncut vertices](three.txt)

Start two independent walks at the **same** uniformly chosen vertex. The probability that they finish at the same vertex is $h(G)=\sum_{x,y}P_{xy}^2/n$. For each fixed order through ten this single probability separates all connected simple graphs up to isomorphism except the cycle and complete graph. At order ten the [program](verify_finishing.cpp) checks 11,716,571 types. It recomputes all 31,599 pairs tied at the first modulus with a second modulus. Every one separates. The sum of the orbit sizes agrees with the independent count of labelled connected graphs.

For graphs with exactly three noncut vertices, a [short formula](finite.md#4-three-noncut-vertices) proves the same distinction **within that class** by computation through order 1,000. The [enumerator](verify_three.cpp) and [rational verifier](verify_three.py) cover 55,555,389 types. This gives no all-order classification.

The [original discussion](https://mathoverflow.net/questions/519774) already reports experiments with the full matrix through order eleven and its symmetries through order ten. We check the symmetry assertion independently and study the coarser statistic $h$. See the [reproduction instructions](finite.md#reproduction). For all three transcripts run the following from the repository root with a C++17 compiler supporting OpenMP. Omit the environment variable for a serial build.

~~~sh
OMP_NUM_THREADS=2 python3 -B verify_all.py --finishing-ten
~~~

### An exact search for small labelled inputs

[Method and example](exact.md) · [Inverse search](reconstruct_exact.py) · [Cross-check](verify_exact.py) · [Output](exact.txt)

The exact search enumerates compatible neighborhoods and recomputes each surviving matrix by inclusion-exclusion with rational arithmetic. It returns the first match or, with `--all`, every labelled solution. The algorithm can be exponential. For the [six-vertex example](six-example.json), four candidates pass the preliminary tests. Exactly one survives the full comparison.

~~~sh
python3 -ESB reconstruct_exact.py --all < six-example.json
python3 -ESB verify_exact.py | diff -u exact.txt -
~~~

## Reconstruction across the connectivity threshold

[Research draft (18 pages)](window-recovery.pdf) · [LaTeX](window-recovery.tex) · [Proof](window-recovery.md) · [Algorithm](reconstruct_random.py) · [Example results](random-rule.txt)

For each start vertex, the finishing matrix gives the distribution of the last new vertex discovered by simple random walk. In the independent-edge model, for **every** sequence $p=p_n$ of edge probabilities,
$$
 \Pr(G(n,p)\text{ is connected and determined})
 =\Pr(G(n,p)\text{ is connected})-p^{\binom n2}+o(1).
$$
Here determination is among all connected simple graphs on the same labels. For $np=\log n+c+o(1)$ with $c$ fixed, the joint probability tends to $\exp(-e^{-c})$, and conditional on connectivity the probability of determination tends to one. The error term is additive. See the next section for conditional results when connectivity is rare.

[Section 10](window-recovery.md#10-an-algorithm-that-does-not-use-the-edge-probability) gives a single algorithm. On a connected input use the exact matrix alone. The algorithm first tries a row threshold on a matrix inverse. When needed it recovers edges incident to cut vertices and solves at most one linear program. The probability that the random graph is connected and the rule fails to recover it is $o(1)$. It returns the complete graph on the uniform matrix, including for a cycle.

[Section 11](window-recovery.md#11-a-reconstruction-rule-with-one-inverse) proves the same probability bound for a second rule with just one matrix inversion and $O(n^3)$ further exact arithmetic operations and comparisons. This option uses selected rows of the inverse on the noncut vertices. Its output can be wrong or disconnected at small orders.

~~~sh
python3 -ESB reconstruct_random.py --demo
python3 -ESB reconstruct_random.py < matrix.json
python3 -ESB reconstruct_random.py --one-inverse < matrix.json
python3 -ESB verify_window_recovery.py | diff -u window-recovery.txt -
python3 -ESB verify_random_rule.py | diff -u random-rule.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf window-recovery.tex
~~~

The demo uses a four-vertex clique with a leaf attached at vertex 0. Supply a square JSON array of exact probabilities of order at least three. Write fractions as strings such as `"1/3"`. The output gives zero-based edge pairs and the branch used. The `outside` label with `null` edges indicates failure. The [rational simplex implementation](reconstruct_random.py) verifies primal and dual certificates of optimality and is intended for small examples. The number of pivots can be exponential.

This is an asymptotic guarantee. The [end-to-end test](verify_random_rule.py) recovers 331 of the 728 connected labelled graphs of order five with the default rule and 136 with the one-inverse option. A failed recovery does not establish ambiguity. The [other checker](verify_window_recovery.py) covers 1,602 conditional rates, Green identities and a local potential comparison. See [its output](window-recovery.txt). Neither check is used to prove the theorems.

## All diverging mean degrees

[Recognition (14 pages)](all-diverging.pdf) · [LaTeX](all-diverging.tex) · [Proof](all-diverging.md) · [Recovery](reconstruct_diverging.py) · [Checks](verify_diverging.py) · [Output](all-diverging.txt)

Take $H=G(n,p)$ conditioned to be connected and suppose only $d=np\to\infty$. The probability that its finishing matrix determines $H$ among **all** connected simple graphs on the same labels is
$$
 1-p^{\binom n2}+o(1).
$$
This conditional result includes regimes in which the event of connectivity has probability tending to zero. The proof controls the penultimate vertex even after conditioning on an exceptionally unlikely final vertex. It resamples the middle sections of random walk bridges. Most bridges can be changed freely because the few remaining discoveries can be certified by a small subset.

[Section 8](all-diverging.md#8-a-polynomial-reconstruction-rule) gives a reconstruction rule with conditional success probability tending to one. It uses only the exact rational matrix. In one branch it returns the complete graph on the uniform input. In the other, two rounds of linear programming determine the edges. Polynomial time in the input bit length follows with a polynomial-time rational linear programming algorithm. The supplied program uses the same JSON format as above and an exact two-phase simplex implementation for small examples. Its pivot count can be exponential. The [polygon checks](check_polygons.py) compare it independently to line intersections on [3,000 systems](polygons.txt). The finite checks include a wrong reconstruction at order six. These results are asymptotic.

[Large fixed mean degree (3 pages)](fixed-large.pdf) · [LaTeX](fixed-large.tex) · [Proof](fixed-large.md)

For sufficiently large **fixed** $d$ this argument gives a lower limit of at least $1-Ce^{-cd}$ for simultaneous determination and recovery, with absolute positive $C,c$. The short argument leaves a possible fixed error. A separate proof draft below addresses this error.

[Large fixed mean degree with cycles (22 pages)](fixed-recovery.pdf) · [LaTeX](fixed-recovery.tex) · [Proof](fixed-recovery.md) · [Program](reconstruct_fixed.py) · [Checks](verify_fixed.py) · [Output](fixed-recovery.txt)

For sufficiently large fixed $d$, the probability of determination under the connected law of $G(n,d/n)$ tends to one. [Corollary 3](fixed-recovery.md#one-rule-across-the-two-degree-ranges) combines the fixed and diverging regimes. For any sequence with $np\ge D_0$, the determination probability is $1-p^{\binom n2}+o(1)$, and one rule recovers the sampled graph with probability $1-o(1)$. The proof requires a sufficiently large absolute $D_0$ and does not treat all positive constants. The linear programming branch with Boolean selection recovered all 521 connected labelled graphs of orders three through five with a cut. The unfiltered rule recovered 384 of these graphs. It used one inverse on 269 of them and succeeded on 132 of those. By default, when the cut set is nonempty, the program retries with linear programming if the one-inverse guess fails a necessary connectivity or flux test. The check rejected all 137 incorrect guesses, and the default recovered all 521. Both modes recovered seven specified examples through order nine. It uses exact simplex for small examples. The polynomial bit bound assumes a polynomial-time linear programming solver. The cyclic pieces and two directions of the matrix sign constraint have been rechecked internally. External review is still needed.

For a reproducible small failure try the [matrix of a four-vertex clique with a leaf at 0](fixed-example.json). The first command disables the safeguard and returns the star centered at 0. The second command returns the input graph. The third uses only the linear programming branch. The [six-vertex example](six-example.json) shows a limitation of the safeguard itself. The default adds a spurious edge between vertices 1 and 2. The output passes the connectivity and flux tests, but its finishing probability from 0 to 1 is $322/6435$ instead of $11/105$. The LP branch recovers this particular graph. A wrong guess at a finite order does not show that two graphs have the same matrix.

~~~sh
python3 -ESB reconstruct_fixed.py --no-retry < fixed-example.json
python3 -ESB reconstruct_fixed.py < fixed-example.json
python3 -ESB reconstruct_fixed.py --lp-only < fixed-example.json
python3 -ESB verify_fixed.py | diff -u fixed-recovery.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf fixed-recovery.tex
~~~

[Decorated paths (14 pages)](decorated.pdf) · [LaTeX](decorated.tex) · [Proof](decorated.md) · [Checks](verify_decorated.py) · [Output](decorated.txt)

For $1\ll d\ll\log n$ the final fixed number of discoveries have a joint limit. The label comparison holds in total variation, and the times in jump counts couple on the scale of the fluctuations. At $d=\log\log n+c$ with fixed $c$ the number of side branches along the final path tends to a Poisson variable of mean $e^{-c}/2$. Using $nd$ for the time normalization in place of the corrected volume shifts the limiting Gumbel variable by $e^{-c}$. The [connectivity estimate](decorated.md#2-connectivity-on-a-slightly-smaller-vertex-set) and the high-degree subgraph estimates also enter the recognition proof.

~~~sh
python3 -ESB reconstruct_diverging.py < matrix.json
python3 -ESB verify_diverging.py | diff -u all-diverging.txt -
python3 -ESB check_polygons.py | diff -u polygons.txt -
python3 -ESB verify_decorated.py | diff -u decorated.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf all-diverging.tex decorated.tex fixed-large.tex
~~~

## How many late discoveries behave like independent clocks?

[Research draft (16 pages)](late-clocks.pdf) · [LaTeX](late-clocks.tex) · [Proof](late-clocks.md) · [Rates](late_parameters.py) · [Checks](verify_late.py) · [Output](late-clocks.txt)

Suppose $1\ll d=np\ll\log n$ and condition on connectivity. For each vertex $i$ take an independent geometric clock with success probability equal to its stationary mass times the chance of no return within $\lceil(\log n)^{10}\rceil$ steps. Compare the last $r$ rings to the last $r$ discoveries, including labels and **exact integer step numbers**, from any start. The total variation distance given the graph is
$$
 1-\exp\!\left(-\frac{rd}{e^d-1}\right)+o(1)
$$
in probability, for every sequence $1\le r\le n$. The scale of the transition is $e^d/d$. An independent clock may leave a parent undiscovered after its only child is seen. [Section 6](late-clocks.md#6-the-exceptional-labels-and-the-total-variation-cost) shows how this one constraint accounts for the limiting distance.

The [rate computation](late-clocks.md#9-computing-the-clock-parameters) admits a sparse approximation using $n^{1+\eta}\log^{O(1)}n$ arithmetic operations for any fixed $\eta>0$. Run the following in this directory.

~~~sh
python3 -ESB verify_late.py | diff -u late-clocks.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf late-clocks.tex
~~~

### Sampling from one common distribution

[Research draft (14 pages)](many-lengths.pdf) · [LaTeX](many-lengths.tex) · [Proof](many-lengths.md) · [Checks](check_many.py) · [Output](check_many.txt)

Instead of giving each vertex a separate clock, sample each of the final labels from one common law and sample all times independently of the labels using a Poisson process. [Equation (6)](many-lengths.md#1-the-laws-and-the-comparison) gives six total variation comparisons for this approximation, including the effects of keeping just the lengths or keeping discovery steps as well. They apply up to $r=O(\min\{d,m^2/(\log m)^2\})$, where $m=\log n/(2\log((e^d-1)/d))$. The joint comparison includes a centering error which is absent in the labels alone.

~~~sh
python3 -ESB check_many.py | diff -u check_many.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf many-lengths.tex
~~~

### Optimal mixtures of independent scores

[Research draft (10 pages)](mixtures.pdf) · [LaTeX](mixtures.tex) · [Proof](mixtures.md) · [Checks](verify_mixtures.py) · [Output](mixtures.txt)

Even allowing arbitrary independent scores, the minimum error is $1-\exp(-r\rho)+o(1)$ for the order, where $\rho=d/(e^d-1)$. This also holds for exact steps and, for $r=n^{o(1)}$, for the unordered set. A mixture can use an auxiliary random variable $Z$ shared by all scores. When $r\rho\to\lambda<\infty$, the sharp leading entropy $H(Z)$ required for vanishing error is as follows.

| Observation | Minimum to first order, in nats |
| --- | --- |
| Set or ordered labels | $(\lambda/2+o(1))\log n$ |
| Labels and exact integer steps | $(3\lambda/2+o(1))\log n$ |

[Theorem 1](mixtures.md#1-results) describes the error when the number of components is prescribed. The matching lower bounds use only pairwise independence given $Z$. The model in [Lemma 3](mixtures.md#sampling-the-suffix) already gives vanishing error near the transition by allowing dependence only within disjoint parent and child pairs.

~~~sh
python3 -ESB verify_mixtures.py | diff -u mixtures.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf mixtures.tex
~~~

### The critical number of mixture components

[Research draft (13 pages)](critical-mixtures.pdf) · [LaTeX](critical-mixtures.tex) · [Proof](critical-mixtures.md) · [Numerical check](check_critical.py) · [Output](check_critical.txt)

Suppose $r\rho\to\lambda\in(0,\infty)$ and $h=n^{ck+o(1)}$ mixture components are available for fixed integer $k\ge1$. Here $c=1/2$ for sets and orders and $c=3/2$ for steps. Write $Z\sim\operatorname{Pois}(\lambda)$. If $d=o(\sqrt{\log n})$ the least total variation error is
$$
 \Pr(Z\ge k+1)+\Pr(Z=k)
 \Phi\left(\frac{2(ck\log n-\log h)}{\sqrt{k\log n}}\right)+o(1),
$$
where $\Phi$ is the standard normal distribution function. In particular $h=\lfloor n^{ck}\rfloor$ loses half the mass at $k$. At larger $d$ the integer depths can separate sets and orders even at identical $h$. [Theorem 1](critical-mixtures.md#1-results) gives bounds for every $1\ll d\ll\log n$, with a possible gap when the logarithmic budget stays within a bounded distance of an atom.

~~~sh
python3 -ESB check_critical.py | diff -u check_critical.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf critical-mixtures.tex
~~~

### At one dominant depth

[Research draft (11 pages)](set-window.pdf) · [LaTeX](set-window.tex) · [Proof](set-window.md) · [Checks](check_set_window.py) · [Output](check_set_window.txt)

For an unordered set and mutually independent scores within each component, suppose the parent depth concentrates at a single $j_*$ and $r\rho\to\lambda\in(0,\infty)$. With $h/(n\rho^{j_*+1})\to\alpha$ the limiting error is determined by a finite convex optimization. [Formula (S2)](set-window.md#1-result) is explicit for $1/2\le\alpha\le1$. At $\lambda=1$ the error reaches $1-2/e$ exactly when $\alpha\ge(5-\sqrt{4e-7})/4$. The argument requires full independence and does not extend this conclusion to arbitrary orders or recorded steps.

~~~sh
python3 -ESB check_set_window.py | diff -u check_set_window.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf set-window.tex
~~~

## Conditional reconstruction below the threshold

In the next two papers, sample $G(n,p)$ **conditional on connectivity**. The probability that the finishing matrix determines the graph against arbitrary connected simple competitors is
$$
 1-p^{\binom n2}+o(1)
$$
for every fixed $\rho_0>0$ and $np\ge\rho_0\log n$. The $p^{\binom n2}$ term accounts for the complete graph. Choosing it on uniform input allows recovery with conditional probability tending to one, even when uniqueness fails.

* [One inverse (17 pages)](conditional-recovery.pdf) · [LaTeX](conditional-recovery.tex) · [Proof](conditional-recovery.md) · [Program](reconstruct_conditioned.py) · [Verifier](verify_conditional_recovery.py) · [Results](conditional-recovery.txt). If $np\ge(1/2+\sigma)\log n$ with fixed $\sigma>0$, low-degree vertices are sufficiently far apart for one inverse to suffice.
* [Two inverses (22 pages)](forest-recovery.pdf) · [LaTeX](forest-recovery.tex) · [Proof](forest-recovery.md) · [Program](reconstruct_forest.py) · [Verifier](verify_forest_recovery.py) · [Results](forest-recovery.txt). This covers all fixed $\rho_0>0$. The low-degree vertices can be close. [Integer potentials on a forest](forest-recovery.md#10-integer-potentials-on-the-low-forest) fix the remaining edges in an arbitrary competitor.

Both rules use only the exact labelled matrix and $O(n^3)$ additional arithmetic operations and comparisons. Use the JSON input format above. The guarantees are asymptotic. Both programs make errors at small orders.

~~~sh
python3 -ESB reconstruct_conditioned.py < matrix.json
python3 -ESB reconstruct_forest.py < matrix.json
python3 -ESB verify_conditional_recovery.py | diff -u conditional-recovery.txt -
python3 -ESB verify_forest_recovery.py | diff -u forest-recovery.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf conditional-recovery.tex forest-recovery.tex
~~~

For $np=\rho\log n$ with $0<\rho<1$ fixed, the [cover-time result](forest-recovery.md#11-a-limit-law-for-the-last-discoveries) gives an explicit centering and Gumbel limit, uniformly in the start. The final vertex is typically the leaf of a pendant path whose length is the largest integer maximizing $k(1-k\rho)$ over $k\ge1$. The individual final probabilities retain a correction involving the actual degree at the attachment point. The leading optimization has a precedent for the **unconditioned giant component** in [Cooper and Frieze](https://doi.org/10.1002/rsa.20201).

## Recovery down to an iterated logarithm

Write $d=np$. For a sufficiently large absolute constant $M$ and every $d\ge M\log\log n$, [the conditional theorem](constant-loglog.pdf) gives probability $1-p^{\binom n2}+o(1)$ of determination among all connected simple graphs. The [terminal algorithm](reconstruct_terminal.py) recovers the graph with conditional probability tending to one. It uses only the exact labelled matrix and needs at most four inversions of order at most $n+1$ and $O(n^3)$ additional arithmetic operations and comparisons.

| Assumption on $d$ | Algorithm | Main argument |
| --- | --- | --- |
| $d\ge(1/2+\sigma)\log n$, fixed $\sigma>0$ | [One inverse](reconstruct_conditioned.py) | [Selected rows](conditional-recovery.md#8-inversion-and-the-selected-rows) |
| $d^2/(\log n\log\log n)\to\infty$ | [At most two inverses](reconstruct_forest.py) | [Logarithmic degree](forest-recovery.pdf) and [growing lengths](sublog-recovery.pdf) |
| $d\ge M\log\log n$ | [At most four inverses](reconstruct_terminal.py) | [Pruning](pruned-recovery.pdf), [first terminal hits](terminal-recovery.pdf) and the [fixed-multiple estimates](constant-loglog.pdf) |

The rules take the same JSON format as above. These operation counts start from the given probabilities. Bit lengths are unrestricted. At small orders the output can fail, even on an exact input. The terminal program returns a null edge list for an undefined branch.

* [Growing lengths (15 pages)](sublog-recovery.pdf) · [Proof](sublog-recovery.md) · [LaTeX](sublog-recovery.tex) · [Checker](verify_sublog_recovery.py) · [Transcript](sublog-recovery.txt)
* [Pruning (20 pages)](pruned-recovery.pdf) · [Proof](pruned-recovery.md) · [LaTeX](pruned-recovery.tex) · [Checker](verify_pruned_recovery.py) · [Transcript](pruned-recovery.txt)
* [Terminal algorithm (9 pages)](terminal-recovery.pdf) · [Proof](terminal-recovery.md) · [LaTeX](terminal-recovery.tex) · [Checker](verify_terminal_recovery.py) · [Transcript](terminal-recovery.txt)
* [Fixed multiple (6 pages)](constant-loglog.pdf) · [Proof](constant-loglog.md) · [LaTeX](constant-loglog.tex) · [Checker](verify_constant.py) · [Transcript](constant-loglog.txt)

### The last few discoveries

[Length and time laws (5 pages)](lengths.pdf) · [Proof](lengths.md) · [LaTeX](lengths.tex) · [Checker](verify_lengths.py) · [Transcript](lengths.txt)

Suppose also $d=o(\log n)$. The last vertices discovered are typically leaves of long pendant paths. For any fixed number of final discoveries, their lengths are asymptotically independent samples from a discrete Gaussian centered at $m=(\log n)/(2(d-\log d))$. Its dispersion changes at $d$ of order $\sqrt{\log n}$. [The three regimes](lengths.md#5-three-regimes-of-the-lengths) give a normal limit after scaling, a lattice distribution or a choice between two consecutive integers. The result couples the actual labels and normalized discovery times, uniformly in the starting vertex.

~~~sh
python3 -ESB reconstruct_terminal.py < matrix.json
python3 -ESB verify_sublog_recovery.py | diff -u sublog-recovery.txt -
python3 -ESB verify_pruned_recovery.py | diff -u pruned-recovery.txt -
python3 -ESB verify_terminal_recovery.py --max-order 6 | diff -u terminal-recovery.txt -
python3 -ESB verify_constant.py | diff -u constant-loglog.txt -
python3 -ESB verify_lengths.py | diff -u lengths.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf sublog-recovery.tex pruned-recovery.tex terminal-recovery.tex constant-loglog.tex lengths.tex
~~~

## Deterministic recovery with few missing neighbors

### A uniform bound of order $n\log\log n/\log n$

[Research draft (17 pages)](constant-complements.pdf) · [LaTeX](constant-complements.tex) · [Proof](constant-complements.md) · [Exact checks](check_tilt.py) · [Output](check_tilt.txt)

For some absolute $c>0$, delete the edges of any nonempty graph $F$ of maximum degree at most $c n\log\log n/\log n$ from $K_n$. For all sufficiently large $n$ the remaining graph is determined against arbitrary connected simple competitors. The proof gives no numerical value of $c$. The earlier papers below provide the small-deletion case and the comparison of passages for regular deletion graphs.

~~~sh
python3 -ESB check_tilt.py | diff -u check_tilt.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf constant-complements.tex
~~~

### Earlier bound for arbitrary missing degrees

[Research draft (11 pages)](missing-degrees.pdf) · [LaTeX](missing-degrees.tex) · [Proof](missing-degrees.md) · [Checker](check_missing.py) · [Results](check_missing.txt)

For any deleted graph $F$ with $1\le \Delta(F)=o(n/\log n)$, the finishing matrix of $K_n\setminus E(F)$ determines the graph among all connected simple graphs for sufficiently large $n$. The components of $F$ can be arbitrary, and isolated vertices are allowed. When $F$ has no edges the conclusion fails because the complete graph and the cycle share their finishing matrix.

For unequal degrees, [a marked walk estimate](missing-degrees.md#2-a-row-estimate-depending-on-the-local-degree) detects the change caused by one extra missing neighbor. A [harmonic identity](missing-degrees.md#3-a-minimum-missing-degree-and-an-arbitrary-competitor) controls the sum over common neighbors. The argument [groups starts of minimum missing degree](missing-degrees.md#4-the-vertices-with-minimum-missing-degree) to cancel internal edges. The test suite checks the signed sums and counts, including 47,978 pairs of small graphs satisfying the one-sided closure condition. The regular case and the criterion for one high-degree vertex are in the paper below.

~~~sh
python3 -ESB check_missing.py | diff -u check_missing.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf missing-degrees.tex
~~~

### Earlier square-root bound

[Research draft (16 pages)](small-complements.pdf) · [LaTeX](small-complements.tex) · [Proof](small-complements.md) · [Expansion checks](check_power.txt) · [Passage and resistance checks](check_regular.txt)

Delete the edges of any nonempty simple graph $F$ from $K_n$. For every fixed $\gamma<1/2$, if $\Delta(F)\le n^\gamma$ the resulting graph is determined by its finishing matrix among all connected simple graphs for sufficiently large $n$. The proof covers [unequal degrees](small-complements.md#4-the-nonregular-case) and [regular complements](small-complements.md#5-additivity-and-the-components-of-a-regular-complement) with arbitrary components. The excluded empty $F$ gives the complete graph, which shares its matrix with the cycle.

The [first test](check_power.py) checks the expansion and the neighborhood argument, and the [second](check_regular.py) checks the passage estimates, electrical identities and a mixed difference on graphs through order 200. The limiting proof is analytic.

~~~sh
python3 -ESB check_power.py | diff -u check_power.txt -
python3 -ESB check_regular.py | diff -u check_regular.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf small-complements.tex
~~~

### Regular missing degrees up to $o(n/\log n)$

[Research draft (9 pages)](regular-full-range.pdf) · [LaTeX](regular-full-range.tex) · [Proof](regular-full-range.md) · [Exact checks](check_static.py) · [Transcript](check_static.txt)

If $F$ is regular of degree $1\le t=o(n/\log n)$, the same determination holds, with arbitrary component sizes and structures. [Section 6](regular-full-range.md#6-a-criterion-using-a-single-vertex) gives a more general criterion for a graph with asymptotically uniform off-diagonal entries and one vertex of degree $n-1-o(n/\log n)$. It forces a linear lower bound on both the minimum degree and the Laplacian gap.

~~~sh
python3 -ESB check_static.py | diff -u check_static.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf regular-full-range.tex
~~~

## Random graphs up to the complete graph

[Research draft (12 pages)](dense-recovery.pdf) · [LaTeX](dense-recovery.tex) · [Proof](dense-recovery.md) · [Exact checks](verify_dense_recovery.py) · [Results](dense-recovery.txt)

For every fixed $\epsilon>0$ and $np\ge(1+\epsilon)\log n$, the probability that $G(n,p)$ is connected and determined among **all connected simple graphs** is
$$
 1-p^{\binom n2}+o(1).
$$
In particular if $n^2(1-p)\to\lambda\in[0,\infty)$, the limit is $1-e^{-\lambda/2}$. The complete graph has the same matrix as a cycle. The result includes $p\to1$ and uses the [sparse paper](sparse-recovery.pdf) away from this endpoint.

[Theorem 4](dense-recovery.md#9-nonregular-complements-of-subpolynomial-degree) gives a deterministic result for every nonregular complement $F$ with $\Delta(F)\le n^{o(1)}$. There is no restriction on the multiplicity of the minimum degree, or on the number of components of $F$. This includes deleting one edge or a nonempty matching that misses a vertex. Some regular cases, including a perfect matching, follow from a [different argument](near_complete.md).

The [walk traced on a neighborhood](dense-recovery.md#4-an-almost-universal-vertex) allows the proof to start with just one high-degree vertex of a competitor. The [third-order expansion](dense-recovery.md#7-completing-the-column-expansion) detects a common neighbor in $F$. The [fourth-order comparison](dense-recovery.md#9-nonregular-complements-of-subpolynomial-degree) distinguishes starts of equal degree via their neighbors' degrees and walks of length three. The [exact check](check_nonregular.py) separates the two effects through [order 1,024](check_nonregular.txt).

~~~sh
python3 -ESB verify_dense_recovery.py | diff -u dense-recovery.txt -
python3 -ESB check_nonregular.py | diff -u check_nonregular.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf dense-recovery.tex
~~~

## Bounded-degree expanders

[Research draft (13 pages)](bounded-recovery.pdf) · [LaTeX](bounded-recovery.tex) · [Proof](bounded-recovery.md) · [Reconstruction program](reconstruct_bounded.py) · [Verifier](verify_bounded_recovery.py) · [Transcript](bounded-recovery.txt)

Fix $\Delta<\infty$ and $\kappa>0$. For sufficiently large $n$, every graph $H$ of maximum degree at most $\Delta$ and combinatorial Laplacian gap at least $\kappa$ is determined among all connected simple graphs. The competing graph need not satisfy either bound. [Examples](bounded-recovery.md#9-applications-and-finite-checks) include graphs with linearly many cut vertices and, with high probability, two cycles joined by a uniformly chosen perfect matching between them.

The [algorithm](bounded-recovery.md#5-inversion-and-the-recovery-rule) needs neither constant. Invert the principal block on the noncut vertices. When cuts are present, also solve a system on the cuts to find their incident edges. A comparison with the indirect conductances then determines the other edges. The CLI accepts a square JSON array with integers or rational strings such as "2/3". It returns zero-based candidate edges or a null result when necessary consistency tests fail. Successful checks alone cannot certify a candidate at small orders. For example, the rule fails on a copy of $K_4$ with one edge subdivided.

~~~sh
python3 -ESB reconstruct_bounded.py --demo
python3 -ESB verify_bounded_recovery.py | diff -u bounded-recovery.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf bounded-recovery.tex
~~~

## Sparse random graphs and fixed regular degree

[Research draft (12 pages)](sparse-recovery.pdf) · [LaTeX](sparse-recovery.tex) · [Proof](sparse-recovery.md) · [Exact checks](verify_sparse_recovery.py)

With probability tending to one, **no other connected simple graph** on the same labels has the same last-discovery matrix in either of these models.

* A uniform simple $d$-regular graph for any fixed $d\ge3$.
* $G(n,p)$ with $(1+\epsilon)\log n\le np$ and $p\le1-\epsilon$ for fixed $\epsilon>0$.

[Sections 2–5](sparse-recovery.md#2-killed-walks-and-a-local-matrix-formula) estimate the cost of avoiding one or two vertices, including near short cycles. [Section 6](sparse-recovery.md#6-inversion-and-a-recovery-rule) gives a row-dependent reconstruction threshold. [Sections 7–9](sparse-recovery.md#7-the-potential-of-an-arbitrary-competitor) use the Laplacian of a potential to rule out arbitrary competitors. These are asymptotic results for independent review.

The [finite test](sparse-recovery.txt) includes the cube, a triangular prism, a wheel and all 249 labelled biconnected graphs of orders three through five. Run `python3 -ESB verify_sparse_recovery.py`. The row-dependent rule succeeds on $K_{3,3}$ and fails on many five-vertex examples. The test illustrates the scope of the theorem. Rebuild with `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf sparse-recovery.tex`.

## Almost all graphs and dense symmetric graphs

[Research draft (12 pages)](recovery.pdf) · [LaTeX](recovery.tex) · [Probability estimates](mixing.md) · [Proof of recovery](recovery.md)

The matrix records the distribution of the last vertex discovered by a random walk for each starting vertex. Almost every labelled graph is determined by this matrix among all connected simple graphs. More generally this holds with probability tending to one in $G(n,p)$ when $np/(\log n)^{12}\to\infty$ and $p$ is bounded away from one. The same conclusion holds for all sufficiently large dense, connected, noncomplete arc-transitive graphs. These results concern [Philip Weiss's question](https://mathoverflow.net/questions/519774) and are drafts for independent review.

* [Part I](mixing.md) estimates probabilities for one and two specified last discoveries. It bounds early coverage by tracking the conditional discovery rates on a sparse set of vertices.
* [Part II](recovery.md) recovers the edges by inverting the matrix and testing a threshold. This tolerates an entrywise error $o(n^{-2})$ on the indicated targets. The uniqueness proof separately shows why an arbitrary graph with the exact same matrix must coincide with the target.
* [Exact checks](verify_recovery.py) compare the occupation identities with inclusion-exclusion. They illustrate why the recovery rule needs a size qualification. Run `python3 -ESB verify_recovery.py` and compare the [recorded output](recovery.txt). Rebuild with `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf recovery.tex`.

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

The [precise probability estimate](precise.md#1-a-more-accurate-probability-estimate) also reduces the sufficient logarithmic exponent in the first random graph paper to three. The [sparse graph argument](sparse-recovery.md) uses different estimates to reach much lower degrees.

The analytic proofs do not depend on the finite tests. The [resolvent and rate calculations](verify_precise.py) and [three-color check](verify_closure.py) use exact arithmetic. The [estimation example](verify_estimator.py) uses floating-point Newton iteration after computing the input matrices exactly. Its numerical integration by product expansion is intended only for small examples.

~~~sh
set -e
for name in precise closure estimator
do
    python3 -ESB "verify_$name.py" | diff -u "$name.txt" -
done
for paper in extensions structure
do
    SOURCE_DATE_EPOCH=1798297200 latexmk -pdf "$paper.tex"
done
~~~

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

## Other checks and earlier results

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
