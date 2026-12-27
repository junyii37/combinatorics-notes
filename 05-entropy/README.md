# Entropy of a weighted Bernoulli sum

For independent Bernoulli variables $X_i$ and positive weights $w_i$, write $H$ for the Shannon entropy of $\sum_i w_iX_i$, measured in nats. Two different questions arise depending on whether the success probabilities must be equal.

## Separate success probabilities

[Amir's September 15 update](https://mathoverflow.net/a/515134) asked about $(u,v,u+v)$ with distinct positive $u,v$. This case and the single-collision Hessian result have several public proofs, including [rochefall](https://github.com/rochefall/open-math-research/blob/038d65972d729dc16c17e1cc89f80cadf5b6ada2/results/bernoulli-complementary-collision.md), [the FlareZ123 discussion](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/single-collision-joint-concavity-agent51.md) and [salogelTorres](https://github.com/salogelTorres/bernoulli-single-collision-entropy). We retain the proof here for comparison and use in the extensions.

| Weight pattern | Conclusion |
|---|---|
| [One reduced relation](heterogeneous.md) involving at least three indices | The Hessian is negative definite throughout the open cube. This includes the previously treated Case 2. |
| [Several separated relations](separated.md) | The same conclusion holds. There are lists with arbitrarily many overlapping relations satisfying the condition. |
| [Five distinct weights](distinct.md) given by $(1,2,3,4,7)$ | Joint concavity fails even when the sum of the five probabilities is held fixed. |

A reduced relation is an equality between sums of two disjoint nonempty sublists, counted once up to swapping the two sides. This removes coincidences obtained by adding the same terms to both sides.

## One common success probability

[Neunhäuserer's original question](https://mathoverflow.net/questions/514729) concerns concavity along the diagonal. It remains open here in general. The five-weight counterexample above varies two probabilities in opposite directions.

### Scope and earlier results

[Hillion and Johnson](https://doi.org/10.3150/16-BEJ860) give joint concavity for unit weights. For positive arbitrary weights, [Tang and Ding](https://github.com/Tang1206cc/bernoulli4-entropy-concavity) treat four variables analytically and [Shmalo](https://github.com/yspennstate/bernoulli-sum-entropy-concavity) gives certificates through six. See also the [seven-variable certificate](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/seven-variable-complete-agent50.md), [collision rank at most four](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/rank-four-complete-agent50.md) and [two-representation theorem](https://github.com/mxym/math/issues/136). Results through six below are retained as checks with a particular curvature bound.

[Roland and Codex, Theorem 2](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) treat exactly one unordered colliding pair of count vectors. Write $r_*$ for the dimension of the span of the feasible differences among $k$ grouped counts. A one-dimensional span can contain many colliding pairs and long fibres. It is also important to distinguish the [collision rank on individual bits](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/seven-variable-complete-agent50.md) from $r_*$. With $N=\sum_i n_i$ the former is $N-k+r_*$. Indeed summation within groups maps bit differences onto all feasible count differences, and its kernel is spanned by within-group swaps, each itself a bit collision. Thus the two ranks can differ by an arbitrarily large amount.

[Roland and Codex](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) prove strict concavity for a binomial plus one weighted bit in a range of large weights, and for a single unordered pair of colliding count vectors. The [fixed-alphabet result](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/dense-lattice-repetitions-agent36.md) gives eventual strict concavity when weights generating the lattice occur in proportions bounded below. Here the two-group bound has no restrictions on proportions or total length, and the sufficient multiplicity threshold for many groups depends only on their number. For related estimates near the endpoints see the [posterior type bounds](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-types-endpoint-agent22.md).

We also use an identity equivalent to the [four-term divergence formula](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-pair-curvature-agent22.md). The proofs below give the translation and the moment estimates used here. The [comparison by result](../PRIOR-WORK-2026-12-27.zh.md) distinguishes overlap from the questions addressed in this round.

### Few count relations

**[Entropy with few count relations (16 pages)](relations.pdf)** · [LaTeX](relations.tex) · [Exact certificate](check_all_lines.py) · [Certificate transcript](check_all_lines.txt)

Group equal weights into $k$ independent binomial counts of sizes $n_i$. Let $r$ be the dimension of the span of the **feasible differences** $v\in\mathbb Z^k$ with $\sum_i w_i v_i=0$ and $|v_i|\le n_i$. This counts independent ways in which two count vectors can yield the same sum. All bits use one common probability $p$.

* If [$r\le1$](single-relation.md), then $-p(1-p)H''(p)\ge1/50$ for all $0<p<1$. This includes two arbitrary positive weights and any multiplicities. Disjoint supports of independent relations give a further extension by additivity.
* An [explicit analytic estimate](low-rank.md) gives strict concavity, for example, if $r=2$ and $k\ge60$.
* A [projection estimate](leverage.md) gives strict concavity when $r=o(\sqrt k)$ for all sufficiently large $k$. Its constant is implicit.

The rational certificate proves the scalar inequalities for the first result. The [separate examples](check_examples.py) compare two formulas for the curvature and scan 289,800 parameter choices using floating-point arithmetic. Their [output](check_examples.txt) provides a numerical check only. The [direct rank and curvature test](check_grouped_rank.py) compares the grouped and bitwise ranks on 630 boxes. It enumerates 686,392 bit strings, checks all output masses and then bounds the logarithms by an integer series. For each box it differentiates the mass polynomials directly at seven rational probabilities, independently of the posterior formula. The [4,410 enclosures](check_grouped_rank.txt) each have width below $10^{-8}$. This is a finite grid comparison. All three scripts use the Python standard library.

~~~sh
python3 -ESB check_all_lines.py | diff -u check_all_lines.txt -
python3 -ESB check_examples.py | diff -u check_examples.txt -
python3 -ESB check_grouped_rank.py | diff -u check_grouped_rank.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf relations.tex
~~~

### Repeated weights

**[Entropy of weighted Bernoulli sums (24 pages)](multiplicities.pdf)** · [LaTeX](multiplicities.tex) · [Verification](#verifying-the-multiplicity-results)

For independent $I_i\sim\mathrm{Bin}(n_i,p)$ and positive $w_i$, consider the entropy in nats of $\sum_i w_i I_i$. All groups use the same success probability. This research draft proves strict concavity in the following cases.

| Result | Hypotheses | Bound or conclusion |
|---|---|---|
| [Two groups](two-weights.md) | Any two positive weights, with any positive multiplicities. | $-p(1-p)H''(p)>1/100$. |
| [Large multiplicities](many-repetitions.md) | $k\ge3$ weights, each repeated at least $256k^2$ times. | $-p(1-p)H''(p)\ge19/32$ by an analytic proof. |
| [One relation with unit steps](unit-relation.md) | All feasible differences of counts giving the same sum are multiples of one vector with entries $0,\pm1$. At most 12 entries are nonzero and at most seven have either sign. | $-p(1-p)H''(p)\ge17/250$, with arbitrary multiplicities. |
| [One relation with small multiplicities](group-overlap.md) | Feasible differences span at most one direction. Every group that can change along it has multiplicity at most two. | Strict concavity for any number of groups. |

The [common identity](two-weights.md#1-a-posterior-identity-for-arbitrary-weights) expresses the second derivative using the conditional probabilities of pairs of bits given the sum. For two groups, their counts fluctuate along a line on each level set of the sum. This reduces the proof to a scalar inequality that covers every multiplicity. The large-multiplicity bound instead uses projected moments.

### Recurrences

**[Entropy increments for Fibonacci recurrences](entropy.pdf)** · [LaTeX](entropy.tex) · [Theorem 1](chains.md) · [Theorem 2](chains-initial.md)

If each weight after the first is larger than the preceding total or is the sum of a suffix of at least two earlier weights, then every entropy increment satisfies $-p(1-p)(H_N-H_{N-1})''\ge1/8$. The order can change at each step. For two arbitrary positive initial weights followed by the ordinary Fibonacci recursion and for Neunhäuserer's Fibonacci-like overlap construction, the paper proves the bound $-p(1-p)H_N''\ge2-\log 2+(N-2)/8$ for $N\ge2$. Equality is attained at two equal weights and $p=1/2$.

### Related results and alternative proofs

* [The Fibonacci-like recursion](fibonacci-initial.md) in [Neunhäuserer's question](https://mathoverflow.net/questions/514729) has strictly concave entropy for every length and every second term. This includes [the Fibonacci graph](https://arxiv.org/pdf/2609.05546#page=2). The [base argument](fibonacci.md) gives strict concavity of the golden-ratio entropy rate. [A common bound](fib_sharp.md) has sharp constant term.
* [Higher orders](multinacci.md) include all multinacci entropy rates. For orders ten and above the argument there is analytic.
* [Two blocks of arbitrary size](two-blocks.md) give strictly negative curvature for $n$ unit weights and $m$ copies of $n$, for every $n\ge2$ and $m\ge1$.
* [Adding repeated large weights](large-block.md) preserves concavity and makes it strict. After normalizing the initial $n$ weights to have maximum one, any number of copies of $W\ge 2+\sqrt{6n\log n}$ suffices. For a binomial base the threshold can be lowered to $2+\sqrt{4n\log(2n)}$.
* [All positive real weights through dimension six](note.md) satisfy the stronger curvature inequality $-p(1-p)H''(p)>1$ for $n\ge2$ in this range.
* [A proof for four weights](four.md) needs no numerical check.
* [An average fibre-size criterion](sparse.md) applies in every dimension.

### Verifying the multiplicity results

From the repository root run `python3 -B verify_all.py --entropy-exact`. It runs five Python checks, a C++17 interval calculation with outward rounding, the [GMP rational certificate](verify_two_weights_exact.cpp) and an [independent exact replay](replay_two_weights.py) of the rounded bounds. The full verification of this paper uses Python 3.10 or later, GCC with IEEE 754 binary64 and the GMP C++ development files. Keep assertions enabled. Appendix B gives individual commands.

The ordinary `--extended` run includes the five checks and the [binary64 version](verify_two_weights.cpp) without a GMP dependency. Adding `--entropy-exact` runs all the checks above as well. The [exact transcript](two-weights-exact.txt) covers 511 parameter intervals and 5,226,388 accepted products of intervals. The [replay](two-weights-replay.txt) covers a different partition. Both use exact sign tests.

The supporting checks address the [curvature identity](check_two_weights.py), [moment bounds](check_many_repetitions.py), [integer polynomial inequalities](check_unit_relation.py), [overlap constants](check_group_overlap.py) and [direct count examples](check_count_fibres.py). The example calculations do not replace the inequalities in the paper.

## Checks

Run in this directory with Python 3.10 or later. The variable-order proof also uses C++17, IEEE 754 binary64 with gradual underflow and the compiler flags shown below. The [proof guide](chains.md) explains the outward rounding. All these checks are included in the repository's `--extended` run.

~~~sh
set -e
g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math verify_chains.cpp -o /tmp/verify_chains
/tmp/verify_chains > chains.run
diff -u chains.txt chains.run
python3 -B check_chains.py > chain-checks.run
diff -u chain-checks.txt chain-checks.run
python3 -B verify_chain_initial_integer.py > chain-initial-integer.run
diff -u chain-initial-integer.txt chain-initial-integer.run
~~~

The remaining checks use only Python's standard library. The separate-probability arguments for one reduced relation and for separated relations are analytic, as is the common-probability two-block argument. The second script checks examples, the diagonal allocation on all configurations of a 16-variable example and the numerical constants of the scalar estimate.

~~~sh
set -e
python3 -B verify_distinct.py > distinct.run
diff -u distinct.txt distinct.run
python3 -B verify_relations.py > relations.run
diff -u relations.txt relations.run
python3 -B verify_blocks.py > blocks.run
diff -u blocks.txt blocks.run
python3 -B verify_fib_integer.py > fib_integer.run
diff -u fib_integer.txt fib_integer.run
python3 -B verify_multinacci_integer.py > multinacci_integer.run
diff -u multinacci_integer.txt multinacci_integer.run
python3 -B fib_check_tables.py
python3 -B fib_derivative_check.py
python3 -B verify.py > verification.run
diff -u verification.txt verification.run
python3 -B check_sparse.py
~~~

[Integer certificate](fib-integer.md) · [Counterexample computation](verify_distinct.py) · [Example checks](verify_relations.py) · [Common-parameter verifier](verify.py)
