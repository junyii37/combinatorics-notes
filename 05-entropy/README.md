# Entropy of a weighted Bernoulli sum

For independent Bernoulli variables $X_i$ and positive weights $w_i$, write $H$ for the Shannon entropy of $\sum_i w_iX_i$, measured in nats. Two different questions arise depending on whether the success probabilities must be equal.

## Separate success probabilities

[Amir's September 15 update](https://mathoverflow.net/a/515134) leaves Case 2 of the three-variable problem open. This is the list $(u,v,u+v)$ with distinct positive $u,v$. The following research drafts treat that case and several extensions.

| Weight pattern | Conclusion |
|---|---|
| [One reduced relation](heterogeneous.md) involving at least three indices | The Hessian is negative definite throughout the open cube. In particular this resolves Case 2 in the affirmative. |
| [Several separated relations](separated.md) | The same conclusion holds. There are lists with arbitrarily many overlapping relations satisfying the condition. |
| [Five distinct weights](distinct.md) given by $(1,2,3,4,7)$ | Joint concavity fails even when the sum of the five probabilities is held fixed. |

A reduced relation is an equality between sums of two disjoint nonempty sublists, counted once up to swapping the two sides. This removes coincidences obtained by adding the same terms to both sides.

## One common success probability

[Neunhäuserer's original question](https://mathoverflow.net/questions/514729) concerns concavity along the diagonal. It remains open here in general. The five-weight counterexample above varies two probabilities in opposite directions.

### Few count relations

**[Entropy with few count relations (15 pages)](relations.pdf)** · [LaTeX](relations.tex) · [Exact certificate](check_all_lines.py) · [Certificate transcript](check_all_lines.txt)

Group equal weights into $k$ independent binomial counts of sizes $n_i$. Let $r$ be the dimension of the span of the **feasible differences** $v\in\mathbb Z^k$ with $\sum_i w_i v_i=0$ and $|v_i|\le n_i$. This counts independent ways in which two count vectors can yield the same sum. All bits use one common probability $p$.

* If [$r\le1$](single-relation.md), then $-p(1-p)H''(p)\ge1/50$ for all $0<p<1$. This includes two arbitrary positive weights and any multiplicities. Disjoint supports of independent relations give a further extension by additivity.
* An [explicit analytic estimate](low-rank.md) gives strict concavity, for example, if $r=2$ and $k\ge60$.
* A [projection estimate](leverage.md) gives strict concavity when $r=o(\sqrt k)$ for all sufficiently large $k$. Its constant is implicit.

The rational certificate proves the scalar inequalities for the first result. The [separate examples](check_examples.py) compare two formulas for the curvature and scan 289,800 parameter choices using floating-point arithmetic. Their [output](check_examples.txt) provides a numerical check only. Both scripts use the Python standard library.

~~~sh
python3 -ESB check_all_lines.py | diff -u check_all_lines.txt -
python3 -ESB check_examples.py | diff -u check_examples.txt -
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf relations.tex
~~~

### Repeated weights

**[Entropy of weighted Bernoulli sums (23 pages)](multiplicities.pdf)** · [LaTeX](multiplicities.tex) · [Verification](#verifying-the-multiplicity-results)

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

The remaining checks use only Python's standard library. The one-relation, separated-relation and two block arguments are analytic. The second script checks examples, the diagonal allocation on all configurations of a 16-variable example and the numerical constants of the scalar estimate.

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
