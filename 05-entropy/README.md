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

* [The Fibonacci-like recursion](fibonacci-initial.md) in [Neunhäuserer's question](https://mathoverflow.net/questions/514729) has strictly concave entropy for every length and every second term. This includes [the Fibonacci graph](https://arxiv.org/pdf/2609.05546#page=2). The [base argument](fibonacci.md) gives strict concavity of the golden-ratio entropy rate. [A common bound](fib_sharp.md) has sharp constant term.
* [Higher orders](multinacci.md) include all multinacci entropy rates. For orders ten and above the argument there is analytic.
* [Two blocks of arbitrary size](two-blocks.md) give strictly negative curvature for $n$ unit weights and $m$ copies of $n$, for every $n\ge2$ and $m\ge1$.
* [Adding repeated large weights](large-block.md) preserves concavity and makes it strict. After normalizing the initial $n$ weights to have maximum one, any number of copies of $W\ge 2+\sqrt{6n\log n}$ suffices. For a binomial base the threshold can be lowered to $2+\sqrt{4n\log(2n)}$.
* [All positive real weights through dimension six](note.md) satisfy the stronger curvature inequality $-p(1-p)H''(p)>1$ for $n\ge2$ in this range.
* [A proof for four weights](four.md) needs no numerical check.
* [An average fibre-size criterion](sparse.md) applies in every dimension.

## Checks

Run in this directory with Python 3.10 or later. The one-relation, separated-relation and two block arguments are analytic. The second script checks examples, the diagonal allocation on all configurations of a 16-variable example and the numerical constants of the scalar estimate.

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
