# Exact inversion on small labelled graphs

[Search](reconstruct_exact.py) · [Cross-check](verify_exact.py) · [Transcript](exact.txt) · [Six-vertex example](six-example.json)

The fast reconstruction rules can return a wrong answer at small orders. Here the input is a square array $P$ of rational probabilities with zero diagonal. We search for a connected simple graph on the given labels and compute its entire finishing matrix before returning it. This is an exponential algorithm for small inputs. It makes no claim of a new identification theorem. See [Weiss's question and the public matrix identity](https://mathoverflow.net/questions/519774#comment1357447_519774), [the flux criterion](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8085889961) and the [earlier finite results](finite.md).

From this directory, using Python 3.10 or later and quoted fractions in the JSON input, run

~~~sh
python3 -ESB reconstruct_fixed.py < six-example.json
python3 -ESB reconstruct_exact.py < six-example.json
python3 -ESB reconstruct_exact.py --all < six-example.json
python3 -ESB verify_exact.py | diff -u exact.txt -
~~~

The first command adds an erroneous edge $12$. In the exact search, four graphs survive the preliminary tests. Only the graph with edge set $\{01,02,03,04,15,25\}$ has the specified matrix. Starting at 0, the probability of finishing at 1 is $11/105$. Adding edge $12$ changes it to $322/6435$.

The default exact search returns the first match or `null`. This gives no information about uniqueness. The `--all` option returns every matching labelled graph. A uniform matrix can have many answers, including the complete graph and each labelled cycle. To distinguish nonexistence from failure to finish, use only a normally completed run.

## Why the list is exhaustive

Let $L$ be the combinatorial Laplacian of a possible input graph. The [necessary identities](cuts.md) say that $LP$ is symmetric with nonnegative off-diagonal entries and that a column of $P$ vanishes exactly at a cut vertex. Consequently the row and column of $LP$ at any cut vanish.

At a vertex $i$ consider each nonempty neighborhood $A_i$ avoiding $i$. Its proposed row of $LP$ is

$$
 z_i=|A_i|P_{i,\cdot}-\sum_{j\in A_i}P_{j,\cdot}.
$$

Clear denominators with one common multiplier. Reject rows violating the zero and sign tests. Having chosen a row for $i$, restrict each remaining list at $j$ to neighborhoods with the same decision on the edge $ij$ and with $z_j(i)=z_i(j)$. The search branches on every row in a shortest remaining list. These restrictions cannot remove the true graph. At a complete assignment check connectivity and the exact cut set. Every simple graph has only one tuple of labelled neighborhood rows.

Finally compute the entire candidate matrix by [inclusion-exclusion on first hits](verify_cuts.py). For target $y$, sum the probability of hitting $y$ first among a set $A$ containing it, with sign $(-1)^{|A|-1}$. On each walk the sum over $A$ is one if there are no vertices first visited after $y$, and zero otherwise by the binomial formula. The first-hit probabilities solve Dirichlet systems over the rationals. This last comparison is an equality test and does not rely on a tolerance or uniqueness conjecture.

## Checks

For each order from two through five we build a reference table from **all** connected labelled graphs using a separate [recursion on visited sets](verify_conditional_recovery.py). We run the complete inverse search on one representative of each isomorphism type and compare its full list of answers to the table. This covers 30 representative inputs against 771 labelled graphs. The tests include both small example files and a stochastic matrix with no graph realizing it. The total in the last column of the transcript counts answers separately for each input, so a uniform matrix can contribute several times.
