# Exact inversion on small labelled graphs

[Search](reconstruct_exact.py) · [Cross-check](verify_exact.py) · [Transcript](exact.txt) · [Six-vertex example](six-example.json)

The fast reconstruction rules can return a wrong answer at small orders. Here the input is a square array $P$ of rational probabilities with zero diagonal. We search for a connected simple graph on the given labels and compute its entire finishing matrix before returning it. This is an exponential algorithm for small inputs. It makes no claim of a new identification theorem. See [Weiss's question and the public matrix identity](https://mathoverflow.net/questions/519774#comment1357447_519774), [the flux criterion](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8085889961) and the [earlier finite results](finite.md).

From this directory, using Python 3.10 or later and quoted fractions in the JSON input, run

~~~sh
python3 -ESB reconstruct_fixed.py --no-retry < six-example.json
python3 -ESB reconstruct_fixed.py < six-example.json
python3 -ESB reconstruct_exact.py < six-example.json
python3 -ESB reconstruct_exact.py --all < six-example.json
python3 -ESB verify_exact.py | diff -u exact.txt -
~~~

The unfiltered inverse adds edge $12$, which changes $P_{01}$ from $11/105$ to $322/6435$. The default rule rejects this guess and retries using the linear programs. Both the retry and the exact search recover $\{01,02,03,04,15,25\}$. Only the exhaustive search checks uniqueness.

The default exact search returns the first match or `null`. This gives no information about uniqueness. The `--all` option returns every matching labelled graph. A uniform matrix can have many answers, including the complete graph and each labelled cycle. To distinguish nonexistence from failure to finish, use only a normally completed run.

## Why the list is exhaustive

Let $L$ be the combinatorial Laplacian of a possible input graph. The [necessary identities](cuts.md) say that $LP$ is symmetric with nonnegative off-diagonal entries and that a column of $P$ vanishes exactly at a cut vertex. Consequently the row and column of $LP$ at any cut vanish.

At a vertex $i$ consider each nonempty neighborhood $A_i$ avoiding $i$. Its proposed row of $LP$ is

$$
 z_i=|A_i|P_{i,\cdot}-\sum_{j\in A_i}P_{j,\cdot}.
$$

Clear denominators with one common multiplier. Reject rows violating the zero and sign tests. Having chosen a row for $i$, restrict each remaining list at $j$ to neighborhoods with the same decision on the edge $ij$ and with $z_j(i)=z_i(j)$. The search branches on every row in a shortest remaining list. These restrictions cannot remove the true graph. At a complete assignment check connectivity and the exact cut set. Every simple graph has only one tuple of labelled neighborhood rows.

### Two additional tests before recomputing the matrix

Write $Z=LP$ for a candidate graph $G$ of order $n\ge3$. For each pair $i,j$ of distinct noncut vertices, the [excursion identity](cuts.md#1-from-finishing-probabilities-to-hitting-probabilities) expresses $Z_{ij}$ as $d_i$ times the probability that the walk from $i$ visits all interior vertices $V\setminus\{i,j\}$ before its first hit of $j$ and reaches $j$ before returning to $i$.

1. **Support.** We must have $Z_{ij}>0$ exactly when $G-\{i,j\}$ is connected. The interior of a successful excursion is a covering walk there. Conversely, if the interior is connected, each endpoint has a neighbor in it because the other endpoint is a noncut vertex. A walk covering the interior between these neighbors suffices.
2. **Upper bound.** Let $A_{ij}$ be the adjacency indicator, $a=d_i-A_{ij}$ and $b=d_j-A_{ij}$. Then

$$
Z_{ij}+\mathbf{1}_{n>3}\sum_{k\in N(i)\cap N(j)}\frac{1}{d_k}
\ \le\ \frac{ab}{a+b}.
$$

To prove the bound, let $u(v)$ be the probability from $v$ of hitting $i$ before $j$, counting time zero. It is harmonic on the interior with boundary values 1 and 0. Its energy is

$$
\sum_{\{x,y\}\in E}(u(x)-u(y))^2
=u^{\mathsf T}Lu
=(Lu)_i
=d_i\Pr_i(\tau_j<\tau_i^+),
$$

where $\tau_i^+$ is the first positive return time. Among functions with those boundary values $u$ minimizes energy. Indeed the difference from $u$ vanishes on the boundary, so the cross term is zero by harmonicity. Setting every interior value to $a/(a+b)$ gives energy $A_{ij}+ab/(a+b)$. A direct step contributes $A_{ij}$ to the scaled first-hit probability and misses every interior vertex. When $n>3$, the two-step paths $i,k,j$ also miss at least one interior vertex. Each contributes $1/d_k$ and these events are disjoint. Subtracting them proves the inequality. At order three the two-step paths can cover the graph. At order two the direct step covers it, so the program skips both tests.

**Six-vertex example.** Four candidates pass the original row and cut tests. Starting from the true graph one may add either, both or neither of the two edges below.

| Added edge | Obstruction |
| --- | --- |
| $12$ | Deleting 1 and 2 isolates 5, yet $Z_{12}=2/21>0$. |
| $34$ | $Z_{34}=2(31/70)-32/105=61/105$. Here $a=b=1$, so even the upper bound without the common-neighbor term is only $1/2$. |

The first obstruction persists if $34$ is present, and the second persists if $12$ is present. This leaves one candidate. The [fast rule](reconstruct_fixed.py) uses the same tests to decide when to retry a small-cut inverse guess. A pass alone does not certify a solution.

**Why subtract two-step paths?** In the [sibling example](fixed-recovery.md#why-the-indirect-weights-still-matter) the tree has edges $01,02,03,34$. Adding edge $12$ preserves the support test. The proposed $Z_{12}=13/30$ is less than $1/2$, so the uncorrected bound allows it. But the common neighbor 0 has degree three. The corrected upper bound is $1/2-1/3=1/6$, which excludes the edge.

### Exact comparison

Finally compute the entire candidate matrix by [inclusion-exclusion on first hits](verify_cuts.py). For target $y$, sum the probability of hitting $y$ first among a set $A$ containing it, with sign $(-1)^{|A|-1}$. On each walk the sum over $A$ is one if there are no vertices first visited after $y$, and zero otherwise by the binomial formula. The first-hit probabilities solve Dirichlet systems over the rationals. This last comparison is an equality test and does not rely on a tolerance or uniqueness conjecture.

## Checks

For each order from two through five we build a reference table from **all** connected labelled graphs using a separate [recursion on visited sets](verify_conditional_recovery.py). We run the complete inverse search on one representative of each isomorphism type and compare its full list of answers to the table. This covers 30 representative inputs against 771 labelled graphs. At order six, the same independent recursion supplies the input for each of the 112 connected isomorphism types. We check that the extra pair tests accept the true graph in every case. The tests include both small example files and a stochastic matrix with no graph realizing it. The total in the last column of the transcript counts answers separately for each input, so a uniform matrix can contribute several times.
