# Combinatorics notes

[Original three notes (PDF)](combinatorics-notes.pdf) · [Related work](RELATED-WORK.md) · [Download all files (ZIP)](https://github.com/junyii37/combinatorics-notes/archive/refs/heads/main.zip)

Thirteen problems in combinatorics and probability. Each entry links to a proof or a guide to the papers, with code for the finite checks. The manuscripts await independent review. Corrections and references to earlier work are welcome.

## Selected results

**Uniform leaf deletion.** Delete a uniformly chosen leaf at each step until one vertex remains. Over all trees with $n$ edges, the minimum probability that two independent runs leave the same vertex is asymptotic to $3^{1/3}(\log n/n)^{2/3}$. With maximum degree at most three, the leading constant becomes $(146/21)^{1/3}$. See the [all-tree theorem](12-leaf-deletion/trees.pdf), [distance profile](12-leaf-deletion/all-tree-profile.pdf) and [higher moments](12-leaf-deletion/powers.pdf).

**Reconstructing a graph from random walks.** Entry $P(x,y)$ gives the probability that a walk from $x$ visits $y$ last among all discoveries. [Every tree](06-finishing/finishing.pdf) is determined by this matrix among connected simple graphs. For $G(n,p)$ conditioned on connectivity and $np\ge D_0$ for a sufficiently large absolute constant, the [probability of unique determination](06-finishing/fixed-recovery.md#one-rule-across-the-two-degree-ranges) is $1-p^{\binom n2}+o(1)$. A complete graph and a cycle have the same matrix.

**Weighted Bernoulli sums.** For independent Bernoulli variables with common success probability $p$, the entropy $H$ of their weighted sum is strictly concave for any two positive weights with arbitrary multiplicities. The [count relation theorem](05-entropy/relations.pdf) gives $-p(1-p)H''(p)\ge 1/50$ whenever the differences of equal-sum count vectors span a space of dimension at most one. The unrestricted common-parameter question remains open here.

## Problems and proofs

| Topic | Result or scope |
| --- | --- |
| [01 · Permutation Penney games](01-penney/rotation.md) | Conditional on the game ending at draw $n>k\ge3$, the right rotation wins with probability at least $1/2+1174/(11127(k+1))$. This bound is sharp. |
| [02 · Pairwise unions](02-set-unions/mo487716-en.md) | Under Wiesner's hypotheses the minimum number of distinct unions is $3^{2/3}h^2/2+O(h^{5/3})$. |
| [03 · Chessboard visibility](03-chess/README.md) | Seven constructions and three impossibility proofs. The $(3,5)$ queen configuration needs exactly 16 pieces. |
| [04 · Slab tilings](04-cubes/cycles.md) | Through ten slabs the only possible pairs of slab count and cube side are $(1,1)$ and $(3,6)$. |
| [05 · Bernoulli entropy](05-entropy/README.md) | Concavity for a common probability and Hessian tests for separate probabilities. |
| [06 · Finishing matrices](06-finishing/README.md) | Graph reconstruction, collision probabilities, entropy and the laws of late discoveries. Includes an [exact inverse for small inputs](06-finishing/exact.md). |
| [07 · Subtraction games](07-subtraction/README.md) | Five is the sharp upper bound on the size of an inclusion-minimal move set for a three-move game. |
| [08 · Harmonic gradients](08-gradients/README.md) | A disk map on $2m+6$ vertices has $m$ disjoint interior edges with equal oriented gradients for every boundary assignment. |
| [09 · Nonattacking teams](09-chess-teams/note.md) | The maximum common team size is $\lfloor n^2/6\rfloor$ for four bishop teams on an $n\times n$ board and three for five knight teams on a $5\times5$ board. |
| [10 · Magic squares and Sidon sets](10-magic/note.md) | The order-ten search finds 208,606 admissible lines and excludes ten restricted cases. The unrestricted case remains open here. |
| [11 · Pendant hyperedges](11-pendants/README.md) | A log-concave strong independence sequence becomes strictly log-concave when every vertex gets the same nonempty list of pendant edges, each with at least one new private vertex. |
| [12 · Uniform leaf deletion](12-leaf-deletion/README.md) | Sharp asymptotics for survivor distances, degree constraints and the [smallest balanced spider beating the path](12-leaf-deletion/balanced.md). |
| [13 · Cones and coronas](13-corona/README.md) | An eight-vertex counterexample to a real-rootedness conjecture, with a [Lean proof](13-corona/Corona.lean). |

To explore the seven chessboards, extract the ZIP and open `03-chess/atlas.html` locally. Select a piece to see its targets.

## Reproducing the checks

Run these commands from the repository root. The default suite needs only Python 3.10 or later and its standard library.

~~~sh
python3 -B verify_all.py
~~~

Use `--topic` with one or more numbers from the table to reproduce a specific result. For example, the first command checks the chessboards against the interactive atlas. The second runs the certificate and independent audit for the main pendant theorem.

~~~sh
python3 -B verify_all.py --topic 03
python3 -B verify_all.py --extended --topic 11
~~~

The default suite samples all thirteen topics. The extended suite includes longer certificates. The runner checks assertions and compares recorded outputs line by line. The general arguments are in the papers.

| Option | Coverage and requirements |
| --- | --- |
| `--cpp` | Slab tilings, subtraction-game subsets, magic squares and balanced spiders (04, 07, 10, 12). Requires C++17 with unsigned 128-bit integers. |
| `--extended` | The Python and C++ suites plus larger enumerations and numerical certificates. The interval calculations require IEEE 754 binary64 with gradual underflow. |
| `--entropy-exact` | The [multiplicity certificates](05-entropy/README.md#verifying-the-multiplicity-results). Requires C++17 and GMP C++ development files. |
| `--finishing-ten` | Graph scores and symmetries through order ten, plus graphs with three noncut vertices through order 1,000. |

Run either specialist option alone for just that check. With `--extended`, include the corresponding topic if using `--topic`. The command below runs the complete aggregate suite. Omit `OMP_NUM_THREADS=2` for a serial build of the order-ten enumerator.

~~~sh
OMP_NUM_THREADS=2 python3 -B verify_all.py --extended --entropy-exact --finishing-ten
~~~

The [verification workflow](.github/workflows/verify.yml) checks the standard suite, small-graph recovery and subtraction-game subsets on pushes that change code or data. A manual run or a matching push with `[verify-all]` in the head commit message also runs the extended and specialist checks in parallel. The [Lean proof](13-corona/README.md#lean), [optional Z3 tests](07-subtraction/README.md) and alternative Fibonacci checks using python-flint are separate.

OpenAI Codex helped develop the arguments, write the notes and implement the checks.
