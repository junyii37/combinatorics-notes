# Necessary patterns in an order-ten counterexample

**Finite result.** For [Tatsunori Irie's question, MathOverflow 519933](https://mathoverflow.net/questions/519933), see the [line enumeration and reduction](note.md). Consider a partition of $`\{1,\ldots,100\}`$ into ten parts of size ten, each summing to 505. Call a part admissible when its positive pairwise differences are distinct, it has no consecutive entries, and it contains no distinct $a,b,c$ with $a+b=c$. Equality of two positive differences gives exactly a three-term arithmetic progression or a four-distinct-entry sum collision, according to whether their pairs overlap.

If all parts are admissible, the partition must contain each of the following patterns, possibly in different parts.

* Some part contains $x$ and $2x$.
* Some part contains $y$ and $y+2$.
* For **each** $`m\in\{5,6,7,8,9\}`$, some part contains three entries congruent modulo $m$.
* At least one part has a sum of squares differing from 33,835 by at least 502.
* Across the ten parts, at least 12 tens digits and at least 22 units digits are missing in total, counting omissions separately for each part after subtracting one from the entries.

Equivalently, the first conclusion says that even under the admissibility conditions one cannot adjoin 0 to every part and have all ten enlarged sets be Sidon. Indeed the only possible new collision left is $0+2x=x+x$.

These conditions apply separately to the row partition and to the column partition of any order-ten counterexample. In particular, it would contain two distinct doubling pairs and two distinct gap-two pairs, since a row and a column have only one entry in common. **The unrestricted order-ten conjecture remains open in this calculation.** A pair $x,2x$ alone does not give three distinct labels $a,b,c$ satisfying $a+b=c$.

## Second moments cannot be nearly constant

Consider either the ten rows or the ten columns of a hypothetical order-10 counterexample to [Irie's question](https://mathoverflow.net/questions/519933). Each part has sum 505. Its sum of squares, $`Q(L)=\sum_{x\in L}x^2`$, has average

```math
\overline Q=\frac1{10}\sum_{x=1}^{100}x^2=33\,835.
```

Of the 208,606 admissible lines, 9,219 satisfy $|Q(L)-33\,835|\le500$. Exhaustive exact cover on this subfamily yields no partition. Since $Q(L)\equiv505\pmod 2$, at least one line has $|Q(L)-33\,835|\ge502$. The ten deviations sum to zero. Another line must therefore deviate in the opposite direction by at least the least even integer above $502/9$, namely 56. In particular the range of the ten sums of squares is at least 558.

Equivalently, the within-line population variances $Q(L)/10-50.5^2$ have mean $833.25$. At least one differs from the mean by at least $50.2$ (more than $6\%$), and their range is at least $55.8$. The conclusion holds separately for the row and column partitions and does not assume that the two diagonals satisfy any extra constraint. In particular it rules out order-10 bimagic squares as counterexamples.

## How far from two Latin squares?

For $1\le x\le100$ write $x-1=10t(x)+u(x)$ with $0\le t(x),u(x)\le9$. For a part $A$ let

```math
D_t(A)=10-|\{t(x):x\in A\}|,\qquad
D_u(A)=10-|\{u(x):x\in A\}|.
```

For either digit the number of missing values equals the number of repetitions beyond the first appearance. For example, using seven distinct units digits in a part contributes three to the total for units. The last two searches give

```math
\sum_A D_t(A)\ge12,\qquad \sum_A D_u(A)\ge22.
```

In particular, some part uses at most eight different tens digits and some part uses at most seven different units digits. Thus even a single digit array of a counterexample could not be a Latin square. These bounds hold separately for rows and columns. They need not be optimal.

## Exhaustive checks

The input consists of all 208,606 admissible parts. The first eight tests discard lines individually. The final two use all lines and test a bound on the total number of missing digits. Each search is independent, so no argument assumes that two of the forced patterns lie in the same part.

| Restriction tested | Eligible parts | Partitions |
|---|---:|---:|
| No doubling pair | 60,144 | 0 |
| No gap-two pair | 52,314 | 0 |
| No triple in a single residue class modulo 5 | 4,578 | 0 |
| No triple in a single residue class modulo 6 | 6,235 | 0 |
| No triple in a single residue class modulo 7 | 20,722 | 0 |
| No triple in a single residue class modulo 8 | 37,558 | 0 |
| No triple in a single residue class modulo 9 | 56,433 | 0 |
| All square sums within 500 of the mean | 9,219 | 0 |
| At most 11 missing tens digits in total | 208,606 | 0 |
| At most 21 missing units digits in total | 208,606 | 0 |

### Choosing an uncovered label for the square-sum test

The [square-sum search](moments.hpp) starts with all 9,219 eligible lines. At each node let $U$ be the uncovered labels. Keep exactly the lines contained in $U$. If fewer lines remain than are needed, or a label has no possible line, this branch fails. Choose one uncovered label. Every completion must use exactly one remaining line containing it. Branch over all such lines, removing their labels and discarding all intersecting lines. An empty $U$ would be a partition.

At depths zero through three the pivot is a label occurring in the fewest remaining lines, breaking ties by label. At greater depths the counts are capped at three. Four workers split the first set of choices by their indices modulo four. The root is counted once. Input order for these counts is the lexicographic order from [lines.cpp](lines.cpp).

### Integer costs for the other nine tests

[obstructions.cpp](obstructions.cpp) uses exact integer costs for the other searches. Choose any integers $`w_1,\ldots,w_{100}`$ summing to zero. Set $p(A)=0$ for the first seven tests. For the last two take $`p(A)=2500D_t(A)`$ or $`2500D_u(A)`$ respectively. Assign a part the cost

```math
c(A)=p(A)+\sum_{x\in A} w_x .
```

A partition's total cost is exactly its total penalty, since each label is used once. The cost budget is zero in the first seven tests and $2500$ times the missing-digit budget in the last two. Order the parts by increasing cost, breaking ties by the bit mask of their entries.

Suppose $j$ disjoint parts have been selected in this order. Let $R$ be the initial budget minus the cost so far. In any completion the next part costs at most $\lfloor R/(10-j)\rfloor$ by averaging. Branch over every later disjoint part meeting that bound. This keeps $R$ nonnegative even when some costs are negative. At depth nine we test all later parts with cost at most $R$ for disjointness. Ten disjoint ten-element parts necessarily cover all labels. Every partition within budget has a branch and its parts have only one possible order.

For the first 16,384 parts in sorted order the program caches pairwise disjointness as bit sets. Only earlier selected indices are consulted, so all lookups for a candidate in this prefix are inside the cache. Beyond it the code tests the full 100-entry masks directly. Any surviving partition causes an immediate error, independently of the counters.

The [integer cost vectors](costs.hpp) affect only search order and speed. To choose them we approximately balanced the entry frequencies in a distribution on eligible parts with probabilities proportional to $`\exp(\sum_{x\in A}v_x-p(A)/1000)`$. We then centered $v$, rounded $-1000v$ to integers and adjusted one coordinate to make their sum zero. For the missing-digit tests we used a zero-sum vector at the same scale. The verifier checks the sum and uses no floating-point arithmetic. The balancing procedure and the quality of its approximation are irrelevant to correctness.

## Reproduction

The [build instructions](note.md) generate all lines and run the searches. The [record](obstructions.txt) gives prefix counts at depths zero through nine. The final column counts completed partitions. In particular, the modulus-nine search reaches three prefixes of length nine, and none admits its required complement.
