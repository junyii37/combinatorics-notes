# Admissible lines and exact covers in normal magic squares

[Tatsunori Irie, MathOverflow 519933](https://mathoverflow.net/questions/519933/a-conjecture-about-any-normal-magic-square-satisfying-one-of-four-conditions) asks whether every normal magic square of order at least three contains a row, column or main diagonal exhibiting one of four additive patterns.

**Scope.** We independently reproduce the exhaustive partition test through order eight. At order nine we count every admissible line and verify four sample partitions. At order ten we enumerate all **208,606** admissible lines. Ten [restricted searches](patterns.md) force doubling and gap-two pairs, congruences, dispersion of square sums and decimal-digit repetitions in each of the two partitions. The unrestricted order-ten question remains unresolved here.

## The two partition conditions

Put $N=n^2$ and $M=n(N+1)/2$. A line is an $n$-subset of $`\{1,\ldots,N\}`$ with sum $M$. In a counterexample each line must pass three tests.

1. No two entries differ by one.
2. All $\binom n2$ positive differences are distinct.
3. No sum of two distinct entries belongs to the line.

For the second test, two pairs with equal positive difference either share the middle entry of a three-term progression or give two equal sums using four distinct entries. Both implications reverse. The third test allows a number and its double on the same line.

[Shahrooz Janbaz](https://mathoverflow.net/questions/519933/a-conjecture-about-any-normal-magic-square-satisfying-one-of-four-conditions#comment1357860_519933) pointed out the orthogonal-partition formulation. The rows must partition all $N$ labels into admissible lines. The columns form another such partition. The partitions are **orthogonal** when every row meets every column in exactly one label. Conversely, an orthogonal pair yields an array with the required rows and columns by placing the unique common label at each intersection. The diagonal conditions still require a suitable ordering of both partitions. Finding no orthogonal pair therefore suffices for exclusion.

## Counts

| Order | Magic sum | Admissible lines | Partitions | Unordered orthogonal pairs |
|---:|---:|---:|---:|---:|
| 3 | 15 | 2 | 0 | 0 |
| 4 | 34 | 7 | 0 | 0 |
| 5 | 65 | 67 | 0 | 0 |
| 6 | 111 | 384 | 1 | 0 |
| 7 | 175 | 2,128 | 8 | 0 |
| 8 | 260 | 10,444 | 24 | 0 |
| 9 | 369 | 53,998 | 4 verified examples | 0 among their 6 pairs |
| 10 | 505 | 208,606 | Not enumerated in full | Undetermined |

[Irie's comment](https://mathoverflow.net/questions/519933/a-conjecture-about-any-normal-magic-square-satisfying-one-of-four-conditions#comment1357880_519933) reports the same partition counts through eight, followed by 74 partitions and no orthogonal pair at nine. Our order-nine search stopped early. The [four examples](order9.txt) can be verified with [verify.py](verify.py) without running that search. The Python checker also enumerates lines independently through order seven using all sums $a+b$ with $a\le b$. Distinctness of these sums is the Sidon condition. It tests the extra forbidden relation with distinct summands separately.

## Reproduction

Use Clang or GCC with C++17 and unsigned 128-bit integers, and Python 3 for the independent sample check. Run from this directory.

```sh
c++ -O3 -std=c++17 lines.cpp -o lines
c++ -O3 -std=c++17 partitions.cpp -o partitions
for n in 3 4 5 6 7 8; do ./lines "$n" | ./partitions "$n"; done
./lines 9 | wc -l
python3 verify.py
./lines 10 > rows.txt
wc -l rows.txt
c++ -O3 -pthread -std=c++17 obstructions.cpp -o obstructions
./obstructions < rows.txt
```

The optional full order-nine run, `./lines 9 | ./partitions 9`, is substantially slower and needs about 350 MiB for its compatibility table. The order-ten output contains ten increasing space-separated integers per line, in lexicographic order. Its SHA-256 digest with LF line endings is `d40d1f964dbaa7af8bf4d476b5231a10d168cf01a65ddf74ae1a8e6bce3e5d67`. Only the lines go to standard output. The default order for [lines.cpp](lines.cpp) is ten.

## Why the enumeration is exhaustive

**Generating a line.** Append entries in increasing order, maintaining the chosen labels and their positive differences. For a new entry $x$, the new differences $x-y$ are automatically distinct, so checking that they avoid the existing differences suffices. The intersection of the new differences with the chosen labels contains two or more elements exactly when some distinct earlier entries sum to $x$. A single element can only be $x/2$.

The generator uses an extra bound on the remaining sum. Let

```math
F(m)=\sum_{j=1}^{m-1} j(m-j+1),
```

with $F(0)=F(1)=0$. For $m$ ordered entries, the sum of their distances from the left endpoint is a weighted sum of adjacent gaps with coefficients $m-1,\ldots,1$. The gaps are distinct integers at least two. Matching the smallest gap to the largest coefficient gives the lower bound $F(m)$. Reversal gives the same bound for the right endpoint. If $m$ entries remain with total $R$ and the next entry is $x$, then

```math
mx+F(m)\le R \le x+(m-1)N-F(m-1).
```

Thus no valid choice is discarded. At $m=1$ the two bounds force $x=R$.

**Partitioning.** [partitions.cpp](partitions.cpp) assigns each label an integer price with total zero across all labels, checked on input. A line's score is the sum of its prices. We use a centered second moment through order seven. The fixed prices at eight and nine were chosen by approximately balancing the label frequencies under exponentially tilted line weights, then rounding and restoring zero total. They affect running time only.

Sort the lines by score, breaking ties by their label masks. Every partition occurs in one strictly increasing index order. If the remaining labels have total price $B$ and require $r$ more lines, their first line has score at most $B/r$ by averaging. Initially $B=0$, and subtracting an eligible score preserves nonnegativity. Intersecting bit sets of compatible lines enforces disjointness. At the final step the unused labels determine the unique possible last line, which we look up in the remaining sorted suffix. Every pair of resulting partitions is checked directly for orthogonality.
