# Finishing matrices and tree reconstruction

**Research draft for independent review.** The finishing matrix of a labelled tree determines it among connected simple graphs on the same labels if the tree has at most **21 leaves**, or if some parent has between one and ten leaf children. The general question remains open here.

## Uniform bound on the remaining candidates

[The excursion-clock argument](clocks.md) bounds **every** possible added component by an absolute constant. Its maximum degree grows at most logarithmically in the relevant component order, in conflict with the earlier degree bound for sufficiently large orders. The explicit cutoff of $10^{18}$ concerns individual components. The tree can still have arbitrarily many vertices. For stars the proof also bounds the number of leaves. The result gives no practical enumeration of the remaining cases.

## Why ten vertices suffice for the 21-leaf result

1. [Tree reconstruction](note.md) and [cut vertices](cuts.md) reduce a competing graph to the original tree with edges added among leaves.
2. [The sibling reduction](extension.md) shows that added edges join siblings, no leaf is isolated in a nonempty addition, and no added component has a universal vertex. Section 5 gives the exact expansion used by the checker.
3. [The degree bound](sparse.md) rules out vertices of degree one in an added component. The [integer certificate](certificate.md) then rules out every remaining connected type of order at most ten. The [complete counts](components10.txt) include 11,716,571 connected types at order ten alone.
4. Any nonempty addition must contain at least two components. Otherwise all leaves would share a parent, the tree would be a star, and deleting its centre would leave a connected graph. Each component needs at least eleven leaves, hence at least 22 in total.

The [cycle exclusion](cycles.md) and [dense component bound](dense.md) give additional restrictions without an order cutoff. Neither is needed for the 21-leaf claim.

## Reproduction

Use Python 3.10 or later with assertions enabled. The C++17 verifier requires 128-bit integers. OpenMP is optional. Use argument 9 for a shorter check.

```sh
python3 -B verify_siblings.py
python3 -B verify_clocks.py > clocks.run
diff -u clocks.txt clocks.run
python3 -B verify_cycles.py > cycles.run
diff -u cycles.txt cycles.run
g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
OMP_NUM_THREADS=3 ./verify_components 10 > components.run
diff -u components10.txt components.run
```
