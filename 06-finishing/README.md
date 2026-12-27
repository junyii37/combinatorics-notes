# Finishing matrices and tree reconstruction

**Research draft for independent review.** A labelled tree with **at least two internal vertices** is determined by its finishing matrix among all connected simple graphs on the same labels. There is no leaf-count restriction in this result. [The proof](nonstar.md) uses an exact interval calculation. The separate order-ten certificate also covers every star with at most 21 leaves.

## Why an internal edge matters

For a proposed added component with parent $c$, choose a leaf reached from $c$ through an internal edge. The time to cover the outside in the excursion clock has distribution function $G(t)$ with $G(t)/(1-e^{-t})$ nondecreasing. [The clock identities](clocks.md) convert the finishing matrix data into two integrals. [The nonstar argument](nonstar.md) uses two independent path segments from each suitable excursion to show that a particular combination of the integrals would have to be too large.

The only finite checks needed for this argument are [the original certificate through order seven](verify_siblings.py) and [the new integral certificate](verify_nonstar.py). The latter covers four degree ranges in 673 parameter boxes. The [transcript](nonstar.txt) records the mesh sizes.

## Remaining stars

The argument using an internal edge does not apply to a star. [The clock bounds](clocks.md) give a finite upper bound for this case. If an impostor exists then every component of the added graph has order between 11 and $10^{18}-1$. The number of leaves is smaller than the eighth power of the largest component order. This is far too large for the current enumeration.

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
python3 -B verify_nonstar.py > nonstar.run
diff -u nonstar.txt nonstar.run
python3 -B verify_clocks.py > clocks.run
diff -u clocks.txt clocks.run
python3 -B verify_cycles.py > cycles.run
diff -u cycles.txt cycles.run
g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
OMP_NUM_THREADS=3 ./verify_components 10 > components.run
diff -u components10.txt components.run
```
