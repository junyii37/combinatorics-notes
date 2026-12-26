# Minimal rules for three-move subtraction games

[Read the paper](subtraction.pdf) · [LaTeX source](subtraction.tex) · Research draft for independent review

[Liu’s question on page 4](https://arxiv.org/pdf/2612.40476v1#page=4) concerns an ordinary normal-play subtraction game whose shortest move set has size three. Can an inclusion-minimal move set giving the very same Sprague–Grundy sequence be arbitrarily large?

**The sharp upper bound is five.** It holds without assuming periodicity from heap zero. Even if the observation tells us only which heaps lose, the inclusion-minimal tables are exactly the same. An infinite competing table is allowed. For example, the two tables $\{2,11,13\}$ and $\{2,6,11,12,17\}$ are both minimal for the repetition of `00110011001122332233223`. A period of 23 is the smallest allowing size five.

The qualifier *minimal* matters. Adding move 12 to $\{4,11,14\}$ preserves every single-heap outcome, but changes the nim value at heap 36 from two to three.

## What is proved where

| Paper | Main argument |
|---|---|
| [Sections 1–2](subtraction.pdf#page=1) | To force an original move at a winning heap, disqualify each alternative by finding two losing heaps at that distance. The competing table has no size or common-divisor constraint. |
| [Section 3](subtraction.pdf#page=3) | Every ambiguity occurs in a family with two alternating parts. Three tests characterize its realizations below one period. Theorem 6 counts the minimal ones by size, including both endpoints of the parameter range. |
| [Section 4](subtraction.pdf#page=6) | For additive triples with short final block, a direct proof recovers [Manabe’s additive formulas](https://arxiv.org/pdf/2609.05358v3#page=17). An explicit competing table matches the entire required prefix except its final heap. |
| [Section 5](subtraction.pdf#page=8) | When $2a<b<c<a+b$, the two largest moves can be forced from local outcomes. |
| [Section 6](subtraction.pdf#page=9) | When $c>a+b$, a one-block recurrence handles the zeros following $c$. A table of translations proves rigidity whenever no move can be deleted. This part works regardless of the eventual period. |

For largest move at most $C$, the worst heap index needed to identify the minimal tables is $(8/25)C^2+O(C)$. This holds both for full nim data and for binary outcomes. For example, put $b=4a+1$, $c=5a+1$ with $a\ge2$. The two exact last indices are $8a^2-a-1$ and $8a^2+3a$, respectively. One fewer observed heap permits an impostor in each case. The paper identifies the whole exceptional family. All other three-move inputs need fewer than $3c$ indices beyond zero.

## Reproduction

Run from this directory with Python 3.10 or later and assertions enabled. The following three tests use only the standard library.

```sh
python3 -B verify_counts.py
python3 -B verify_rigidity.py 128
python3 -B verify_prefix.py 48
```

* [Periodic counts](counts.txt) compare 7,658 inclusion-minimal tables across 168 two-part words. The code checks the three tests, single deletions, the safe sets and both types of equivalence.
* [Local checks](rigidity-128.txt) cover 341,376 triples. The code computes both the mex and the binary recurrences, checks each branch, and checks the rival tables just below the exact additive thresholds.
* [Independent enumeration](prefix-48.txt) constructs both families from all prefix constraints at a uniform upper bound. It uses no forcing witnesses or arithmetic case split. Among 17,296 inputs, 103 have a minimal table of size five.

There is also a [C++17 exhaustive subset checker](verify_subsets.cpp). It runs through every two-part word with at most 20 optional safe moves, testing every candidate containing the mandatory least move. The three tests and both kinds of equivalence agree on [120,003,700 candidate tables across 475 words](subsets.txt), with 23,266 inclusion-minimal tables. Use GCC or Clang with assertions enabled.

```sh
c++ -O3 -std=c++17 verify_subsets.cpp -o /tmp/subtraction-subsets
/tmp/subtraction-subsets
```

An **optional** [unbounded arithmetic check](verify_translations.py) uses the Python package `z3-solver` (tested with 5.5.0.0). Run `python3 -B verify_translations.py` with the package available. It checks the 12 choices of heap in Sections 6.3–6.4, including the two small-block cases. It uses a separate unsatisfiability test for each target, gap condition and common translation. Each domain is checked for nonemptiness. [All 36 tests pass](translations.txt).

This last test replaces the multiples $2ma,2ja,2ia$ by independent integer variables with necessary spacing constraints. The domain is enlarged. To certify membership in a block, the program uses a finite list of expressions guaranteed to be multiples of $2a$ on genuine inputs. This is a sufficient test, so a missed block would obstruct verification. The resulting formulas use only linear integer arithmetic. The program assumes the local zero rule in Lemma 9. It does not formalize the entire paper.

Build the PDF into a separate directory to avoid leaving TeX intermediates in the source tree.

```sh
mkdir -p /tmp/subtraction-build
SOURCE_DATE_EPOCH=1798297200 latexmk -pdf -halt-on-error -outdir=/tmp/subtraction-build subtraction.tex
```

## Earlier notes

The [pure-period proof](note.md), its [large-third-move argument](large-c.md) and the [first counting derivation](counts.md) document the earlier route. Their original restrictions do not apply to the standalone paper. The older [pure-period checker](verify.py) and [run through 60](verification-60.txt) are retained as additional comparisons.
