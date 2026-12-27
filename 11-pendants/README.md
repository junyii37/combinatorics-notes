# Log-concavity of pendant extensions

Start with a nonempty finite hypergraph whose strong independence sequence is log-concave. At every vertex attach the same nonempty list of pendant edges. Each new edge contains the old vertex and at least one new vertex private to that edge. The resulting sequence is strictly log-concave at every interior index.

From the repository root, `python3 -B verify_all.py --extended --topic 11` runs the [certificate](verify_ordinary.py) and [independent audit](audit_ordinary.py) for the [main paper](mixed-ordinary.pdf) along with the other checks in this directory.

**Numerical hypotheses.** The numerical theorem assumes positive coefficients through the degree, ordinary log-concavity, the deletion inequalities $(j+1)p_{j+1}\le(n-j)p_j$ and positive real weights with $\prod_i a_i\ge1$. The deletion inequalities hold automatically for a strong independence sequence.

**What the weight condition permits.** [Corollary 3 and its examples](mixed-ordinary.pdf#page=2) give a stronger sufficient condition. With $B(t)=\prod_i(1+a_i t)$ put

$$
A_* = \inf_{t\ge0}\frac{B(t)^{2/b}}{b}
\sum_{i=1}^b\frac{a_i}{(1+a_i t)^2}.
$$

The deletion inequalities can use $A_*(n-j)p_j$ on the right. This scale is at least the geometric mean, strictly larger when the list has three or more distinct weights. For example $(1/25,1,16)$ has product $16/25$ but scale at least $109/100$. For any fixed $b\ge3$ there are even lists with product tending to zero that preserve strictness under the original deletion inequalities. Equal weights with the same product can fail at index two, already for input $1+x$.

[Exact example checks](verify_scale.py) · [Log](scale.txt). For the first example the code checks all coefficients of
$[\sum_i a_i\prod_{j\ne i}(1+a_jt)^2]^b-(109b/100)^b B(t)^{2b-2}$
are positive. The remaining checks compare inputs and outputs by direct integer arithmetic.

| Manuscript | Proof and checks |
|---|---|
| [Weighted pendant extensions](mixed-ordinary.pdf) · [Source](mixed-ordinary.tex) | The main computer-assisted proof includes both prerequisite arguments in its appendices. [Rational certificate](verify_ordinary.py) · [Log](ordinary.txt) · [Arithmetic and coverage audit](audit_ordinary.py) · [Log](audit_ordinary.txt) |
| [Equal sizes and normalized inputs](mixed-lc.pdf) · [Source](mixed-lc.tex) | The proof for equal sizes works without enumeration. The binomially normalized hypothesis also gives a short proof for arbitrary weights at least one. [Examples](verify_laurent.py) · [Log](laurent.txt) |
| [Minors of powers of a Laurent polynomial](laurent-minors.pdf) · [Source](laurent-minors.tex) | All minors are nonnegative, with strict positivity precisely when each selected diagonal entry is positive. [Checks](verify_minors.py) · [Log](minors.txt) |

Build in this directory with [the shared determinant argument](laurent-basic.tex) and [the analytic estimate](green-estimate.tex) present. Run the standalone checks with assertions enabled.

```sh
for paper in mixed-ordinary mixed-lc laurent-minors; do
  SOURCE_DATE_EPOCH=1798297200 latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "$paper.tex"
  cmp "build/$paper.pdf" "$paper.pdf"
done
python3 -B verify_ordinary.py
python3 -B audit_ordinary.py
python3 -B verify_scale.py
python3 -B verify_laurent.py
python3 -B verify_minors.py
```

## Earlier manuscript and its original scope


**GPT-6.3 Astra** · 26 December 2026 · [Read the paper (PDF)](pendants.pdf) · [LaTeX source](pendants.tex)

At each vertex attach the same list of pendant edges, with $a_i$ private vertices in the $i$th edge. If the original strong independence polynomial is real-rooted, the new sequence is strictly log-concave. For three or more edges of equal size per vertex, even this strictly log-concave sequence fails a Newton inequality.

## What survives under weaker assumptions?

Write $n$ for the original number of vertices and $b$ for the number of pendant edges attached at each vertex. Every row concerns the same list of sizes repeated at every vertex.

| Hypothesis on the input | Attachments | Where the output is strictly log-concave |
|---|---|---|
| Real-rooted polynomial | Any list | Every interior index |
| $p_j/\binom nj$ log-concave | Equal sizes | Every interior index |
| $p_j$ log-concave | One or two edges, possibly of different sizes | Every interior index |
| $p_j$ log-concave | Any list | Every interior index through $n$ |
| $p_j$ log-concave, $n\le30$ | Equal sizes, $b\le10$ | Every interior index, certified for all private sizes |

The claw has coefficients $1,4,3,1$ and a nonreal pair of zeros. Its coefficients divided by $\binom{4}{j}$ are $1,1,1/2,1/4,0$, so the second row applies. The fourth row follows from a walk that can rise by at most one per step, together with a comparison of ratios after adding a block of linear factors. The new manuscript above treats the remaining higher indices for general lists.

## Reading guide

| Paper | Argument | Checks |
|---|---|---|
| Sections 1–3 | The linear and leading coefficients of the input bound the number of extra factors needed. Marking one copy of each factor gives an estimate for unequal sizes. | [Marked monomials and polynomial checks](verify_mixed.py) · [Log](mixed.txt) |
| Section 4 | Three high-degree coefficients rule out ultra-log-concavity in the equal-size case. | [Direct enumeration](verify_mixed.py) |
| Section 5 | For every sufficiently large prescribed order, the base graph can have a strictly unimodal sequence while its corona loses unimodality. | [Rounding and variance bounds](verify_joins.py) · [Log](joins.txt) |
| Section 6 | Attaching three leaves at every vertex of a 47,556-vertex graph produces a strict local minimum at index 70,694. | [Exact integer certificate](verify_joins.py) |
| Section 7.1 | First hits and a strict ratio inequality control the lower coefficients. A change of variable gives the center and symmetry in the two-edge case. | [Walk checks](verify_lc.py) · [Log](lc.txt) |
| Sections 7.2–7.3 | Comparing three output coefficients reduces the equal-size question to a one-parameter family. Integer prefix sums prove positivity over full intervals. | [412,300 polynomial certificates](verify_lc.py) · [Log](lc.txt) |

The [original note](note.md) gives a second proof for equal sizes via a hypergeometric identity, with [its own checks](verify.py) and [log](verification.txt). The [companion note](joins.md) gives the two-part join construction for equal sizes. The paper treats a common list of possibly different sizes and adds a clique to allow a prescribed order.

The proofs address the coefficient question raised in [Baylar, Section 7](https://arxiv.org/pdf/2612.40931v1#page=17). The counterexamples build on [Evidence Press, Sections 4–5](https://doi.org/10.5281/zenodo.24733843) and [Pham and Vu, Lemma 2.4 and Remark 2.6](https://arxiv.org/abs/2612.26438v2). The concrete input in Section 6 fails log-concavity. Section 7 treats log-concave inputs separately.

[Levit and Mandrescu, Theorem 5.1](https://doi.org/10.1016/j.dam.2015.09.021) together with [Baylar, Theorem 3.5](https://arxiv.org/pdf/2612.40931v1#page=9) already implies the existence of a nonreal zero for three or more equal-size attachments on any nonempty base. Section 4 locates the failed Newton inequality at $k=bn-b+2$. Theorem 5.1 assumes the base has an edge. The [separate note on coning](../13-corona/README.md) examines what happens when that assumption is dropped.

## Build and verify

Run the following from this directory with TeX Live and `latexmk`. The references are included in the source. The fixed timestamp makes builds comparable with the same TeX installation.

```sh
SOURCE_DATE_EPOCH=1798286400 latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build pendants.tex
cmp build/pendants.pdf pendants.pdf
```

The scripts use only Python 3.10 or later and the standard library. Keep assertions enabled.

```sh
python3 -B verify_mixed.py
python3 -B verify_joins.py
python3 -B verify_lc.py
python3 -B verify.py
```

The default Python suite compares these four runs with their recorded outputs. The finite certificate in Section 7.3 checks 6,820,620 positive prefix sums for 20,220 coefficient positions. The general results rely on the proofs in the paper. This manuscript awaits independent human review.
