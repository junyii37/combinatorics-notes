# Three problems in combinatorics

[Illustrated notes (PDF)](combinatorics-notes.pdf) · [Download notes and interactive boards (ZIP)](https://github.com/junyii37/combinatorics-notes/archive/refs/heads/main.zip) · [Verification log](verification.txt)

<img align="right" width="224" src="03-chess/queens.png" alt="Ten teal queens and six orange queens. Five lines connect the orange queen at row 5, column 2 to its targets.">

Each teal queen sees three orange queens. Each orange queen sees five teal queens. No queen sees another of its own color.

Counting visible pairs shows that the two populations must be in the ratio 5 to 3. Could eight queens suffice? The [geometric argument](03-chess/README.md) rules out eight, so the sixteen queens shown here are optimal.

To explore the seven boards, extract the ZIP and open `03-chess/atlas.html` in a browser. Select a piece to see its targets, then follow a target to see what it attacks.

<br clear="all">

## Results

### [Permutation Penney games](01-penney/rotation.md)

[Roy Choudhury, Question 7.1](https://arxiv.org/pdf/2611.28063#page=11)

Suppose a game on permutations of length $k \ge 3$ ends on draw $n>k$. The right rotation $B$ of the first player's pattern satisfies

```math
(k+1)\left(\Pr(B\text{ wins}\mid T=n)-\frac12\right)\ge\frac{1174}{11127}.
```

The constant is sharp. Equality occurs on draw nine for the starting patterns 132 and 312. For 132 against 213 the exact counts are 5,270 and 5,857.

### [Distinct pairwise unions](02-set-unions/mo487716-en.md)

[Wiesner, MathOverflow 487716](https://mathoverflow.net/questions/487716/lower-bound-for-a-family-of-set-unions)

Suppose each pair of the $h$ families shares at least $h$ sets, no set belongs to three families, and choosing one set from each family always gives an empty intersection. The minimum number of distinct unions of two different sets is

```math
M(h)=\frac{3^{2/3}}2h^2+O(h^{5/3}).
```

The lower bound uses a basis of incidence vectors and a projection inequality. The upper bound uses triples and disjoint pools of auxiliary points. An [alternative finite-field construction](02-set-unions/affine-construction.md) also gives the leading constant.

### [Chessboard visibility](03-chess/README.md)

[Friedman, Math Magic, February 2007](https://erich-friedman.github.io/mathmagic/0207.html)

Seven [explicit boards](03-chess/found) give existence results. The queen cases $(4,6)$, $(4,7)$ and $(4,8)$ are impossible. The proof of minimality for $(3,5)$ concerns the number of queens. The six other constructions carry no optimality claim.

## Reproducing the checks

Run the following command from the repository root with Python 3.10 or later. The scripts use only the standard library and work offline.

```sh
python3 verify_all.py
```

| Note | What the code checks |
| --- | --- |
| Permutations | Two implementations check the finite part for lengths 3 and 4. Direct enumeration of all $9!$ orderings verifies the example. Additional tests cover the overlap bounds. |
| Set unions | All 65,536 families on a four-point ground set are screened for the covering hypothesis. The checker enumerates intersections in five small instances, constructs all 135,200 sets at $h=65$, and tests the affine blocks in the appendix. |
| Chessboards | A separate checker tests visibility for all seven boards, totaling 608 pieces and 2,396 directed attacks. |

The general arguments, including the asymptotic estimates and the geometric impossibility proofs, are in the notes. Passing the scripts certifies only the stated finite checks.

## Related work and status

Roy Choudhury's [Theorem 1.3 and Table 5](https://arxiv.org/pdf/2611.28063) give the unconditional advantage and finite comparisons through draw 11. The [analysis of Question 7.2](https://isitsolved.com/journal/2611.00128/the-minimum-rotation-advantage-in-permutation-penney-games) concerns the unconditional minimum. A [Lean verification](https://github.com/rainwangphy/aftd/blob/efd9143ab7db0b28f6039b4f6875ce26d68bb5d5/lean/AFTD/Kb/Tcs/PenneyRotationAdvantageK3N4Direct.lean) covers the case $k=3$, $n=4$ of Question 7.1.

On 20 December 2026, the linked MathOverflow question showed no posted answer and the ten chess entries were marked with question marks in the table dated 12 December 2026. A search of the original sources, arXiv, public problem discussions and GitHub found no equivalent general proofs or matching set of chess results. The search was limited to publicly accessible material and does not establish priority.

OpenAI Codex helped develop the arguments, write the notes and implement the checks. These are working notes awaiting independent mathematical review. Corrections and references to earlier work are welcome.
