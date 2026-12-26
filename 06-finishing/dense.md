# Very dense sibling components are impossible

Use the notation and path decomposition of [the degree bound](sparse.md).
Let S be a nontrivial component of the graph added among sibling
leaves, of order s. We prove that **some vertex of S has more than
s/256 non-neighbours in S**, excluding the vertex itself from the
count. This is independent of any finite enumeration.

Suppose every vertex has at most $s/256$ non-neighbours. There is
no universal vertex by the sibling argument, so $s\ge256$.
Choose x attaining the maximum excursion rate M, a neighbour y of x
and a non-neighbour z of x. Write $p=sb$ for the probability of
finishing in S from c. The tree gives

$$
Z_{xy}=2a-b>a,\qquad Z_{xz}=a-b,\qquad
(s-1)a\le sb.
$$

Indeed in the tree a start at x marks that leaf and continues from c.
It can only decrease the chance of finishing in S. Consequently

$$
Z_{xz}<Z_{xy}/s. \tag{1}
$$

Our argument constructs enough paths contributing to $Z_{xz}$
from paths contributing to $Z_{xy}$ to contradict (1).

## 1. A bound on the number of visits

A path contributing to $Z_{xy}$ starts at x, ends at y, visits
all vertices and has neither endpoint in its interior. Its weight
is the product of the reciprocal degrees at all interior positions,
including repetitions. Call such a path good if every vertex of S
is visited at most $12\log s$ times. Good paths have total weight
at least $0.49 Z_{xy}$.

To prove this, use the measure in (2) of the degree bound. More
than half its mass is at times $t\le T=3\log(3M)/M$. Since missing
x in S suffices to prevent coverage,

$$
p\ge F_O(T)e^{-MT},\qquad
F_O(T)\le (3M)^3 p\le 27s^3p. \tag{2}
$$

For two distinct vertices v,y of S, the chance from v of hitting y
before returning to v is at least 0.49. Indeed they have at least
$s-2-2s/256$ common neighbours. Each contributes a two-edge
path of conductance $1/2$ in parallel, and $d_G(v)\le s$.
One can also see the bound without electrical terminology. Extend
the function $u(w)=\Pr_w(\tau_y<\tau_v)$ by zero at v and one at y.
The sum of u over neighbours of v equals the sum of $1-u$
over neighbours of y by summing the Laplacian. Together the sums
include one for each common neighbour. The first sum divided by
the degree of v gives the desired probability. The same proof
works in the cone J alone.

For a walk on J from x up to its first hit of y, the probability
of more than $12\log s$ visits to any fixed vertex of S other
than y is therefore at most

$$
0.51^{\lfloor 12\log s\rfloor}\le 2s^{-8}.
$$

This follows by restarting at each visit. Take a union bound over S.
In the part of the measure with $t\le T$, requiring outside
coverage multiplies weights by at most $F_O(T)$. Dropping this
requirement, the time restriction, and all coverage and no-return
conditions gives at most $d_G(x)$ times the corresponding probability
on J. Indeed erasing the outside excursions does not change the counts
of visits to S, and the remaining walk chooses the next edge out of c
uniformly among those into S. Hence the bad weight in that part is
at most

$$
F_O(T)\,s\cdot 2s^{-7}\le54 s^{-3}p
\le54 s^{-2} Z_{xy}<0.01 Z_{xy}.
$$

This proves the claimed good weight.

## 2. Changing the final vertex

For a vertex v of S let $B_v=S\setminus(\{v\}\cup N_F(v))$.
Fix a good source path. Change its terminal y to z and the first
occurrence of z to y. For each subsequent occurrence of z make the
following replacement.

* If neither neighbouring letter of the original path is in
  $B_y$, write y there.
* Otherwise choose a vertex w of S outside $\{x,y,z\}$
  adjacent to y and to both neighbouring letters in the changed
  path, and write w there. Call this position exceptional.

These choices are independent. Indeed z cannot occur in consecutive
positions, so the neighbouring letters are unchanged except for the
possible final y now written z. A consecutive pair z,y at the end
remains adjacent after exchanging its letters. The letter c is adjacent
to every member of S. All unchanged neighbours of an original z
are in S or equal to c.

Any remaining nonedge in the changed path is incident to the first
new y or the terminal z. Insert a common neighbour from S outside
$\{x,y,z\}$ at each such nonedge. There are at most three such
insertions, before and after the first y and before the terminal z.
If the first y and terminal z are consecutive their edge needs no
repair. Both the exceptional replacements and the insertions have
at least $0.9s$ choices each. They require adjacency to at most
three specified vertices, each of which forbids at most $1+s/256$
members of S, and we exclude three additional vertices.

The output is a path counted by $Z_{xz}$. The only letters
removed from the original are occurrences of z and the terminal y,
and these labels both occur in the output. The new endpoint z is
absent from its interior, as is x. A chosen auxiliary letter may have
occurred elsewhere, which causes no problem.

## 3. Accounting for multiple sources

Consider any fixed output path. Independently choose three fair bits
specifying whether to delete the letter immediately before and after
the first y and immediately before the terminal z. Use positions in
the output path, rejecting inconsistent choices. After those deletions,
consider all interior positions whose letter is outside
$\{x,y,z\}$ and which have a neighbouring letter in $B_y$
*other than the terminal position*. Mark each candidate independently
with probability $2/s$. Change every marked letter and every
interior y to z, and the final z to y. Reject invalid decodings.

The correct three bits and precisely the exceptional marks recover
the source. Every exceptional position is eligible, since the neighbour
that made it exceptional was an unchanged interior letter in $B_y$.
Conversely, no exceptional replacement lies in $B_y$, by adjacency
to y. After deleting the inserted letters, the number m of candidate
positions for any correct decoding is thus at most

$$
m\le 2|B_y|\cdot12\log s\le(24s/256)\log s.
$$

Every fixed choice of output path, bits and marks decodes to at most
one source path, and determines all auxiliary letters used in its
encoding. Thus summing output weights times these decoding probabilities
over all encodings cannot exceed $Z_{xz}$.

Let k be the number of exceptional positions, j the number of
insertions, and N the number of occurrences of z in the source.
Each substitution at z changes the interior weight by a factor
at least $d_G(z)/s\ge 1-1/256$. Each insertion costs at most a
factor s in the denominator. The terminal position carries no degree
factor. Summing over all auxiliary letters, the contribution of this
source to the weighted decoding sum, divided by its original weight,
is at least

$$
\frac18(1-1/256)^N
 (0.9s)^k(2/s)^k(0.9)^j (1-2/s)^m
\ge \frac{0.9^3}{8}s^{-3/8}.
$$

For the last step use $N\le12\log s$,
$\log(1-1/256)\ge-2/256$ and $\log(1-2/s)\ge-3/s$.
The total exponent loss is at most $(24+72)/256=3/8$.

Summing over the good source paths now gives

$$
Z_{xz}\ge 0.49\frac{0.9^3}{8}s^{-3/8}Z_{xy}
>\frac1{24}s^{-3/8}Z_{xy}>\frac1s Z_{xy},
$$

since $s^{5/8}\ge32$. This contradicts (1) and proves the claim.
