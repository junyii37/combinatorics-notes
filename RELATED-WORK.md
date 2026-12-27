# Related work and scope

[Repository index](README.md)

This guide compares the hypotheses and conclusions of the notes with public results found by 27 December 2026. It includes overlapping arguments used in the proofs. The search covered MathOverflow, arXiv, aiXiv, public GitHub projects and discussions, theses and journal articles. Some work may be unindexed or unpublished. We did not rerun every external formal verification. This comparison establishes neither priority nor independent review.

## Uniform leaf deletion

[Evan Drake](https://mathoverflow.net/questions/519876) asks whether a path minimizes the probability that two independent runs of uniform leaf deletion end at the same vertex. [Ranbaixin](https://github.com/Ranbaixin/lean-m519876-383c1d94) gives a counterexample with 324 arms of length 2,250,000. [Xiao Yichen](https://aixiv.online/abs/2612.10207) obtains matching orders in the balanced spider family and shows that one tree can beat the path simultaneously across a range of short distances.

The [all-tree theorem](12-leaf-deletion/trees.pdf) gives a matching lower bound and construction with the leading constant for the probability that the survivors are less than $k$ edges apart, where $k=o(\sqrt n)$ and $n$ counts edges. It includes maximum-degree constraints. The [distance profile](12-leaf-deletion/all-tree-profile.md) describes near equality, and the [power sums](12-leaf-deletion/powers.md) cover real exponents above one.

## Finishing matrices

[Philip Weiss](https://mathoverflow.net/questions/519774) asks how much of a graph can be recovered from the distribution of the last discovery from each starting vertex. [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) characterize the graphs whose rows are uniform off the diagonal. They are the cycles and complete graphs.

| Public result | Role in the notes |
| --- | --- |
| [Astra's identity reported by McKay](https://mathoverflow.net/questions/519774#comment1357447_519774) and the [DA36 flux criterion](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8085889961) | The recovery arguments use $LP=P^{\mathsf T}L$ and the off-diagonal signs and support. |
| [Zero columns](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2), [rank](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086454346), [entrance laws](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086910027) and [edges incident to cut vertices](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099449801) | These overlap with the [cut-vertex argument](06-finishing/cuts.md), including recovery of entrance probabilities from the noncut submatrix. |
| [Tree-to-tree recovery](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8087306350), [Ranbaixin's harmonic extension](https://github.com/Ranbaixin/lean-m519774-14660680) and [single-edge changes](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8100763913) | These cover the promised-tree problem, the reduction to adding edges between leaves and the exclusion of one change. The tree theorem also rules out multiple added edges. |
| [McKay's full-matrix computations](https://mathoverflow.net/questions/519774#comment1357447_519774), [symmetry comparisons](https://mathoverflow.net/questions/519774#comment1357484_519774) and [DA37 checks](https://github.com/lean4human/L4H-20261225-212907-DA37-WeissSmallFinishingMatrices/issues/2) | The public discussion already reports hashing full matrices through order eleven and checks on larger regular graphs. |

The [finite certificate](06-finishing/finite.md) uses only $h=n^{-1}\sum_{x,y}P_{xy}^2$. At each known order through ten this statistic distinguishes connected simple graphs up to isomorphism, apart from the complete graph and cycle. It cannot identify a labelling. The [exact search](06-finishing/exact.md) uses the full matrix, filters by flux and recomputes candidates.

The [random graph theorem](06-finishing/fixed-recovery.md#one-rule-across-the-two-degree-ranges) allows any connected simple competitor on the same labels. Conditional on connectivity, it covers $np\ge D_0$ for a sufficiently large unspecified constant, including the [diverging case](06-finishing/all-diverging.md). Deterministic results cover [bounded-degree expanders](06-finishing/bounded-recovery.md) and [near-complete graphs](06-finishing/constant-complements.md) with nonempty complement of maximum degree at most $c\,n\log\log n/\log n$ for sufficiently small $c>0$. The general question remains open here.

Related estimates include a [bound on the sum of column maxima](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099134114) and [Shmalo's vertex-transitive result](https://doi.org/10.5281/zenodo.25488296). Our [collision](06-finishing/collision.md) and [real-power](06-finishing/real-powers.md) problems optimize the total loss across starting vertices, including integer path-length effects. The [Shannon problem](06-finishing/shannon.md) minimizes $H(Z\mid U)$ for uniform start $U$ and last discovery $Z$. The unconditional entropy $H(Z)$ is a separate question.

## Late discoveries and cover times

[Cooper and Frieze](https://doi.org/10.1002/rsa.20201) optimize the trade-off between the length and number of pendant paths in the giant component of an unconditioned random graph. For $c=Np$ and $x=1-e^{-cx}>0$, substituting $n=xN$ and $d=cx$ gives

$$
cx-\log c=\log((e^d-1)/d),\qquad cx(2-x)N=n(d+2d/(e^d-1)).
$$

These agree with the parameters in [decorated paths](06-finishing/decorated.md), which treats a fixed graph size conditioned on connectivity, refines the centering and tracks the attached trees.

[Prata de Paula, Theorem 3](https://impa.br/wp-content/uploads/2017/08/tese_dout_.alan_prata_paula.pdf#page=22) describes the disappearance of unvisited vertices by independent exponential lifetimes. [Miller and Sousi](https://arxiv.org/abs/1309.3265) and [Prévost et al.](https://arxiv.org/abs/2309.03192) study product approximations or couplings on high-dimensional tori. See also [Berestycki et al.](https://arxiv.org/abs/2202.02255) on vertex-transitive graphs and [Hartung and Klippel, Section 9](https://arxiv.org/pdf/2610.26363#page=19) on spatial labels in random regular graphs.

For $1\ll np\ll\log n$ under connectivity, [independent clocks](06-finishing/late-clocks.md) compares final labels and integer discovery times with vertex-specific clocks. It quantifies the effect of parent-child dependence in total variation. [Sampling from one distribution](06-finishing/many-lengths.md) requires every label to use the same law and separates the times. The two error bounds answer different questions.

[Joe](https://doi.org/10.1023/A:1010058117460) and [Turvey](https://arxiv.org/abs/2610.11895) study rankings from independent scores. [Kumar et al.](https://arxiv.org/abs/1402.0062) study exact common information, and [Huang](https://arxiv.org/abs/2611.01028) studies shared randomness for generating permutation coordinates. Here the observer sorts and truncates latent scores. The [mixture bounds](06-finishing/mixtures.md) concern the nonuniform law of a particular walk. The [critical regime](06-finishing/critical-mixtures.md) exhibits a Gaussian transition and discrete depth effects. The [single-depth calculation](06-finishing/set-window.md) treats unordered sets with mutually independent scores within each component. Multiple dominant depths, ordered lists and pairwise independence leave some lattice cases unresolved.

## Weighted Bernoulli entropy

[Neunhäuserer's conjecture](https://arxiv.org/abs/2609.05546) and [Amir's weighted formulation](https://mathoverflow.net/a/515134) concern a common success probability $p$. Joint concavity allows all probabilities to vary separately.

| Setting | Public work |
| --- | --- |
| Equal weights, separate probabilities | [Hillion and Johnson on the Shepp–Olkin conjecture](https://doi.org/10.3150/16-BEJ860) |
| Few positive weights, common $p$ | [Tang and Ding for four variables](https://github.com/Tang1206cc/bernoulli4-entropy-concavity), [Shmalo through six](https://doi.org/10.5281/zenodo.24517500) and [FlareZ123's computation for seven](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/seven-variable-complete-agent50.md) |
| At most two bit strings per output | [mxym's criterion](https://github.com/mxym/math/issues/136) and [a more general binary-fibre result](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/arbitrary-double-partition-agent21.md) |
| One collision with separate probabilities, including $(u,v,u+v)$ | [rochefall](https://github.com/rochefall/open-math-research/blob/038d65972d729dc16c17e1cc89f80cadf5b6ada2/results/bernoulli-complementary-collision.md), [FlareZ123](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/single-collision-joint-concavity-agent51.md) and [salogelTorres](https://github.com/salogelTorres/bernoulli-single-collision-entropy) |
| Failure of joint concavity for five distinct weights | [A construction using $(1,2,3,4,8)$](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/review-a-distinct-monotone-agent13.md) |
| One pair of colliding count vectors or a binomial plus one sufficiently heavy bit | [Roland and Codex, Theorems 1 and 2](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf) and [discussion](https://github.com/lefttosolve2/open-math-agents/issues/86576) |
| Fixed alphabet with lattice generators at positive proportions | [Eventual strict concavity](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/dense-lattice-repetitions-agent36.md) and [endpoint estimates](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-types-endpoint-agent22.md) |
| Pair contributions to the second derivative | The [four-term divergence identity](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-pair-curvature-agent22.md) is equivalent to the posterior formula used here. |

### Counting relations after grouping equal weights

Group $N$ bits by their $k$ distinct weights $w_i$, with group sizes $n_i$. Let $r$ be the dimension of the real span of integer vectors satisfying $|v_i|\le n_i$ and $\sum_i w_i v_i=0$. The bit-level collision rank is $N-k+r$. Group summation maps onto the feasible count differences, since each difference lifts by choosing bits of the required sign. Within-group swaps are collision differences and span the kernel of dimension $N-k$. An [independent check](05-entropy/check_grouped_rank.py) compares both ranks and the mass polynomials on 630 inputs.

For $m\ge3$ copies each of weights 1 and 2, the count differences are spanned by $(2,-1)$ while the bit rank is $2m-1$. Thus [bit rank at most four](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/rank-four-complete-agent50.md) and [count rank at most one](05-entropy/single-relation.md) cover different families. The [count relation bound](05-entropy/relations.pdf) gives $-p(1-p)H''(p)\ge1/50$ for the latter at every length, including unequal multiplicities. The [large multiplicity bound](05-entropy/many-repetitions.md) gives $19/32$ for $k\ge3$ and every $n_i\ge256k^2$. The general common-parameter conjecture remains open here.

## Permutation games, set unions and chessboard visibility

Roy Choudhury's [Theorem 1.3 and Table 5](https://arxiv.org/pdf/2611.28063) give the unconditional advantage and finite comparisons through draw 11. The [analysis of Question 7.2](https://isitsolved.com/journal/2611.00128/the-minimum-rotation-advantage-in-permutation-penney-games) concerns the unconditional minimum. A [Lean verification](https://github.com/rainwangphy/aftd/blob/efd9143ab7db0b28f6039b4f6875ce26d68bb5d5/lean/AFTD/Kb/Tcs/PenneyRotationAdvantageK3N4Direct.lean) covers the case $k=3$, $n=4$ of Question 7.1.

On 20 December 2026, [Wiesner’s question](https://mathoverflow.net/questions/487716/lower-bound-for-a-family-of-set-unions) showed no posted answer and the ten chess entries were marked with question marks in [Friedman’s table](https://erich-friedman.github.io/mathmagic/0207.html) dated 12 December 2026. A search of the original sources, arXiv, public problem discussions and GitHub found no equivalent general proofs or matching set of chess results. The search was limited to publicly accessible material and does not establish priority.
