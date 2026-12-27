# Random leaf deletion on spiders and trees with a bounded core

[Sharp asymptotics (17-page PDF)](spiders.pdf) · [LaTeX source](spiders.tex) · [First balanced counterexample](balanced.md)

In [Drake's problem](https://mathoverflow.net/questions/519876), each deletion chooses uniformly among current leaves. Write $X,Y$ for independent survivors on the same tree. We count **edges** by $N$ and vertices by $N+1$. A spider has at least three arms. It is balanced when their lengths differ by at most one.

## Asymptotic results

[Xiao Yichen](https://aixiv.online/abs/2612.10207) disproved path optimality and established matching order bounds in the balanced family. The [new argument](arbitrary.md) gives sharp leading constants for **all spiders**, with no restriction on the arm lengths. In particular
$$
\min_{T\ \mathrm{spider}}\Pr(X=Y)\sim 3^{1/3}\left(\frac{\log N}{N}\right)^{2/3}.
$$
Near equality concentrates almost all edges on about $(3N/(8\log N))^{1/3}$ long arms. At the optimum the hub accounts for one third of the leading collision probability. The [balanced local limit](asymptotic.md) proves attainment.

[An exact asymptotic criterion](profile.md) determines whether a sequence is optimal from the lengths alone. Choose $z$ so the expected number of unfinished arms at time $z$ is one and let $a_i$ be the individual probabilities of remaining unfinished. For collisions, put $R=(3N/(8\log N))^{1/3}$. Asymptotic optimality is equivalent to $z\sim N/R$ and $R\sum_i a_i^2\to1$. [A single exceptional arm](profile.md#one-exceptional-arm) can change the leading constant even when it contains a vanishing fraction of all edges.

The argument covers every integer distance threshold $1\le k=o(\sqrt N)$. [Section 9](arbitrary.md#9-one-spider-for-a-whole-range-of-distance-thresholds) treats simultaneous comparison to the path. [Section 10](arbitrary.md#10-prescribing-the-total-number-of-arms) treats prescribed numbers of arms. These arguments are analytic.

### Several branching vertices

[Theorem 3](core.md) allows the hub to be replaced by a tree of any fixed bounded size. The same sharp minimum holds. The cost of splitting the hub is an explicit nonnegative term determined by the distances among four independent attachment points. Splitting the mass equally between two adjacent hubs raises the asymptotic collision probability of an optimal spider by a factor of $25/24$.

## Finite results

The [integer scan](balanced.md) proves that the only balanced spider with $N\le277808$ and collision probability at most that of the path has 16 arms of length 17,363. This finite result has a different scope from the asymptotic one. We do not establish the first counterexample among arbitrary spiders or general trees.

* [High-precision bounds](note.md) certify the counterexample and all 16 ways to shorten arms by one up to symmetry.
* [Independent quadrature](window.md) checks 32 consecutive balanced sizes for 16 arms.
* [A hub bound](hubs.md) excludes $r\ge30$ for all the sizes in the finite theorem.

## Checks

Run the commands in [the finite proof](balanced.md#reproduction) for its certificates. Rebuild the paper with `SOURCE_DATE_EPOCH=1798297200 latexmk -pdf spiders.tex`. The [optional regression test](check_spider.py) independently computes the unfinished-arm distribution by leaf deletion and by integrated clock probabilities for 834 spiders with at most 16 edges. It also tests the depth estimates on explicit mixtures of conditional distributions. Run `python3 -ESB check_spider.py` and compare the [counts](check_spider.txt).

The [core check](check_core.py) compares exact probabilities from exponential clocks and direct deletion at 4,393 vertices of all 435 unlabelled trees of orders 2–11. It also tests 2,394 contractions and 65,736 combinations of a quartet and a threshold. Run `python3 -ESB check_core.py` and compare the [counts](check_core.txt). Both regression tests run under `python3 verify_all.py --extended` in the repository root.
