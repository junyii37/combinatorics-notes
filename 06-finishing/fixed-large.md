# A quantitative bound at large fixed mean degree

**Research draft for independent review.** Let $P_H(x,y)$ be the probability that simple random walk on a connected simple graph $H$ starting at $x$ discovers $y$ last, with $x$ counted as visited at time zero. Say that $H$ is determined when no other connected simple graph on the same labels has the same matrix.

**Theorem.** There are absolute constants $D_0,C,c>0$ such that for every fixed real $d\ge D_0$, if $H$ has the law of $G(n,d/n)$ conditioned on connectivity, then
$$
 \liminf_{n\to\infty}
 \Pr\big(H\text{ is determined and the two-stage rule recovers }H\big)
 \ge 1-C e^{-cd}.
 \tag{1}
$$
The rule is Section 8 of [the diverging-degree argument](all-diverging.md), abbreviated **A**, and requires no input of $d$. Competitors have no degree restrictions. This lower bound leaves a positive possible exceptional probability at any fixed $d$. In particular it gives no assertion of convergence to one at fixed $d$.

We record the changes in A and in [the decorated path argument](decorated.md), abbreviated **D**. No limit law for cover time or final labels is used. Constants in expressions $O(e^{-cd})$ below are absolute and $c$ may decrease a finite number of times. We choose $D_0$ sufficiently large to meet the finitely many constant inequalities below. Terms $o_n(1)$ may depend on the fixed $d$.

## 1. Graph properties with a fixed error budget

Use $\Lambda=\log n$, $K=\lceil2\Lambda/d\rceil$, $\alpha=10^{-10}$ and $\beta=10^{-5}$. We claim that the geometry and spectral gap statements used in A, Sections 1 and 5, hold jointly except with probability
$$
 O(e^{-cd})+o_n(1),
 \tag{2}
$$
where $|W|=o(n)$ in A, Section 5 is replaced by $|W|\le n/4$. The same initial geometry works for the connected graph on $n-s$ labels at the same $p=d/n$, uniformly for $0\le s\le2K$.

Indeed the conditional counting bound D(9) continues to hold. In its proof from [the forest argument](forest-recovery.md), Section 2, the ordinary chance that a fixed vertex is in a component of size at most half the graph is bounded by twice its isolated probability. For fixed large $d$ the size-two term is $O(d e^{-2d})+o_n(1)$ and the sum for larger sizes is bounded by
$$
 \frac{1+o_n(1)}{d}\sum_{j\ge3}(2ed e^{-d/2})^j .
$$
Here the extra factor two in the base allows for the slightly smaller vertex set. This sum is less than $e^{-d}/2$ eventually by taking $D_0$ large. The positive association argument is unchanged.

The star bound on the maximum degree $\Delta\le10\Lambda$ has cost at most
$$
 n(ed/(10\Lambda))^{10\Lambda}\exp(O(e^{-d}\Lambda))=o_n(1).
$$
The three-common-neighbor exclusion also costs $o_n(1)$. For the small-set edge estimate in D, Section 3, take $D_0$ so large that $\log(n/j)\ge(3/4)\log d-o_n(1)$ implies
$$
 \log(ej\sqrt d/(2n))\le-\tfrac14\log(n/j).
$$
At size $j$ the union bound costs at most $\exp[-c\sqrt d\,j\log(n/j)]$ and the first feasible $j$ is at least $\sqrt d$. Splitting the sum at $j=\sqrt n$ gives $o_n(1)$. For the large-set estimates with $m_0=\lceil n/d^{3/4}\rceil$ the binomial entropies are $O(j\log d)$ per size $j\ge m_0$. The boundary and volume exponents are at most $-c d j$ before these costs, and even the volume correction $\exp(O(ne^{-d}))$ is absorbed at $j=m_0$. Two disjoint sets of size $m_0$ with no joining edge cost at most $(en/m_0)^{2m_0}e^{-p m_0^2}=o_n(1)$, since $d^{1/4}$ dominates $\log d$ for large $D_0$. This proves the expansion estimates. They imply $V\asymp nd$ for the sum of degrees by considering the two parts of a balanced partition and counting incident edges, or by the same upper volume bound for the whole graph.

For D(10) the external-degree test costs at most $e^{-(1-\beta)d}$ for each mark, since $\alpha(1-\log\alpha)<\beta/4$ and all local witness sizes are at most $\Lambda^4$. The tree and mark choice factor including the conditioning correction is at most $(8e^{O(e^{-d})})^l\le 10^l$ on $l$ labels. Take $D_0$ so large that $100\log(10d)<d/10$. The exclusion of connected witnesses with $j>K$ marks and at most $100j$ vertices as in A, Section 5 then costs at most
$$
 \sum_{j>K}100j\,n e^{-0.8jd}=o_n(1)
$$
since $Kd\ge2\Lambda$. As in A the bound is applied only within the local size cap. For cyclic witnesses from $j=1$ replace $n$ by $d(100j)^2$ and the sum is $O(e^{-cd})$. These estimates include the first crossing of low component size $K$, the exclusions through low vertices, and the connected and cyclic witnesses in the enlargement. The low count bound $|U|\le n e^{-(1-2\beta)d}$ fails with probability $O(e^{-cd})+o_n(1)$ by the same Markov estimate in D, taking $\log(10d)<\beta d/4$. The expected upper bound on the two-layer neighborhood in A, Section 5 is $n O(e^{-cd})$ on the original size event. Markov gives $|U_1|\le n/8$ except for (2). The deterministic star contraction and addition proof of A applies unchanged and gives $|W|\le |U_1|+|U|\le n/4$.

For the gaps the only large-set correction is $\alpha d|U|$, smaller than $dm_0/20$ for fixed large $d$. The same conductance proof therefore gives an absolute positive high gap and full gap at least $c'\Lambda^{-4}$. Increase $D_0$ to make $\alpha\sqrt d/8\ge d^{1/3}$. This gives the required diameter for every induced graph of minimum degree at least $\alpha d/4$. All remaining integer and minimum degree requirements of the geometric proof hold for large $D_0$. This proves (2).

## 2. Many long pure paths

Let $c_N$ be the ordinary connectivity probability on $N\in[n-2K,n]$ labels. The breadth-first formula D(6), using [van der Hofstad and Spencer](https://arxiv.org/pdf/math/0502579#page=3), now gives
$$
 c_N=(1+O(e^{-cd})+o_n(1))(1-(1-d/n)^N)^{N-1}.
$$
Indeed the three queue failure bounds of D, Section 2 are a sum of $e^{-c'dt}$ over stages $t\ge1$, a term exponentially small in $n$, and a sum of $(2ed e^{-d/3})^j$ over $j\ge1$. Thus with $q=e^{-d}$,
$$
 c_{n-s}/c_n=(1+O(e^{-cd})+o_n(1))R^s,\qquad
 R=\frac{\exp(-dq/(1-q))}{1-q}.
 \tag{3}
$$
The Taylor remainders used in D(7) are $o_n(1)$ uniformly over these $s$.

Take $j=\lfloor K/4\rfloor$ and count the paths in A, Section 1 with the outside root test. Put $\mu=n(d e^{-d} R)^j$. By (3) the mean before the root test is $(1+O(e^{-cd})+o_n(1))\mu$. In the remaining connected graph the closed low neighborhood occupies at most the fraction $(1+\alpha d)e^{-(1-2\beta)d}$ except for (2), so the root test costs at most the same order of relative error by exchangeability. The disjoint-path second factorial moment is at most $(1+O(e^{-cd})+o_n(1))\mu^2$. Here
$$
 \frac{\log\mu}{\Lambda}
 =1+\frac{\log d-d+\log R}{2d}+o_n(1)>0.47
$$
for sufficiently large $d$ and $n$. Chebyshev's inequality shows there are at least $n^{0.45}$ selected leaves with distinct parents except for probability (2). This gives the last required graph input.

## 3. Deterministic consequences of the graph inputs

The only remaining losses depending on $d\to\infty$ in A are in the high minimum estimate. The proof of A(5) gives, for a universal $C_1$ at all $d\ge D_0$,
$$
 \min_{z\notin A\ \mathrm{high}} g_A(z)
 \ge \tfrac12\exp[-C_1(1+\log\Lambda/\log d)/d]
 \ge\Lambda^{-1/100}\qquad(|A|\le2)
 \tag{4}
$$
after taking $D_0$ sufficiently large. Indeed the small-set growth factor there is at least $d^{1/3}$, the initial sublevel cardinality is at most $O(\Lambda^5)$, and the step increases the threshold by the factor $1+16/(\alpha d)$. All constants are independent of $d$.

In A(8) this gives the first two lower bounds $d\Lambda^{-1/25}$ and $K^{-1}\Lambda^{-1/25}$ respectively for large $n$, absorbing the constants. The third bound $\Lambda^{-5}$ persists. In A, Section 3 the disjoint high-root path estimate is still at least $h/(2K)$ since $K\to\infty$, and all the remaining estimates in that section use only $1\le K\le\Lambda$, the rooted paths and the spectral estimates. The bridge resampling argument now gives in place of A(3)
$$
 \begin{aligned}
 R_y(x)&\le e^{-\Lambda^{1.9}}&&(x\text{ high},\ y\in B),\\
 \max_xR_y(x)&\le e^{-\Lambda^{0.9}}
 &&(y\text{ high with no low neighbor}).
 \end{aligned}
$$
The first bound absorbs the full $O(\Lambda\log\Lambda)$ logarithmic propagation loss and multiplication by $n$. The second absorbs all fixed polynomial losses in $\Lambda$. Hence the deterministic arguments of A, Sections 6–8 give determination and the two-stage rule on the same event. The numerous distinct cut parents put the input in the linear programming branch. Combining the finitely many failure bounds proves (1). $\square$
