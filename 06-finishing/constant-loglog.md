# A fixed multiple of the iterated logarithm

**Research draft for independent review.** Write $P_H(x,y)$ for the probability that simple random walk from $x$ on a connected simple labelled graph $H$ discovers $y$ last. Count $x$ as visited at time zero. A graph is *determined* if no other connected simple graph on the same labels has the same $P_H$.

**Theorem.** There is a finite absolute constant $M$ with the following properties. Suppose $H$ has the law of $G(n,p)$ conditioned on connectivity and
$$
 d=np\ge M\log\log n .
 \tag{1}
$$
Then the probability of determination is $1-p^{\binom n2}+o(1)$. The rule in [the terminal reconstruction note](terminal-recovery.md), Section 7, recovers $H$ with probability tending to one from the exact matrix $P_H$ alone, with at most four inverses of order at most $n+1$ and $O(n^3)$ further arithmetic operations and comparisons. If also $d=o(\log n)$ then Theorem 2 of [the pruning argument](pruned-recovery.md) holds, including the Gumbel law and the relative estimates at individual final labels.

In the determination assertion competitors are unrestricted apart from the stated graph type. In the recovery assertion the rule can succeed on the complete graph even though that graph is not determined. All probabilities concerning graphs in this note use conditioning on connectivity unless indicated otherwise.

We use the proofs in the pruning and terminal notes, abbreviated **P** and **T**, and [the forest argument](forest-recovery.md), abbreviated **F**. For example P(12) refers to equation (12) there. We give the changes needed in those proofs. This is a large-constant result. We make no assertion for all positive multiples of $\log\log n$.

## 1. Parameters and quantitative conventions

By the subsequence arguments in the corollaries of P and T, it suffices to treat
$$
 \Lambda=\log n,\qquad M\log\Lambda\le d=o(\Lambda).
 \tag{2}
$$
Keep the definitions of $a,K,k_0,k_*,T,t_-,t_+,t_{\max}$ in P. Use $\alpha=10^{-10}$, $\beta=10^{-5}$ and $\nu=10^{-7}$. All assertions of P(3) persist except the final one, which becomes
$$
 K\log\Lambda\le 3\Lambda/M.
 \tag{3}
$$
The following conventions specify the order of choice of constants. In estimates following P one may demand any **fixed finite** inverse power $\Lambda^{-A}$ of precision in place of $\Lambda^{-\omega(1)}$, by taking $M$ sufficiently large depending on $A$. Only finitely many such demands are needed. More precisely, an estimate $O(\Lambda^b e^{-cd})$ for fixed $b$ and $c>0$ gives the desired precision when $M>(A+b+1)/c$. We always arrange $b,c$ independent of $M$ once it exceeds a fixed lower bound. A finite sum, a fixed polynomial loss, and a fixed positive power of such errors are harmless by increasing the input precision. When summing over possible labels or discovery histories below, we specify why no uncontrolled loss proportional to $n$ occurs. In particular this convention does not allow discarding a factor $e^{O(K\Lambda\log\Lambda)}$ on the scale $e^{o(\Lambda^2)}$.

## 2. Graph estimates and counts

The conditioning bound P(4) is unchanged. For every set of labels of size at most $\Lambda^6$ its correction is $1+O(\Lambda^6 e^{-d})$, sufficient for all local witnesses below. Larger sets in P, Section 2 already keep the correction in full, or use decreasing events alone. We can strengthen the degree bound on our typical graphs to
$$
 \Delta_H=\max_i d_i=o(\Lambda).
 \tag{4}
$$
For example set $w=\log(\Lambda/d)\to\infty$. Counting stars of size $q_0=\lceil\Lambda/\sqrt w\rceil$ by P(4) bounds the conditional failure probability by
$$
 (1+o(1))\,n(ed/q_0)^{q_0}=\exp[-\Omega(\Lambda\sqrt w)] .
$$
Throughout we may still bound $\Delta_H$ by $10\Lambda$.

The proofs of P, Sections 2 and 9 hold simultaneously for the indicated deletion thresholds up to $4\alpha d$. Indeed the external degree test is valid at that largest allowance. The plane-tree factor in P(5) absorbs the conditioning correction at the sizes used, all at most $\Lambda^6$. In the group and cycle estimates
$$
 (1+20h)\log(10d)\le(21\nu+o(1))d,\qquad
 100\log(10d)=o(d),\qquad h=\lfloor\nu d/\log d\rfloor .
$$
Thus the connected witnesses with more than $K$ marks still cost $e^{-\Omega(\Lambda)}$ in total by $Kd\ge2\Lambda$. For cyclic witnesses, sums over $1\le j\le K$ of the form $\Lambda^{O(1)} e^{-(1-\beta)jd}(10d)^{j+10h}$ cost at most $\Lambda^{O(1)}e^{-0.9d}$. The same bound holds with $(10d)^{100j}$ at $1\le j\le\Lambda^4$. The argument for $|U|$ loses a factor $e^{-\beta d+o(d)}$ in its failure probability. These estimates and the unchanged expansion and volume estimates give all required graph properties, with failure probabilities of arbitrary prescribed finite inverse power precision. In particular no cycle through a low vertex uses at most four high vertices, also directly by the low-centered tree balls of P.

The comparison of connectivity probabilities in P(7) only loses fixed polynomial factors in $\Lambda$ on the exceptional events just considered and on $e^{-d}$, since at most $2K$ labels are removed. This gives its stated $O(e^{-cd})$ error for some absolute $c>0$. The same applies to the first and second factorial moments of $M_j$, the number of paths of length $j$ from a leaf with interior degrees two. In P(8) the tree factor can be taken to be $r^r$ by choosing one parent for each extra label, with the end of the continued path distinguished. Since $r\le K\le\Lambda$, the extra logarithmic cost per vertex is at most $2\log\Lambda$. The sum over the continuation lengths costs at most $e^{(20\nu+o(1))d}$. This still gives the displayed bound $\mu_j e^{-0.9d}$, where $\mu_j=e^{\Lambda-ja}$. In P(10) we use $\log(jd)\le 2\log\Lambda\le2d/M$. For $M$ large, the $r\ge1$ summands there total at most $\mu_l e^{-0.9d}$, and the $r=0$ class II bound remains $(1+o(1))\mu_l e^{\beta d}$. The union bounds in P(6) and P(9) now work since there are at most $\Lambda$ lengths, and $\Lambda e^{-\beta d}=o(1)$. In the upper bound of P(6) the usual failure bound $O(K/\Lambda^2)$ suffices. None of the subsequent arguments requires arbitrary inverse power precision for the probability of that upper bound.

## 3. A shorter early hitting estimate

We need a refinement of P, Section 4, since $\log\Lambda/d$ need not tend to zero. Write $W_*$ for the transition matrix recording successive distinct high vertices. Its conductances consist of direct edges and the indirect contributions of low components as in P. Let $m_0=\alpha d$. For distinct high vertices $x,y$ we have
$$
 (W_*^2)_{xy}\le 5/m_0^2 .
 \tag{5}
$$
Here is a proof accounting for the possible large number of boundary contacts of a single low component.

Contract each low component to a node, retaining all high-high edges. Each incidence is simple by acyclicity. Any cycle in this graph meeting a contracted node and using at most four high vertices would lift to a forbidden cycle, by joining the two contacts inside each low tree. Each positive indirect transition joins two high vertices incident with a common contracted node. It is at most $1/m_0$ and the sum from $x$ through one fixed node is at most $1/m_0$. The full transition probability is at most $2/m_0$.

In a two-step route from $x$ through $z$ to $y$, choose a direct or indirect contribution on each step. For those with indirect first step, its contracted node is unique across all the routes under consideration. Indeed each gives a simple path in the contracted graph from $x$ to $y$ with at most one internal high vertex. If both steps use the same node, shorten the path through that node. Paths with different first nodes would form a cycle through a contracted node using at most $x,y$ and the two intermediate high vertices. Thus all indirect-first contributions together cost at most $2/m_0^2$.

For a direct first and indirect second step, reversing the routes shows that the node used in the second step is unique. At most one neighbor $z$ of $x$ can be incident with that node, since two would give a forbidden cycle. These routes cost at most $1/m_0^2$. Direct-direct contributions cost at most $2/m_0^2$ by the common neighbor bound. This proves (5).

For $l\ge3$, condition at step $l-2$. The chance to be at $y$ then is at most $2/m_0$, and $(W_*^2)_{yy}\le2/m_0$. Thus every entry of $W_*^l$ is at most $9/m_0^2$. For $M_*=(I+W_*)/2$, the first $B_0\log\Lambda$ terms in the lazy expected hit count from $x\ne y$ are therefore bounded by
$$
 \tfrac12\sum_{l<B_0\log\Lambda}(M_*^lW_*)_{xy}
 =O(1/d+\log\Lambda/d^2)=o(1),
$$
since the coefficient of $W_*$ in $M_*^lW_*$ is $2^{-l}$. The constant high-chain gap and the rest of the sum in P are unchanged. This proves the required $o(1)$ bound and hence P(13), after the low-mark estimate below.

## 4. Walk estimates to a prescribed precision

The full spectral gap and the distinct high chain gap in P, Section 4 follow as before. In the large-set part use $10\Lambda |U|/(dm)=o(1)$ by $|U|\le n e^{-(1-2\beta)d}$ and (2), with $m=\lceil n/d^{3/4}\rceil$. For arbitrary subsets of $D$ and up to three additional marks, the total stationary mass is bounded by $O(\Lambda e^{-(1-2\beta)d})$. Multiplication by a fixed polynomial in $\Lambda$ in P(11) therefore causes no problem. The spectral remainder still costs $O(n^{-50})$. In P(12), replace the last equality by
$$
 l_0\theta^{h-2}\le\Lambda^{11} e^{-\nu d/2},\qquad
 \theta=(\alpha d-1)^{-1},\quad l_0=\lceil8\Lambda^{10}\rceil .
 \tag{6}
$$
This follows from $(h-2)\log(1/\theta)\sim\nu d$. In particular this bound is $o(1/d)$ for $M$ large. Balls about the selected leaves are disjoint, giving the estimate for their union with the same error. Detailed balance in P(14) costs $10\Lambda(l_0+1)$ on the occupation bounds, with the Poisson errors already summed there. Equations P(13)–P(22) now follow unchanged. In particular in P(16) the additive errors in estimating the survival at the root may be taken smaller than $1/(Kd^2)$.

For clarity, the remainder of the relative-error argument in P, Section 7 works to any fixed required precision as follows.

* The bound in P(23) on the sum of omission probabilities may be taken to be $\Lambda^{3210}$. In fact $K/k\le32$ in the main range, and the losses are $\Lambda^{100K/k}$, $\Lambda^2$ for the count, at most $\Lambda$ lengths and a bounded factor. At $k<K/32$ the original $3\Lambda$ exponent still suffices. The ratio $K\log\Lambda/T=O(\log\Lambda/\Lambda)$ tends to zero.
* In F(23) the spectral denominator loses a polynomial by P(17), and the numerator for a leaf costs its one neighbor. The sum over all possible gap starts of the early hit bound uses P(14) once, with a polynomial loss for the transformed density. The remaining initial parts cost $O((|D|+1)s_0)=O(\Lambda^{10}e^{-(1-2\beta)d})$. Integration of the late rates costs at most $10K\Lambda$. Thus the cumulative rate estimate is valid to any prescribed finite inverse power, including after the loss $\Lambda^{3210}$ in comparing products. The reversed interval induction uses a single geometric sum bounded by $16\eta/(1-2\eta)$ with $\eta$ bounded by (6) times a fixed polynomial in $\Lambda$, as in P. No error is multiplied by the number of possible histories.
* The high-label omission bound costs $n e^{-\Omega(\Lambda^2)}$ times a polynomial. For at most $O(K)$ close omitted lows the saving is $e^{-c t_-/K^2}\le e^{-c'd}$, with positive absolute constants by P(22). This also holds with the pair used in T, Section 4, by the same comparison there. For the remaining low lengths $l\ge K/32$, the time shift costs at most $6400\log\Lambda$ in the exponent, allowing the denominator $l-1/2$. The correction $C'/(ld)$ costs $O(1)$ since $T/(l^2d)=O(1)$. Against these losses the two savings are $d/2$ and $(1/40-3\beta)d$ by P(9) and the extra exit in class II. These suffice after summing at most $\Lambda$ lengths. At $l<K/32$ the exponent $3\Lambda$ absorbs all $n$ labels.
* The tail above $t_{\max}$ and the early error below $t_-$ are unchanged. In particular $e^{-\Lambda^{40}}$ absorbs the reciprocal integral bound $e^{O(K\Lambda^2)}$ and the polynomial factors in $n$. Hence P(24)–P(27) hold with the precision convention of Section 1. This includes the bound on $\max_i R_y(i)$ for every suitable $y$.

## 5. Comparison for arbitrary competitors and the algorithm

Two logarithmic costs require care. In P(29) use the sharper walk length already given there,
$$
 r=O(K(\Lambda/\log d+K)).
$$
By (3),
$$
 (r+1)\log\Lambda
 =O\left(\frac{\Lambda^2}{M\log d}+\frac{\Lambda^2}{Md}+\log\Lambda\right)
 =o(\Lambda^2).
$$
For the change of time in P(28) use (4) and $r_y\le2\Delta_H$, $r_{\{x,y\}}\le4\Delta_H$, to bound the cost by
$$
 O(\Delta_H K\log\Lambda)=o(\Lambda^2).
$$
This proves P(28) and preserves the $o(\Lambda^2)$ errors in T(5). In the propagation argument of P, Section 10, we still have $K^2\log\Lambda=o(\Lambda^2)$ and $\Lambda\log\Lambda/\log d=o(\Lambda^2)$.

For P, Section 11, use P(27) to precision $\Lambda^{-A}$ with $A$ sufficiently large. P(31) then has error $O(\Lambda^{4-A/2})$. All other losses are fixed polynomials independent of $A$. Indeed the component size there is $O(K\Lambda)$, and the path argument gives $T^0_{iy}\ge c\Lambda^{-4}$ for some $y$ for each $i$ in the enlarged set. The exceptional column count is $O(\Lambda^{16})$ by the Green operator norm. This bounds the row sums of the competing difference by $O(\Lambda^{24})$ using the argument there. The tree sizes are $O(K\Lambda^2)$, so the absolute sum of each $Lf$ used there is $O(\Lambda^7)$. Thus even $A=200$ suffices at this step. The integer comparison and the rest of that proof are exact.

In T, Sections 1–2 all estimates involving $e^{o(\Lambda^2)}$ now follow with the same exponents, by the two improved logarithmic costs and P(13). For the random deletion threshold use
$$
 (1+o(1))\mu_1\le |C|\le (1+o(1))K\mu_1 ,
 \qquad \mu_1=nde^{-d}.
$$
It follows that $d-2\log\Lambda-o(1)\le\log(n/|C|)\le d+o(1)$, so the chosen threshold still belongs to $[\alpha d,4\alpha d]$. The simultaneous graph statements apply.

Finally the overlap in T(10)–T(11) is at least $\Lambda^{-b}$ for some absolute $b$ independent of the precision and $M$. Indeed the prescribed pair estimate was included above, P(17) loses a fixed polynomial, the integral tail above $t_++K\log\Lambda$ is $o(1)$, and the time shift in the extra exponent is at most $101(K/k_*)\log\Lambda+O(1)$ by P(16). Therefore the bordered inverse costs only a fixed polynomial in T(13)–T(14). Choose the precision of P(27) large enough that T(14) has error $o(\Lambda^{-110})$. The rest of the fourth inverse and rounding proof uses the unchanged threshold $\lfloor\log_2 n\rfloor^{-100}$ and size cap $\lfloor\log_2 n\rfloor^5$. This specifies only finitely many precision requirements and proves the two graph conclusions.

## 6. Root degrees for the limit law

The relative tolerance in P, Section 12 need not tend to zero under (2). We give a second moment replacement.

For $0\le u\le2K$, consider the connected law on $n-u$ vertices at the same $p$. The joint law of all edges touching one or two fixed labels differs in total variation from the unconditioned marginal by $O(e^{-cd})$ for an absolute $c>0$. Indeed truncate each of their degrees at $10\Lambda$. The two tail probabilities are $e^{-\Omega(\Lambda)}$ by counting stars, also under conditioning by P(4). For any atom of the remaining bits of these stars, prescribe its present edges and use absence of all its other edges as the decreasing test in P(4). The ratio is bounded above by $1+O(\Lambda e^{-d})$ since the present edges touch at most $20\Lambda+2$ labels. Sum over any event and also over its complement to obtain the claim.

For $j\in J_n$ of P, let $N_j$ count the paths in $M_j$ whose root has degree outside $d(1\pm2d^{-1/4})$. Let $b_j$ be the corresponding probability for $1+\operatorname{Bin}(n-j-1,p)$. Uniformly $b_j=e^{-\Omega(\sqrt d)}$. The path enumeration in P, Section 3 gives
$$
 \mathbb E N_j=(b_j+O(e^{-cd}))\mu_j,\qquad
 \mathbb E[N_j(N_j-1)]\le (b_j^2+O(e^{-cd}))\mu_j^2 .
 \tag{7}
$$
Indeed conditional on the forced path the rest has the connected law on $n-j$ labels. Two distinct paths in the second moment have disjoint nonroot sets, neither containing either root. The same-root contribution is $O(\mu_j^2/n)$ by the label count and P(7). At distinct roots use the two-star estimate on the remaining $n-2j$ labels. Under the ordinary law the two degrees there can be coupled to independent $\operatorname{Bin}(n-j-1,p)$ variables except at cost $O((j+1)p)$, by resampling their common edge and adding the missing trials. Each root receives one more edge from its own path. These estimates prove (7).

Now $\mu_j\ge e^{\Lambda/3}$ on $J_n$ eventually. The variance from (7) and Chebyshev's inequality give $N_j/\mu_j\le b_j+2/\Lambda=o(1)$ simultaneously there with high probability, since the failure bound is $O(\Lambda^3(e^{-cd}+e^{-\Lambda/3}))$. This yields the required vanishing relative degree error except for $o(\mu_j)$ roots. All other estimates of P, Section 12 remain valid. In particular the correction in P(16) contributes a bounded factor at each such length, so the exceptional roots do not affect the relative estimate for the sum. This proves the limit-law assertion and finishes the theorem. $\square$

## 7. Checks

The [check script](verify_constant.py) verifies the counting of marked root degrees coefficient by coefficient in the number of graph edges, including shared roots. It also computes the two- and three-step transition maxima by exact arithmetic on cubes with low stars attached to separated contacts. The low stars in these deterministic examples are designated for the trace calculation. The [output](constant-loglog.txt) was produced by `python3 -ESB verify_constant.py`. These are finite checks of separate proof steps.
