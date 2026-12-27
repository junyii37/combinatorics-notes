# The constant window for sets at one dominant depth

Run simple random walk from a specified vertex of a labelled graph sampled from $G(n,d/n)$ conditional on connectivity, where $1\ll d\ll\log n$. Report the unordered set of the last $r$ new labels. For comparison, choose one of at most $h$ components, draw one score per vertex independently in that component and report the $r$ largest scores, breaking ties in favor of smaller labels. The distributions and mixture weights may depend on the graph and the start.

We use the notation of [The critical number of independent score laws](critical-mixtures.md), abbreviated C, and its references [M](mixtures.md) and [L](late-clocks.md). In particular $\rho=d/(e^d-1)$, and $p_j$ in C(1) is the deterministic depth law at the reporting threshold. Here the observation is the unordered set of the last $r$ discoveries and **the scores in each component are mutually independent**. The result concerns this class only. In particular the proof uses independence between a collection of scores and the entire collection of remaining scores.

Assume $r\rho\to\lambda\in(0,\infty)$ and there is a deterministic depth $j_*=j_*(n)$ with $p_{j_*}\to1$ in C(1). Define
$$
 M_*=n\rho^{j_*+1},\qquad
 \pi_0=e^{-\lambda},\qquad \pi_1=\lambda e^{-\lambda},\qquad
 W=\frac{1-\pi_0}{\pi_1}=\frac{e^\lambda-1}{\lambda}.
$$
Here $M_*=n^{1/2+o(1)}$ and $M_*\sim\lambda\exp(\lambda_{j_*}t)$ by C(1) and L(6). It is the asymptotic number of relevant parent identities. Suppose the positive integers $h$ satisfy $h/M_*\to\alpha\in[0,\infty)$.

## 1. Result

**Theorem.** The infimum of the total variation errors for $h$ components satisfies
$$
 \delta_h^{\rm ind}=1-\pi_0-\pi_1 R(\alpha)+o(1)
 \tag{S1}
$$
in probability over the graph, uniformly in the starting vertex. The deterministic function $R$ is given below by a linear optimization with explicit coefficients. It equals zero at zero and one for $\alpha\ge1$.

For $1/2\le\alpha\le1$ there is a closed formula,
$$
 R(\alpha)=\min\left\{1,\ \alpha+
  \min_{0\le x\le1}\frac{W-\alpha+x^2/\lambda}{3+4x}\right\}.
 \tag{S2}
$$
The minimizing $x$ is
$$
 \min\left\{1,\frac{\sqrt{9+16(e^\lambda-1-\lambda\alpha)}-3}{4}\right\}.
$$
The formula also holds for $0<\alpha<1/2$ whenever its right side is at most $2\alpha$.

For instance, at $\lambda=1$ the limiting error equals $\Pr(\operatorname{Pois}(1)\ge2)$ precisely when
$$
 \alpha\ge\frac{5-\sqrt{4e-7}}{4}.
$$
Thus about $0.758$ components per relevant parent suffice. The construction uses some components with more mass than their successful outputs. It also makes use of reports containing a child without its parent.

### The optimization for all $\alpha$

A type consists of an integer $\ell\ge1$ and positive numbers $(a_i,b_i)_{i=1}^\ell$ with $a_i b_i$ nondecreasing. Put
$$
 s_i=(a_i b_i)^{-1},\quad s_{\ell+1}=0,\qquad
 L_0=1,\quad L_i=\prod_{j=1}^i(1+a_j)(1+b_j),
$$
where $s_i,L_i$ are local notation for the type. Its two costs are
$$
 Z=\sum_{i=1}^\ell(s_i-s_{i+1})L_i,\qquad
 D=Z-s_1-\sum_{i=1}^\ell\frac1{a_i}.
 \tag{S3}
$$
Each type will supply $\ell$ distinct parent identities with one full unit of useful mass apiece. It takes $Z$ units of mixture mass, of which $Z-D$ units can be used for reports with no parent.

Take any finite collection of types indexed by $v$, with real coefficients $c_v\ge0$. Then $R(\alpha)$ is the supremum of $\sum_v c_v\ell_v$ subject to
$$
 \sum_v c_v\le\alpha,\qquad
 \sum_v c_v\ell_v\le1,\qquad
 \sum_v c_v Z_v\le\frac1{\pi_1},\qquad
 \sum_v c_v D_v\le W .
 \tag{S4}
$$
The coefficients represent numbers of components divided by the number of parent identities. At most four types suffice to approximate the supremum arbitrarily well. For $0<\alpha\le1$, the optimization is a finite-dimensional convex program. It suffices to use at most one type of each size
$$
 1\le\ell\le \left\lceil 2e^2\lceil2/\alpha\rceil\right\rceil.
$$
Section 6 gives the reduction. It also provides error bounds for smaller truncations.

## 2. Reduction of the true law

We work on the high probability graph events of C. All errors concerning the walk are uniform in the start. Use the plus cutoff of C §2. Let $P$ consist of the parents of depth $j_*$ with a typical outside root, retained after the deletion test of L(16). Write $M=|P|$ and $y(p)$ for the child of $p$.

By L(6), $j_*/m\to1$. Use a window in C(9) containing this depth. The proof there shows
$$
 M\sim M_*,\qquad
 q_p^+=(1+o(1))\frac{\lambda}{M}\quad(p\in P),\qquad
 \sum_{p\in P_0\setminus P}q_p^+=o(1).
 \tag{S5}
$$
Indeed the typical-root contribution to the weight at this depth tends to $\lambda$, the atypical contribution is negligible, and each typical parent has weight $(1+o(1))\exp(-\lambda_{j_*}t)$ uniformly. Conditioning on absence of the other parents in the plus model costs $o(1)$.

Let $A\subseteq P$ be the surviving parents. Their indicators are independent in this model. With error $o(1)$ the true report contains exactly these parents and also contains all their children, by the two-cut argument of C §2. The probabilities of no parent and of each singleton are
$$
 \Pr(A=\varnothing)=\pi_0+o(1),\qquad
 \Pr(A=\{p\})=(1+o(1))\pi_1/M
 \tag{S6}
$$
uniformly for $p\in P$.

Consider the optional labels $i\in S\cup B_0$ using the retention probabilities $u_i$ for the case $A=\varnothing$. Thus $u_i=q_i^+$ except that $u_{y(p)}=(q_{y(p)}^+-q_p^+)/(1-q_p^+)$ for every original paired parent $p\in P_0$. Give retained labels independent exponential times of rates
$$
 \eta_i=-Vm\log(1-s_i/V).
$$
Here $s_i$ is the graph rate of C. Rounding these times up in units $1/(Vm)$ gives the exact geometric delays. The chance of any tie among them is $o(1)$ by the point mass estimate of C §3.

For general $A$ generate the same optional list independently of $A$ and delete the optional copies of the forced children. A deletion is needed with probability $o(1)$ by $\mathbb E|A|=O(1)$ and $\max_i u_i\le n^{-1/12}$. Whenever all forced labels are reported and the suffix is long enough, the rest of the report consists exactly of the first $r-2|A|$ optional labels in decreasing time. This gives an approximation in total variation averaged over $A$. We do not condition the optional scores on the successful inclusion of the forced labels.

### The background labels

We record estimates for the optional list,
$$
 \begin{gathered}
 \mu=\sum_i u_i\sim r,\qquad (\mu-r)/\sqrt r\to\infty,\qquad
 \max_i u_i\le n^{-1/12},\\
 \eta_i\asymp1,\qquad
 \sum_i u_i(\eta_i-1)^2=o(r),\qquad
 M\min_{p\in P}u_{y(p)}\to\infty .
 \end{gathered}
 \tag{S7}
$$
For the first line one may choose the plus cut sufficiently slowly by the diagonal procedure of M(10), so that its relative counting error is $o(\epsilon_n)$ and $\epsilon_n\sqrt r\to\infty$. The modifications of the leaf probabilities have total cost at most $\sum_{p\in P_0}q_p^+=O(1)$ by M(6). The last assertion follows from (S5) and the uniform ratio in L(13).

The path tests of C §2 give the uniform rate bounds. The leaves in single-exit trees at depths $j/m\to1$ have $\eta_i=1+o(1)$ uniformly by L(8)–(9) and the upper path test. Those outside any fixed relative window have negligible weight by L(6), (9), (14). The second leaf type has total weight $o(r)$ by L §3, and $B_0$ has weight $O(1)$. This proves the squared deviation estimate.

Let $x_*>0$ solve $\sum_i u_i e^{-\eta_i x_*}=r$ and set
$$
 v_i=\frac{u_i e^{-\eta_i x_*}}r .
$$
Then $x_*=o(1)$ and $\sqrt r\,x_*\to\infty$. Write $B_s$ for the unordered labels of $s$ independent samples from $v$. Repetitions may be resolved arbitrarily, since $r^2\max_i v_i=o(1)$. We shall also use
$$
 M r\min_{p\in P} v_{y(p)}\to\infty .
 \tag{S8}
$$

For $s=r$ or $r-2$ the first $s$ optional labels have law within $o(1)$ in total variation of $B_s$. To prove this, give omitted labels time zero and let $X$ be the $(s+1)$st largest time. Then $X=x_*+O_{\mathbb P}(1/\sqrt r)$. Indeed the count above $x_*\pm C/\sqrt r$ has variance $O(r)$ and its mean differs from $r$ in the corresponding direction by at least $c C\sqrt r$ for fixed large $C$, by (S7). Both test points are positive eventually.

Put $l_i(x)=u_i e^{-\eta_i x}$. For positive $x$, conditional on $X=x$, the probability of a given $s$-set $B$ of preceding labels is proportional to
$$
 \prod_{i\in B}\frac{l_i(x)}{1-l_i(x)}
 \sum_{j\notin B}\frac{\eta_j l_j(x)}{1-l_j(x)} .
 \tag{S9}
$$
This follows by summing the densities for the identity in position $s+1$. On $|x-x_*|\le C/\sqrt r$ the sum in (S9) is uniformly $(1+o(1))\sum_j\eta_j l_j(x)$, and the product equals $(1+o(1))\prod_{i\in B}l_i(x)$ since $r\max_i u_i=o(1)$. Thus this is within $o(1)$ of the law of $s$ independent draws with probabilities $v_i(x)=l_i(x)/\sum_j l_j(x)$, after forgetting order. The chance of a repeated draw is uniformly $o(1)$.

The second derivative of $\log\sum_i l_i(x)$ is $\operatorname{Var}_{v(x)}\eta_i=o(1)$ uniformly in this interval by (S7). Taylor's formula bounds the relative entropy of the $s$ draws from $v(x)$ against those from $v(x_*)$ by
$$
 \tfrac12 s(x-x_*)^2\sup_{|y-x_*|\le C/\sqrt r}
        \operatorname{Var}_{v(y)}\eta_i=o(1).
$$
Pinsker's inequality and then $C\to\infty$ prove the assertion.

Consequently, up to total variation error $o(1)$, the part of the true law with at most one parent is the subprobability measure
$$
 \pi_0\,\mathcal L(B_r)+
 \frac{\pi_1}{M}\sum_{p\in P}
       \mathcal L\big(\{p,y(p)\}\cup B_{r-2}\big).
 \tag{S10}
$$
The chance of a duplicate forced child is negligible even uniformly in $p$. We keep the remaining true mass, with two or more parents, separate.

## 3. What one component can report

Fix any candidate mixture with at most $h$ components. We bound its overlap with the true law, namely one minus the total variation distance. All exceptional probabilities used for this bound will be uniform over candidate laws.

For each component $z$, C(17)–(20) for sets give a deterministic set $P_z\subseteq P$ with $|P_z|\le (Q+1)Q^3$, where $Q\to\infty$ sufficiently slowly and $Q\le r^{1/100}$. On a common observable event of true probability $1-o(1)$, apart from probability $o(1)$ under component $z$, every reported parent in $P$ belongs to $P_z$. To see this apply C(20) to records, intersect its family with $P$, and require that all reported parents from $P$ have their children. The latter requirement holds with high probability for the walk. The threshold proof only needs $h\le n^{1/2+o(1)}$.

Further require that at most one child of $P_z$ is reported for **each** $z$. This also has true probability $1-o(1)$. In the plus model the inclusions of the children of $P$ are independent and their probabilities are at most $n^{-1/2+o(1)}$ by C(12). A union bound before transfer costs at most $h\,O(Q^8)n^{-1+o(1)}=o(1)$. On these events a component cannot contribute appreciably to overlap on reports with two or more parents. Call the $2|P_z|$ parent and child labels designated in component $z$. On the remaining reports relevant for overlap the designated labels selected by this component must be one of the following.

* No parent and at most one child.
* One parent $p\in P_z$ and its own child, with no other designated labels.

### One cutoff suffices

Remove the designated scores temporarily, calling all other scores background scores. Use lexicographic scores $(T_i,-i)$ as in C. Let $T$ be the $r$th highest background score. We claim that for the preceding two patterns we may test designation by comparing every designated score to $T$. The total exceptional probability is $o(1)$, after one additional restriction of true probability $1-o(1)$. This assertion addresses the fact that only the highest $r$ scores are observable.

For a fixed lexicographic value $t$, let $N(t)$ count the background scores strictly above $t$. The deterministic sets
$$
 U(t)=\{i\text{ in background}:\Pr_z((T_i,-i)>t)\ge1/2\}
$$
are nested. Choose a fixed $F_z$ of size $\lfloor r/2\rfloor$ contained in all $U(t)$ of at least that size. This is possible since the distinct sets form a finite chain. If there are no such sets use any background labels. Impose the test that fewer than 20 labels of $F_z$ appear in the report, simultaneously for all $z$. For any 20 specified labels their inclusion in the plus model costs at most $n^{-10/12}$, since they involve at least ten independent singleton or pair groups, with individual inclusion probabilities at most $n^{-1/12}$ by M(6). Thus failure in the model costs at most $h r^{20} n^{-10/12}=o(1)$. As before the cost of transfer to the report is paid once.

With at most two selected designated scores, any disagreement between selection and passing $T$ requires some designated score $t$ with $N(t)\in\{r-2,r-1\}$. Indeed every selected designated score exceeds $T$, while an unselected one above $T$ must have at least $r-2$ background scores above it. For each tested score, condition only on its own value $t$, leaving all background scores independent with their original laws.

* If $\operatorname{Var}N(t)\ge\sqrt r$, each point probability of $N(t)$ is $O(r^{-1/4})$. For a sum of independent indicators of variance $\sigma^2$ the characteristic function has modulus at most $\exp(-2\sigma^2\sin^2(u/2))$ at argument $u$. Fourier inversion gives the bound $O(1/\sigma)$.
* If the variance is smaller and $\mathbb E N(t)<3r/4$, Chebyshev gives probability $O(r^{-3/2})$ of either indicated count.
* In the remaining case $|U(t)|\ge \mathbb E N(t)-2\operatorname{Var}N(t)\ge\lfloor r/2\rfloor$ for large $n$. Indeed probabilities below $1/2$ sum to at most twice their variance sum. At least $r/4-O(1)$ labels of $F_z$ exceed $t$ in expectation. The probability that fewer than 22 do so is $O(1/r)$ by Chebyshev. If $N(t)\le r-1$ and at most two designated labels are selected, at most two of those exceeding labels can be lost from the report. Hence the test on $F_z$ excludes all remaining cases.

Summing over $O(Q^4)$ scores proves the claim. No conditioning on passing the tests was used.

### The common random threshold

For each designated label $i$ put $g_i(t)=\Pr_z((T_i,-i)>t)$. Given the background threshold $T$, the pass indicators have the product law with Bernoulli parameters $g_i(T)$ by full independence of the scores. Every $g_i$ is nonincreasing in the same lexicographic order. Hence for any $x_i$ the sets $\{t:g_i(t)\le x_i\}$ are upper sets and are nested. The joint distribution function of the vector $(g_i(T))_i$ therefore equals the minimum of its marginal distribution functions. Applying the marginal generalized inverses to the same uniform variable on $[0,1]$ gives precisely this joint law. This parametrizes the pass probabilities by nondecreasing functions of one variable, including when the ordinary value of $T$ leaves its label random.

Write $e_{z,0}$ for the probability of no parent and at most one child among the passing designated labels, and $e_{z,p}$ for the probability that exactly the pair $p,y(p)$ passes. Set $e_{z,p}=0$ for $p\notin P_z$. If the mixture weights are $w_z$ and $q_*=\pi_1/M$, its overlap with the walk is bounded above by
$$
 \min\left\{\pi_0,\sum_z w_z e_{z,0}\right\}
   +\sum_{p\in P}\min\left\{q_*,\sum_z w_z e_{z,p}\right\}
   +o(1).
 \tag{S11}
$$
Indeed restrict to the common true events, charge the exceptions under each component with its own weight, and use (S6) separately on the disjoint no-parent and singleton classes. The true probability of any excluded report and the total weighted candidate error are both $o(1)$.

## 4. From random thresholds to the linear optimization

For a single component suppress $z$ and measure mass in units of $q_*$. The parent and child pass probabilities may first be approximated by nondecreasing step functions strictly below one. This costs arbitrarily little in (S11) at each fixed $n$, by approximation in $L^1$ of the finitely many probabilities and the elementary product coupling. In particular the approximation error can be taken $o(1)$ before passing to the limit.

Let $a_i(t),b_i(t)$ be the parent and child odds of passing at threshold parameter $t$, indexed by the designated pairs. They are nonnegative and nondecreasing. Give each step of the uniform parameter the mass of the component on that step times the conditional probability that no designated label passes, in units of $q_*$. This defines a finite measure $\nu$ on ordered steps. The component's total mass $Z$, the cost $D$ left after subtracting the mass of no parent and at most one child, and the useful single-pair masses $f_i$ are exactly
$$
 \begin{aligned}
 Z&=\int\prod_i(1+a_i)(1+b_i)\,d\nu,\\
 D&=\int\left[\prod_i(1+a_i)(1+b_i)-1-\sum_i b_i\right]d\nu,\\
 f_i&=\int a_i b_i\,d\nu .
 \end{aligned}
 \tag{S12}
$$
Thus $Z=w_z/q_*$, $D=Z(1-e_{z,0})$, $f_i=Z e_{z,i}$. Conversely any such finite measure and odds define a threshold mixture by weighting each step by the full product integrand of $Z$ and normalizing. Both cost polynomials in (S12) have nonnegative coefficients. This observation will allow two reductions.

### Rounding the useful mass

For every parent distribute the capped mass $\min(1,\sum_z f_{z,i})$ among its components in portions $t_{z,i}\in[0,f_{z,i}]$. Suppress $z$ again. First scale both odds of each pair by $\sqrt{t_i/f_i}$ to make its useful mass $t_i$, setting both to zero for a zero portion. The costs can only decrease.

Now independently for each positive portion keep the pair with probability $t_i$, multiplying both of its odds by $1/\sqrt{t_i}$ when kept and setting them to zero otherwise. Each resulting useful mass is zero or one, with mean $t_i$. For a monomial using one or both odds of pair $i$, the mean multiplier is $\sqrt{t_i}$ or one respectively. Hence the expected costs $Z,D$ do not increase. Discard empty outcomes. This expresses the desired useful mass as an average of integer counts of unit contributions, with total coefficient at most one per original component. This averaging is for a necessary bound on costs. We will realize the resulting types separately in the construction.

### A single activation level for each pair

Fix an outcome with $\ell$ unit contributions. Write a given nondecreasing $a_i$ as the sum of its nonnegative jumps times upper step indicators $\mathbf1_E$. For a jump of size $c_E$ choose its upper set $E$ with probability $c_E\int_E b_i\,d\nu$. These probabilities sum to one by the unit contribution constraint. Replace $a_i$ by $\mathbf1_E/\int_E b_i\,d\nu$ for the chosen set. Terms with zero probability are ignored. The unit constraint is preserved exactly. The pointwise mean of the replaced function is bounded by its previous value. Both costs are affine and nondecreasing in this coordinate, so neither increases in expectation.

Repeat for each parent and child coordinate, always using the current partner in the normalization. All useful masses remain one. For each pair intersect its two upper sets and use that common set for both odds. This preserves their product and can only decrease costs. Remove any measure below the first activation. On ordering by activation, the positive odds are constants $a_i,b_i$ on nested upper sets of measures $s_i=1/(a_i b_i)$, with $s_i$ nonincreasing. The step with the first $i$ pairs active therefore has measure $s_i-s_{i+1}$. This gives exactly (S3), including the subtraction $\int(1+\sum b_i)\,d\nu=s_1+\sum_i1/a_i$.

### The mass budgets

Sum the resulting coefficients and costs over components and divide by $M$. Write $u=\sum_v c_v\ell_v$ and $d_*=\sum_v c_v D_v$. We have
$$
 \sum_v c_v\le h/M,\qquad u\le1,\qquad
 \sum_v c_v Z_v\le1/\pi_1.
$$
The bound (S11) is at most
$$
 \min\{\pi_0,1-\pi_1 d_*\}+\pi_1 u+o(1).
$$
If $d_*>W$, multiply all coefficients by $W/d_*$. The expression without the error cannot decrease under this change, since $u\le d_*$ by (S12). Explicitly the gain is $\pi_1(d_*-W)(1-u/d_*)$. Thus the upper bound for overlap is at most $\pi_0+\pi_1 R(h/M)+o(1)$. This step allows the candidate to devote more mass to a component than it ultimately matches.

The function $R$ is nondecreasing, concave by mixing feasible coefficients, and bounded by one. It is therefore continuous on $(0,\infty)$. The estimate $D\ge\ell^2$ proved in Section 6 gives $R(\alpha)\le\sqrt{W\alpha}$ by Cauchy–Schwarz, so continuity also holds at zero. Since $M\sim M_*$ this proves the necessary bound in (S1).

## 5. Realization by independent scores

Fix a feasible finite collection in (S4). When $\alpha>0$ we can multiply all coefficients by a constant arbitrarily close to one from below so that $\sum c_v<\alpha$. Use $\lfloor M c_v\rfloor$ copies of each type and assign them disjoint groups of $\ell_v$ parent identities from $P$. There are enough labels by (S4). Give each copy mixture weight $q_* Z_v$. The weights sum to at most one. Put the remaining mass on one component with no designated pair. This fits within $h$ for large $n$. At $\alpha=0$ just use the latter component.

### A threshold independent of the visible background in the limit

Within one copy, remove its designated children from the categorical probabilities $v$ of Section 2, renormalizing to $\tilde v$. The change in the law of $r$ samples is $o(1)$ uniformly over assignments, since each copy has bounded size and $r\max v_i=o(1)$. For each background label independently give it a uniform score on $(0,1)$ with probability $2r\tilde v_i$ and zero otherwise. Use zero for all other nondesignated labels. These are valid probabilities since $2r\max\tilde v_i=o(1)$.

Let $K'$ be the number of positive background labels. With probability $1-o(1)$ it is between $3r/2$ and $3r$ by Chebyshev. Conditional on $K'=k'$ in this range, the unordered positive set has probabilities proportional to
$$
 \prod_{i\in B}\frac{2r\tilde v_i}{1-2r\tilde v_i}.
$$
The product of denominators is $1+o(1)$ uniformly since $r^2\max\tilde v_i=o(1)$. Ordering the positive labels by their scores gives a uniform permutation independent of the sorted score values, conditional on $K'$ and the positive set. Thus conditional on $K'$ and the sorted values, the ordered positive labels are within $o(1)$ in total variation of $k'$ independent samples from $\tilde v$. Indeed the latter have a repeat with probability $o(1)$ and, conditional on distinctness, have the indicated product weights up to a uniform relative $o(1)$.

In particular the first $r$ background identities may be replaced, at total cost $o(1)$, by independent samples from $v$ independent of the sorted values and $K'$. This conclusion concerns their joint law with the values. It is why choosing a state by a background order statistic does not bias the observed background appreciably.

### Implementing the shared threshold without extra components

For the chosen type let state $i$, $1\le i\le\ell$, have target probability
$$
 \omega_i=(s_i-s_{i+1})L_i/Z .
$$
On $K'\ge r$ let $T$ be the $r$th largest positive background score. Its conditional law given $K'\ge r$ is continuous. Divide its range, in decreasing order, into intervals of conditional probabilities $\omega_i$, permitting empty intervals. Choose deterministic numbers $1=t_1\ge t_2\ge\cdots\ge t_\ell$ so that $T<t_j$ on precisely the states $i\ge j$, up to null endpoints.

Independently for each designated pair $j$ give its parent score $t_j$ with probability $a_j/(1+a_j)$, otherwise zero. Give its child score $t_j$ with probability $b_j/(1+b_j)$, otherwise zero, independently of the parent. All scores, including the background, are drawn independently. The state is read from the background scores only in the analysis. The component draws no extra common variable.

For each fixed boundary $t_j$ the count of background scores above it has mean $2r(1-t_j)$ and variance asymptotic to that mean when it is positive. The chance the count is $r-1$ is $O(r^{-1/2})$ uniformly over boundaries, by the variance and point probability bounds of Section 3. There are a bounded number of boundaries per copy. Outside these exceptions, if at most two designated labels exceed $T$, all such labels enter the report, the others stay out, and the background fills the remaining positions in order. This also handles equal positive scores of the parent and child.

Conditional on state $i$, only pairs $1,\ldots,i$ can pass the threshold. Their individual odds are the prescribed $a_j,b_j$. Multiplying by $\omega_i$ and summing gives the following masses from this copy, up to a total error $o(1)$ after weighting and summing over all copies.

* For each $j$, a report with the pair $j$ alone among the designated labels has mass $q_*$ since $s_j a_j b_j=1$. Its remaining labels have law $B_{r-2}$ up to negligible error.
* A report with no designated label has mass $q_*s_1$ and background law $B_r$.
* A report with only designated child $j$ has mass $q_*/a_j$ and background law $B_{r-1}$, since $s_j b_j=1/a_j$.

The conditional background replacement above was in joint total variation, so no division by a possibly small state probability is needed. The separate component with no designated pair uses the same background rule and reports $B_r$ up to $o(1)$.

### Why child-only reports count

Sum the child-only subprobabilities over the copies. Write $\chi_i$ for the mass assigned to forcing just child $i$, zero for the other labels. The groups of parents are disjoint and the types are fixed, so $\max_i\chi_i=O(1/M)$ and $\sum_i\chi_i\le1$. Against $r$ independent samples $X_1,\ldots,X_r$ from $v$, the subprobability that inserts a child of weight $\chi_i$ in a uniformly chosen position among $r-1$ ordinary samples has density
$$
 \frac1r\sum_{j=1}^r\frac{\chi_{X_j}}{v_{X_j}} .
$$
Its mean is $\sum_i\chi_i$ and its variance is at most
$$
 \frac1r\sum_{i:\chi_i>0}\frac{\chi_i^2}{v_i}
 \le\frac{O(1)}{Mr\min_{p\in P}v_{y(p)}}=o(1)
$$
by (S8). After forgetting order the subprobability therefore differs by $o(1)$ in total variation from $(\sum_i\chi_i)\mathcal L(B_r)$. This argument permits nonuniform assignments of the copies.

The constructed no-parent contribution has mass at least $1-\pi_1\sum_v c_vD_v\ge\pi_0$ up to negligible error. The singleton contributions cover distinct terms of (S10) with total mass $\pi_1\sum_v c_v\ell_v+o(1)$. The remaining outcomes can be ignored for this lower bound on overlap. Taking the supremum proves (S1).

## 6. Evaluating the optimization

Telescoping (S3) gives
$$
 \begin{aligned}
 Z&=s_1+\sum_{i=1}^\ell L_{i-1}(1+1/a_i+1/b_i),\\
 D&=\sum_{i=1}^\ell
 \left[L_{i-1}(1+1/b_i)+(L_{i-1}-1)/a_i\right].
 \end{aligned}
 \tag{S13}
$$
In particular $D\ge\ell^2$. Indeed in the first term of each summand for $D$ replace $L_{i-1}$ by $\prod_{j<i}(1+b_j)$ and drop the second term. The resulting lower bound follows by induction using
$$
 1+1/b+(1+b)(\ell-1)^2\ge\ell^2 .
$$
Thus by (S4) omitting all $\ell>J$ costs at most $W/(J+1)$ in coverage. Since $Z\ge D\ge\ell^2$, omitting $Z>H$ costs at most $\sum_{Z_v>H}c_v Z_v/\sqrt H\le1/(\pi_1\sqrt H)$. For $Z\le H$ all reciprocal odds lie in $[0,H]$, with the nonterminal ones at least $1/H$ by $L_{\ell-1}\le Z$. This permits finite approximation by compactness in the reciprocal coordinates. A zero terminal reciprocal may be approached by positive ones. Arbitrarily small budget excesses can be absorbed by scaling all coefficients down by a common factor tending to one.

### An exact finite reduction

A single-pair type approaches $Z=D=1$ by taking both odds large. We may use these limiting values for a singleton throughout the optimization by the same scaling argument. In particular $R(\alpha)=1$ for $\alpha\ge1$.

For $0<\alpha\le1$ put $m_0=\lceil2/\alpha\rceil$ and $J_0=\lceil 2e^2m_0\rceil$. Coverage $u\le\alpha$ can be obtained using singletons. For $u>\alpha$ we may arrange that $\sum c_v=\alpha$. Indeed the all-singleton allocation for the same coverage has count $u$ and costs no more than the original allocation. Mix these allocations until the count is $\alpha$.

Consider the part with $\ell>J_0$, of count $p$ and coverage $q$. If $p>0$, the complementary part is nonempty and its mean size $s$ is at most the overall average $u/\alpha\le m_0/2$. Pool the large part with just enough of the complementary part, in its existing proportions, to make the pooled average size $m_0$. This is possible because the large average exceeds $m_0$ while the overall average is smaller. The pooled count is
$$
 p+\frac{q-m_0p}{m_0-s}\le 2q/m_0 .
$$
Replace this pool by the same count of types of size $m_0$ with all odds $1/m_0$. Their individual costs are at most $Z=m_0^2(1+1/m_0)^{2m_0}\le e^2m_0^2$. Both replacement costs are therefore at most $2e^2m_0 q$, whereas the large part alone cost at least $J_0 q$ in each budget. This preserves count and coverage and eliminates every size exceeding $J_0$.

For a fixed size, use log odds as variables. Both costs in (S13) are convex in these variables. Indeed $L_{i-1}-1$ is a sum of monomials with positive coefficients and the costs are sums of exponentials of affine forms. The ordering constraints become linear. Jensen's inequality now combines all types of the same size by averaging log odds with weights proportional to their coefficients, without increasing either cost. For each size take its coefficient $c$ and its vector of log odds multiplied by $c$ as variables. The weighted costs are then the convex perspectives $cZ(y/c),cD(y/c)$, on the domain $c>0$ together with $(c,y)=(0,0)$, where the contribution is zero. This formulation uses the supremum, as an optimal allocation may be approached only in a limit. This proves the finite convex formulation of (S4).

Finally, for any positive coverage $u=\sum c_v\ell_v$, the three other quantities in (S4) divided by $u$ form a convex combination of $(1/\ell_v,Z_v/\ell_v,D_v/\ell_v)$. Carathéodory's theorem in dimension three gives the four-type assertion.

### A supporting inequality for all sizes

For $0\le x\le1$ every type satisfies
$$
 (1-x^2)D+x^2 Z\ \ge\ 1+(3+4x)(\ell-1).
 \tag{S14}
$$
For $\ell=1$ this follows from $Z\ge D\ge1$. When $\ell=2$ put $a=a_1$, $b=b_1$ and drop nonnegative reciprocal terms of the second pair. The left side is at least
$$
 (1+1/b)(1+x^2/a)+(1+a)(1+b)
 \ \ge\ \big(\sqrt{1+x^2/a}+\sqrt{1+a}\big)^2
 \ \ge\ 4+4x.
$$
At $x>0$ equality is approached with $a=x$, $b=1$ and the last pair's odds tending to infinity. The resulting limiting costs are
$$
 D_2=4+2x,\qquad Z_2=4+2x+2/x .
 \tag{S15}
$$

For $\ell\ge3$ put $t=\ell-1$. The first term and the first summand in $Z$ in (S13) give $(1+1/a_1)(1+1/b_1)$. The remaining sum is at least $L_1 t^2$ by the same induction as for $D$. With $y=\sqrt{a_1 b_1}$ this gives
$$
 Z\ge(1+1/y)^2+t^2(1+y)^2
   \ge(1+t^{2/3})^3\ge \ell^2+4t .
$$
The minimum over $y>0$ occurs at $y=t^{-2/3}$, and the last inequality uses $t^{2/3}+t^{4/3}\ge2t$. Combining this bound with $D\ge\ell^2$ gives (S14), since
$$
 \ell^2+4x^2 t-1-(3+4x)t=t\big(t-2+(2x-1)^2\big)\ge0.
$$

### Sharpness with two sizes

Sum (S14) using (S4). Since $1/\pi_1=W+1/\lambda$ the coverage $u$ satisfies
$$
 \alpha+(3+4x)(u-\alpha)\le W+x^2/\lambda .
$$
This proves the upper bound in (S2) for all $0\le\alpha\le1$. The minimum of the quotient there occurs at the stated $x$, by differentiation. It is positive. Write $y$ for the minimum value of the quotient, and $t=\min(1-\alpha,y)$. If $t\le\alpha$, use coefficient $t$ on the two-pair type (S15) and $\alpha-t$ on the one-pair type. Their coverage is $\alpha+t$.

Indeed if $x<1$, the derivative equation gives $y=x/(2\lambda)$ and
$$
 \alpha+(3+2x)y=W,\qquad
 \alpha+(3+2x+2/x)y=1/\pi_1 .
$$
If $x=1$, then $y=(1/\pi_1-\alpha)/7$ and $\lambda(W-\alpha)\ge5/2$. Thus $\alpha+5y\le W$ and $\alpha+7y=1/\pi_1$. These are exactly the last two budgets. Limiting odds can be replaced by finite odds by first decreasing all coefficients arbitrarily slightly. The condition $t\le\alpha$ holds in the range claimed in (S2).

For $\lambda=1$ and $\alpha\in[1/2,1]$ the minimizer is interior. Setting $\alpha+x/2=1$ in the derivative equation gives $4(1-\alpha)^2+2(1-\alpha)=e-2$. This yields the stated threshold. Monotonicity and the strict inequality $R(1/2)<1$ exclude smaller values of $\alpha$. $\square$


## 7. Finite checks

The [check script](check_set_window.py) tests the cost identities, the supporting inequality and the random rounding step with rational arithmetic on finite inputs. Its final table evaluates the closed formula numerically. See the [output](check_set_window.txt). These tests do not establish the probability estimates or the limiting result.
