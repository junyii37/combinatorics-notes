# The critical number of independent score laws

Run simple random walk from a specified vertex of a simple graph $H$ with the law of $G(n,d/n)$ conditioned on connectivity. Count the starting point as discovered at time zero. Suppose
$$
 \Lambda=\log n,\qquad 1\ll d\ll\Lambda,\qquad
 \rho=\frac d{e^d-1},\qquad r\rho\to\lambda\in(0,\infty).
$$
All logarithms are natural. The data consist of the final $r$ new labels. We compare three formats $f$. A **set** forgets their order. An **order** lists them from last to first. **Steps** report this ordered list and the exact integer discovery steps.

A mixture chooses a discrete component and then independently assigns a random score to each vertex. It reports the $r$ highest scores in the given format, breaking ties in favor of smaller labels. For sets and orders the scores may be arbitrary real variables. For steps they must be nonnegative integers, and the reported times are the scores. We allow all distributions to depend on the graph, starting point and format. Write $\delta_h$ for the infimum of the total variation errors using at most $h$ components. All results also hold when scores within a component need only be pairwise independent.

The [first-order result](mixtures.md), called **M**, gives a sequence of Poisson tail probabilities at all powers $h=n^{\alpha+o(1)}$ except positive multiples of $c=c_f$, where $c=1/2$ for sets and orders and $c=3/2$ for steps. We determine the transition at each of these exceptional powers up to a bounded uncertainty in $\log h$. In the range $d=o(\sqrt{\log n})$ there is a Gaussian transition. For larger $d$ the possible depths are separated on a lattice. In particular retaining the order can move the transition by a diverging number of log units, even though it does not change $c$.

## 1. Results

Use the notation of M, with
$$
\begin{gathered}
 a=-\log\rho,\quad m=\Lambda/(2a),\quad K=\lceil2\Lambda/d\rceil,\\
 v_n=n(d+2\rho),\quad
 \mu_j=n\rho^j,\quad \lambda_j=1/j-1/(j^2d).
\end{gathered}
$$
Take $t$ from M(5) with $R=r$. Define $p_j$ by
$$
 p_j=\mu_j e^{-\lambda_j t}/r,\qquad
 \sum_{j=1}^K p_j=1.
 \tag{1}
$$
Take independent $J_1,\ldots,J_k$ with this distribution. For each format put
$$
 \begin{gathered}
 w_{\rm set}=0,\qquad w_{\rm order}=\tfrac12\log r,\qquad
 w_{\rm steps}=\log(v_n m),\\
 Y_f=\sum_{\nu=1}^k(\lambda_{J_\nu}t+w_f).
 \end{gathered}
 \tag{2}
$$
Let $\pi_k=\Pr(\operatorname{Pois}(\lambda)=k)$ and $T_j=\Pr(\operatorname{Pois}(\lambda)\ge j)$. All errors in conditional probabilities or distances tend to zero in probability over $H$, uniformly over starting points. The auxiliary variables in (1)–(2) have deterministic laws independent of the sampled graph.

**Theorem 1.** Fix an integer $k\ge1$ and let $h=n^{ck+o(1)}$ be positive integers. For every deterministic sequence $b_n\to\infty$,
$$
 \begin{aligned}
 \delta_h&\ge T_{k+1}+\pi_k\Pr(Y_f>\log h+b_n)-o(1),\\
 \delta_h&\le T_{k+1}+\pi_k\Pr(Y_f>\log h-b_n)+o(1).
 \end{aligned}
 \tag{3}
$$
In particular, this determines the error up to $o(1)$ whenever $\Pr(|Y_f-\log h|\le C)\to0$ for every fixed $C$. Indeed choose $b_n$ increasing sufficiently slowly. A bounded change in $\log h$ at a lattice mass can require more information than (3) supplies.

In Theorems 2 and 3 keep the assumptions of Theorem 1 on $k$ and $h$.

**Theorem 2.** When $d=o(\sqrt\Lambda)$, in all three formats
$$
 \delta_h=T_{k+1}+\pi_k\,
 \Phi\!\left(\frac{2(ck\Lambda-\log h)}{\sqrt{k\Lambda}}\right)+o(1),
 \tag{4}
$$
where $\Phi$ is the standard normal distribution function. At $h=\lfloor n^{ck}\rfloor$ exactly half the Poisson mass at $k$ is lost in the limit. Every intermediate value between the two consecutive tail probabilities can occur with the same leading exponent.

**Theorem 3.** When $d/\sqrt\Lambda$ is bounded below by a positive constant, put
$$
 \begin{gathered}
 b=(\Lambda-\log r)/(2a),\qquad
 \gamma_j=\frac{\exp(-a(j-b)^2/b)}{\sum_{l=1}^K\exp(-a(l-b)^2/b)},\\
 u_f=\frac{k(\Lambda-\log r+w_f)-\log h}{a}.
 \end{gathered}
 \tag{5}
$$
Let $J'_1,\ldots,J'_k$ be independent lengths with law $\gamma$. If $a\,\operatorname{dist}(u_f,\mathbb Z)\to\infty$ then
$$
 \delta_h=T_{k+1}+\pi_k\Pr\left(\sum_{\nu=1}^k J'_\nu<u_f\right)+o(1).
 \tag{6}
$$
When $d/\sqrt\Lambda\to\infty$ one may use just $\lfloor b\rfloor$ and $\lfloor b\rfloor+1$ in (5), renormalizing their weights. The second length has probability $(1+\exp((a/b)(1-2\{b\})))^{-1}$ with this convention.

For example suppose $d/\sqrt\Lambda\to\infty$ and $\{b\}\to1/4$. At $k=1$, $h=\lfloor\sqrt n\rfloor$, a set has limiting error $T_2$ and an order has limiting error $T_1$. Indeed $\log r=a+\log\lambda+o(1)$, the length is $\lfloor b\rfloor$ with probability tending to one and the two cutoffs are $b-1/2+o(1)$ and $b+o(1)$, respectively.

We use M, [the comparison for geometric clocks](late-clocks.md), called **L**, and [the analysis of pendant paths](decorated.md), called **D**. M and L give the walk approximation, the two cuts and the first-order bounds. We need to count precisely how many different records of a prescribed kind one component can generate. The order case also requires controlling the possible ranks of an adjacent pair and how accurately those ranks must be simulated.

## 2. The law of the surviving parents

We use the notation of M, L and D for the graph. In particular $V$ is the sum of all degrees, $L=\lceil\Lambda^{10}\rceil$ is the return horizon, and $s_i$ is the degree of $i$ times its probability of no positive return through step $L$. We work in the range $r\rho\to\lambda\in(0,\infty)$, so $r\to\infty$ and $r=n^{o(1)}$. Put
$$
 \tau=v_n m,\qquad
 v_n=n(d+2\rho),\qquad
 I_f(p)=\lambda_{j(p)}t+w_f ,
 \tag{7}
$$
where $j(p)$ is the depth of a parent $p$ measured from the outside root, and $t=t(r)$ is the solution at $R=r$. Thus $V/v_n\to1$ in probability by D(8), $\tau\sim n\Lambda/2$, and $\log\tau=\Lambda+\log\Lambda-\log 2+o(1)$. Throughout the proof $Q=Q_n$ can be any sufficiently slowly growing positive integer with $Q\le\min(\Lambda,r^{1/100})$ and $\log Q=o(b_n)$. Fixed powers of $Q$ will be harmless in the support counts.

Take the two cuts of M(10), with $R_\pm=(1\pm\epsilon_n)r$ and $\epsilon_n\downarrow0$ sufficiently slowly. Write $t_\pm=t(R_\pm)$ and $N_\pm=\lfloor Vt_\pm\rfloor$. The plus suffix is the longer one. Use
$$
 q_i^\pm=(1-s_i/V)^{N_\pm}.
$$
The logarithmic derivative in absolute value of the left side of M(5) is a weighted average of the $\lambda_j$, hence at least $(1-1/d)/K$. Consequently
$$
 |t_\pm-t|=O(K\epsilon_n)=o(m).
 \tag{8}
$$

Recall the retained labels of L, Sections 3 and 4. A parent $p\in P_0$ has a unique child $y(p)$, the deepest leaf of its pendant tree. The outside root belongs to the high graph. Each of these pairs is in a separate low component. The sets $S,B_0$ of leaves include the paired children, the unpaired leaves and the sibling pairs described there. The selection and the deletion test of L(16) depend only on the graph, so the same lists serve at both cuts.

### Depth and mass

We may take a common $P'\subseteq P_0$ as in M(7), keeping parents in a slowly shrinking relative window about $m$. With $P'_j=\{p\in P':j(p)=j\}$, we claim
$$
 \sum_{p\in P_0\setminus P'}q_p^\pm=o(1),\qquad
 \sum_{j=1}^K
 \left|\sum_{p\in P'_j}q_p^\pm-r\rho\,p_j\right|=o(1),
 \qquad p_j=\mu_j e^{-\lambda_j t}/r.
 \tag{9}
$$
Here and below graph estimates hold with probability tending to one in the sense of M. In particular a sum of absolute errors over the depths is intended in (9).

First, for parent depth $j\in[0.95m,1.05m]$, L(8)–(9) and the path test give uniformly
$$
 q_p^\pm\asymp e^{-\lambda_j t}.
 \tag{10}
$$
Indeed the test interpolates from one at the outside root to zero at $p$, extending constantly on all side branches and on the child, with value one elsewhere. Its squared stationary norm is $1-O(K\Lambda/V)$. Thus the single-target killing rate lies between $(1-O(n^{-1/3}))/(j+C/d)$ and $(1+O(K\Lambda/V))/j$. Now $t/(j^2d)=O(1)$ and (8) applies. For a typical outside root as in L(11), with no other low neighbor and degree $d+O(d^{3/4})$, the ratio in (10) tends uniformly to one. In particular, after shrinking the parent window,
$$
 \frac{s_p}{V}=\frac{1+o(1)}{\tau}\quad(p\in P'),\qquad
 \frac{s_i}{V}\asymp\frac1\tau\quad(i\in S\cup P_0\cup B_0).
 \tag{11}
$$
For the second estimate use the same path test at depths comparable to $m$. For an unpaired leaf with several exits at the low fork use value one at that fork and interpolate along the remaining path, of length one less. The lower bound follows from L(9).

For completeness, count the typical-root parents of depth $j$ before the deletion test of L(16), writing $X_j$ for their number. Uniformly in the displayed central range,
$$
 \mathbb E X_j=(1+o(1))\rho\mu_j,\qquad
 \mathbb E[X_j(X_j-1)]\le(1+o(1))(\rho\mu_j)^2.
$$
These are the single and double prescriptions of L(14). In the marked path count the endpoint must have one child, a leaf, which is uniquely deepest. This has probability $\rho+O(\rho^2)$ including the size cap. The outside root test in the remaining connected graph loses relative $o(1)$ uniformly in the prescribed size by D, Section 4. The expected number of actual parents failing it is $o(\rho\mu_j)$. Distinct counted parents have disjoint trees with both outside roots outside the union, so the two-prescription upper bound applies. As $\rho\mu_j\ge n^{0.4}$ eventually in this range, the expected relative absolute deviations of $X_j$ from $\rho\mu_j$ tend uniformly to zero.

Multiply these deviations in counts by $e^{-\lambda_j t}$ before summation. Their total expected cost is $o(1)$ because $\sum_j\rho\mu_j e^{-\lambda_j t}=r\rho=O(1)$. The atypical roots are negligible by the upper bound of (10). The thinning of L(16) loses total weight $o(1)$ at either cut. For every fixed relative window contained in the central range the deterministic weight outside tends to zero by L(6). By L(12) the total parent weight is $\rho R_\pm+o(1)=r\rho+o(1)$. This proves (9) by taking the window to shrink sufficiently slowly. It also gives
$$
 \sum_{p\in P'}e^{-\lambda_{j(p)}t}=O(1),\qquad
 |P'|\le n^{1/2+o(1)},\qquad
 \max_{p\in P'}\max(q_p^\pm,q_{y(p)}^\pm)\le n^{-1/2+o(1)}.
 \tag{12}
$$
Indeed (10) gives the first estimate and $\lambda_{j(p)}t=(1/2+o(1))\Lambda$ uniformly in this window. The children have depth $j(p)+1\sim m$, so L(8)–(9) and (8) give the last estimate.

### Moving from the suffix to the report

Use the model of M, Lemma 3 at the plus cut, conditioned on no surviving parent outside $P'$. Let $A\subseteq P'$ be the set of its surviving parents. It has independent indicators of parameters $q_p^+$. Conditional on $A$, each such parent has time $N_++G_p$ with a fresh positive geometric delay of parameter $s_p/V$, and its child has that time plus an independent $D_p$. The latter is the first hitting time of $y(p)$ from $p$, capped at $L$. Other labels are kept and timed as in M. In particular the unforced positive delays, given the surviving labels, are independent geometrics, independent of the parental delays.

Replacing the independent parent indicators by independent Poisson counts of the same means costs $O(\sum_p(q_p^+)^2)=o(1)$ by (12). The resulting depth counts are independent Poisson variables. By (9) they can be coupled to independent Poisson variables of means $r\rho\,p_j$ with summed error $o(1)$. Thus $|A|$ is within $o(1)$ in total variation of $\operatorname{Pois}(\lambda)$. Conditional on $|A|=k$, the depths in independent uniform random order are within $o(1)$ in total variation of $k$ independent draws from $(p_j)_{j=1}^K$. Indeed conditioning costs at most a fixed factor since $\pi_k>0$, and independent Poisson counts given their sum have the multinomial law.

In the walk the numbers of surviving parents in $P'$ at $N_+$ and $N_-$ both approach this same Poisson law by M, Lemma 3. They are ordered on the same trajectory. With probability $1-o(1)$ they are equal. To see this, truncate the larger number at a fixed integer $v$, and sum the differences of the tail probabilities through $v$, then let $v$ increase. Equality gives equality of the sets by inclusion. The plus suffix contains at least $r$ labels and the minus suffix at most $r$, with probability $1-o(1)$. Hence in the coupling to the plus model the reported parents from $P'$ are exactly $A$, and all their children are also reported, with the model's exact steps, except with probability $o(1)$. The monotonicity argument uses only the walk itself and the two marginal approximations.

Finally, the delays of the forced children are tight jointly, even if $Q$ grows arbitrarily slowly,
$$
 \Pr(\exists p\in A:D_p>Q)=o(1).
 \tag{13}
$$
For a fixed integer $B$ the last $B$ ancestors above $p$ exist and are low for all large $n$. In L(14), having the parent pattern and any off-path branch at those ancestors costs at most $B\rho^2$, by independence of their decorations from the endpoint offspring. Dropping the size cap and deepest condition only increases this bound. Multiplying expected counts by the upper bound in (10), the total expected $q_p^+$-weight of these exceptions on the graph event is $O(B\rho^2 r)=o(1)$. For every other parent, until step $B$ or the child hit the walk has the law of ordinary nearest-neighbor walk on the integers started at zero and aiming at one. By recurrence the probability of no hit by $B$ tends to zero as $B$ increases. Now use $\sum_p q_p^+=O(1)$ and first hold $B$ fixed with $Q\ge B$, then let $B$ increase. This proves (13).

With probability $1-o(1)$ each such child immediately precedes its parent in the reported reverse order. Indeed, excluding the forced children, there are at most $(R_++1)\Lambda$ positive times except with probability $o(1)$. Conditional on the surviving set, the probability of two of these times being within $2L$ is at most $(R_++1)^2\Lambda^2(4L+1)\max_i d_i/V=o(1)$ on this size range. This separation and $1\le D_p\le L$ suffice.

## 3. Upper bound

Use the plus model just described. Conditional on $A$ we simulate the desired report by independent scores with at most
$$
 Q^{O_k(1)} e^{l w_f}\qquad (l=|A|\le k)
 \tag{14}
$$
values of additional common randomness. The error statements below are averaged over the model, so it is enough to bound the probability of an unsuccessful coupling on $|A|\le k$.

**Set.** No additional common randomness is needed. Give omitted labels score zero. For unforced surviving labels map their positive times $v$ to $v/(1+v)$. Set the scores of each forced parent and child to two and three respectively. These choices are independent given $A$. With probability $1-o(1)$ all the forced labels were already in the first $r$ positions of the plus model, so moving them above all the others preserves the reported set.

**Steps.** Record each $G_p$ for $p\in A$ capped at $\lceil Q\tau\rceil$. The cap is used with probability $o(1)$ by (11) and the bounded expectation of $|A|$. Given these data a parent time is constant, its child uses the same time plus an independent $D_p$, and all remaining scores have their independent conditional laws, using zero for omissions. This gives at most $(2Q\tau)^l$ choices, as required. The cut time $N_+$ is fixed given the graph.

**Order.** In the remainder of this construction write $j=|A|\le k$. We give a mixture of at most $(2Q^3\sqrt r)^j$ products approximating the order of the whole suffix and its size, with error $o(1)$ uniformly in these $A$. Truncating to $r$ entries, with omitted labels at score zero to pad a short list, gives the required approximation. When $j=0$ all scores in the model are already independent. Suppose $j\ge1$. Call the retained labels other than the $j$ forced children primary labels. The parents in $A$ are always present. Each other possible primary label $i$ is retained independently with probability $u_i\le q_i^+$, so $\sum_i u_i=O(r)$ by M(6), the sum running over these optional labels. The number of primary labels has second moment $O((r+j)^2)$.

Use independent exponential variables $E_i$ of rates
$$
 \eta_i=-Vm\log(1-s_i/V)
$$
independently of retention. Then $\lceil Vm E_i\rceil$ has exactly the law of the geometric delay $G_i$. For $p\in P'$ we have $\eta_p=1+o(1)$ uniformly. Indeed if the parent has depth $\ell\sim m$, the Rayleigh quotient in L for the singleton rate $r_p$ gives $r_p\le 1/(\ell(1-2K/V))$. Take the test function equal to one outside the pendant tree, decreasing linearly to zero along the root path to $p$ and constant on each side branch. Its edge energy is $1/\ell$ and its squared norm in stationary measure is at least $1-2K/V$. The matching estimate follows from L(8)–(9).

First rank the primary labels by decreasing $E_i$ and replace each $p\in A$ in this list by the consecutive entries $y(p),p$. The resulting order agrees with the model unless two primary geometric delays differ by at most $L$. Indeed $1\le D_p\le L$ and rounding preserves the strict order of distinct rounded values. Given the primary labels their geometric delays are independent and have point masses at most $10\Lambda/V$. The union bound, averaged over retention, gives error $O((r+j)^2 L\Lambda/V)$.

Write the parent values in increasing order $0=x_0<x_1<\cdots<x_j$, keeping their identities. Call the vector good if $x_j\le Q$ and every gap including the initial one is at least $1/Q$. Since the parent rates are bounded above and bounded away from zero, the probability of failure is $O(j e^{-c Q}+j^2/Q)$ for a constant $c>0$. This follows by testing each parent against zero and each pair of parents against one another using the bounded densities. On good vectors round each parent value up to a multiple of
$$
 \Delta=\frac{1}{Q^2\sqrt r},
 \qquad \widehat x_h=\Delta\lceil x_h/\Delta\rceil.
$$
The rounded values are distinct. We next show that replacing the exact values by their rounded representatives changes the conditional order law by $O(1/Q)$, uniformly over good vectors.

Let $\phi$ be the continuous piecewise affine map of $[0,\infty)$ taking $x_h$ to $\widehat x_h$ for $0\le h\le j$, linear between consecutive knots and of slope one after $x_j$. The rounding errors lie in $[0,\Delta]$, so almost everywhere
$$
 |\phi'-1|\le Q\Delta=\frac{1}{Q\sqrt r}=:\varepsilon.
$$
In particular $\phi$ is strictly increasing. Applying it simultaneously to all primary values preserves their order exactly. It remains to compare the transformed optional values to fresh ones at the original rates.

For $E$ exponential of any rate $\eta>0$, change of variables and integration by parts give
$$
\begin{aligned}
 D_{\rm KL}\big(\mathcal L(\phi(E))\Vert\mathcal L(E)\big)
 &=\mathbb E\big[\eta(\phi(E)-E)-\log\phi'(E)\big]\\
 &=\mathbb E\big[\phi'(E)-1-\log\phi'(E)\big]\le 2\varepsilon^2 .
\end{aligned}
$$
The boundary terms vanish since $\phi(0)=0$ and $\phi(t)-t$ is constant for large $t$. The last bound uses $\varepsilon\le1/2$. Encoding omission by zero multiplies the divergence for label $i$ by $u_i$. By independence the joint divergence is $O(r\varepsilon^2)$, so Pinsker's inequality bounds the total variation by $O(\sqrt r\,\varepsilon)=O(1/Q)$. This also bounds the difference after sorting with the rounded parents and inserting their children. The comparison holds for every fixed good vector, hence also upon mixing with its original distribution.

To implement a product for a rounded vector, give the parent at $\widehat x_h$ the constant score $N_+ + \lceil Vm\widehat x_h\rceil$ and its child that score plus one. Draw the optional labels independently with probabilities $u_i$, assigning the retained ones independent scores $N_+ + G_i$ and omitted labels score zero. Consecutive parent scores differ by more than two since $Vm(1/Q-\Delta)\to\infty$. The order agrees with the rounded continuous list with its inserted children unless two retained optional delays tie or one lies within one step of a prescribed parent delay. By the same point mass bound the additional error is $O((r+j)^2\Lambda/V)$.

Use the joint probabilities of the good event and each rounded, labelled vector as mixture weights. Assign the bad mass to one arbitrary product. There are at most $\lceil Q^3\sqrt r\rceil^j+1\le (2Q^3\sqrt r)^j$ choices for $j\ge1$ and large $n$. The resulting error is $o(1)$ for bounded $j$ and gives (14) for orders.

### Counting the retained components

Retain all components for $l<k$ and, when $l=k$, only those for which
$$
 \sum_{p\in A} I_f(p)\le\log h-b_n .
$$
For $l<k$ the support cost is $n^{c_f l+o(1)}$ as an upper bound by (12), (14) and the definition of $w_f$. For $l=k$ the total number of retained components is at most
$$
 Q^{O_k(1)} h e^{-b_n}
       \left(\sum_{p\in P'} e^{-\lambda_{j(p)}t}\right)^k=o(h).
 \tag{15}
$$
Indeed on a retained tuple $e^{k w_f}\le h e^{-b_n}\prod_{p\in A}e^{-\lambda_{j(p)}t}$. Summation over ordered tuples allowing repetitions only enlarges the bound. This argument avoids a factor for the number of possible depths, even for very slowly growing $b_n$. The support fits within $h$ since $\log h=c_f k\Lambda+o(\Lambda)$. Reassign the discarded mass to a single retained component. The depth approximation following (12) now gives
$$
 \delta_h\le T_{k+1}+
     \pi_k\Pr(Y_f>\log h-b_n)+o(1).
 \tag{16}
$$

## 4. Lower bound

Here the score coordinates within any one component of a candidate mixture need only be pairwise independent. The argument restricts attention to a test event whose probability tends to one under the true law. We never assume conditional independence after imposing that event.

### Two thresholds for the paired labels

Fix a candidate mixture of at most $h$ components. In component $z$ use $\Pr_z$ for the score law and $T_i$ for the score at label $i$. For any fixed label set and desired mean $u$, use the cut in the lexicographic order $(T_i,-i)$ from M(12), applied to this set only. It gives an upper set of scores whose expected count in the label set belongs to $[u,u+1]$. If there are fewer than $u$ labels, include them all. In either case with probability at least $1-O(1/u)$, every one of the first $\lfloor u/2\rfloor$ labels in the restricted ranking lies in that upper set, taking all available labels if necessary. This follows by the variance bound of M(12) or deterministically in the short-set case.

Use the following events for coordinate scores to pass the corresponding cuts.

* Let $B_i$ use all labels at mean $2r$.
* Let $B^P_p$ use the parents in $P'$ at mean $Q$.
* Form the deterministic set
$$
 \mathcal P_z=\{p\in P':\Pr_z(B_{y(p)})>Q^{-3}\}.
$$
For $p\in\mathcal P_z$ let $B^C_p$ use the score at $y(p)$ in the restricted ranking of $\{y(p):p\in\mathcal P_z\}$ at mean $Q$.

All these definitions depend on the component. The two restricted cuts satisfy
$$
 \sum_{p\in P'}\Pr_z(B^P_p)\le Q+1,\qquad
 \sum_{p\in\mathcal P_z}\Pr_z(B^C_p)\le Q+1 .
 \tag{17}
$$
The preliminary cut gives $|\mathcal P_z|\le(2r+1)Q^3=n^{o(1)}$.

Fix an integer $g_0>2c_f k$ and let $\mathcal E$ be the following observable event. The report contains at most $\lfloor Q/2\rfloor$ parents in $P'$ and, for **every** component $z$, fewer than $g_0$ children of parents in $\mathcal P_z$. Under the actual law $\mathcal E$ has probability $1-o(1)$, uniformly over proposed mixtures. Indeed the parent count is tight. In the plus model the children of $P'$ have independent inclusion indicators of respective probabilities $q^+_{y(p)}$, also after excluding parents outside $P'$. By (12) the chance of violating the child condition in this model is at most
$$
 h\big((2r+1)Q^3\big)^{g_0} n^{-g_0/2+o(1)}=o(1).
 \tag{18}
$$
The error for transferring the whole event to the true report is paid only after this union bound.

Consider now component $z$ of the candidate. On $\mathcal E$, except for an event of unconditional probability $O(1/r+1/Q)$, all reported labels pass the global cut, all reported parents in $P'$ pass their restricted cut, and all reported children of $\mathcal P_z$ pass the child cut. Indeed the report intersects any fixed label set in an initial segment of its restricted ranking, including in the unordered format. For a reported pair with $p\notin\mathcal P_z$, the summed probability of passing its two required cuts is at most
$$
 \sum_{p\in P'\setminus\mathcal P_z}
       \Pr_z(B^P_p)\Pr_z(B_{y(p)})\le (Q+1)Q^{-3}
 \tag{19}
$$
by pairwise independence. Within $\mathcal P_z$ the two restricted cuts in (17) are available simultaneously. This is what removes a loss depending on $r$.

### Records available to a single component

In the order format require adjacency of the pair as described below. In the set format a record is a reported parent $p\in P'$ together with its reported child, identified by $p$. In the steps format require also that the child time exceed the parent time by an integer between one and $Q$, and use the record $(p,v)$ with $v$ the parent time.

For each component $z$ we construct a family $\mathcal H_z$ of records satisfying
$$
 |\mathcal H_z|\le Q^{O(1)},\qquad
 \Pr_z(\mathcal E\text{ and some reported record lies outside }\mathcal H_z)=o(1).
 \tag{20}
$$
All errors are uniform in the score laws. Only parents in $\mathcal P_z$ are used for the family.

**Set.** Include each $p\in\mathcal P_z$ for which $\Pr_z(B^P_p)>Q^{-3}$. The cardinality is at most $(Q+1)Q^3$. The probability of a missing possibility with both restricted cuts passed is at most $Q^{-3}\sum_{p\in\mathcal P_z}\Pr_z(B^C_p)$, by pairwise independence. Together with (19) this proves (20).

**Steps.** Include $(p,v)$ when $p\in\mathcal P_z$ and $\Pr_z(B^P_p,T_p=v)>Q^{-4}$. There are at most $(Q+1)Q^4$ such possibilities. For a given child score passing $B^C_p$, at most $Q$ parent times make a record with it. Thus for omitted possibilities with both cuts passed the probability is bounded by $Q Q^{-4}\sum_{p\in\mathcal P_z}\Pr_z(B^C_p)$. This proves (20) also for steps.

### Possible ranks in an order component

In the order case a record gives the label $p$ and the bin of its rank from the top. These bins consist of successive blocks of $\lceil\sqrt r\rceil$ consecutive ranks, truncating the final block if necessary. Its associated child must immediately precede it. We refine the set argument. For each component we have a deterministic set of at most $Q^{O(1)}$ heavy parent labels. For each such parent we can restrict the possible rank of a record to at most $Q^{O(1)}\sqrt r$ integers, at an additional cost $o(1)$ in probability. Only pairwise independence is needed.

Use the lexicographic scores of M, Section 4. The count in any fixed segment or interval has variance at most its mean. Since each lexicographic atom has mass at most one in the sum of the score laws, a deterministic upper segment of expected count in $[u,u+1]$ exists for $0\le u\le n-1$. At an atom one may include the atom. Across levels separated by more than one the chosen segments are nested.

Take $w=Q\sqrt r$. Partition the upper part of the score order by nested segments at expected levels $jw$ for $j=1,\ldots,\lceil2r/w\rceil$, starting at the empty segment. Each bin has expected count between $w-1$ and $w+1$. With probability $1-o(1)$ all selected scores belong to this part by Chebyshev's inequality. The probability that any bin is empty is at most
$$
 \frac{\lceil2r/w\rceil}{w-1}=O(Q^{-2}).
$$
If no bin is empty, scores of an adjacent pair occupy the same bin or consecutive bins.

Write $B$ for a polynomial bound in $Q$ on the number of heavy parent labels in the component. Call a bin substantial for a particular parent if its score has probability at least $\xi=1/(BQ)$ of lying there. There are at most $1/\xi$ such bins per parent. The probability that a parent occupies a bin of smaller probability and its child is in the same or a neighboring bin is at most $3\xi$, by independence of the two scores and summation over the child bin. The cost over all heavy parents is at most $3/Q$. We used unconditional probabilities.

Apply Chebyshev only at the endpoints of the at most $B/\xi$ substantial bins. Their cumulative counts differ from their means by at most $BQ^2\sqrt r$ except on an event of probability $O(Q^{-3})$. Each substantial bin therefore contributes at most $(Q+2BQ^2)\sqrt r+3$ possible ranks. Keep all rank bins intersecting each such interval of possible ranks, paired with the corresponding parent. This leaves only $Q^{O(1)}$ records per component.

### The true records

Use the plus model. For $l\in\{k,k+1\}$ and any specified $l$ records with distinct parents, on a common event of model probability $1-o(1)$ the following upper bound holds for their joint occurrence as forced records,
$$
 Q^{O_k(1)}
       \exp\left(-\sum_{\nu=1}^l I_f(p_\nu)\right).
 \tag{21}
$$
The bound concerns the probability of the intersection with the event. It requires no conditioning on success of the coupling. In applying (21) we also require that every parent in $A$ gives a reported record. The coupling and (13) show this holds with probability $1-o(1)$, with all times preserved, and the ordered pairs are consecutive with that probability.

**Set and steps.** The parent indicators are independent with probabilities at most $C\exp(-\lambda_{j(p)}t)$ by (10). For steps the specified time of a surviving parent further costs at most $C/\tau$ by (11), independently for distinct parents. This proves (21) in these formats even before restriction to a common event.

### True rank probabilities

Use the exponential representation of the order upper bound, with time unit $Vm$. On the separation event in Section 2 the ceiling $G_i=\lceil Vm E_i\rceil$ preserves the primary order. We use the original exponential values here, without the coarser rounding of Section 3. Conditional on $A$, with $|A|\le Q$, the primary delays of the parents in $A$ are independent of the optional labels. Each has density bounded by two and rate at least $1/2$. We can restrict them all to $[0,6\log Q]$ at cost $O(Q^{-2})$.

Among the optional labels those with rescaled rates in $[1/2,2]$ have total inclusion probability at least $r/2$ for large $n$ on the graph event. Indeed the typical central leaves of L(11)–(14) account for $(1+o(1))R_+$ by the uniform relative error there and L(6). Their rates in the new units are in the stated interval, by L(8), (11). Removing the forced children costs at most $Q$, and the other modifications of leaf probabilities cost at most $\sum_{p\in P_0}q_p=O(1)$ by M(6).

Take $Q\le r^{1/100}$. Partition $[0,6\log Q]$ into equal intervals of lengths between $\Delta=Q^{14}/\sqrt r$ and $2\Delta$. In every interval the expected number of optional times is at least
$$
 \tfrac14 r Q^{-12}\Delta=\tfrac14 Q^2\sqrt r .
$$
The counts are sums of independent indicators. With probability $1-o(1)$ every interval contains more than $3\sqrt r$ optional times, by Chebyshev and a union bound over $O((\log Q)/\Delta)$ intervals. This event depends only on the optional labels once $A$ is fixed.

Freeze the optional labels and their times on this event. For a specified parent rank bin, the number of optional labels preceding the parent must lie in a fixed interval of at most $\lceil\sqrt r\rceil+2Q+1$ consecutive values, since the parents and their children change the rank by at most $2Q$. Within $[0,6\log Q]$ the possible parent times therefore lie in at most two consecutive mesh intervals, of total length at most $4\Delta$, up to null endpoints. This containment uses no information about the other parent times. Conditional independence of the parent times now bounds the probability of any $\ell$ specified rank bins by $(8\Delta)^\ell$ on the restricted event. More precisely, we bound the intersection with the good event before dividing by any success probability. This contributes the factor $Q^{O_k(1)}r^{-\ell/2}$ for $\ell\le k+1$. The exceptional events have probability $o(1)$ **in total**, before considering any union over components or tuples. Multiplication by the parent inclusion bound from the set case gives (21), after averaging over the rest of $A$.

### Union over tuples and components

For $l\in\{k,k+1\}$ form $\mathcal H^{(l)}$ by taking the union over $z$ of the $l$-tuples of records in $\mathcal H_z$ with distinct parents. Each tuple in this definition must use a single common component. Thus $|\mathcal H^{(l)}|\le h Q^{O_k(1)}$.

In the plus model, on the common event used for (21), the probability of seeing any tuple of $\mathcal H^{(k+1)}$ among the forced records is at most
$$
 h Q^{O_k(1)} n^{-(k+1)c_f+o(1)}=o(1)
$$
since $I_f(p)=(c_f+o(1))\Lambda$ uniformly on $P'$. The chance of seeing a tuple of $\mathcal H^{(k)}$ with $\sum I_f(p)>\log h+b_n$ is at most $Q^{O_k(1)}e^{-b_n}=o(1)$. Both bounds concern the full model before transfer to the actual observation.

Test for $\mathcal E$ and either a reported $(k+1)$-tuple outside $\mathcal H^{(k+1)}$ or a reported $k$-tuple outside $\mathcal H^{(k)}$ with $\sum I_f(p)>\log h+b_n$. Under the candidate mixture this has probability $o(1)$ by averaging (20). Under the true law the event occurs, apart from an error $o(1)$, whenever the coupled model has $|A|\ge k+1$ or has $|A|=k$ and $\sum_{p\in A} I_f(p)>\log h+b_n$. The bounds were uniform in the mixture, and the coupling cost was incurred just once for the test event. The conditional depth law after (12) therefore gives
$$
 \delta_h\ge T_{k+1}+
     \pi_k\Pr(Y_f>\log h+b_n)-o(1).
 \tag{22}
$$
This completes the proof of Theorem 1. $\square$

## 5. Distribution of the critical cost

The parameter $b$ of (5) differs from $m$ by $1/2+o(1)$, since $\log r=a+\log\lambda+o(1)$. Both tend to infinity. We prove
$$
 \sum_{j=1}^K|p_j-\gamma_j|=o(1).
 \tag{23}
$$
This is a statement about the deterministic equation in (1). It uses $R=r$, so its center is shifted relative to a calculation for the very last discovery.

Write $A=a/b$, $v=\operatorname{dist}(b,\mathbb Z)$, $z_j=A((j-b)^2-v^2)$, $Z=\sum_j e^{-z_j}$ and $C=\log Z+a/d$. Set
$$
 t_*=a(b^2-v^2)+bC,\qquad
 u_j(s)=\mu_j e^{-\lambda_j s}/r .
$$
Completing the square gives the exact identity
$$
 \log u_j(t_*)=-\frac bj(z_j+C)+\frac{t_*}{j^2d}.
 \tag{24}
$$
Here $1\le Z\le K$, $0<C=O(\log\Lambda)$ and $t_*\sim ab^2$. For $z_j\le100\log\Lambda$,
$$
 |j/b-1|\le \frac1{2b}+\sqrt{\frac{100\log\Lambda}{ab}}.
$$
If $b\ge(\log\Lambda)^2$, this bound times $\log\Lambda$ tends to zero. On these lengths $t_* /(j^2d)=a/d+o(1)$ and (24) equals $-z_j-\log Z+o(1)$ uniformly.

If $b<(\log\Lambda)^2$, then $A$ is larger than any fixed power of $\log\Lambda$. At most the two integers bracketing $b$ can have $z_j\le100\log\Lambda$, so $C=O(1)$. On the smaller range $z_j\le\sqrt b$ the same calculation gives $\log u_j(t_*)=-z_j-\log Z+o(1)$. On the rest of these at most two integers, $u_j(t_*)=O(e^{-\sqrt b/2})$.

For both cases, the contribution of $z_j>100\log\Lambda$ is $o(1)$. For $b/4\le j\le K$ this follows from $b/j\ge1/5$ eventually and $t_* /(j^2d)=O(1)$. For $j<b/4$, directly
$$
 \log u_j(t_*)=2ab-aj-(1-1/(jd))t_*/j\le-ab
$$
eventually. The discarded $\gamma$ mass tends to zero by the same cuts. We have proved $\sum_j|u_j(t_*)-\gamma_j|=o(1)$. Since all $u_j$ are decreasing in the same argument, $\sum_j|u_j(t_*)-p_j|=|\sum_j u_j(t_*)-1|=o(1)$. This gives (23).

### Many relevant integers

When $d=o(\sqrt\Lambda)$, $A\to0$. Under $\gamma$ the variable $\sqrt{2A}(j-b)$ converges to a standard normal by Riemann sums, since the mesh tends to zero and both endpoints go to infinity in absolute value on opposite sides. The tails are bounded by the corresponding Gaussian integrals and one mesh interval. By (23) this also holds for $J_\nu$. We have the identity
$$
 \lambda_j t=\Lambda-\log r-aj-\log p_j .
 \tag{25}
$$
For $J$ of law $p$, $\Pr(-\log p_J>\log K+u)\le e^{-u}$ for $u>0$. Also $\log r=o(\sqrt\Lambda)$, $w_{\rm order}=o(\sqrt\Lambda)$, $w_{\rm steps}=\Lambda+O(\log\Lambda)$ and $a/\sqrt{2A}\sim\sqrt\Lambda/2$. By independence and (25),
$$
 \frac{Y_f-ck\Lambda}{\sqrt{k\Lambda}/2}
 \ \Longrightarrow\ \mathcal N(0,1).
$$
Convergence of distribution functions to a continuous law is uniform, by monotonicity on a finite probability grid. Take $1\ll b_n\ll\sqrt\Lambda$ in (3). Both terms give (4), even at varying comparison points.

### Bounded width

For $d/\sqrt\Lambda$ bounded below, $A$ is bounded below by a positive constant. The laws of $J-\lfloor b\rfloor$ are tight by (23) and Gaussian summation. In particular $-\log p_J$ is tight as well. One can first restrict to a fixed number $D$ of likely lengths, then bound their contribution to $\Pr(-\log p_J>u)$ by $D e^{-u}$. Consequently
$$
 Y_f-\log h=a\left(u_f-\sum_{\nu=1}^k J_\nu\right)+O_{\mathbb P}(1).
$$
In (3) take $b_n$ tending to infinity slower than the distance $a\,\operatorname{dist}(u_f,\mathbb Z)$. This proves (6) by (23). When $A\to\infty$, all terms outside the stated two lengths have total relative mass $O(e^{-A})$ by summing from the first omitted integer on either side. Dividing the two retained weights gives the probability in Theorem 3. $\square$

## 6. Numerical checks of the depth law

The [numerical check](check_critical.py) solves (1) directly by bisection in log space. It compares the resulting probabilities to (5), without using the expansion (24) in the root finder. The inputs take $r$ to be powers of two and $r\rho=1$. Only the real parameter $\Lambda$ enters this deterministic calculation.

For $b=4a^2$ it compares the one-parent tail used in (3) to the Gaussian expression at five shifts for all three formats. For $a$ near $j^2$ and $b=j+1/4$ it tests the separation between a set and an order. Three further tests near each half integer compare the second mass with the two-length probability in Theorem 3. Run `python3 -ESB check_critical.py` and compare with the [transcript](check_critical.txt). These are floating-point checks on the auxiliary distributions, not simulations of the walk or certificates of convergence.
