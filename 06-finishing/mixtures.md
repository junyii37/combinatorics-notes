# How much shared randomness do the last discoveries require?

Let $H$ have the law of $G(n,p)$ conditioned on connectivity, where
$$
 \Lambda=\log n,\qquad 1\ll d=np\ll\Lambda,\qquad
 \rho=\frac{d}{e^d-1}.
 \tag{1}
$$
All logarithms are natural. Run ordinary discrete-time simple random walk from a vertex $x$, counting $x$ as discovered at time zero. We study three observations of its last $r$ discoveries.

| Observation | Report | Cost $c$ |
| --- | --- | --- |
| Set | The $r$ labels, without order | $1/2$ |
| Order | The labels in reverse order of discovery | $1/2$ |
| Steps | The ordered labels and their exact integer discovery steps | $3/2$ |

In a **mixture of independent scores**, first draw a discrete random variable $Z$. Given $Z=z$, draw one independent score per vertex. Report the $r$ highest scores in the specified format, breaking ties in favor of the smaller label. In the set and order cases scores may be arbitrary real random variables, including constants. In the steps case use nonnegative integer scores and report their values as the times. All choices of distributions may depend on $H,x,r$ and the observation. In particular, there is no restriction to geometric clocks, identical distributions or common parameter families.

Write $\delta_h$ for the infimum of the total variation distances to the actual observation among mixtures with at most $h$ possible values of $Z$. All comparisons condition on the graph. Errors tend to zero in probability over that graph, uniformly in $x$. Let
$$
 T_j(\lambda)=\Pr(\operatorname{Pois}(\lambda)\ge j)
 \qquad (j\ge1).
$$
Set $T_j(+\infty)=1$.

## 1. Results

**Theorem 1.** Suppose $1\le r=n^{o(1)}$. Fix an integer $k\ge0$ and $\alpha$ with $ck<\alpha<c(k+1)$. If $h=n^{\alpha+o(1)}$ then
$$
 \delta_h=T_{k+1}(r\rho)+o(1).
 \tag{2}
$$
For $k=0$ this also holds at $\alpha=0$, including $h=1$. In particular even for the unordered set, a single product of arbitrary score laws has minimum error
$$
 1-\exp(-r\rho)+o(1).
 \tag{3}
$$
For order and steps, (2)–(3) continue to hold for arbitrary $1\le r\le n$. At positive boundary exponents $\alpha=ck$ the proof gives bounds between $T_{k+1}(r\rho)-o(1)$ and $T_k(r\rho)+o(1)$.

**Pairwise independence.** Both theorems remain true if the score laws in each component are only required to be pairwise independent.

For example, take $r\rho\to1$ and $h=n$. To report the order one can get error tending to $1-2/e$, and cannot improve this limit. For the actual steps even $n$ components give limiting error $1-1/e$. With $n^2$ components the limiting error for the steps becomes $1-2/e$.

**Theorem 2.** Let $r\rho\to\lambda\in[0,\infty)$. For $0<\epsilon<1$ let $C_\epsilon$ be the infimum of the entropy $H(Z)$ in nats over the discrete mixtures giving total variation error at most $\epsilon$. Then
$$
 \frac{C_\epsilon}{\log n}
 = c\sum_{j\ge1}\big(T_j(\lambda)-\epsilon\big)_++o(1).
 \tag{4}
$$
For error tending to zero, every such sequence has $H(Z)/\log n\ge c\lambda-o(1)$, and there exists a sequence with error tending to zero and $H(Z)/\log n=c\lambda+o(1)$. This last assertion permits vanishing error. It makes no claim about exact simulation. For $r\rho\to\infty$, $C_\epsilon/\log n$ diverges for each fixed $\epsilon<1$ in the ranges of Theorem 1.

### Context

Independent scores include familiar ranking models such as the [Plackett–Luce model](https://doi.org/10.1007/s00180-020-00959-3), which can be obtained by ranking independent exponential waiting times from smallest to largest. The entropy criterion is related to the minimum entropy of an auxiliary variable giving conditional independence, studied by [Kumar, Li and El Gamal](https://arxiv.org/abs/1402.0062). Here the scores are latent. The observable is a ranking, a set or a timed list, and only the law of this observable needs to be approximated.

The comparison for one specific family of geometric clocks is proved in [Independent clocks for the final discoveries](late-clocks.md), abbreviated **L**. It gives the upper bound in (3). We use its graph estimates and the proof of its surviving-set approximation. The new lower bounds apply to every mixture in the indicated classes. The matching constructions account for all the rare parent and child pairs in a single observation. On average the cost per such pair is about $\frac12\log n$ nats to locate. Synchronizing its two integer discovery steps requires a further $\log n$ nats.

For restrictions imposed by independent random utilities, see [Joe](https://doi.org/10.1023/A:1010058117460) and [Turvey](https://arxiv.org/abs/2610.11895). [Huang](https://arxiv.org/abs/2611.01028) studies shared randomness when processors must generate the individual coordinates of a permutation. Here an observer first sorts the scores. Independent continuous identically distributed scores already produce the uniform permutation in this model.

## 2. A model with dependence only inside disjoint pairs

Here are the inputs from L. Write $V=\sum_i d_i$ for the sum of the vertex degrees and $L=\lceil\Lambda^{10}\rceil$ for the local horizon, distinguishing it from the paper **L**. Let $s_i$ be $d_i$ times the chance of no positive return to $i$ in the first $L$ steps starting there. Write
$$
 K=\lceil2\Lambda/d\rceil,\quad a=-\log\rho,\quad
 m=\Lambda/(2a),\quad \mu_j=n\rho^j,\quad
 \lambda_j=1/j-1/(j^2d).
$$
Given $R\ge1$ with $\rho R=O(1)$, take $N=\lfloor Vt\rfloor$ as in L(4), where
$$
 \sum_{j=1}^K \mu_j e^{-\lambda_j t}=R,\qquad
 q_i=(1-s_i/V)^N.
 \tag{5}
$$
A label survives if still undiscovered at step $N$. A suffix contains just the discoveries strictly after $N$, with their exact steps.

Use the graph event and the retained sets $S,P_0,B_0$ of L, Sections 2–4. These are vertex sets. For each parent $p\in P_0$ there is a paired leaf $y(p)\in S$, its only child. The two labels lie at the tip of a pendant tree attached to the high graph by a single edge. Parent depths are measured from the outside root in that graph. Distinct pairs belong to distinct low components. In $B_0$ there are disjoint pairs of sibling leaves. These and the parent pairs are the only shared low components among the retained labels. In particular the leaf sets of the two kinds are disjoint.

By L(8)–(13),
$$
\begin{gathered}
 \sum_{i\in S}q_i\sim R,\qquad
 \sum_{p\in P_0}q_p=\rho R+o(1),\qquad \sum_{i\in B_0}q_i=O(1),\\
 \max_i q_i\le n^{-1/12},\quad
 \max_{p\in P_0}q_p/q_{y(p)}=o(1),\qquad
 1/(2K)\le s_i\le d_i\le10\Lambda,\quad V\asymp nd .
 \tag{6}
\end{gathered}
$$
We will keep only the parents with depth $j=m(1+o(1))$ for the synchronizations. More precisely we can take a shrinking deterministic window about $m$ in relative depth, and denote the corresponding subset by $P'$, such that
$$
 |P'|\le n^{1/2+o(1)},\qquad
 \max_{p\in P'}q_p\le n^{-1/2+o(1)},\qquad
 \sum_{p\in P_0\setminus P'}q_p=o(1).
 \tag{7}
$$
For a fixed relative window of half-width $\beta>0$, the count in it has expectation at most $K n^{1/2+\beta/2+o(1)}$ by L(14). Outside the window the weighted sum tends to zero by L(6), (9), (14). Within the window L(8)–(9) and $t\sim\Lambda^2/(4a)$ give the bound $n^{-1/(2(1+\beta))+o(1)}$. Apply Markov's inequality and let $\beta$ decrease sufficiently slowly. All uses of subpolynomial factors in the proof can equivalently take a sufficiently small fixed window for any prescribed slack in the exponents.


### Sampling the suffix

For now keep all parents. Form a random subset $A\subset P_0$ by including each $p$ independently with probability $q_p$. Use the following rules, independently between disjoint pairs and singletons.

* For $p\in A$, set the time of $p$ to $N+G_p$, where $G_p$ is geometric on the positive integers with parameter $s_p/V$. Set the time of $y(p)$ to the time of $p$ plus $D_p$. Draw $D_p$ independently as the minimum of $L$ and the hitting time of $y(p)$ in an ordinary walk started at $p$.
* For $p\notin A$, omit $p$. Keep $y(p)$ with probability
$$
 (q_{y(p)}-q_p)/(1-q_p).
$$
* For every other label in $S\cup B_0$, keep it with probability $q_i$. Give each label retained by these last two rules time $N+G_i$, with independent geometric delays of parameters $s_i/V$.

Omit all other labels. Sort the retained labels in decreasing time, using the given tie rule. In this model the number of surviving parents is asymptotically Poisson,
$$
 d_{\rm TV}\big(\mathcal L(|A|),\operatorname{Pois}(\rho R)\big)=o(1).
 \tag{8}
$$
Indeed independent Poisson variables with respective means $q_p$ couple to the parent indicators at total cost $O(\sum_p q_p^2)=o(1)$, and the means sum to $\rho R+o(1)$.

**Lemma 3.** For (5), the model suffix including steps is within $o(1)$ in total variation of the actual suffix, uniformly in the start. The law of the model may also be conditioned on $A\subset P'$ at cost $o(1)$.

**Proof.** The surviving set has exactly the law of $U^*$ in L(22). For each pair the two inclusion probabilities are $q_p,q_{y(p)}$ and the parent implies the child. Equivalently sample the child first as done in L. Thus L(22) proves the assertion about the set from stationarity. The arbitrary-start and short-interval arguments of L, Section 7 apply here as well. For clarity, ignoring an initial $L$ steps and starting afresh changes the suffix with probability at most $O((L+1)\max q_i)$ by the singleton survival bound. The state at this restart can be coupled to stationarity at cost $o(1)$. The shifted cutoff $N-L$ changes the model set law by $o(1)$, since on each pair the three atom masses are
$$
 1-q_{y(p)},\qquad q_{y(p)}-q_p,\qquad q_p
$$
and each $q_i$ changes by relative $O(L\max d_i/V)$. Summing the changes suffices by (6).

Discard histories with more than $(R+1)\Lambda$ survivors, or any simultaneous surviving siblings in $B_0$. This costs $o(1)$ by (6) and the model set law. For each surviving parent remove its child temporarily from the list of targets. The resulting targets are in distinct low components. From any fresh stationary state the discovery steps of these targets alone can be coupled to independent geometric delays, as in L, Section 7. We detail the extra requirement of recording the delays at the paired children.

First ignore the $L$ steps after the cutoff. This costs $o(1)$ on average in the walk, by subtracting the two singleton survival probabilities at the ends of the interval as in L, Section 7. For the model the chance of any target in these steps is $O((R+1)\Lambda L\max d_i/V)=o(1)$. A paired child could be seen in this interval only after its parent. The state after the interval can be replaced by a fresh stationary state by L(7), without conditioning on absence of discoveries in those steps.

Couple successive discoveries among the targets up to step
$$
 M=\lceil100K\Lambda V\rceil .
 \tag{9}
$$
In each gap, use the conditional probabilities of L(20) for the remaining targets, with no initial killed set. The long-gap probabilities for each remaining target are $(s_i+O(n^{-\Omega(1)}))/V$ by L(21), where the exponent is fixed and positive. In the first $L$ steps the probability of any hit is polynomially small by L(16), (19), except for initial states of negligible probability under stationarity. These estimates allow sequential coupling of each next discovery time and label with a race of independent geometrics. The total error is $o(1)$, since the number of short parts is $n^{o(1)}$, the horizon is $n^{1+o(1)}$, and the per-step probability of a tie in the geometric races is at most $n^{-2+o(1)}$.

When the next target hit is a paired parent $p$, interrupt this procedure immediately at the hit. Sample the next $2L$ steps of the actual walk from $p$ afresh. Use the first $L$ to generate $D_p$ for the model. There is probability $o(1)$, uniformly in $p$, of failing to hit $y(p)$ by $L$. In fact for parent depth $j$ the chance of reaching the outside root before $y(p)$ is $1/(j+1)$, by the linear harmonic function on the root path extended constantly along side branches. The expected time to either boundary is $O((K+1)^2)$ by the commute time bound in the tree including the outside root, all of whose other edges can be suppressed up to that boundary. Markov's inequality and $j\asymp m\to\infty$ suffice.

The chance of a different remaining target in these $2L$ steps is polynomially small, by L(16) for the first $L$ and ordinary mixing for each later step from $p$. The independent races also miss the remaining targets in this time except with probability $n^{-1+o(1)}$. Use the second $L$ steps to restart at stationarity, with error $o(1)$ even conditional on the first $L$ steps. No absence of discoveries is imposed in making this replacement. Hits in the interval are charged to the coupling error separately. Resume the gap procedure with the remaining targets. The independent geometric residuals are fresh by memorylessness. The independent construction can be generated online this way, since no unused future target times are exposed before an interruption.

Only $|A|$ interruptions are needed, and this number is tight by (8). All errors therefore tend to zero. More explicitly one can first restrict to any fixed upper bound on $|A|$, then let that bound increase. Both laws have all target times below $M-2L$ except with probability $o(1)$ by (6) and L(7)–(9). A child of a surviving parent could not have been discovered before that parent. This gives the timed suffix coupling. Finally (7) bounds the cost of excluding the other parents. $\square$

### From suffixes to the last $r$ labels

When $r\rho\to\lambda\in(0,\infty)$, we may use two values
$$
 R_+=(1+\varepsilon_n)r,\qquad R_-=(1-\varepsilon_n)r
 \tag{10}
$$
with $\varepsilon_n\downarrow0$ sufficiently slowly. With probability tending to one the plus suffix contains **at least** $r$ entries and the minus suffix contains **at most** $r$. Indeed the number of survivors divided by $R$ tends to one in probability by L, Theorem 2. To obtain both assertions choose successively fixed $\varepsilon>0$ decreasing to zero and use a diagonal sequence. The estimates are uniform in $x$. The same conclusion holds in the models by Lemma 3. All parameters, sets and suffixes relative to the two different cuts can be used separately. No joint coupling of the two cuts is required.


## 3. Building the mixtures

Suppose first that $r\rho\to\lambda\in(0,\infty)$. Use the plus cut of (10) and condition the model on $A\subset P'$. A label omitted by the model will be given score zero. Since the suffix contains enough labels with probability tending to one, the largest $r$ scores give the required observation up to $o(1)$ in total variation.

**Lemma 4.** In each format there is a mixture giving error $o(1)$ whose auxiliary variable can be written as $(J,U)$, with
$$
\begin{gathered}
 d_{\rm TV}(\mathcal L(J),\operatorname{Pois}(\lambda))=o(1),\qquad
 \mathbb E J=\lambda+o(1),\qquad \mathbb E J^2=O(1),\\
 \#\{u:\Pr(J=j,U=u)>0\}\le n^{(c+o(1))j}\qquad(j\ge0).
 \tag{11}
\end{gathered}
$$
The error in the exponent is independent of $j$.

**Proof.** Use $J=|A|$. Given that $A\subset P'$, the indicators in $P'$ are still independent with the original probabilities. The distribution and moment estimates follow from (6)–(8). The information in $U$ will first specify $A$, with at most $n^{(1/2+o(1))j}$ choices for $j$ parents by (7).

For the steps observation also include the time of every $p\in A$, capped at $M$ as in (9). The cap changes the model with probability $o(1)$ by the geometric tail bound. Conditional on $A$ and those times, use the stated parent times as constants, and give each forced child the corresponding time plus its independent $D_p$. All other scores are independent using the stated rules conditioned on $A$. This costs a factor at most $M^j=n^{(1+o(1))j}$, proving (11) for this case.

For the order or the set it suffices to record each parent time up to a bin of length
$$
 B=\left\lfloor\frac{n}{(R+1)^3\Lambda^{10}}\right\rfloor=n^{1-o(1)}.
$$
Use consecutive bins starting at $N+1$ and containing the times up to $M$, extending the last bin to full length. For each $p\in A$ assign $p$ the first score of its bin and $y(p)$ that score plus one. The number of choices per pair is at most $1+M/B=n^{o(1)}$. Given $A$ and these bins, the other scores can still be drawn independently.

To check the order, consider all positive target times before the binning, excluding the forced children and initially without capping. Conditional on the set, these are independent with point masses bounded by $\max_i d_i/V$. Except with probability $o(1)$ their number is at most $(R+1)\Lambda$ and all lie below $M$. The chance of any two being within $2B+2L$ of one another on this size event is at most
$$
 (R+1)^2\Lambda^2(4B+4L+1)\max_i d_i/V=o(1).
$$
If none are this close, binning keeps every relative order, including that within each pair as the child has a strictly later score. This proves the claim. $\square$

For $k\ge1$ and $\alpha>ck$, use the components with $J\le k$ and put any leftover mass on one of them. There are at most $n^{ck+o(1)}$ components. For $k=0$ this takes just one component. In each case the error is at most $T_{k+1}(\lambda)+o(1)$. If $r\rho\to0$ use the single independent geometric law of L, Theorem 1. These facts and the trivial upper bound one suffice for all the upper bounds on $\delta_h$.

## 4. A lower bound for arbitrary score laws

Here we use no regularity of the scores. The main point is to control how many different parent identities, or parent identities together with times, one independent law can use to produce paired discoveries.

### A deterministic threshold

Fix one component of a proposed mixture. Use the lexicographic scores $(T_i,-i)$, where $T_i$ is the random score of vertex $i$. There is a deterministic cut in this ordered space such that the indicators $B_i$ of being above the cut satisfy
$$
 2r\le\sum_i\Pr(B_i=1)\le2r+1.
 \tag{12}
$$
Here $r\to\infty$ and $r=n^{o(1)}$, so $2r+1<n$ eventually. To see this take an upper quantile of the sum of the $n$ score measures at tail mass $2r$. Include labels tied at that threshold in the fixed priority order until reaching the requested mass. The last increment is at most one. Pairwise independence of the scores suffices to make these indicators pairwise independent, so their sum has variance at most $2r+1$. The selected $r$ labels all satisfy $B_i=1$ with probability $1-o(1)$, uniformly over the score laws, by Chebyshev's inequality.

### Heavy possibilities in one component

Take a minus cut from (10). A **record** in the set and order cases is a parent $p\in P'$ for which both $p$ and $y(p)$ are selected. In the steps case additionally require that the reported child time exceeds the parent time by between one and $L$ steps, and record $(p,t)$ with $t$ the parent time. These are observable tests on the final $r$ entries in the respective formats. They do not require observing which entries belong to the suffix.

For any fixed $\gamma>0$ call a parent heavy in this score component if $\Pr(B_p=1)>n^{-\gamma}$, in the set and order cases. For steps call $(p,t)$ heavy if $\Pr(B_p=1,T_p=t)>n^{-\gamma}$. In either case there are at most
$$
 (2r+1)n^\gamma
 \tag{13}
$$
heavy possibilities. With probability $1-o(1)$ **all** records produced by this component are heavy. Indeed restrict to the envelope of (12). The sum of the probabilities for light parent and child pairs in that envelope is bounded for the first two formats by
$$
 n^{-\gamma}\sum_p \Pr(B_{y(p)}=1).
$$
For the steps case, fix a child score and indicator. At most $L$ light parent times can give a record with that child score. By independence this costs at most $Ln^{-\gamma}$ times the chance of the child indicator. Summing gives the same bound with factor $L$. Each bound uses only pairwise independence. Both errors are $o(1)$ by (12) since the paired leaves are distinct and $r=n^{o(1)}$. We have bounded the **unconditional** probabilities of light pairs in the envelope, without conditioning on the number above the cut.


### The competing law spreads records over many possibilities

In the model of Lemma 3 at the minus cut, use the records of the parents in $A\cap P'$ with their forced children. Before truncation, the probability of any specified collection of $j$ such records with distinct parents, for fixed $j$, is bounded above by
$$
 n^{-(c-o(1))j}.
 \tag{14}
$$
For labels use the independence and the bound on each $q_p$ in (7). For steps the time of each included parent has point masses at most $10\Lambda/V=n^{-1+o(1)}$, independently between parents. The child delay is between one and $L$ by construction.

Let $\mathcal Z_0$ be any collection of components of a candidate mixture, of cardinality at most $n^{cj-\delta}$ for fixed $0<\delta<cj$. Form the collection $\mathcal H$ of all $j$-tuples of heavy possibilities with distinct parents drawn from the heavy possibilities of **one common component** in $\mathcal Z_0$, taking the union over these components. For $\gamma<\delta/(2j)$, (13) gives
$$
 |\mathcal H|\le n^{cj-\delta}\big((2r+1)n^\gamma\big)^j.
$$
By (14) the minus model contains any of these tuples among its forced records with probability $o(1)$ in total. On the other hand it has at least $j$ forced records from $P'$ with probability $T_j(\lambda)+o(1)$ by (7), (8). With probability tending to one the actual last $r$ entries include the entire minus suffix in the coupling of Lemma 3. Hence the actual observation has probability at least $T_j(\lambda)-o(1)$ of displaying **some tuple of $j$ records outside $\mathcal H$**. This event is observable even for the unordered set without times.

In the entire candidate mixture its probability is at most $\Pr(Z\notin\mathcal Z_0)+o(1)$, by the uniform one-component bound. Thus if the approximation has error $e$,
$$
 \Pr(Z\notin\mathcal Z_0)\ge T_j(\lambda)-e-o(1)
 \qquad(|\mathcal Z_0|\le n^{cj-\delta}).
 \tag{15}
$$
In this comparison the error of Lemma 3 is paid just once, after union over all proposed tuples. It is independent of the candidate scores and their number of components.

Taking all $h$ components in (15) with $j=k+1$ proves the lower bound of (2) whenever the exponent is strictly below $c(k+1)$. At a positive boundary $ck$, use also the upper bound with $k-1$ in Section 3.

### Larger and varying ranks

For $r=n^{o(1)}$ and $r\rho\to\infty$ take a minus suffix with $R=C/\rho$ for any fixed $C>0$. It has size at most $r$ with probability tending to one by L, Theorem 2. The proof of (15) therefore applies with $T_j(C)$. Let $C$ increase to obtain the bound with $T_j(+\infty)$. In the order and steps formats we can also project any longer list to its first $\lfloor C/\rho\rfloor$ entries. This takes every candidate into the same class for the smaller observation and cannot increase the total variation distance. Thus the lower bounds extend to arbitrary larger ranks in these two formats. A projection of this kind is unavailable for sets, for which $r=n$ would in fact give a deterministic answer.

Finally, passage to subsequences on which $r\rho$ has a limit in $[0,\infty]$ proves Theorem 1 for the asserted ranges. One can take the errors simultaneously in all starts, since the score estimates are uniform in the candidate mixture and all walk comparisons used above are uniform in $x$.

## 5. Entropy of the mixing variable

Fix $\lambda\in(0,\infty)$ first. For a countable mixing law write $p_z=\Pr(Z=z)$ and
$$
 I=-\log p_Z\,/\,\log n .
$$
For any fixed $0<\delta<c$ there are at most $n^{cj-\delta}$ components with $p_z\ge n^{-cj+\delta}$. Use these in (15). For any fixed positive integer $J_0$,
$$
\begin{aligned}
 \mathbb E I
 &\ge (c-\delta)\sum_{j=1}^{J_0}\Pr(I>cj-\delta)\\
 &\ge (c-\delta)\sum_{j=1}^{J_0}\big(T_j(\lambda)-e\big)_+-o(1).
\end{aligned}
 \tag{16}
$$
For the first inequality integrate the tail probability over consecutive intervals ending at $cj-\delta$. Take $\delta$ small and $J_0$ large. This gives the lower bounds of Theorem 2, since $\mathbb E I=H(Z)/\log n$ and $\sum_{j\ge1}T_j(\lambda)=\lambda$. For $\lambda=+\infty$ the lower bound diverges by the last part of Section 4.

For the upper bound take the mixture of Lemma 4. Its entropy is at most
$$
 H(J)+(c+o(1))\,\mathbb EJ\log n
$$
by (11). Here $H(J)=O(1)$ by comparison to a geometric law of mean one, giving $H(J)\le(1+\mathbb E J)\log 2$ by nonnegativity of relative entropy. This proves the vanishing-error upper bound.

For fixed positive $\epsilon<1$, choose a deterministic $e_n\downarrow0$ such that the error of Lemma 4 is at most $e_n$ with high probability over the graph, uniformly in the starting vertex. On those graphs discard mass $b_n=\epsilon-e_n$ for large $n$, taking the largest values of $J$ first and splitting the boundary mass if necessary. Give it to one fixed component with $J=0$. This changes the mixture law by at most $b_n$ in total variation. The new variable $J'$ has
$$
 \Pr(J'\ge j)=\big(\Pr(J\ge j)-b_n\big)_+
 \quad (j\ge1).
$$
The number of possibilities given $J'$ still satisfies (11), and $H(J')=O(1)$. The second moment bound gives a uniform upper bound $O(1/J_0)$ on the sum of the tails beyond $J_0$. Thus
$$
 \mathbb E J'=\sum_{j\ge1}\big(T_j(\lambda)-\epsilon\big)_++o(1).
$$
The resulting error is at most $\epsilon$, proving (4). On any exceptional graphs one may always implement the actual observation by a countable mixture of point masses, which suffices for the in-probability statement. For $\lambda=0$ the single law in (3) gives both upper bounds on typical graphs, and the lower bounds are zero. All constructions used full conditional independence and the lower bounds used only pairwise independence. This proves the stated extension and finishes the proof. $\square$


## 6. Attainment for finite graphs

The infima defining $\delta_h$ and $C_\epsilon$ are attained for each fixed graph. We include the argument to clarify the role of arbitrary score distributions.

For sets and orders, within one component use lexicographic scores $Y_i=(T_i,-i)$ and let $\nu$ be the average of their marginal laws. Replace each $Y_i$ by $\nu((-\infty,Y_i))+U_i\nu(\{Y_i\})$, with independent uniform $U_i$ on $[0,1]$ independent of the scores. The average marginal is now uniform, by splitting each atom across its interval of cumulative mass. Equivalently test any initial segment at its quantile under $\nu$. Every individual marginal is atomless and there are almost surely no ties by pairwise independence. The transform preserves the order. The joint laws on the compact cube having this average marginal and the specified independence are closed under weak convergence. Ranking is continuous away from ties, giving compactness of the possible observation laws.

For steps add one point $\infty$ to compactify the nonnegative integers. The independence conditions persist under weak limits. Each specified finite timed output is a closed and open event, since every score is then bounded by its largest reported time. Hence the overlap with the target law, the sum over finite outputs of the smaller of the two masses, is continuous by domination by the target. Replacing every infinite score by zero after optimization preserves independence and cannot reduce overlap. These arguments and compactness of the simplex of mixture weights establish attainment for at most $h$ components.

Finally a finite-entropy exact mixture exists by mixing over deterministic observations. The cover time has a geometric block tail on a fixed connected graph, since a spanning tree tour can be followed from any state with positive probability. Given cover time $s$ there are at most $n^r(s+1)^r$ reports. In a minimizing sequence for $C_\epsilon$ sort the weights in decreasing order. For entropy bounded by $B$, the mass after slot $h$ is at most $B/\log(h+1)$. A diagonal subsequence therefore gives convergence of weights in sum of absolute differences and simultaneous weak limits of all component laws as above. Overlap passes to the limit by the tail bound. Entropy is lower semicontinuous by Fatou's lemma, and replacing infinite scores as before gives an admissible minimizer.

## 7. Finite checks

The [verification script](verify_mixtures.py) tests the finite comparisons separately from the asymptotic graph estimates.

* Enumerate three rational parent and child laws, including equal marginal survival probabilities. Check both the child-first construction and the mixture conditional on the parent time.
* Take 16 pairwise independent scores $a+ib$ modulo 17 with $a,b$ independent uniform residues, $0\le i<16$. For any two indices, the pair runs through all 289 values exactly once. Use four coordinatewise recodings including ties. For seven ranks and four thresholds for heavy possibilities, check (12)–(13) and the light-record bound, with and without a time test.
* Verify the order after binning in 216 separated examples with two forced pairs. Check 1,188 individual tail identities after discarding upper mass from a finite count distribution.

Run the following command in this directory to reproduce the [transcript](mixtures.txt).

~~~sh
python3 -ESB verify_mixtures.py | diff -u mixtures.txt -
~~~
