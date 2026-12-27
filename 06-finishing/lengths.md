# Lengths of the final pendant paths

**Research draft for independent review.** Let $H$ have the law of $G(n,p)$ conditioned on connectivity. Suppose
$$
 \Lambda=\log n,\qquad
 M\log\Lambda\le d=np=o(\Lambda)
 \tag{1}
$$
for a sufficiently large absolute constant $M$. We use [the pruning argument](pruned-recovery.md), abbreviated **P**, with the changes for a [fixed multiple of the iterated logarithm](constant-loglog.md). In particular the result also holds in the original range $d/\log\Lambda\to\infty$ of P. We derive a common formula for the last few discoveries, including the individual labels and the effect of the integer lattice on their pendant lengths.

## 1. A product approximation

Use the selected leaves $D_j$ of P, Section 3. Each $i\in D_j$ is connected to a high root by a pendant path of $j$ edges with all interior degrees two. The path is separated from other low vertices in the sense of P. Put
$$
 a=d-\log d,\quad K=\lceil2\Lambda/d\rceil,\quad
 m=\frac{\Lambda}{2a},\quad A=\frac{a}{m}=\frac{2a^2}{\Lambda},
 \quad v=\operatorname{dist}(m,\mathbb Z).
$$
Here $m$ is the optimal real length $k_0$ of P. The maximum over integer lengths and the weights we use are
$$
\begin{gathered}
 T=\frac{\Lambda^2}{4a}-av^2,\qquad
 H_j=(j-m)^2-v^2,\qquad
 Z_n=\sum_{j=1}^K e^{-A H_j},\\
 \gamma_j=Z_n^{-1}e^{-A H_j},\qquad
 b_n=T+m\left(\log Z_n+\frac{a}{d}\right).
\end{gathered}
 \tag{2}
$$
The subtraction of $v^2$ keeps $Z_n\ge1$ even when the mass is concentrated on a single integer. With
$$
 J_n=\{1\le j\le K:\ |j/m-1|\le(\log\Lambda/\Lambda)^{1/4}+2/m\},
$$
define the following distribution $\sigma_H$ on labels. Choose a length $j$ according to $\gamma$ conditioned on $J_n$ and then choose a uniformly random member of $D_j$. With high conditional probability all these sets are nonempty by P(6).

Run simple random walk on $H$ from $x$, counting the starting label as visited. Write $I_l$ for the $l$-th last label discovered, $N_l$ for the number of jumps at its discovery and $V$ for the sum of the degrees. Thus $N_1$ is the cover time in jumps and $N_l>N_{l+1}$.

**Theorem.** For each fixed positive integer $r$, with high conditional probability over $H$, uniformly in $x$ the following coupling exists. Let $Y_1,\ldots,Y_r$ be independent with distribution $\sigma_H$. Independently choose mean-one exponential variables $E_1,\ldots,E_r$, mutually independent, and put $X_l=-\log(E_1+\cdots+E_l)$. Then for every fixed $\epsilon>0$,
$$
 \Pr\left(
 \exists\, l\le r:\quad
 I_l\ne Y_l\quad\text{or}\quad
 \left|\frac{N_l/V-b_n}{m}-X_l\right|>\epsilon
 \right)=o(1).
 \tag{3}
$$
In particular the joint law of the labels is approximated in total variation, and the normalized time vector approaches the ordered largest $r$ points of intensity $e^{-u}\,du$, independently of the label approximation. The time approximation is in probability under the coupling, allowing for the discrete jumps.

We give the proof first, followed by the three length regimes.

## 2. An integer saddle estimate

Recall the quantities of P, Section 12,
$$
 \mu_j=e^{\Lambda-ja},\quad
 \lambda_j=1/j-1/(j^2d),\quad
 \Psi(t)=\sum_{j=1}^K \mu_j e^{-\lambda_j t},\quad
 \Psi(B_n)=1,\qquad w_j=\mu_j e^{-\lambda_j B_n}.
$$
We claim
$$
 B_n=b_n+o(m),\qquad \sum_{j=1}^K |w_j-\gamma_j|=o(1),\qquad
 \sum_{j\notin J_n}\gamma_j=o(1).
 \tag{4}
$$
Indeed set $c_n=\log Z_n+a/d$. For bounded real $u$,
$$
 \log(\mu_j e^{-\lambda_j(b_n+mu)})
 =-\frac{m}{j}A H_j-\frac{m}{j}(c_n+u)
   +\frac{b_n+mu}{j^2d}.
 \tag{5}
$$
This is an exact identity since $T-j(\Lambda-ja)=a H_j$. We show that on a central set of lengths the right side equals
$$
 -A H_j-\log Z_n-u+o(1)
 \tag{6}
$$
uniformly for bounded $u$, and both arrays have negligible total mass off that set. This also works if $m$ tends to infinity very slowly.

For $m\ge(\log\Lambda)^2$ take as central set $A H_j\le50\log\Lambda$. There
$$
 |j/m-1|\le O(1/m+\sqrt{\log\Lambda/\Lambda}).
$$
This is $o(1/\log\Lambda)$, and $0\le\log Z_n\le\log K$. Since $T=a(m^2-v^2)$, the last term of (5) is $a/d+o(1)$. These facts give (6). For $m<(\log\Lambda)^2$ use instead $A H_j\le\sqrt m$. Now $A\ge\Lambda/(2(\log\Lambda)^4)$. Outside the two integers $\lfloor m\rfloor,\lfloor m\rfloor+1$ we have $H_j\ge1$, so $Z_n\le2+o(1)$ and only those two lengths can be central. For them $|m/j-1|=O(1/m)$, giving (6) again on the central set. Both choices of central set lie inside $J_n$ eventually.

For $j<K/32$ the terms in (5), after exponentiation, sum to $o(1)$ by $\lambda_j(b_n+mu)\ge3\Lambda$ as in P(23). For $j\ge K/32$ we have $m/j\ge1/5$ eventually, the last term in (5) is bounded uniformly and $c_n\ge0$. Thus the exponentials of (5) and (6) are both bounded by $O(e^{-A H_j/5})$ there. In the first case this costs $O(K\Lambda^{-10})$ in the tail. In the second it costs $O(Ke^{-A/5}+e^{-\sqrt m/5})$, allowing for at most one discarded nearest length. The same tail bounds for the exponentials of (6) also cover $j<K/32$ by their definition.

It follows that $\Psi(b_n+mu)=e^{-u}+o(1)$ uniformly on compact intervals and that the total mass of $\gamma$ off the central set tends to zero. Strict monotonicity gives the first relation of (4). Using (5)–(6) at $u=(B_n-b_n)/m$ proves the remaining assertions.

## 3. The endpoint intensities

On the typical graphs of P write $D=\bigcup_{j=1}^K D_j$ and use $r_i$ for the lowest killing rate at the singleton $i$ in the continuous-time walk of jump rate $V$. For each fixed $L>0$ we have
$$
 \sum_{i\in D}\int_{-L}^{\infty}
 \left|
 m r_i e^{-r_i(b_n+mu)}-\sigma_H(i)e^{-u}
 \right|\,du=o(1).
 \tag{7}
$$
First consider $j\in J_n$. P(16) gives
$$
 \sup_{i\in D_j}|m r_i-1|=o(1),\qquad
 (r_i-\lambda_j)b_n=
 \frac{b_n}{j^2d}\left(1-\frac{d}{d_{b(i)}}\right)+O(1/d),
$$
where $b(i)$ is the high root. The last expression is uniformly bounded since $d_{b(i)}\ge\alpha d$. It tends to zero uniformly outside $o(\mu_j)$ exceptional labels at each length, by the root estimate of P, Section 12 or its fixed-multiple replacement. Since $|D_j|\sim\mu_j$ uniformly there, this implies
$$
 \sum_{j\in J_n}\sum_{i\in D_j}
 \left|e^{-r_i b_n}-\frac{\mu_j e^{-\lambda_j b_n}}{|D_j|}\right|=o(1).
$$
Here the total of the reference weights is at most $\Psi(b_n)=1+o(1)$. By (5)–(6) those reference weights, after grouping by length, are within $o(1)$ in absolute sum of $\gamma$ conditioned on $J_n$. On $[-L,\infty)$ the densities $m r_i e^{-m r_i u}$ converge to $e^{-u}$ in absolute integral uniformly for these lengths, by uniform convergence on compact intervals and the tail bound $2e^{-u/2}$ for $u\ge0$. These estimates imply (7) on $J_n$.

For the other lengths, the sum of the first integrals in (7) is
$$
 \sum_{j\notin J_n}\sum_{i\in D_j}e^{-r_i(b_n-mL)}=o(1)
$$
by the negligible-tail estimate in P, Section 12. Indeed $b_n-mL$ is between $t_-$ and $t_+$ for large $n$. There is no reference mass there. This proves (7).

## 4. The last labels and their times

We use a coupling for first discoveries, retaining the labels throughout. Work in continuous time first. Remove from $D$ any leaf within $\delta$-distance less than $3h$ of $x$, in the distance of P. There is at most one by separation. Call the remaining set $S$. Every label outside $S$ has been seen by $t_-$ with probability $1-o(1)$ by P(26) and the singleton bound P(11) for the possible extra omitted leaf. For that leaf $r_i\ge1/(2K)$ gives $e^{-r_i t_-}=e^{-\Omega(\Lambda)}$. This also shows that (7) holds with the first density set to zero for the omitted leaf.

By P, Section 7 and F, Section 6 of [the forest argument](forest-recovery.md), couple the first discovery times $\tau_i$ of $i\in S$ with independent exponential clocks $T_i$ of respective rates $r_i$. Explicitly use the independent mean-one thresholds for cumulative discovery rates, and divide each threshold by $r_i$ to obtain $T_i$. Until discovery or $t_{\max}$ the discrepancy between the cumulative rate and $r_i t$ is at most $\varepsilon_n=o(1)$ simultaneously for all these labels. This bound holds for every history. Since $t_{\max}=10K\Lambda$ and $r_i\ge1/(2K)$,
$$
 \Pr(\max_{i\in S}T_i>t_{\max}-1)
 \le n e^{-(t_{\max}-1)/(2K)}=o(1).
$$
We may take $\varepsilon_n=o(1/K)$ by P, Section 7 and its fixed-multiple refinement. On the complementary event each threshold is attained by $t_{\max}$. Evaluating at discovery gives
$$
 \max_{i\in S}|\tau_i-T_i|\le2K\varepsilon_n=o(m).
 \tag{8}
$$
The coupling of the observed history can be extended to a full walk by its conditional law given that history. Equivalently all estimates on events involving the remaining labels can be applied to the marginal walk.

### Independent clocks as a finite point process

Consider the marked points $((T_i-b_n)/m,i)$ with first coordinate at least $-L$. Each label contributes a point with probability $q_i=e^{-r_i(b_n-mL)}$. We have $\max_i q_i=e^{-\Omega(\Lambda)}$ in the sense of an upper bound, and $\sum_i q_i=e^L+o(1)$ by (7). Replace each independent Bernoulli count by an independent Poisson count of mean $q_i$, and give its points independent times with the same conditional density as before. This changes the point configuration with probability at most $O(\sum_i q_i^2)=o(1)$ under a coupling. Indeed at each label the discrepancies in the probabilities of zero, one and more than one are $O(q_i^2)$, and a single point can be shared on a common count of one.

The resulting intensity at label $i$ is $m r_i e^{-r_i(b_n+mu)}\,du$. By (7) this process can be coupled to the Poisson process of intensity $\sigma_H(i)e^{-u}\,du$ with discrepancy probability $o(1)$. Take the pointwise minimum intensity in common and use independent extra Poisson processes for the remaining intensities. Their expected total count is bounded by (7). These finite-measure constructions follow directly by sampling a Poisson count of the total mass and then independent points according to the normalized measure. Splitting such a sample into disjoint regions gives independent Poisson counts by the multinomial formula.

In the reference process the labels are independent samples from $\sigma_H$ independent of the times. Under $v=e^{-u}$ the times become the increasing points of a unit-rate Poisson process on $(0,e^L]$. Its first $r$ points, when present, are the first $r$ partial sums of independent mean-one exponentials by the independent increments and the no-point probability $e^{-s}$ in an interval of length $s$. Extend the process past $e^L$ independently. The resulting first $r$ labels and transformed times give exactly the reference law of (3).

For fixed $L$ the chance that fewer than $r$ reference points exceed $-L+1$ is
$$
 e^{-e^{L-1}}\sum_{j=0}^{r-1}\frac{e^{j(L-1)}}{j!}.
$$
This tends to zero as $L\to\infty$. The finitely many reference times above $-L$ are almost surely distinct, so the probability that some gap is at most $4K\varepsilon_n/m$ tends to zero for each fixed $L$. On the remaining events, (8) preserves the largest $r$ labels and perturbs each of their normalized times by $o(1)$. Clocks below $-L$ cannot overtake a time above $-L+1$, and labels outside $S$ are seen by $t_-<b_n-mL$ except on an event of probability $o(1)$. This proves the continuous-time coupling assertion by first fixing $L$, then letting it tend to infinity. To obtain a single sequence of couplings one may let $L$ increase through positive integers sufficiently slowly for all the fixed-$L$ errors to vanish, uniformly in the starting point.

### Returning to jump counts

In the marginal walk, the jump chain and its independent holding times of mean $1/V$ give exactly the continuous-time process used above. With probability tending to one all discoveries occur by time $t_{\max}$ by the preceding estimates. By the Poisson variance bound there are at most $2Vt_{\max}$ jumps up to that time with high probability. For each $N_l$ condition on the jump chain. On $N_l\le2Vt_{\max}$, the corresponding continuous discovery time is a sum of $N_l$ holding times of conditional mean sum $N_l/V$ and variance at most $2t_{\max}/V=o(1)$. Chebyshev's inequality for the fixed number of indices proves (3). $\square$

## 5. Three regimes of the lengths

Let $J_l$ be the selected length of $I_l$, set to zero if the label is outside $D$. By (3) and (4), $(J_1,\ldots,J_r)$ is within $o(1)$ in total variation of $r$ independent draws from $\gamma$ in (2), jointly with the time approximation of (3). This gives the following consequences.

### Growing dispersion

If $d=o(\sqrt\Lambda)$ then $A\to0$. The variables $\sqrt{2A}(J_l-m)$ converge jointly to independent standard normals, independent of the limiting times. In this case
$$
 Z_n\sim\sqrt{\pi/A},\qquad
 b_n=T+m\left(\tfrac12\log(\pi/A)+a/d+o(1)\right).
$$
Indeed the sums after multiplication by $\sqrt A$ are Riemann sums for $e^{-x^2}$ with mesh $\sqrt A$. Both endpoints recede to infinity in absolute value since $\sqrt A\,m=\sqrt{\Lambda/2}$ and $K\sim4m$. The decreasing tails are bounded by the corresponding integrals and one mesh interval.

### Bounded positive dispersion

If $d/\sqrt\Lambda\to c\in(0,\infty)$ and $m-\lfloor m\rfloor\to\theta$ along a subsequence, the offsets $J_l-\lfloor m\rfloor$ converge jointly to independent samples on $\mathbb Z$ of masses proportional to
$$
 \exp[-2c^2(k-\theta)^2]\qquad(k\in\mathbb Z).
$$
This follows by summable domination in (2) since $A\to2c^2$.

### Two neighboring lengths

If $d/\sqrt\Lambda\to\infty$, put $q=\lfloor m\rfloor$ and $\xi=2A(m-q-1/2)$. The only two lengths needed are $q,q+1$, with probabilities
$$
 \frac{1}{1+e^\xi},\qquad \frac{1}{1+e^{-\xi}}
$$
up to absolute $o(1)$. Their reference ratio is exact. The omitted weights sum to $O(e^{-A})$ because at distance $k\ge1$ beyond the nearer end of this pair the increase in squared distance over $v^2$ is at least $k^2$. This also gives the transition law when $\xi$ stays bounded.

The product assertion concerns a fixed number of last discoveries. No growing number of labels or convergence rate uniform in that number is claimed.

## 6. Finite saddle checks

The [numerical checks](verify_lengths.py) solve the deterministic equation for $B_n$ in the shifted coordinate $(B_n-T)/m$. They compare $B_n$ with $b_n$ and the weights $w$ with $\gamma$ in each regime, including exact and near midpoints. Run `python3 -ESB verify_lengths.py` to reproduce the [table](lengths.txt). These checks use $\Lambda$ as a real parameter, without constructing a random graph. They address the saddle approximation alone.
