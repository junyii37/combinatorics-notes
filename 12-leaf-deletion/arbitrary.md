# Sharp short-distance asymptotics for all spiders

**Research draft.** A spider has a single hub and $r\ge3$ arms of arbitrary positive integer lengths $l_i$ with sum $N$. Repeatedly remove a uniformly random leaf until just one vertex survives. Take independent survivors $X,Y$ on the same tree and write
$$
D_k(T)=\Pr(d_T(X,Y)<k),\qquad C(T)=D_1(T).
$$

[Drake](https://mathoverflow.net/questions/519876) asked about extremality of the path. [Xiao Yichen, version 2](https://aixiv.online/abs/2612.10207) obtained counterexamples and matching order bounds for balanced spiders. The [balanced calculation](asymptotic.md) gives sharp upper bounds with explicit constants. We now prove that allowing **arbitrary** arm lengths gives exactly the same leading minimum. This is an asymptotic result. The [finite first counterexample](balanced.md) is proved minimal only under the balance restriction.

## 1. Result and scales

**Theorem.** For any sequence of integers $1\le k=o(\sqrt N)$ set
$$
A=2k-1,\qquad B=2k^2-2k+1,\qquad L=NA^2/B^2,\qquad
R=\left(\frac{3L}{8\log L}\right)^{1/3}.
$$
All logarithms are natural. Over all spiders with $N$ edges,
$$
\min_T D_k(T)\ \sim\ V=(3A^2 B)^{1/3}
                       \left(\frac{\log L}{N}\right)^{2/3}.
\tag{1}
$$
In particular $\min C(T)\sim 3^{1/3}(\log N/N)^{2/3}$. Balanced spiders with $r\sim R$ attain (1). In every asymptotically minimizing sequence, some $(1+o(1))R$ arms of lengths $(1+o(1))N/R$ contain all but $o(N)$ edges. Section 8 sharpens this concentration. Section 10 characterizes which total arm counts are possible. [Sections 11–13](profile.md) give a necessary and sufficient condition in terms of all the arm lengths and quantify the effect of exceptional arms.

Write $t_*=N/R$ and $\rho=\sqrt{2\log R/t_*}$. Here $L\asymp N/k^2\to\infty$ and $\log R\sim(\log L)/3$. Direct substitution gives
$$
B\rho^2\sim V/3,\qquad A\rho/R\sim 2V/3,\qquad
V\asymp(\log L/L)^{2/3}=o(k/\sqrt N).
\tag{2}
$$
By [the upper bound](asymptotic.md), it suffices to consider a sequence with $D_k(T)=O(V)$. Constants below may depend on the implicit constant here.

## 2. No arm can have large winning probability

Use the [independent clocks](note.md#1-a-positive-integral), writing $T_i$ for the time of the $l_i$-th ring on arm $i$, $S$ for the second largest time, $I$ for the label of the last arm and $D$ for its remaining length at $S$. Let $J$ be the survivor depth. Conditional on the history to this point, $J$ has law $\operatorname{Bin}(D,1/2)$. We keep the label $I$ even when $J=0$.

Let $\alpha_i=\Pr(I=i)$, $M_i=\max_{j\ne i}T_j$ and $m_i=\max_{j\ne i}l_j$. If $U_i$ is the count on arm $i$ at $M_i$, then $U_i$ conditional on $M_i$ is Poisson of mean $M_i$. On $I=i$ we have $D=l_i-U_i$. Since
$$
\mathbb E(M_i-m_i)^2\le\sum_{j\ne i}\mathbb E(T_j-l_j)^2\le N,
\qquad \mathbb E M_i\le N,
$$
it follows that $\mathbb E(U_i-m_i)^2\le2N$. The conditional binomial variance now gives
$$
\mathbb E\left[\mathbf1_{\{I=i\}}\big(2J-(l_i-m_i)\big)^2\right]\le 3N .
$$
Consequently an interval of $O(\sqrt{N/\alpha_i})$ consecutive depths carries joint mass at least $\alpha_i/2$ with label $i$. Partition it into intervals of $k$ consecutive depths. Two survivors with the same label in the same interval have distance less than $k$, including at depth zero. Cauchy–Schwarz gives
$$
D_k(T)\ \gtrsim\ \alpha_i^{5/2}\,k/\sqrt N .
$$
By (2) this yields the uniform initial estimate
$$
\max_i\alpha_i=O(L^{-1/15}(\log L)^{4/15}).
\tag{3}
$$

## 3. A common time before the last two completions

Put $b=\sqrt{\log L}$. Choose $t$ by $\Pr(\max_i T_i\le t)=e^{-b}$, possible by continuity and strict increase. Set $q_i=\Pr(T_i>t)=\Pr(\operatorname{Pois}(t)<l_i)$. If only arm $i$ is unfinished at $t$ it wins, so
$$
\alpha_i\ge q_i\prod_{j\ne i}(1-q_j)\ge e^{-b}q_i.
\tag{4}
$$
Hence $\max_i q_i\le L^{-1/15+o(1)}$ and $t\ge(\log L)/16$ eventually since $q_i\ge e^{-t}$. Also $\sum_i q_i\sim b$ by taking logarithms of the product. Thus
$$
\Pr(S<t)=e^{-b}\left(1+\sum_i\frac{q_i}{1-q_i}\right)=o(1).
\tag{5}
$$

We record a lower-tail estimate in a form that works even for $t$ much larger than $L$. For $0<y\le1/2$, if $l\ge t(1-y)$, then
$$
\log\Pr(\operatorname{Pois}(t)<l)\ge
-t\big[y+(1-y)\log(1-y)\big]-O(1+y\sqrt t).
\tag{6}
$$
Indeed sum $\lfloor\sqrt t\rfloor$ masses immediately below $\lfloor t(1-y)\rfloor$. Stirling's formula at each index $j$ gives
$-t+j-j\log(j/t)-\tfrac12\log t+O(1)$ for the log mass. The change in the first three terms across the window is $O(1+y\sqrt t)$ by differentiation. The number of terms cancels the factor $t^{-1/2}$.

Set $\beta_0=\frac1{20}\sqrt{(\log L)/t}\le1/5$. Since $y+(1-y)\log(1-y)\le y^2$ on this range, applying (6) with $y=\beta_0$ contradicts the bound on $q_i$ if any $l_i\ge t(1-\beta_0)$. Therefore
$$
l_i<t(1-\beta_0)\qquad\text{for all }i.
\tag{7}
$$

## 4. An envelope for depths

For any subset of labels with $l_i\le t(1-\beta)$, $0<\beta<1$, restrict to those labels and $S\ge t$. We use **unnormalized** joint masses $p_{ij}=\Pr(I=i,S\ge t,J=j)$ on this set of labels and let $w_i=\sum_{j\ge0}p_{ij}$. Write $w=\sum_i w_i$.

Given $S=s\ge t,I=i$, the count on this arm has law $\operatorname{Pois}(s)$ conditioned to be below $l_i$. Thus successive probabilities of $D=d$ have ratio $(l_i-d)/s\le 1-\beta$, with zero past the support. In particular $D$ is stochastically dominated by a geometric variable on $\{1,2,\ldots\}$ with success probability $\beta$. This follows by summing the ratio inequality to bound successive tails. Binomial thinning preserves stochastic domination. Consequently each depth law with positive mass, divided by $w_i$, is stochastically dominated by the distribution
$$
z_0=\frac{\beta}{1+\beta},\qquad
z_j=\frac{2\beta}{(1+\beta)^2}
       \left(\frac{1-\beta}{1+\beta}\right)^{j-1}\quad(j\ge1).
\tag{8}
$$
Indeed substitute $(1+x)/2$ in the generating function of the geometric variable.

We also need monotonicity **at positive depths**. For any decreasing mass sequence $a_d$ on $d\ge1$, the thinned mass at $j\ge1$ is $2\mathbb E[a_{W_j}]$, where $W_j$ has law $2^{-d-1}\binom dj$ on $d\ge j$. This is the number of trials before the $(j+1)$-st success in fair coin tossing, so it increases stochastically with $j$. The same formula applies at zero if we extend $a_0=a_1$. This adds $a_1$ to the actual mass at zero, which is already at least $a_1/2$. Thus the thinned mass at one is at most three times the actual mass at zero. Averaging preserves both properties, so $p_{ij}$ decreases for $j\ge1$ and $p_{i1}\le3p_{i0}$. In particular
$$
\sum_i\sum_{0\le j<2k}p_{ij}
\ \le\ 12\sum_i\sum_{0\le j<k/2}p_{ij}
\ \le\ 12\sqrt{D_k(T)}=o(1).
\tag{9}
$$
For the first inequality one may replace $p_{i0}$ by $3p_{i0}$ to make the whole sequence decreasing. For the second, two depths below $k/2$ always give distance below $k$.

## 5. Locating the time scale

Use (7) with all labels and $\beta=\beta_0$, so $w=1-o(1)$ by (5). From (8) the probability under the envelope of depth less than $k/2$ is at least a constant times $\min(k\beta_0,1)$, by summing the geometric series. By (9) this gives $k\beta_0=O(\sqrt V)$. Hence
$$
t\gtrsim k^2\log L/V\asymp t_* .
\tag{10}
$$

The envelope also places at least half its mass at depths up to $\lceil 2/\beta_0\rceil$. Partition these depths into intervals of $k$ consecutive indices separately for each label. As in Section 2,
$$
D_k(T)\gtrsim k\beta_0\sum_i w_i^2 .
\tag{11}
$$
This uses $k\beta_0=o(1)$ and the fact that the joint events for different labels are disjoint, even at the hub.

Only lengths at least $(1-o(1))t$ need be kept. Indeed $t_*\gtrsim N^{2/3}$ by the definition of $R$ and $L\le N$. For $l_i<(1-t^{-1/4})t$ the usual Poisson bound gives $q_i\le\exp(-\sqrt t/2)$, by the exponential Markov inequality. Since $w_i\le q_i$ and there are at most $N$ labels, these short arms have total $w_i=o(1)$. There are at most $(1+o(1))N/t$ remaining arms. Cauchy–Schwarz in (11) yields
$$
V\gtrsim k\beta_0 t/N,\qquad
t\lesssim t_*,\qquad
\sum_i w_i^2=O(1/R),
\tag{12}
$$
using (2) and (10).

## 6. Sharpening the envelope on almost all of the mass

Fix $0<\epsilon<1/2$. Omit the short arms of Section 5, the labels with $w_i>R^{-1+\epsilon}$ and those with $\alpha_i>2w_i$. The second omission costs $O(R^{-\epsilon})$ in total $w_i$ by (12), and the third costs at most $\sum_i(\alpha_i-w_i)=o(1)$ by (5). Denote the number retained by $m$. Thus
$$
w=1-o(1),\qquad m\le(1+o(1))N/t,\qquad
q_i\le 2e^b R^{-1+\epsilon}=R^{-1+\epsilon+o(1)}
$$
on the retained set, by (4). Define
$$
\beta=(1-\epsilon)\sqrt{2\log R/t}.
$$
If any retained $l_i\ge t(1-\beta)$, (6) would imply
$q_i\ge R^{-(1-\epsilon)^2+o(1)}$ since $\beta=o(1)$ and $y+(1-y)\log(1-y)\sim y^2/2$. This contradicts the last bound, as $(1-\epsilon)^2<1-\epsilon$. Thus (8) applies with this sharper $\beta$ on the retained labels, and $k\beta=o(1)$ by (2), (10).

## 7. Two disjoint contributions

First count retained pairs whose depths sum to less than $k$. Stochastic domination gives a contribution at least
$$
w^2\sum_{j+h<k} z_j z_h=(1+o(1))B\beta^2.
\tag{13}
$$
Here $z_0\sim\beta$ and $z_j\sim 2\beta$ uniformly for $1\le j<k$. The three counts are one pair at the hub, $2(k-1)$ depth pairs with just one zero, and $(k-1)(k-2)/2$ positive depth pairs.

Next count same-arm pairs with **both** depths at least $k$ and with difference less than $k$. By monotonicity at positive depths, their contribution is at least
$$
A\sum_i\sum_{j\ge 2k}p_{ij}^2.
$$
Indeed for each $j\ge2k$ use $(j,j)$ and both orders of $(j,j-u)$ for $1\le u<k$. All these pairs are disjoint from (13).

To estimate this square sum use a decreasing test sequence $v_j=z_j$ for $j\ge1$ and $v_0=z_1$. By stochastic domination and (9),
$$
\sum_i\sum_{j\ge2k}p_{ij}z_j
\ge w\sum_{j\ge0}z_jv_j-o(\beta)
\ge (1-o(1))\beta .
$$
Here $\sup_j v_j=O(\beta)$ and $\sum_{j\ge1}z_j^2=\beta/(1+\beta)^2$ by (8). Cauchy–Schwarz with the same test sequence on all $m$ arms gives
$$
\sum_i\sum_{j\ge2k}p_{ij}^2\ge (1-o(1))\beta/m.
\tag{14}
$$

Combining (13)–(14) with $m\le(1+o(1))N/t$, and writing $x=t/t_*$, we have
$$
\frac{D_k(T)}{V}
\ge (1-o(1))\left(\frac{(1-\epsilon)^2}{3x}
                +\frac{2(1-\epsilon)\sqrt{x}}{3}\right).
\tag{15}
$$
By (10) and (12), $x$ stays in a compact subinterval of $(0,\infty)$. Send $\epsilon$ to zero after taking a subsequential limit. The function $(1/x+2\sqrt x)/3$ has unique minimum one at $x=1$. This proves (1), and near equality requires $t\sim t_*$.

For the last assertion of the theorem, let $m_0$ count **all** arms with $l_i\ge(1-t^{-1/4})t$, independently of $\epsilon$. We have $m\le m_0\le(1+o(1))N/t$. Using $m_0$ as the denominator in (14) shows that near equality forces $m_0\sim N/t$, since any fixed proportional deficit would strictly increase the second term in (15) for all sufficiently small $\epsilon$. These arms all have lengths between $(1-t^{-1/4})t$ and $t$ by (7), proving the claimed concentration of edges.

## 8. Stability at the scale of the surviving arm

In fact near equality forces a much narrower range of lengths after removing $o(N)$ edges in whole arms. There is a set of $(1+o(1))R$ arms containing $N-o(N)$ edges on which
$$
\max_{i,j}|l_i-l_j|=o(1/\rho).
\tag{16}
$$
To see this, let $H$ be the set of $m_0$ long arms from Section 7 and keep $p_{ij}$ for **all** $i\in H$ on $S\ge t$. Use (8) at parameter $\rho$ as a test sequence $z^*$. Stochastic domination is applied only with the parameter $\beta$ on retained labels. We claim
$$
\sum_{i\in H}\sum_{j\ge2k} p_{ij}^2\le(1+o(1))\rho/m_0,
\qquad
\sum_{i\in H}\sum_{j\ge2k}p_{ij}z^*_j\ge (1-o(1))\rho .
\tag{17}
$$
For the first inequality, use (13) on the retained labels and the disjoint same-arm bound on all of $H$. Using $t\sim t_*$ and (2), the normalized square sum has limit superior at most $[3-(1-\epsilon)^2]/2$ in units of $\rho/m_0$. Send $\epsilon$ to zero. For the second, test the retained labels against $v_0=z_1^*$ and $v_j=z_j^*$ for $j\ge1$. The argument of (14) now has the lower bound
$$
(1-o(1))\sum_{j\ge1} z_j z_j^*-o(\rho)
=(1-o(1))\,\frac{2\beta\rho}{(\beta+\rho)(1+\beta)(1+\rho)}-o(\rho).
$$
First $\beta/\rho\to1-\epsilon$, then send $\epsilon$ to zero. This proves (17).

Expanding the square gives
$$
\sum_{i\in H}\sum_{j\ge2k}(p_{ij}-z_j^*/m_0)^2=o(\rho/m_0).
$$
The corresponding sum of absolute differences up to depth $M/\rho$ tends to zero for each fixed $M$ by Cauchy–Schwarz. The mass below $2k$ is negligible by (9) and $k\rho=o(1)$. The comparison distribution has mass tending to $1-e^{-2M}$ up to $M/\rho$, so taking $M$ to infinity bounds the remaining tails of both distributions. Hence $\sum_{i\in H}|w_i-1/m_0|=o(1)$.

Let $a_i=\Pr(I=i,T_i\ge t)$. By (5) replacing $w_i$ by $a_i$ still gives total absolute error $o(1)$. Discarding $o(m_0)$ labels leaves $a_i=(1+o(1))/m_0$ uniformly, by Markov's inequality with a threshold tending to zero sufficiently slowly. For $l_i\ge l_j$ among these labels, the maximum-time density gives
$$
a_i=\int_t^\infty \frac{P_{l_i-1}(s)}{F_{l_i}(s)}
             \prod_h F_{l_h}(s)\,ds
\ \ge\ (1-\beta_0)^{-(l_i-l_j)}a_j,
$$
where $P_d(s)=e^{-s}s^d/d!$ and $F_l(s)=\Pr(\operatorname{Pois}(s)\ge l)$. Indeed $F_{l_i}\le F_{l_j}$, and each Poisson mass ratio is at least $t/l_i\ge(1-\beta_0)^{-1}$ by (7). Since $a_i/a_j\to1$ uniformly and $\beta_0\asymp\rho$, this proves (16). The discarded long arms have $o(N)$ edges in total.

## 9. One spider for a whole range of distance thresholds

[Xiao Yichen](https://aixiv.online/abs/2612.10207) proved a vanishing simultaneous ratio and determined its order in the balanced family. Here we give the leading constant over all spiders. For an integer $1\le K=o(\sqrt N)$ evaluate $A,B,L,R$ at $k=K$. Then
$$
\min_{T\ \mathrm{spider}}\ \max_{1\le k\le K}
\frac{D_k(T)}{D_k(P_{N+1})}
\ \sim\ 3^{1/3}\sqrt\pi\,\frac{(\log L)^{2/3}}{L^{1/6}} .
\tag{18}
$$
Indeed the difference of the two path survivors has law $\operatorname{Bin}(2N,1/2)-N$, by complementing the second binomial. Its masses for shifts of absolute value below $K$ are all $(1+o(1))/\sqrt{\pi N}$ by Stirling or by adjacent ratios starting at zero. This gives the lower bound in (18) using (1) just at $K$.

For the upper bound take a balanced spider with $r\sim R$. The [balanced distance formula](asymptotic.md#3-survivor-profile-and-distances) holds for every choice $k\le K$, hence uniformly in this range by taking a worst sequence. With $\gamma=\sqrt{2\log r/\lfloor N/r\rfloor}$, the ratio at $k$ is
$$
(1+o(1))\sqrt{\pi N}
\left(\frac{\gamma}{r}+\frac{2k^2-2k+1}{2k-1}\gamma^2\right).
$$
The last coefficient is $(2k-1+1/(2k-1))/2$, increasing with $k\ge1$. Thus the same spider attains the lower bound asymptotically for the maximum.

## 10. Prescribing the total number of arms

A sequence of arm counts $3\le r\le N$ permits spiders attaining (1) to relative error $o(1)$ if and only if
$$
r=o(N),\qquad \liminf_{N\to\infty} r/R\ge1 .
\tag{19}
$$
Necessity follows from the long arms of Section 7. Their number is asymptotic to $R$, and each remaining arm needs at least one edge.

Conversely, take $s=\min(r,\lfloor R\rfloor)\sim R$ and $m=r-s=o(N)$. Build a balanced core of $s$ arms and $N-m$ edges, then add $m$ arms of length one at the hub. The core attains (1) asymptotically because replacing $N$ by $N-m$ changes $L,R,V$ by factors $1+o(1)$. Couple the core clocks in the two trees. If all added arms finish before the second largest core completion time, the final remaining path and its survivor can be shared. With $c=\lfloor(N-m)/s\rfloor\asymp t_*$, the failure probability is at most
$$
s\Pr(\operatorname{Pois}(c/2)\ge c)+ m e^{-c/2}
\le s(e^{1/2}/2)^c + m e^{-c/2}=o(V).
$$
Indeed it suffices for no core arm to finish by $c/2$ and every added arm to have finished by then. Two independent copies of this coupling preserve $D_k$ up to $o(V)$ because the core distances are unchanged.
