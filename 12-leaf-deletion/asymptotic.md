# Sharp short-distance asymptotics for balanced spiders

**Research draft.** Delete a uniformly chosen leaf repeatedly until one vertex remains. Let $X,Y$ be independent survivors on the same tree. We write
$$
D_k(T)=\Pr(d_T(X,Y)<k),\qquad C(T)=D_1(T).
$$
[Drake's question](https://mathoverflow.net/questions/519876) asks whether the path uniquely minimizes these quantities. [Xiao Yichen, version 2](https://aixiv.online/abs/2612.10207) gives counterexamples and matching order bounds within the class of balanced spiders. Here we derive the leading constants and the asymptotically optimal number of arms. The [finite minimum-size calculation](balanced.md) is independent of this argument.

A balanced spider has $r\ge3$ arms of lengths $c$ or $c+1$, with $c=\lfloor N/r\rfloor$ for $N$ **edges**. All logarithms are natural.

## 1. Statement

**Theorem.** Take any integer sequence $1\le k=o(\sqrt N)$. Put
$$
A=2k-1,\qquad B=2k^2-2k+1,\qquad L=NA^2/B^2.
$$
Then $L\to\infty$, and over balanced spiders with $N$ edges,
$$
\min_T D_k(T)\ \sim\ (3A^2 B)^{1/3}
              \left(\frac{\log L}{N}\right)^{2/3}.
\tag{1}
$$
A sequence attains this minimum to relative error $o(1)$ if and only if
$$
r\sim r_0=\left(\frac{3L}{8\log L}\right)^{1/3}.
\tag{2}
$$

For collisions this specializes to
$$
\min C(T)\sim 3^{1/3}\left(\frac{\log N}{N}\right)^{2/3},
\qquad r\sim\left(\frac{3N}{8\log N}\right)^{1/3}.
$$
At the optimum one third of the leading collision probability comes from the hub and two thirds from pairs on the same open arm. The constants here concern balanced spiders. The optimization over arbitrary trees is a separate problem.

## 2. The last unfinished arm

Use the [Poisson representation](note.md#1-a-positive-integral). Arm $i$ has length $l_i\in\{c,c+1\}$ and completion time equal to the $l_i$-th arrival in its own rate-one process. Let $S$ be the second largest completion time, $I$ the label of the last arm, and $D$ its remaining positive length at time $S$. Conditional on $I,D$, the final depth from the hub has law $\operatorname{Bin}(D,1/2)$ on arm $I$.

First assume
$$
r\to\infty,\qquad \log r=o(c),\qquad
\beta=\sqrt{2\log r/c}.
\tag{3}
$$
Thus $\beta\to0$ and $c\beta^2\to\infty$. We prove, for each fixed $M>0$,
$$
\Pr(I=i,D=d)=\frac{\beta}{r}\big(e^{-\beta d}+o(1)\big)
\quad (1\le d\le M/\beta)
\tag{4}
$$
uniformly in the label and in this depth range. We will also need $O(\beta/r)$ as a bound for every $d\ge1$.

Write $P_j(t)=e^{-t}t^j/j!$, $Q_l(t)=\sum_{j<l}P_j(t)$ for the probability that an arm of length $l$ has yet to finish, and $F_l=1-Q_l$. Conditional on $S=t,I=i$ the other processes have fixed the threshold and the distinguished count is conditioned only to be less than $l_i$. Thus
$$
\Pr(D=d\mid S=t,I=i)=P_{l_i-d}(t)/Q_{l_i}(t),\qquad 1\le d\le l_i .
\tag{5}
$$
The weight of label $i$ given $S=t$ is proportional to
$$
W_i(t)=\frac{Q_{l_i}(t)}{F_{l_i}(t)}
\sum_{j\ne i}\frac{P_{l_j-1}(t)}{F_{l_j}(t)}.
\tag{6}
$$
This follows by specifying the last two labels and factoring out $\prod_j F_{l_j}(t)$ from the joint density.

### Location of the second completion from the end

Consider $t=c(1+\eta)$ with $\eta\to0^+$, $c\eta^2\to\infty$ and $l\in\{c,c+1\}$. The successive downward Poisson ratios give
$$
\frac{P_{l-d}(t)}{P_{l-1}(t)}
=\prod_{j=1}^{d-1}\frac{l-j}{t}
=\exp(-\eta d+o(1))\qquad(1\le d\le M/\eta).
\tag{7}
$$
Indeed the error in the logarithm is $O(\eta+d\eta^2+d^2/c)$. For all $d$ in the support the product is bounded above by $(1+\eta)^{1-d}$. A Riemann sum using (7) and then this geometric tail gives
$$
Q_l(t)\sim P_{l-1}(t)/\eta.
\tag{8}
$$
At $\eta=a\beta$ with any fixed $a>0$, Stirling's formula gives
$$
\log Q_l(t)=-c(\eta-\log(1+\eta))-\log(\sqrt c\,\eta)+O(1)
=-(a^2+o(1))\log r.
$$
For $a>1$ the expected number unfinished tends to zero. For $0<a<1$ it diverges, and the variance is bounded by the mean by independence. This proves
$$
Z=(S-c)/(c\beta)\ \longrightarrow\ 1
\quad\text{in probability.}
\tag{9}
$$
With $Z=1+o(1)$, (7)–(8) give (4) conditionally on $S$ since $Q_c/Q_{c+1}\to1$, both $F$'s tend to one and $P_c/P_{c-1}=t/c\to1$ in (6).

### Averaging without losing the local scale

For $c/2\le t\le 2c$, ratios of the $W_i$ in (6) are bounded by an absolute constant. Indeed
$$
Q_{c+1}/Q_c\le1+t/c,\qquad F_c/F_{c+1}\le1+(c+1)/t
$$
by retaining one adjacent term in the denominators. The density ratios are bounded as well. Hence each label has conditional probability $O(1/r)$.

On this interval the conditional masses in (5) have maximum at most
$$
C_0\left(c^{-1/2}+(t-c)_+/c\right)
\tag{10}
$$
for an absolute $C_0$. For $t\le c$, $Q_l(t)$ is bounded below by $Q_c(c)\to1/2$ by the Poisson central limit theorem, and the largest Poisson mass is $O(c^{-1/2})$ by Stirling. For $t\ge c$ the largest retained mass is $P_{l-1}$. The first $\lfloor 1/(c^{-1/2}+(t-c)/c)\rfloor+1$ terms in the downward sum are each at least a fixed positive fraction of it, by the product in (7). In fact for $d-1\le\sqrt c$ their logarithmic loss is $O((d-1)(t-c)/c+(d-1)^2/c)$.

The tails $S<c/2$ and $S>2c$ have combined probability $O(r e^{-\kappa c})=o(\beta/r)$ for some $\kappa>0$, by a union bound and exponential tails of the individual gamma variables. For $2\le u\le1/\beta$, the Poisson lower-tail bound yields
$$
\Pr(Z>u)\le r Q_{c+1}(c(1+u\beta))
\le r\exp(-c u^2\beta^2/4)=r^{1-u^2/2}.
$$
Indeed at $t=c(1+y)$ apply Markov's inequality to $(1+y)^{-\operatorname{Poisson}(t)}$ and use $y-\log(1+y)\ge y^2/4$ on $[0,1]$. Thus $Z_+$ restricted to $S\in[c/2,2c]$ has uniformly integrable tails. Equations (5), (6) and (10) bound the conditional probabilities in (4), multiplied by $r/\beta$, by a constant times $1+Z_+$ there. The conditional convergence following (9) therefore proves (4) after averaging, with the same uniformity, and gives the all-$d$ bound as well.

## 3. Survivor profile and distances

Let $h$ be the probability of surviving at the hub and $p_{ij}$ the probability of surviving at positive depth $j$ on arm $i$, extended by zero. From (4) we obtain
$$
h\sim\beta,\qquad
p_{ij}=\frac{2\beta}{r}\big(e^{-2\beta j}+o(1)\big)
\quad (1\le j\le M/\beta),\qquad
\sup_{i,j}p_{ij}=O(\beta/r).
\tag{11}
$$
For the hub sum (4) against $2^{-d}$ over labels and $d\ge1$, using the all-$d$ bound to control the tail. For $j\ge1$ the weights $2^{-d-1}\binom dj$ on $d\ge j$ form a probability law with mean $2j+1$ and variance $2(j+1)$, by the binomial series. Thus $\beta d-2\beta j\to0$ in mean square uniformly for $j\le M/\beta$. Use (4) up to $(2M+1)/\beta$ and the uniform upper bound beyond it. The factor two in (11) comes from removing the extra $1/2$ in these weights.

Now suppose $k\beta\to0$. The contribution from pairs at positive depths on the same arm equals
$$
\sum_{|u|<k}\sum_{i=1}^r\sum_{j\ge1}p_{ij}p_{i,j+u}
\sim (2k-1)\frac{\beta}{r},
\tag{12}
$$
where $p_{ij}=0$ for $j\le0$. Indeed for each $u$ in the sum, restricting to $j\le M/\beta$ gives, in units of $\beta/r$, a limit $4\int_0^M e^{-4x}\,dx$ uniformly in $u$ by (11). The omitted contribution is bounded by $O(\beta/r)$ times the total mass beyond $M/\beta$, which tends to $e^{-2M}$ by summing (11) on the retained region. Let $M$ tend to infinity.

The remaining pairs have distance equal to the sum of the depths. Both at the hub give $\sim\beta^2$. Exactly one at the hub gives $(4+o(1))(k-1)\beta^2$. For distinct arms there are $(k-1)(k-2)/2$ ordered positive depth pairs with sum less than $k$. Each contributes $(4+o(1))\beta^2$ after summing over the $r(r-1)$ ordered arm pairs. The errors are uniform by (11), and zero counts contribute zero. This proves
$$
D_k(T)=(1+o(1))\left(A\frac{\beta}{r}+B\beta^2\right)
\quad\text{under (3) and }k\beta\to0 .
\tag{13}
$$

## 4. Optimizing and ruling out other regimes

Since $A/B$ is comparable to $1/k$, we have $L\asymp N/k^2\to\infty$. At $r\sim r_0$ from (2), $\log r\sim(\log L)/3$, $c\sim N/r$ and $k^2\beta^2=O((\log L/L)^{2/3})$. Thus (13) applies and gives (1) as an upper bound. In particular the right side of (1) is $o(k/\sqrt N)$ since its ratio to $k/\sqrt N$ is $O(L^{-1/6}(\log L)^{2/3})$.

Take any sequence of balanced spiders with $D_k$ at most a fixed multiple of that upper bound. We justify the assumptions of (13).

1. **The arm count diverges.** Otherwise pass to a bounded-$r$ subsequence. With probability at least $1/2$ all rate-one Poisson counts at $t=c-K\sqrt c$ are in $[c-2K\sqrt c,c)$ for large $N$, by Chebyshev's inequality and a union bound with fixed large $K$. No arm has yet finished, so the survivor lies within $2K\sqrt c+1$ of the hub. Partition this region into $O(\sqrt N/k)$ pieces of diameter less than $k$ by taking the hub separately and intervals of $k$ vertices along each arm. Cauchy–Schwarz gives $D_k=\Omega(k/\sqrt N)$, a contradiction.
2. **We have $\log r=o(c)$.** Otherwise along a subsequence $\log r\ge\epsilon c$ for some $\epsilon>0$. If $c$ is bounded, the hub has mass at least $2^{-(c+1)}$. If $c\to\infty$, choose a small fixed $y>0$ with $y-\log(1+y)<\epsilon$. At $t=c(1+y)$ even $P_{c-1}(t)=\exp(-c(y-\log(1+y))+O(\log c))$ suffices to show the expected number unfinished diverges. As in (9), $S\ge t$ with probability tending to one. By (5) and the geometric bound on downward ratios, the conditional chance of $D=1$ is at least $y/(1+y)$ then. The hub has mass bounded away from zero, a contradiction in either case.
3. **We have $k\beta\to0$.** Otherwise along a subsequence $k\beta\ge\epsilon>0$. By (11) a positive fraction of the mass is within $\epsilon/(4\beta)$ of the hub, giving $D_k$ bounded away from zero.

Finally put $x=r/r_0$, $v=\log r/\log r_0$. By (13), dividing by the right side of (1) gives
$$
(1+o(1))\,\frac{2\sqrt{v/x}+xv}{3}.
$$
This diverges for $x\to\infty$ and also for $x\to0$. For the latter, $v/x=(r_0/\log r_0)/(r/\log r)$ diverges, as is seen by splitting at $r=\sqrt{r_0}$. Hence $x$ stays bounded above and away from zero, so $v\to1$. The function $(2/\sqrt x+x)/3$ has unique minimum one at $x=1$. This proves (1), (2), and the stated division of the leading collision probability.
