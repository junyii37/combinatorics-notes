# Balanced long arms on a shallow tree

Here we prove the upper bound (45) used for [the construction under a degree bound](degree-distance.md). The same lemma with a one-vertex core gives attainment for [unrestricted trees](all-trees.md). This proof uses the exponential clocks of Section 2 and is independent of the lower bound.

## Setup

Let $m=o(\sqrt n)$ be a positive integer, with scales $A,B,L,R,V$ evaluated at $k=m$ in (1). Take a tree of $n$ edges consisting of a core $K$ of $O(r)$ vertices, of diameter $O(\log r)$, and $r\asymp R$ arms of lengths $l_i\in\{c,c+1\}$ attached at $v_i\in K$. Each leaf of a nonsingleton core receives an arm. Let $\mu_*$ be the law of $v_i$ for a uniformly chosen label and $J_4$ the number of core edges separating four independent such samples two and two. Put
$$
\eta=\sqrt{2\log r/c},\qquad
A_j=2j-1,\quad B_j=2j^2-2j+1\quad(j\ge1),\qquad B_0=0.
$$
Thus $c\sim n/r$, $c\gtrsim n^{2/3}$ and $m\eta\asymp1/R$. We prove uniformly for $1\le j\le m$ that
$$
D_j(T)\le (1+o(1))\left(
A_j\eta/r+\eta^2(B_j+\mathbb E\Psi_j(J_4))\right),
\qquad
\Psi_j(h)=(2h A_j-B_j+B_{(j-h)_+})/3 .
\tag{U1}
$$
In particular on a balanced spider $J_4=0$. With $r\sim R$ the right side at $j=m$ is asymptotic to $V$ by (3).

## The last arm times

Represent removal along each arm, with its attachment held in place, by an independent rate-one Poisson process. Its completion time $T_i$ is the time of arrival $l_i$. Use the notation
$$
P_d(s)=e^{-s}s^d/d!\quad(d\ge0),\quad
Q_i(s)=\Pr(T_i>s)=\sum_{d=0}^{l_i-1}P_d(s),
\quad f_i(s)=P_{l_i-1}(s).
$$
Set $P_d=0$ for $d<0$ and extend the completion densities and distribution functions by zero at negative times. Define $z$ by $r\sum_{d=0}^{c-1}P_d(z)=1$. Then
$$
z=c+(1+o(1))c\eta.
\tag{U2}
$$
To verify this take $s=c(1+a\eta)$ for a fixed $a>0$. For any fixed $M$ and $1\le d\le M/\eta$,
$$
P_{l_i-d}(s)/f_i(s)=
\prod_{j=1}^{d-1}\frac{l_i-j}{s}
=\exp(-a\eta d+o(1)).
$$
The logarithmic error is $O(\eta+d\eta^2+d^2/c)$. The ratio is at most $(1+a\eta)^{1-d}$ for all $d$. A Riemann sum and this geometric tail therefore give $Q_i(s)\sim f_i(s)/(a\eta)$. Stirling's formula gives
$$
\log Q_i(s)=-c(a\eta-\log(1+a\eta))-\log(\sqrt c\,\eta)+O_a(1)
=-(a^2+o(1))\log r .
$$
Bracketing at $a$ on either side of one proves (U2).

The same estimates hold when $a\to1$. At $z$ the two possible values of $f_i$ have ratio tending to one by the adjacent Poisson ratio. For $s=z+y/\eta$ with bounded $y$, $(\log f_i)'(s)=(l_i-1)/s-1=-(1+o(1))\eta$. Thus uniformly in the label, bounded $y$ and $1\le d\le M/\eta$,
$$
rQ_i(s)\sim e^{-y},\qquad
rP_{l_i-d}(s)/\eta=(1+o(1))e^{-y-\eta d}.
\tag{U3}
$$

Write $w=C\log n$. By a union bound over core paths and the exponential moment at $1/2$ the chance any path in the core has total waiting time exceeding $w$ is $O(n^{-8})$ for $C$ large enough. We will often apply this bound with one specified clock omitted. Note $\eta w=o(1)$ and $n^{-8}=o(\eta/r^2)$.

Put $s_-=z-(\log r)/(4\eta)$. For all $s\ge s_--2w$,
$$
-\frac{d}{ds}\log Q_i(s)\ge 1-(l_i-1)/s\ge\eta/2 .
\tag{U4}
$$
The first inequality follows from the geometric upper bound in the downward sum and the second from (U2), since $(\log r)/(4\eta)=c\eta/8$. On $[s_--2w,z]$ the absolute logarithmic derivative of $f_i$ is at most $2\eta$. Consequently for $s\ge s_-$ and shifts $|a|\le w$ we have
$$
P_{l_i-d}(s+a)
\le C_1(\eta/r)(1-\eta/2)^{d-1}
 \begin{cases}
 e^{-y/2}, & y=\eta(s-z)\ge0,\\
 e^{2|y|}, & y<0 .
 \end{cases}
\tag{U5}
$$
Indeed beyond $z$ the logarithmic derivative of $f_i$ is at most $-\eta/2$, and the downward ratios are at most $1-\eta/2$. For $s\in[s_-,z-1/\eta]$, (U4) gives
$$
\prod_{j\notin E}(1-Q_j(s+w))\le \exp(-c_1 e^{|y|/2})
\quad (|E|\le2)
\tag{U6}
$$
with an absolute $c_1>0$, by summing the upper tails at $s+w$. At $s_-$ the right side is $\exp(-c_1 r^{1/8})$. These bounds control even the case $R$ tends to infinity arbitrarily slowly.

## Positive depths

Write $M_i=\max_{j\ne i}T_j$ and $M_i'$ for the disappearance time of every branch other than arm $i$ at its attachment $v_i$, with $v_i$ held in place. The branch recursion gives
$$
M_i'=\max_{j\ne i}\left(T_j+\sum_{v\in[v_j,v_i]\setminus\{v_i\}}E_v\right).
$$
In particular $M_i\le M_i'\le M_i+w$ on the core path event. Survival on arm $i$ at positive depth requires $T_i>M_i'$, as otherwise that arm is already gone before its attachment could be a leaf facing it. If $T_i>M_i'$, a path remains at time $M_i'$ and the final depth has distribution $\operatorname{Bin}(d,1/2)$ for its residual length $d$. This follows by memorylessness, since $v_i$ has not previously become a leaf and at each of the $d$ steps the two endpoints are equiprobable. The joint mass of the event and that length is
$$
b_{id}=\mathbb E P_{l_i-d}(M_i')\quad(d\ge1)
$$
by independence from arm $i$.

Uniformly in $i$, $Y_i=\eta(M_i-z)$ has distribution functions tending to $\exp(-e^{-y})$ on bounded $y$ by (U3). In (U3) the shift $M_i'-M_i$ changes the scaled time by $o(1)$ on the core path event. Equations (U5)–(U6) allow averaging over $M_i\ge s_-$. The upper bound in units of $\eta/r$ is bounded on $Y_i\ge0$, and on $Y_i<0$ its growth $O(e^{2|Y_i|})$ is integrable uniformly by (U6), summing over unit intervals. For $c/2\le M_i<s_-$ the probability is at most $\exp(-c_1r^{1/8})$, while every Poisson mass at $M_i'$ is $O(1/\sqrt c)=O(\eta)$ by Stirling. The probability $M_i<c/2$ is exponentially small in $c$ by one other arm. The omitted terms are therefore $o(\eta/r)$ uniformly for every $d$. Since $e^{-Y}$ has the mean-one exponential law when $Y$ has the limiting distribution, we obtain
$$
b_{id}=(\eta/r)(e^{-\eta d}+o(1))\quad(1\le d\le M/\eta),
\qquad
\sup_{i,d} b_{id}=O(\eta/r).
\tag{U7}
$$
The supremum bound uses (U5) without its geometric factor.

For $j\ge1$ let $p_{ij}$ be the probability of surviving on arm $i$ at depth $j$. The weights $2^{-d-1}\binom dj$ form a probability distribution on $d\ge j$ with mean $2j+1$ and variance $2(j+1)$ by the binomial series. Thus $\eta d-2\eta j\to0$ in mean square uniformly for $j\le M/\eta$. Summing (U7) with twice these weights, using the uniform bound beyond $(2M+1)/\eta$, gives
$$
p_{ij}=(2\eta/r)(e^{-2\eta j}+o(1))\quad(1\le j\le M/\eta),
\qquad
\sup_{i,j}p_{ij}=O(\eta/r).
\tag{U8}
$$
For each shift $|a|<m$ the sum of $p_{ij}p_{i,j+a}$ over $i$ and $j,j+a\ge1$ is $(1+o(1))\eta/r$, uniformly. Indeed restricting to $j\le M/\eta$ gives $4\int_0^M e^{-4x}\,dx+o(1)$ in units of $\eta/r$, since $m\eta=o(1)$. The total mass retained through these depths tends to $1-e^{-2M}$ by (U8), so the uniform bound controls the omitted contribution as $M\to\infty$. Thus the probability of two survivors at positive depths on the same arm and within the threshold in $D_j$ is $(1+o(1))A_j\eta/r$, uniformly for $1\le j\le m$.

## Core vertices and pairs

For $v\in K$ condition on core clocks except $E_v$, restricting sums along paths with the omitted clock set to zero to be at most $w$. Write $\xi_i$ for the sum on $[v_i,v]\setminus\{v\}$. Each incoming direction at $v$ supplies the largest $T_i+\xi_i$ among its labels. Each arm at $v$ is a separate direction. Choose the two largest directions and the maximizing labels $i,j$ in them, in decreasing order, with shifted times $s+a,s$ where $a>0$. The density of this event together with survival at $v$ is
$$
e^{-a} f_i(s+a-\xi_i) f_j(s-\xi_j)\,\mathcal P_{ij}(s,a).
\tag{U9}
$$
The product over labels $h\ne i,j$ has factors $1-Q_h(s+a-\xi_h)$ in the first direction and $1-Q_h(s-\xi_h)$ in all other directions. In particular this accounts for the possibility that the two largest individual times belong to the same direction.

We may restrict to $a\le w$ at a total loss $O(n^{-8})$, since survival requires $E_v>a$. All discarded core outcomes, including failures of the conditioned path restriction, are contained in the single exceptional event concerning the core path sums. For $s<s_-$ the product in (U9) is bounded by $\exp(-c_1 r^{1/8})$ by (U6) at $s_-$. One density is globally $O(1/\sqrt c)$, the other integrates to at most one in $s$, and the exponential integrates to one. This costs $o(\eta/r^2)$ per ordered pair.

In the remaining integral set $y=\eta(s-z)$. After division by $\eta/r^2$, (U3) gives the limiting integrand $e^{-a-2y}\exp(-e^{-y})$ uniformly on bounded windows. Indeed the shifts are negligible there and the unfinished probabilities in the product have sum tending to $e^{-y}$ and maximum tending to zero. The bounds (U5)–(U6) dominate the integrand by an integrable function, using $O(e^{-a-y})$ on $y\ge0$ and $O(e^{-a+4|y|}\exp(-c_1 e^{|y|/2}))$ on $y\le-1$. Since
$$
\int_0^\infty e^{-a}\,da
\int_{\mathbb R}e^{-2y}\exp(-e^{-y})\,dy=1,
$$
we have a uniform upper bound $(1+o(1))\eta/r^2$ per ordered pair. Summing those with distinct directions gives a retained mass at most $(1+o(1))\eta c_v$ at $v$, where $c_v=\Pr(v\in[v_i,v_j])$ for independent uniform arm labels. Indeed labels in distinct directions have their connecting path through $v$.

Finally draw four independent uniform arm labels, placing a distinct virtual ray at each attachment even for repeated labels. Join the first two rays by a doubly infinite path and do the same with the last two. Each path visits $v\in K$ with probability $c_v$. At each positive depth the expected number of its vertices carrying arm label $i$ is $2/r$. The paths use independent samples. By (U8) through depth $m$, the close-pair probability apart from pairs on the same open arm is bounded above by $(1+o(1))\eta^2$ times the expected number of pairs at distance less than the threshold between these paths, up to the discarded $O(n^{-8})$. The virtual distances are correct for distinct arms and for core points, and the count can include extra pairs from repeated labels. By the three pairings in Section 6 this expected count at threshold $j$ is $B_j+\mathbb E\Psi_j(J_4)$. Restoring the same-arm contribution proves (U1).
