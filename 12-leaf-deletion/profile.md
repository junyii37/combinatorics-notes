# A criterion for asymptotic optimality from the arm lengths

This continues [the proof for arbitrary spiders](arbitrary.md). Use the notation of Sections 1–5 there. Under uniform leaf deletion, $D_k$ is the probability that two independent survivors are at distance less than $k$. A spider has $N$ edges, with arm lengths $l_i$, and $1\le k=o(\sqrt N)$. Write
$$
A=2k-1,\quad B=2k^2-2k+1,\quad L=NA^2/B^2,\quad
R=\left(\frac{3L}{8\log L}\right)^{1/3},\quad
t_*=\frac{N}{R},\qquad V=(3A^2 B)^{1/3}\left(\frac{\log L}{N}\right)^{2/3}.
$$
The minimum over all spiders is asymptotic to $V$. The following criterion also detects the effect of a single exceptional arm, even when it contains a vanishing fraction of the edges.

## 11. One threshold and a sum of squares

Write $P_j(s)=e^{-s}s^j/j!$, with $P_j=0$ for $j<0$, and $Q_l(s)=\sum_{j<l}P_j(s)$ for the survival probability of a length-$l$ arm at time $s$ in its independent Poisson process. Define $z$ and $a_i$ by
$$
\sum_i Q_{l_i}(z)=1,\qquad a_i=Q_{l_i}(z).
\tag{20}
$$
The threshold exists and is unique by strict decrease. The letters $a_i$ here refer only to (20).

**Theorem 2.** For arbitrary arm lengths,
$$
\begin{aligned}
D_k=O(V)&\iff z\asymp t_*\ \text{ and }\ R\sum_i a_i^2=O(1),\\
D_k\sim V&\iff z\sim t_*\ \text{ and }\ R\sum_i a_i^2\longrightarrow1 .
\end{aligned}
\tag{21}
$$
In the first regime put
$$
x=z/t_*,\qquad b_z=\sqrt{2\log R/z},\qquad
u_i=\frac{z-l_i}{z b_z},\qquad g(u)=u\Gamma(1+u)^2.
$$
Then all $u_i\ge1/3$ eventually and
$$
\frac{D_k}{V}=
\frac1{3x}+\frac{2R}{3\sqrt x}\sum_{i:\ u_i\le4} a_i^2g(u_i)+o(1).
\tag{22}
$$
Thus even a small set of arms with atypically large $a_i$ can change the leading constant. The truncation at four keeps $g$ bounded.

### Preliminaries for both directions

Assume **either** side of the first line of (21). We first obtain $z\asymp t_*$ and $\max_i a_i\le R^{-1/5+o(1)}$. The right side gives these immediately. From the left side use $t$ of Section 3. Equations (3)–(4) give $\max_i Q_{l_i}(t)\le L^{-1/15+o(1)}$, and Sections 3–5 give $t\asymp t_*$ and $\sum_i Q_{l_i}(t)\sim\sqrt{\log L}$. For $s\ge t$, (7) and the downward ratios in the Poisson sum give
$$
-\frac{d}{ds}\log Q_{l_i}(s)=\frac{P_{l_i-1}(s)}{Q_{l_i}(s)}
\ge 1-\frac{l_i-1}{s}\ge\beta_0.
$$
Hence $0\le z-t=O(\log\log L/\beta_0)=o(t)$, as required.

For the rest of the proof write $\beta=b_z$. We have $\beta\to0$, $z\beta^2=2\log R\to\infty$, $k\beta=O(1/R)$ and $V R^2=3A^2/(4B)\asymp1$ by (2) and the definitions. The Poisson lower bound (6) at $z$ with $y=\beta/3$ would give $a_i\ge R^{-1/9+o(1)}$ if $u_i\le1/3$. This proves the stated lower bound on the $u_i$.

Call the set $1/3\le u_i\le4$ the set $H$ for this proof. It contains at most $(1+o(1))N/z=(1+o(1))R/x$ labels. Set
$$
s_-=z-\frac{\log R}{4\beta}=z(1-\beta/8).
$$
All arm lengths are less than $s_-$. For $s\ge s_-$ the preceding logarithmic derivative bound holds with $\beta/6$ in place of $\beta_0$. The expected number of unfinished arms at $s_-$ is therefore at least $R^{1/24}$. Independence gives $\Pr(S<s_-)\le e\exp(-(1-e^{-1})R^{1/24})$ by applying Markov's inequality to the exponential of minus that count. Moreover
$$
\sum_{i\notin H} Q_{l_i}(s_-)=o(R^{-2}).
\tag{23}
$$
Indeed lengths below $z/2$ cost at most $N e^{-c_0 z}$ for an absolute $c_0>0$, as $z\gtrsim N^{2/3}$. For the other $O(R)$ lengths outside $H$, the Poisson bound $\exp(-(s_- - l_i)^2/(2s_-))$ is at most $R^{-(4-1/8)^2}$. Thus restricting each survivor to $S\ge s_-$ and $I\in H$ changes $D_k$ by $o(V)$.

### Poisson estimates

Uniformly in $i\in H$, for bounded real $y$ and $1\le d\le C/\beta$ with $C$ fixed,
$$
\begin{aligned}
a_i&=R^{-u_i^2+o(1)},\\
Q_{l_i}(z+y/\beta)&=(1+o(1))a_i e^{-u_i y},\\
P_{l_i-d}(z+y/\beta)&=(1+o(1))\beta u_i a_i e^{-u_i(y+\beta d)} .
\end{aligned}
\tag{24}
$$
These local estimates use only $z\asymp t_*$ and $1/3\le u_i\le4$. For the first estimate use (6) and the matching exponential Markov bound. For the other two put $s=z+y/\beta$. The ratios in the downward product $P_{l_i-d}(s)/P_{l_i-1}(s)$ are $(l_i-h)/s$ for $1\le h<d$. Its logarithm is $-u_i\beta d+O(\beta+1/(z\beta^2))$ in the stated range. A Riemann sum and the geometric bound $(1-\beta/6)^{d-1}$ beyond it give $Q_{l_i}(s)\sim P_{l_i-1}(s)/(\beta u_i)$ uniformly. Finally $(\log P_{l_i-1})'(s)=(l_i-1)/s-1=-(u_i+o(1))\beta$. Integrate this over the bounded range of rescaled times to obtain (24).

If we started with $D_k=O(V)$, we still need the square bound. For $i\in H$ the probability of $z\le M_i\le z+1/\beta$ is bounded below uniformly. Indeed the distribution function of the maximum of the other completion times tends to $e^{-1}$ at $z$, since $\sum a_j=1$ and $\max a_j=o(1)$. At $z+1/\beta$ its lower limit is at least $\exp(-e^{-1/3})$ by the derivative bound for $s\ge z$. Independence and (24) now give
$$
\Pr(I=i,S\ge z)\gtrsim a_i .
$$
By the geometric domination in Section 4 with parameter $\beta/3$, at least half this mass is at depths $O(1/\beta)$. Partitioning into blocks of $k$ depths as in (11) proves $D_k\gtrsim k\beta\sum_{i\in H}a_i^2$. Since $k\beta\asymp 1/R$, this and (23) prove $R\sum_i a_i^2=O(1)$.

## 12. The local law for unequal arms

We can now assume the right side of the first line of (21). For every fixed $\epsilon>0$,
$$
\sum_{i\in H:\ |u_i-1|>\epsilon}a_i=o(1).
\tag{25}
$$
For $u_i>1+\epsilon$ use (24) and $|H|=O(R)$. For $u_i<1-\epsilon$ use the square bound divided by the smallest $a_i$ on that set, again by (24).

Let $Y_i=\beta(M_i-z)$. For bounded $y$, (23)–(25) give
$$
\Pr(Y_i\le y)=\prod_{j\ne i}(1-Q_{l_j}(z+y/\beta))
\longrightarrow \exp(-e^{-y})
$$
uniformly in the excluded label. Indeed the sum of the tails tends to $e^{-y}$ while their maximum tends to zero. To average (24), we use the following bounds, uniform for $i\in H$. For $0\le v\le(\log R)/4$,
$$
\Pr(Y_i\le-v)\le\exp(-(1-a_i)e^{v/6}),
\qquad
P_{l_i-d}(z-v/\beta)\le C_1\beta a_i e^{5v}\quad(d\ge1).
\tag{26}
$$
The first follows by integrating the lower bound $\beta/6$ on the hazard rate. For the second, the largest retained Poisson mass is at $l_i-1$ and its logarithmic derivative has absolute value at most $5\beta$ between $s_-$ and $z$. At later times $s\ge z$ the maximum is at most $C_1\beta a_i$. At every $s\ge s_-$ the individual bounds can also be multiplied by $(1-\beta/6)^{d-1}$ using the downward ratios.

Let $m_{id}=\Pr(I=i,S\ge s_-,D=d)$. On $I=i$ we have $M_i=S$. Since the Poisson process on arm $i$ is independent of $M_i$,
$$
m_{id}=\mathbb E\left[\mathbf1_{\{M_i\ge s_-\}}P_{l_i-d}(M_i)\right].
$$
By (24)–(26),
$$
\begin{aligned}
m_{id}&=(1+o(1))\beta a_i u_i\Gamma(1+u_i)e^{-\beta u_i d}
&& (1\le d\le C/\beta),\\
m_{id}&\le C_2\beta a_i (1-\beta/6)^{d-1} &&(d\ge1).
\end{aligned}
\tag{27}
$$
Indeed the left tail after division by $\beta a_i$ is uniformly summable by (26), and the right tail is bounded by a constant times $\Pr(Y_i>v)\le e^{-v/3}$ for $v\ge0$. In a fixed window use convergence to a variable $Y$ with the displayed distribution. Then $e^{-Y}$ has the exponential law of mean one, so $\mathbb E e^{-u_iY}=\Gamma(1+u_i)$. Compactness of $[1/3,4]$ gives uniformity, for instance by passing to convergent subsequences of $u_i$ and $\beta d$.

Let $p_{ij}$ be the joint mass on label $i\in H$, depth $j$ and $S\ge s_-$. Writing $b_i=a_i u_i\Gamma(1+u_i)$ gives
$$
p_{i0}\sim\beta b_i,\qquad
p_{ij}\sim 2\beta b_i e^{-2\beta u_i j}\quad(1\le j\le C/\beta),
\qquad
p_{ij}\le C_3\beta a_i e^{-\beta j/6}
\tag{28}
$$
uniformly. For depth zero use weights $2^{-d}$ on $d\ge1$ in (27). For positive depth, the weights $2^{-d-1}\binom dj$ form a probability law on $d\ge j$ with mean $2j+1$ and variance $2(j+1)$ by the binomial series. Thus $\beta d-2\beta j$ tends to zero in mean square uniformly on this range. Apply (27) up to $(2C+1)/\beta$ and its upper bound beyond. For the all-depth bound use $d\ge j$.

### Pair probabilities

Equation (25) gives $\sum_{i\in H} b_i\to1$, and $\sum_{i\in H}b_i^2=O(1/R)$. Counting pairs at the hub, pairs with just one at the hub, and pairs on distinct open arms at positive depths of sum less than $k$, (28) gives a total
$$
(1+o(1))\beta^2\big[1+4(k-1)+2(k-1)(k-2)\big]\sim B\beta^2.
$$
For a fixed label and any shift $|h|<k$, using $k\beta=o(1)$ and (28) gives
$$
\sum_{j\ge1:\ j+h\ge1}p_{ij}p_{i,j+h}
=(1+o(1))\,4\beta b_i^2\int_0^\infty e^{-4u_i v}\,dv
=(1+o(1))\beta a_i^2g(u_i).
$$
The error is uniform by first cutting at $C/\beta$ and then using the last bound in (28) for an $O(e^{-C/3}\beta a_i^2)$ tail. Summing over the $A$ shifts and all labels, and restoring the omitted events using (23), yields
$$
D_k=B\beta^2+A\beta\sum_{i\in H}a_i^2g(u_i)+o(V).
\tag{29}
$$
This proves the first equivalence of (21) and (22) by (2).

## 13. Equality and the price of an exceptional arm

Put $U=R\sum_i a_i^2$ and $W=R\sum_{i\in H}a_i^2g(u_i)$. We show $U\ge x-o(1)$ and
$$
c_1(U-x)-o(1)\ \le\ W-x\ \le\ c_2(U-x)+o(1)
\tag{30}
$$
for fixed $0<c_1<1<c_2$. In fact take $c_1,c_2$ to bound $g$ below and above on $[1/3,4]$. By (25) a set in $H$ with $u_i=1+o(1)$ uniformly carries total mass $1-o(1)$, taking $\epsilon$ to zero sufficiently slowly. Its sum of squares times $R$ is at least $x-o(1)$ by Cauchy–Schwarz and the bound on $|H|$. On this set $g(u_i)=1+o(1)$, and (23) bounds the contribution from outside $H$. Apply the bounds on $g$ on the rest to get (30).

By (22) we thus have $D_k/V\ge(1/x+2\sqrt{x})/3-o(1)$, with equality to within $o(1)$ precisely if $U-x\to0$. The unique minimum of the function occurs at $x=1$, proving the second line of (21).

### One exceptional arm

Take $r\sim R$ arms, of which $r-1$ have length $c$ and one has length $m\ge c$ with $m=O(c)$. Let $z_0$ solve $r Q_c(z_0)=1$ and set $h_r=\sqrt r\,Q_m(z_0)$. Then
$$
\frac{D_k}{V}\ \longrightarrow\
1+\frac23\,g(1/\sqrt2)\,h^2
\quad\text{if } h_r\to h\in[0,\infty).
\tag{31}
$$
The coefficient of $h^2$ is approximately $0.39037$. If $h_r\to\infty$ the ratio tends to infinity. In particular a single exceptional arm preserves asymptotic optimality exactly when $h_r\to0$.

To prove this, $c\sim t_*$ and $\log r=o(c)$. Write $\eta=\sqrt{2\log r/c}$. The Poisson estimates of (24), or (6) and the exponential upper bound at $c(1+a\eta)$ for fixed $a>0$, give $z_0=c+(1+o(1))c\eta$. For the common arms the hazard rate at $z_0$ is asymptotic to $\eta$ and is at least $(1-o(1))\eta$ for all later times by the downward ratios. We have $z\ge z_0$. When $h_r=O(1)$, $Q_m(z)\le Q_m(z_0)=O(r^{-1/2})$, so $(r-1)Q_c(z)=1-O(r^{-1/2})$ and $z-z_0=O(1/(\eta\sqrt r))$. The longer arm has hazard at most that of the common arm at every time, since
$$
Q_l(s)/P_{l-1}(s)=\sum_{d=1}^l\prod_{j=1}^{d-1}\frac{l-j}{s}
$$
which increases with $l$. Consequently
$$
1\le\frac{Q_m(z_0)}{Q_m(z)}
\le\frac{Q_c(z_0)}{Q_c(z)}
=\frac{1-1/r}{1-Q_m(z)}.
$$
In particular $Q_m(z)\sim Q_m(z_0)$. Now $x\to1$, $U=O(1)$, and the contribution of the common arms to $W$ tends to one. When $h>0$, (24) gives $u_i\to1/\sqrt2$ for the exceptional arm because its mass is asymptotic to $h/\sqrt r$. If $h=0$ its contribution vanishes. This proves (31).

Conversely, any subsequence with bounded $D_k/V$ has $Q_m(z)=O(1/\sqrt r)$ by (21), so the same hazard comparison gives $Q_m(z_0)=O(1/\sqrt r)$. This proves the divergence assertion. For any fixed $h>0$ the critical lengths with $h_r\to h$ have
$$
m-c\sim (1-1/\sqrt2)\sqrt{2c\log r}.
$$
Such integer lengths exist. At fixed $r,c$, take the least $m$ with $Q_m(z_0)\ge h/\sqrt r$. The Poisson bounds on both sides of the indicated length give the asymptotic location by bracketing. Consecutive tails there have ratio tending to one, since $Q_{m+1}/Q_m=1+P_m/Q_m=1+O(\eta)$ at $z_0$ by the same downward product. Starting with $r\sim R$ for the equal-arm tree, the change in $N$ is $o(N)$, preserving $r\sim R$ for the same $k$.

### A bounded range of perturbations

More generally let $r\sim R$, $c=\lfloor N/r\rfloor$, $\eta=\sqrt{2\log r/c}$ and assume $\max_i\eta|l_i-c|=O(1)$. Put $v_i=\exp(\eta(l_i-c))$ and denote averages over labels by a bar. Then
$$
\frac{D_k}{V}
=1+\frac23\,\frac{\overline{v^2}-\bar v^2}{\bar v^2}+o(1).
\tag{32}
$$
Indeed, comparing with the shortest and longest arms in (20) gives $z=c+(1+o(1))c\eta$, as $1/\eta=o(c\eta)$. Thus $x\to1$, $\beta\sim\eta$ and every $u_i\to1$ uniformly. The downward product of (24) gives $Q_{l_i}(z)/Q_c(z)\sim P_{l_i-1}(z)/P_{c-1}(z)$. For each of the $O(1/\eta)$ adjacent ratios the logarithm in the increasing direction is $\log(z/j)=(1+o(1))\eta$, uniformly between the two lengths. Consequently $a_i\sim v_i/(r\bar v)$ uniformly, so $U=O(1)$ and (22) gives (32).
