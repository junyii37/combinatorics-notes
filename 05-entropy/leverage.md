# A multiplicity estimate with no minimum multiplicity

Let the independent counts, weighted sum and feasible differences be as in [the low-rank note](low-rank.md). Let $P$ denote orthogonal projection onto the span of $(v_i/\sqrt{n_i})_{i=1}^k$ for all feasible differences $v$. Set $\tau_i=P_{ii}=\|P e_i\|^2$ and $r=\operatorname{tr} P=\sum_i\tau_i$. Write $J=-p(1-p)H(S)''$ in nats.

**Theorem.** There is an absolute finite constant $C$ such that, for arbitrary multiplicities and $0<p<1$,

$$
J\ \ge\ k-r-Cr\sum_i\frac{\tau_i}{n_i}.
\tag{1}
$$

In particular $J\ge k-r-Cr^2$. Thus $r=o(\sqrt{k})$ suffices for strict concavity for all sufficiently large $k$, even when each weight occurs just once. Also a collection of low-multiplicity groups whose coordinates have small total projection weight can be allowed among larger groups. The proof keeps the constants implicit. For numerical thresholds see the independent explicit estimates in the low-rank and one-relation notes.

## 1. A pointwise upper bound for exceptional events

As in (5) of [the low-rank note](low-rank.md), write $q=1-p$, $\lambda=pq$, $u_i=\mathbb E[I_i\mid S]/n_i$, and put $N_{ij}=n_i(n_j-\mathbf1_{i=j})$. The bit-pair cost is denoted by $C_{ij}$. We have

$$
J\ge k-r-\mathbb E\sum_{ij} N_{ij}(C_{ij})_+ .
\tag{2}
$$

By complementation take $p\le1/2$. For an independent copy $\tilde I$ given $S$, set

$$
d_i=I_i-\tilde I_i,\quad
R_i=d_i^2\left(\frac1{I_i+\tilde I_i}+\frac1{2n_i-I_i-\tilde I_i}\right),
\quad Z_i=\frac{|d_i|}{\mathbb E[|d_i|\mid S]}.
$$

Use zero whenever a numerator vanishes. Set $L(z)=1+\log(1+2z/5)$. Section 3 of the low-rank note gives

$$
N_{ij}(C_{ij})_+\le \frac12\mathbb E[R_i R_j L(Z_i)\mid S].
\tag{3}
$$

Indeed, the proof of (7) there needs only $f/Z\le\alpha |d_j|$ on $f=|d_i d_j|>0$, where $\alpha=\mathbb E[|d_i|\mid S]$. Thus we may take $Z=Z_i$ in that proof, and $W_{ij}+W_{ji}\le R_i R_j$. Either coordinate may be chosen for the multiplier $L$. Constant counts give zero or nonpositive costs and may be omitted.

## 2. Local moments with the projection weights

All implied constants below are absolute. Fix $i$, put $n=n_i$, $\tau=\tau_i$, and write $\mathbf U=((I_j-n_jp)/\sqrt{n_j})_j$. When $\tau>0$ set

$$
Y=\langle\mathbf U,P e_i\rangle/\sqrt\tau,\qquad
X=|Y-\tilde Y|=|d_i|/\sqrt{n\tau},
$$

where the equality holds because $\mathbf U-\tilde{\mathbf U}$ belongs to the range of $P$. If $\tau=0$ then $d_i=0$. The variable $Y$ is a sum of independent centered bits with the coefficients having sum of squares one. For every fixed even $m\ge2$,

$$
\mathbb E |Y|^m\ll_m p,\qquad \mathbb E X^m\ll_m p.
\tag{4}
$$

On expanding the first moment, only partitions of the indices with no singleton block contribute. Each block contributes at most $p$ times the sum of absolute coefficient powers of its size, bounded by $p$. The second estimate follows by the triangle inequality.

We claim

$$
\mathbb E R_i^2\ll \tau_i^2/p .
\tag{5}
$$

Define $b(t)=(t\vee1)^{-1}+((n-t)\vee1)^{-1}$. Whenever $d_i\ne0$, the parenthesis in $R_i$ is at most both $b(I_i)$ and $b(\tilde I_i)$. The inequality $|Y-\tilde Y|^4\le8(|Y|^4+|\tilde Y|^4)$ gives

$$
\mathbb E R_i^2\le16 n^2\tau^2\mathbb E[Y^4 b(I_i)^2].
$$

Decompose $Y=\sqrt\tau (I_i-np)/\sqrt n+V$ where $V$ is independent of $I_i$ and $\mathbb E V^4\ll p$ by the same expansion. We need only

$$
n^2\mathbb E b(I_i)^2\ll p^{-2},\qquad
\mathbb E[(I_i-np)^4 b(I_i)^2]\ll1.
$$

For the first estimate, $1/(t\vee1)^2\le6/((t+1)(t+2))$ for integer $t\ge0$ and the binomial recursion bounds the expectation of the latter by $6/((n+1)(n+2)p^2)$. Reflect for the other denominator. For the second estimate write $\mu=np$. If $\mu\le1$, use the fourth central moment bound $\mu+3\mu^2$. Otherwise use $(I_i\vee1)^{-2}\le4/\mu^2$ on $I_i\ge\mu/2$ and the same moment bound. On the complement use $\mu^4\Pr(I_i<\mu/2)\le\mu^4 e^{-\mu/8}$ by the binomial lower-tail estimate. The reflected argument uses $\mu=nq$. This proves (5).

The multiplier in (3) is controlled as follows. For any nonnegative random variable $U$ with sixth moment and mean $a>0$,

$$
\mathbb E[U^4 L(U/a)^2]\ll(\mathbb E U^6)^{2/3}.
\tag{6}
$$

Indeed $L(z)^2\ll 1+z^{1/3}$. Hölder gives $\mathbb E U^{13/3}\le a^{1/3}(\mathbb E U^6)^{2/3}$. Apply (6) conditionally with $U=X$, so $U/a=Z_i$, and use $R_i\le2n\tau X^2$. For any event $A_i$ determined by $S$ with $\Pr(A_i)\ll p e^{-c n_i}$ for an absolute $c>0$, Hölder and (4) give

$$
\begin{aligned}
\mathbb E[\mathbf1_{A_i} R_i^2 L(Z_i)^2]
&\ll n^2\tau^2 \Pr(A_i)^{1/3}(\mathbb E X^6)^{2/3}\\
&\ll n^2\tau^2 p\, e^{-c n/3}.
\end{aligned}
$$

Together with (3) and (5) this proves

$$
\mathbb E[\mathbf1_{A_i} N_{ij}(C_{ij})_+]
\ll \tau_i\tau_j n_i e^{-c n_i/6}
\ll \tau_i\tau_j/n_i .
\tag{7}
$$

The requirement that $c$ be absolute is used in the last inequality.

## 3. The remaining events

We give the elementary cost bounds used here. For $p\le1/4$, $C\le0$ whenever both posterior bit means are at most $b=5/16$. For $p\le1/8$ the same holds for $b=1/2$. For negative covariance this follows from the second derivative at zero and the positive third derivative as in Section 3 of the low-rank note, since both means are below $q$. For positive covariance the quotient $C(\delta)/\delta^2$ increases, since it is the integral of $(1-t)C''(t\delta)$ over $0<t<1$. If $u\le v$, check only the largest covariance $\delta=u(1-v)$. The two positive divergences sum to at most $2\delta$ and the first subtracted divergence with its coefficient is

$$
\frac qp\delta\left(\frac{\log(1/v)}{1-v}-1\right)\ge2\delta
$$

for the two stated ranges. The bracket decreases in $v$.

For $p\le1/8$ take $A_i=\{u_i>1/2\}$. Conditional Jensen and the binomial exponential moment at $\log(q/p)$ give $\Pr(A_i)\le(4pq)^{n_i/2}\le8p\,2^{-n_i/2}$ for $n_i\ge2$, and Markov gives $\Pr(A_i)\le2p$ for $n_i=1$. For $p>1/8$ take $A_i=\{|u_i-p|>1/16\}$. Conditional Jensen and Hoeffding's inequality give $\Pr(A_i)\le 2e^{-n_i/128}\le16p e^{-n_i/128}$. Thus (7) applies. On the complement of $A_i\cup A_j$ we have dealt with $p\le1/4$ by the preceding zero criterion.

Finally suppose $p\ge1/4$ and $|u-p|,|v-p|\le1/16$. For a feasible bit covariance $\delta$,

$$
(C(u,v,\delta))_+
 \ll \delta^2[(u-p)^2+(v-p)^2]+(\delta_+)^3 .
\tag{8}
$$

In fact
$$
C''(0)=-\frac{(q-u)(q-v)}{\lambda u(1-u)v(1-v)},
\qquad -(q-u)(q-v)\le (u-v)^2/4.
$$

All denominators are bounded away from zero. For negative $\delta$ this suffices by monotonicity of $C''$. For positive $\delta$ use

$$
D(y-\delta,y)\le\frac{\delta^2}{2y}+\frac{\delta^3}{2y^2},
\qquad D(y+\delta,y)\ge\frac{\delta^2}{2y}-\frac{\delta^3}{6y^2},
$$

by the logarithm series in the first case and integrating $(1+t)^{-1}\ge1-t$ twice in the second.

Let $V_i=\operatorname{Var}(I_i\mid S)/n_i$ and $T_i=n_i(u_i-p)^2$. Then $\mathbb E V_i^3\ll\tau_i^3$ since $V_i=\tau_i\operatorname{Var}(Y\mid S)$ by projection, and $\mathbb E T_i^3\ll1$ by conditional Jensen and the same sixth moment expansion. For $i\ne j$ the bit covariance satisfies $\delta^2\le V_i V_j/(n_i n_j)$. Multiplying (8) by $n_i n_j$ and applying Hölder, the expected cost on this event is at most a constant times

$$
\tau_i\tau_j(1/n_i+1/n_j)+\frac{(\tau_i\tau_j)^{3/2}}{\sqrt{n_i n_j}}
\ll \tau_i\tau_j(1/n_i+1/n_j).
$$

For $i=j$ the quadratic term in (8) is dispensable by $C''(0)\le0$ at equal means. If $n_i\ge2$, the positive part of the covariance is at most $V_i/(n_i-1)$. Thus the expected cost is $\ll\tau_i^3 n_i/(n_i-1)^2\ll\tau_i^2/n_i$. Together with (7) for the exceptional events this proves

$$
\mathbb E[N_{ij}(C_{ij})_+]\ll \tau_i\tau_j(1/n_i+1/n_j).
$$

Summing in (2) yields (1).
