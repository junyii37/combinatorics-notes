# Sharp short-distance probabilities under uniform leaf deletion on arbitrary trees

**Research draft for independent review.** A tree has $n$ edges and $n+1$ vertices. At each step remove a uniformly chosen leaf, stopping at a single vertex. Let $X,Y$ be the survivors of two independent runs on the same tree $T$, and set
$$
D_k(T)=\Pr(d_T(X,Y)<k),\qquad D_1(T)=\Pr(X=Y).
$$
[Drake's question](https://mathoverflow.net/questions/519876) asks about extremality of the path. [Xiao Yichen, version 2](https://aixiv.online/abs/2612.10207) disproved path minimality, gave a uniform short-distance comparison and established matching orders in the class of balanced spiders. Our [earlier analysis](spiders.pdf) found the sharp constants for arbitrary spiders and for some trees obtained by replacing the hub with a small tree. Here we allow every finite tree.

## 1. Results

For an integer sequence $1\le k=o(\sqrt n)$ put
$$
\begin{gathered}
A=2k-1,\qquad B=2k^2-2k+1,\qquad L=nA^2/B^2,\\
R=\left(\frac{3L}{8\log L}\right)^{1/3},\quad
V=(3A^2 B)^{1/3}\left(\frac{\log L}{n}\right)^{2/3}.
\end{gathered}
\tag{1}
$$
All logarithms are natural.

**Theorem 1.** Among all trees with $n$ edges,
$$
\min_T D_k(T)\sim V.
\tag{2}
$$
Balanced spiders with $r\sim R$ arms attain this minimum asymptotically. In particular
$$
\min_T\Pr(X=Y)\sim 3^{1/3}(\log n/n)^{2/3}.
$$
For each fixed $d\ge3$ we also give the sharp constants for all these thresholds under the restriction $\Delta(T)\le d$. See [Theorems 2 and 3](degree-distance.md), which also treat simultaneous optimization over a range of thresholds.

Write $h_*=n/R$ and $\rho=\sqrt{2\log R/h_*}$. We will repeatedly use
$$
n\asymp k^2R^3\log R,\qquad V R^2=\frac{3A^2}{4B}\asymp1,
\qquad B\rho^2\sim V/3,\qquad A\rho/R\sim 2V/3.
\tag{3}
$$
These follow from (1), $L\asymp n/k^2\to\infty$ and $\log R\sim(\log L)/3$.

A balanced spider consists of paths attached to one common vertex, with lengths differing by at most one. The upper bound follows by taking a one-vertex core in [the local limit estimate](balanced-core.md), with $m=k$ and $r\sim R$. For the lower bound, take any sequence of trees with $D_k=O(V)$. The constants in intermediate estimates can depend on this bound. All limits and order estimates below refer to such a sequence.

The proof uses the [path maximum estimates](branch-hazard.md) and an [overlap inequality](overlap.md). We divide the cost into two disjoint parts. Close to a median of the survivor law, independent competitions among the branches force a contribution corresponding to the hub of a spider. Farther away, a tail bound on the survivor's depth and a local comparison along unbranched segments force the second contribution. We do not assume a prescribed decomposition of the tree.

## 2. The clocks and a lower bound on height

Give each vertex $v$ an independent exponential waiting time $E_v$ of mean one. Its clock starts when it is first a leaf. Memorylessness gives uniform leaf deletion. Holding $v$ in place, the disappearance time of a branch at $v$ is the largest sum along a path from a leaf of the branch toward $v$, excluding $v$. Indeed the vertex next to $v$ must wait for all its other branches to disappear, and then wait for its own clock. The times in distinct directions are independent. At a vertex of degree at least two, survival is equivalent to the two largest incoming times differing by less than $E_v$. The second largest time is when the vertex becomes a leaf. For degree one use zero as the second time.

Root the tree at a median $o$ of the survivor law. Each component of $T-o$ has mass at most $1/2$, as can be achieved by repeatedly moving into a component of mass greater than $1/2$. Such a walk never reverses an edge. Let $h$ be the height, $p_v=\Pr(X=v)$, and $s_v$ the mass of the entire descendant subtree at $v$, including $v$. Thus $s_v\le1/2$ off the root.

Call the leaf maximizing the path sum to the root, excluding $E_o$, the winning leaf. Ties have probability zero. The survivor lies on its path to the root. More precisely, if $X\ne o$, take the longest path in clock time from $X$ down to a descendant leaf $i$ (possibly $X$ itself). For a leaf $j$ outside that subtree let $a$ be the last common ancestor of $i,j$. If $Z_i,Z_j$ are their times to $o$, then
$$
Z_i-Z_j\ \ge\ E_a+2\sum_{u\in(a,X)}E_u .
\tag{4}
$$
Here the open path excludes both endpoints. Indeed survival at $X$ requires the incoming time from $j$ to be at most $E_X$ plus the largest downward time. Cancel the common prefix in the two sums to obtain (4). This proves the claim.

### A vertex estimate

Uniformly in $v$ we have
$$
p_v\ \gtrsim\ s_v/\sqrt{h+\log n}
\quad\text{up to an additive }O(n^{-20})\text{ error}.
\tag{5}
$$
Off the root the estimate is immediate for $p_v\ge s_v/2$. Otherwise compare the maximum downward time $U$ with the rootward incoming time $W$. The probability of $U>W$ lies between $s_v-p_v$ and $s_v$, by applying the winning path property with $v$ as temporary root. At $o$ divide the directions into two groups each with mass at least $1/5$, possible by accumulating until first passing $1/4$, since $p_o\le\sqrt{D_k}=o(1)$. Use their two maxima for $U,W$. Both signs of $U-W$ then have probability at least $1/5$.

Represent every exponential as half the squared norm of a pair of independent standard normals. The variable $Z=\sqrt{2U}-\sqrt{2W}$ is $\sqrt2$-Lipschitz. Each term is a maximum of Euclidean norms of coordinate projections, and the two sets of coordinates are disjoint. Gaussian isoperimetry gives
$$
\Pr(0<Z\le r)\ge
\Phi(\Phi^{-1}(\Pr(Z\le0))+r/\sqrt2)-\Pr(Z\le0)
\gtrsim r\Pr(Z>0),\quad 0<r\le1.
$$
The last bound follows by integrating the positive lower bound on the normal upper-tail hazard for arguments at least $\Phi^{-1}(1/5)$. With probability $1-O(n^{-20})$ both times are at most $C(h+\log n)$ by the exponential moment at $1/2$, since every path has length at most $2h$ and there are at most $n+1$ candidates. Choose $r=c/\sqrt{h+\log n}$ with $c$ small so $0<Z\le r$ then gives $0<U-W\le1$. The gap of the top two incoming times is no larger than $|U-W|$. The independent event $E_v>1$ now suffices for survival, proving (5).

### Blocks of levels

Put $b=\lceil k/2\rceil$ and let $C_v$ consist of $v$ and its descendants at distance less than $b$. Its diameter is less than $k$. Write $w_v=\Pr(X\in C_v)$. At each of these $b$ levels the sum of the descendant masses is at least $s_v-w_v$. Summing (5) gives
$$
w_v\ge c\min(1,k/\sqrt{h+\log n})s_v-O(n^{-19}).
$$
Since $s_o=1$ and $w_o\le\sqrt{D_k}$, this proves
$$
h\gtrsim k^2R^2\gtrsim (n/\log n)^{2/3}.
\tag{6}
$$
Here we used (3) to absorb $\log n$. In particular $k=o(\sqrt h)$ and $n/h=O(R\log R)$. The blocks at depths $0,b,2b,\ldots$ are pairwise disjoint, so $\sum w_v^2\le D_k$ over these vertices. Squaring the last lower bound and summing yields
$$
\sum_{j\ge0}\sum_{|v|=jb} s_v^2\lesssim h D_k/k^2,
\qquad
\sum_{|v|=m} s_v^2\lesssim \frac{hD_k}{km}\quad(m\ge k),
\tag{7}
$$
where $|v|$ denotes depth. The second estimate follows because the level sums of squares cannot increase with depth.

## 3. Removing short branches and choosing a cut

Put
$$
\beta=\sqrt{2\log R/h},\qquad H=C\sqrt{h\log R},
\qquad D=\left\lfloor\frac{1}{\beta(\log R)^2}\right\rfloor .
\tag{8}
$$
Here $D$ is a depth, whereas $D_k$ denotes a pair probability. By (6), $D/k\to\infty$, $D/\log n\to\infty$ and $\beta D\to0$. Let $G$ be the event that every root path sum, excluding the root, deviates from its length by at most $H$, that $E_o\le H$, and that every path of at most $k$ vertices has sum at most $w=C'(k+\log n)$. By the [tree covering bound](branch-hazard.md) and the exponential moment at $1/2$ with a union bound over endpoint pairs, constants can be chosen so that $\Pr(G^c)=O(R^{-20})$. On $G$ any vertex path sum differs from its vertex count by at most $5H$ for large $n$, by subtraction of root paths at its highest vertex.

Retain the root and the paths to all leaves of depth at least $h-100H$, obtaining a deterministic tree $T'$ with the same height. At least two root directions have height at least $h-5H$. Otherwise a single direction wins on $G$, contradicting the median property and $p_o=o(1)$. The winning leaf is retained on $G$. Its time beats that of a leaf in a different direction by at most $7H$ if that leaf has depth at least $h-5H$. By (4) and the path bounds we get $|X|\le 10H$ on $G$.

The survivor $X'$ on $T'$ with the same clocks agrees with $X$ on $G$. Indeed $X$ lies on the path to the winning leaf. At $X$, a retained leaf of depth $h$ supplies an incoming time at least $h-15H$. Every discarded leaf supplies a time at most $h-85H$. Since $E_X\le1+5H$, both largest incoming times at $X$ must be supplied by retained leaves. Thus $X$ still survives in $T'$. The survivor laws differ in total variation by $O(R^{-20})$, and $D_k(T')=D_k(T)+o(V)$ by coupling and preservation of distances.

From now on use $p_v,s_v$ for $T'$ and write $J=|X'|$. The first sum in (7) includes $s_o=1$, so $D_k(T)\gtrsim k^2/h\ge k^2/n\asymp1/(R^3\log R)$. Thus $D_k(T')\sim D_k(T)$. The coupling changes the sum of squares at any one level by $O(R^{-20})$. The right side of the second bound in (7) for $k\le m\le D$ is at least a constant times $k/D$, and $D/k\le R^{3/2+o(1)}$ by $h\le n$. Therefore that bound persists on these levels. At each depth $m\le 10H$ there are at most
$$
M_*=\frac{n}{h-110H}=(1+o(1))n/h
\tag{9}
$$
vertices by disjointness of their descending paths. Every vertex at smaller depth lies on one of these paths from the root to level $m$. Covering the first $m$ levels by at most $M_*(1+m/k)$ path intervals of diameter less than $k$, assigning each covered vertex to one interval, gives
$$
\Pr(J<m)\le\sqrt{M_*(1+m/k)D_k(T')}.
\tag{10}
$$
For any fixed multiple of $D$ the right side tends to zero. Indeed (3), (6) and (8) give
$$
\frac{nD}{hkR^2}\lesssim \frac{kR}{\sqrt h(\log R)^{3/2}}=o(1).
$$

## 4. Independent branches below the cut

Index the vertices at depth $D$ by $i$. Let $T_i$ be the largest sum along a descending path from $i$ to a leaf, including both endpoints. These variables are independent. Write $F_i,Q_i,f_i$ for their distribution functions, upper tails and densities. The number of labels is at most $M_*=O(R\log R)$. The root race in $T'$ maximizes $T_i+\xi_i$, where $\xi_i$ is the sum over the strict ancestors of $i$ other than $o$. Denote its winning probabilities by $\alpha_i$. The winning path property gives
$$
\alpha_i\ge s_i,\qquad \sum_i(\alpha_i-s_i)=\Pr(J<D)=o(1).
\tag{11}
$$
For an individual label the difference can only be contributed by survivors at its strict ancestors. Covering that path by intervals of $k$ vertices and using (7) gives
$$
\max_i\alpha_i\lesssim
\sqrt{hD_k/(kD)}+\sqrt{(1+D/k)D_k}
\le R^{-1/4+o(1)} .
\tag{12}
$$
Here $D_k$ on the right may be taken for $T'$, or replaced throughout the estimates by a constant times $R^{-2}$. We used $\sqrt h/k\le\sqrt n/k=O(R^{3/2}\sqrt{\log R})$. Both (11) and (12) hold also at depth $\lfloor D/4\rfloor$, with winning probabilities obtained by aggregating the corresponding labels.

For $y>0$ define $t(y)$ by $\prod_i F_i(t(y))=e^{-y}$ and set $t_0=t(\sqrt{\log R})$. These thresholds exist by strict increase. The longest remaining path and a gamma lower-tail bound give $t_0>3h/4$ eventually, since its length in vertices is $h-D+1$. The [density upper bound](branch-hazard.md) says that for fixed $a>0$,
$$
f_i(s)\le C_a\beta Q_i(s)\qquad(s\ge h/2,\ Q_i(s)\ge R^{-a}).
\tag{13}
$$
Thus for $s\ge 3h/4$, any fixed $C$, and $Q_i(s)\ge R^{-a}$,
$$
Q_i(s+u)=(1+o(1))Q_i(s)\qquad(|u|\le CD)
\tag{14}
$$
uniformly. Indeed integrate (13) using exponent $a+1$ up to the first possible crossing of $R^{-a-1}$. Such a crossing to the right is impossible since $\beta D\to0$. For smaller starting tails, the same argument gives $Q_i(s+u)\le(1+o(1))R^{-a}$ by starting from a crossing to the left if necessary.

With probability $1-O(n^{-30})$ every path of at most $2D$ vertices has sum at most $10D$, by the exponential moment at $1/2$ and $D\gg\log n$. In particular for $s\ge t_0$,
$$
Q_i(s+10D)\prod_{j\ne i}F_j(s)\le\alpha_i+O(n^{-30}).
$$
Together with (12)–(14) this gives
$$
\max_i Q_i(t_0)\le R^{-1/4+o(1)},\qquad
\sum_i Q_i(t_0)\sim\sqrt{\log R}.
\tag{15}
$$
The probability of at most one $T_i$ exceeding $t_0$ is
$e^{-\sqrt{\log R}}(1+\sum_i Q_i(t_0)/F_i(t_0))=o(1)$.

### The depth bound

Let $\mathcal I$ be any subset of labels of total $\alpha$-mass $1-o(1)$ with
$$
\max_{i\in\mathcal I} Q_i(t_0)\le R^{-a+o(1)}
\quad\text{for a fixed }0<a\le1.
\tag{16}
$$
Initially take all labels and $a=1/4$. The [sharp hazard bound](branch-hazard.md), with height bound $h$, gives for $i\in\mathcal I$ and $s\ge t_0$,
$$
Q_i(s+u)\le Q_i(s)\exp\{-(\sqrt a-o(1))\beta u\}+R^{-12},
\qquad u\ge0 .
\tag{17}
$$
Indeed integrate until the upper tail first drops below $R^{-12}$, using $\log(1/Q_i)\ge (a-o(1))\log R$. This threshold is above $n^{-12}$ as $R\le n$.

For fixed $x>0$ put $j=\lceil x/\beta\rceil$. With probability $1-o(1)$ every path from $o$ of length $j-1$ or $j$ has sum $j+o(1/\beta)$, and all prefixes through depth $D$ have sum $O(D)$. This follows by gamma concentration and a union bound since $j\gg\log n$. When $J\ge j$ and the root winner is in label $i$, every other label diverges from its path before depth $D$. The open interval in (4) includes the vertices at depths $|a|+1,\ldots,j-1$, with $a$ the last common ancestor. Their clocks sum to at least $j-1-o(1/\beta)-O(D)$. Removing the initial prefixes in (4) now gives
$$
T_i\ge M_i+2j-o(1/\beta),\qquad M_i=\max_{l\ne i}T_l .
$$
The error here can be taken deterministic on the common high-probability event. Up to probability $o(1)$ we have $i\in\mathcal I$ and $M_i\ge t_0$, by (15). Since $T_i$ is independent of $M_i$, summing (17) at $s=M_i$ and using $\sum_i\mathbb E Q_i(M_i)=1$ yields
$$
\Pr(\beta J\ge x)\le e^{-2\sqrt a\,x}+o(1).
\tag{18}
$$

In particular a fixed positive mass occurs through depth $O(1/\beta)$. Equation (10) now gives $D_k(T')\gtrsim k\beta h/n$ and therefore $h\lesssim h_*$. Applying (7) with this sharper bound gives
$$
\sum_{|i|=D}s_i^2\lesssim(\log R)^3/R .
$$
Discard labels with $s_i>e^{\sqrt{\log R}}/R$ or $\alpha_i>2s_i$. The first group has $s$-mass $o(1)$ by the square bound, and the second has $\alpha$-mass $o(1)$ by (11). The remaining labels have total $\alpha$-mass $1-o(1)$ and $\alpha_i\le R^{-1+o(1)}$. The same argument as for (15) gives (16) with $a=1$ on this set. Thus
$$
\Pr(\beta J\ge x)\le e^{-2x}+o(1)\quad\text{for every fixed }x>0 .
\tag{19}
$$

## 5. A common measure on the cut

Fix $0<l<1<r<\infty$. We work first at fixed $l,r$, and let this interval expand at the end. With $r_i(s)=-\log F_i(s)$ set $Z=\int_l^r y e^{-y}\,dy$. Write $\mathcal H$ for the labels retained in the last paragraph of Section 4 with the additional restriction $Q_i(t(2r))\ge R^{-8}$.

We record three uniform facts on the enlarged time interval
$$
I=[t(2r)-50D,\ t(l/2)+50D].
$$
For large $n$ this interval lies above $h/2$, since $t(2r)\ge t_0$.

1. The sum of $r_i(s)$ over all omitted labels is $o(1)$ uniformly for $s\in I$.
2. For the labels originally retained in Section 4, $\max_i Q_i(s)\le R^{-1+o(1)}$ throughout $I$, by (14)–(16).
3. For all labels changing an argument in $[t(2r),t(l/2)]$ by $O(D)$ changes $r_i$ by $o(1)$ times its value plus $O(R^{-12})$, by (14) and $\max Q_i=o(1)$. The errors summed over labels are $o(1)$ since $\sum r_i\le2r$ before the change.

For the first fact, it suffices by monotonicity and the third fact to bound tails at $t(2r)$. In the root competition use the disjoint events $T_i>t(2r)+10D$ and all other times below $t(2r)$ for the labels omitted at the end of Section 4. Equation (14) and the prefix bound show that their total tail mass is at most $(1+o(1))e^{2r}$ times their total $\alpha$-mass plus $o(1)$. This tends to zero. The additional restriction costs at most $M_* R^{-8}=o(1)$ at this time.

At $s=t(2r)$ the sum of the upper tails is at most $2r$. Applying (17) with $a=1/4$ there shows that $t(l/2)-t(2r)=O_{l,r}(1/\beta)$, since $\max_i Q_i=o(1)$ and $\sum_i R^{-12}=o(1)$ with the sum here over labels. By integrating (13) with exponent ten, every $i\in\mathcal H$ has $Q_i(s)\ge R^{-9}$ on $I$. Otherwise reaching $R^{-9}$ from $R^{-8}$ would cost $\log R$ in logarithmic tail decrease on an interval allowing only $O_{l,r}(1)$. Hence, with $\lambda_i=f_i/F_i$,
$$
(1-o(1))\beta r_i(s)\le\lambda_i(s)\le C\beta r_i(s)
\qquad (s\in I,\ i\in\mathcal H).
\tag{20}
$$
The lower bound uses (H2), $Q_i\le R^{-1+o(1)}$ and $Q_i\sim r_i$. We use (13) for the upper bound.

Define nonnegative weights supported on $\mathcal H$ by
$$
\nu_i=\int_l^r r_i(t(y)) e^{-y}\,dy,\qquad
\mu_i=\nu_i/\sum_{j\in\mathcal H}\nu_j\quad(i\in\mathcal H).
\tag{21}
$$
Their normalizing sum is $Z+o(1)$ by the first fact. Importantly, the same measure $\mu$ works for all the following comparisons. For any real numbers $|\delta_i|\le 20D$ put
$$
y_\delta(s)=\sum_{i\in\mathcal H}r_i(s-\delta_i),\qquad
t_\delta=y_\delta^{-1}.
$$
By the three facts above $y_\delta(t(y))=y+o(1)$ uniformly for $l/2\le y\le2r$. In particular $t_\delta(y)$ lies between $t(2r)$ and $t(l/2)$ for $l\le y\le r$. The negative derivative of $y_\delta$ is at least $(1-o(1))\beta y_\delta$ there by (20), so $|t_\delta(y)-t(y)|=o(1/\beta)$ on $[l,r]$. The other side of (20) now gives, uniformly over all these choices,
$$
\int_l^r r_i(t_\delta(y)-\delta_i)e^{-y}\,dy=(1+o(1))\nu_i
\qquad(i\in\mathcal H).
\tag{22}
$$
In particular the error is relative even at a very small group of labels.

For any vertex $v$ at depth $\lfloor D/4\rfloor$, the $\mu$-mass of its descendant labels tends to zero uniformly. Indeed their sum of $r_i(t(2r))$ is at most $(1+o(1)) e^{2r}$ times the chance the winning leaf is below $v$, plus $o(1)$, by the same disjoint events as before. Use (12) at this level and (21).

## 6. The inner contribution

For $|v|\le D/2$ put
$$
c_v=\Pr\{v\in[i_1,i_2]\}
=1-\sum_{C\text{ component of }T'-v}\mu(C)^2 ,
$$
using two independent labels drawn from $\mu$, viewed as vertices at depth $D$. The bracket denotes the entire connecting path. We claim
$$
p_v\ge(1-o(1))\beta Z c_v
\tag{23}
$$
uniformly. This includes vertices of arbitrarily large degree.

Condition on the waiting times above the cut except $E_v$. With probability $1-o(1)$ all path sums in this region are at most $10D$, by the exponential moment estimate after (14), applied with the missing clock set to zero. For each incoming direction at $v$ its time is the maximum of $T_i+\xi_i(v)$ over its labels, where $\xi_i(v)$ is the sum of clocks strictly between the cut label and $v$. These shifts lie in $[0,10D]$. The directions are conditionally independent.

Fix one direction with label set $S$ and let $U,V_1$ be the conditional distribution functions of its maximum and the maximum over all other directions. Use $u,v_1$ for their densities. Conditioning on the two maxima, its contribution to survival at $v$ as largest direction equals
$$
\int_0^\infty e^{-a}\int_{\mathbb R}u(s+a)v_1(s)\,ds\,da.
$$
If $\mu(S)\mu(S^c)=0$ we need no bound for this direction. Otherwise restrict to $0\le a\le D$ and take shifts $\delta_i=\xi_i(v)-a\mathbf1_{\{i\in S\}}$. Restrict $s$ to $[t_\delta(r),t_\delta(l)]$. On this interval all omitted labels have joint probability $1-o(1)$ of meeting their respective upper cutoffs by the first fact in Section 5. Dropping their nonnegative density contributions and keeping their distribution factors therefore bounds the integrand below by $1-o(1)$ times the product of the two densities for the maxima of the retained shifted labels.

For these two groups (20) adds over labels to give (C2) with $\gamma=(1-o(1))\beta$. Their masses in (C3) are $(1+o(1))Z\mu(S)$ and $(1+o(1))Z\mu(S^c)$ by (22). Thus the restricted density integral is at least
$$
(1-o(1))\beta Z\,\mu(S)(1-\mu(S)).
$$
Integrate against $e^{-a}$, sum over directions and average the conditioned clocks. All errors are uniform relative errors, so the sum gives (23).

### Four cut labels

Use four independent samples of $\mu$. Except with probability $o(1)$ their ancestors at depth $\lfloor D/4\rfloor$ are all distinct, by the last conclusion of Section 5. This event is invariant under all permutations of the samples. On this event take the two paths $[i_1,i_2]$ and $[i_3,i_4]$ and count ordered pairs of vertices, one on each path, having depths at most $D/2$ and distance less than $k$.

The minimal connecting tree has two three-way junctions joined by a segment of length $a$ or a single four-way junction, in which case put $a=0$. All junctions lie above level $\lfloor D/4\rfloor$. Each of the four outer paths has more than $k$ edges still within the depth cutoff. Write $B_j=2j^2-2j+1$ for $j\ge1$ and $B_0=0$.

* One pairing stays on the two sides of the central segment. The distance is $a$ plus the two distances from the respective junctions. The count is $B_{(k-a)_+}$ by using one point at each junction and two at each positive distance.
* Each other pairing shares the central segment. Its $a+1$ vertices each have $A$ partners. Each of the two ends of the first path supplies $2(k-j)-1$ partners from distance $j$, $1\le j<k$. The total is $(a+1)A+2(k-1)^2=B+aA$.

The average of the three counts is at least $B$, since $2aA-B+B_{(k-a)_+}$ is $2a^2$ if $a<k$ and nonnegative otherwise. By independence the unrestricted expected count is the sum of $c_v c_w$ over eligible vertex pairs. Therefore (23) gives
$$
\Pr(d(X',Y')<k,\ \max(|X'|,|Y'|)\le D/2)
\ge(1-o(1))\beta^2 Z^2 B.
\tag{24}
$$
The left side does not depend on $l,r$. Taking lower limits first and then sending $l\downarrow0,r\uparrow\infty$ removes $Z^2$. In particular $D_k(T')\gtrsim B\beta^2$ and hence $h\gtrsim h_*$. Together with Section 4 this proves $h\asymp h_*$.

## 7. The outer contribution

We now have $h\asymp h_*$, $\beta\asymp 1/(kR)$ and $M_*\asymp R$. Define $\widetilde p_v=\Pr(X'=v,G)$ with the common event $G$ of Section 3.

### Comparing shifted locations

Take a descending segment $v_0,\ldots,v_u$ of $T'$, where $1\le u<k$. Assume that all its vertices have degree two in $T'$ and none is the root. Let $U$ be the incoming time from below at $v_u$ and $W$ that from above at $v_0$. These are independent of each other and the clocks of the segment. For an independent $S\sim\Gamma(u,1)$,
$$
p_{v_0}=\mathbb E e^{-|U+S-W|},\qquad
p_{v_u}=\mathbb E e^{-|U-W-S|}.
\tag{25}
$$
For the first formula the $u$ contributing clocks are at $v_1,\ldots,v_u$ and for the second at $v_0,\ldots,v_{u-1}$. In each case the remaining endpoint clock gives the exponential.

Let $d_j$ count the vertices of a path from a leaf $j$ in the upper branch toward $v_0$, excluding $v_0$. The contribution of this leaf to the density of $W$ at $t$ is $g_j(t)\psi_j(t)$, where $g_j$ is the $\Gamma(d_j,1)$ density and $\psi_j$ is nondecreasing by the path comparison in the [hazard proof](branch-hazard.md). On $G$ any maximizing leaf has $t\ge h/2$, since an opposing root direction reaches at least $h-5H$, and $|t-d_j|\le5H$. Also $S\le w$ in the second formula of (25). Keeping these necessary conditions and dropping all other restrictions of $G$ gives
$$
\widetilde p_{v_u}\le\mathbb E_{U,S}\left[\mathbf1_{\{S\le w\}}
\sum_j\int_{\substack{t\ge h/2\\|t-d_j|\le5H}}
 e^{-|U-t-S|}g_j(t)\psi_j(t)\,dt\right].
$$
The endpoint clock integrated out for this upper bound is independent of the retained conditions. Uniformly in this range,
$$
\log\frac{g_j(t+2S)}{g_j(t)}
=-2S+(d_j-1)\log(1+2S/t)
\ge-O\big(w(H+w)/h\big)=-o(1)
$$
by $\log(1+x)\ge x-x^2/2$ for $x\ge0$, (6) and $k\beta=O(1/R)$. In the first formula of (25), evaluate the density of $W$ at $t+2S$ on the same restricted domain. Then $U+S-(t+2S)=U-t-S$. As $\psi_j(t+2S)\ge\psi_j(t)$, comparison gives
$$
p_{v_0}\ge(1-o(1))\widetilde p_{v_u}.
\tag{26}
$$
There is no additive error per vertex, which matters when individual masses are smaller than the probability excluded by $G$.

### Summing all shifts

Fix $M>1$ and let $j_0=\lfloor M/\beta\rfloor<10H$ eventually. Split the tree through this depth into descending chains, marking the root, the branching vertices and the vertices at depth $j_0$. There are $O(M_*)$ marks and chains by (9) and the degree sum. Discard the marks and the first and last $k$ vertices of each open chain, discarding the whole chain if shorter. These exclusions are covered by $O(M_*)$ sets of diameter less than $k$, so their total $p$-mass is $O(\sqrt{M_*D_k(T')})=o(1)$. Also discard depths through $2D$, with mass $o(1)$ by (10).

Let $\mathcal W$ be the remaining vertices through depth $j_0$. For each $v\in\mathcal W$ take the pair $(v,v)$ and both orders of the pairs of $v$ with each ancestor at distance $1,\ldots,k-1$. All pairs are distinct and both depths exceed $D/2$. By (26) their total probability is at least
$$
(1-o(1))A\sum_{v\in\mathcal W}\widetilde p_v^2.
$$
For the square sum use the test function $e^{-2\beta|v|}$. Integrate $2e^{-2t}\Pr(\beta J\le t)$ over positive $t$ and use (19) and Fatou's lemma to get $\liminf\mathbb E e^{-2\beta J}\ge1/2$. Dropping depths beyond $j_0$ loses at most $e^{-2M}$, and all other omissions lose $o(1)$. Thus
$$
\sum_{v\in\mathcal W}\widetilde p_v e^{-2\beta|v|}
\ge\tfrac12-e^{-2M}-o(1),\qquad
\sum_{v\in\mathcal W}e^{-4\beta|v|}
\le\frac{M_*}{1-e^{-4\beta}}\sim\frac{n}{4h\beta}.
$$
Cauchy–Schwarz and then $M\to\infty$ yield
$$
\Pr(d(X',Y')<k,\ \min(|X'|,|Y'|)>D/2)
\ge(1-o(1))A\beta h/n .
\tag{27}
$$

## 8. Optimization

The events in (24) and (27) are disjoint. Set $x=h/h_*$, which is bounded above and away from zero. Using (3) and $\beta=\rho/\sqrt x$, we have
$$
\frac{D_k(T)}{V}\ge\frac{1}{3x}+\frac{2\sqrt{x}}{3}-o(1)\ge1-o(1).
\tag{28}
$$
The last minimum is unique at $x=1$. This proves Theorem 1. Every asymptotically optimal sequence must have height $h\sim n/R$ from any survivor median. The inner event in (24) then contributes one third of the leading probability, and the outer event in (27) two thirds.

**Simultaneous comparison.** For $1\le m=o(\sqrt n)$ evaluate $A,B,L,R,V$ at $k=m$. By the bound at $m$ alone and the [upper bound (U1)](balanced-core.md) with one central vertex, choosing $r\sim R$,
$$
\min_{T}\max_{1\le k\le m}\frac{D_k(T)}{D_k(P_{n+1})}
\sim 3^{1/3}\sqrt\pi\,\frac{(\log L)^{2/3}}{L^{1/6}} .
\tag{29}
$$
Indeed at threshold $j\le m$ the path probability is asymptotic to $(2j-1)/\sqrt{\pi n}$ uniformly. At each step on the path either endpoint is equally likely to be removed, so the difference of the two final positions has the law $\operatorname{Bin}(2n,1/2)-n$, whose probabilities at shifts of magnitude less than $m$ are uniformly asymptotic to $1/\sqrt{\pi n}$. In (U1) with a one-vertex core the middle length $J_4$ vanishes, and $B_j/(2j-1)$ is nondecreasing. Thus the largest leading upper bound for the ratio occurs at $m$. The [subcubic construction](degree-distance.md#13-attainment) also attains (29) when $m\to\infty$.

The proof continues in [Sections 9–13](degree-distance.md). [Sections 14–18](tree-stability.md) study the case of near equality. The supporting lemmas are the [path estimates](branch-hazard.md), [density overlap](overlap.md) and [balanced construction](balanced-core.md).
