# A sharp hazard bound for arbitrary exponential path maxima

Let a nonempty rooted forest have at most $n$ vertices. Attach independent mean-one exponential variables to the vertices. For each root-to-leaf path take the sum over its vertices, and let $T$ be the largest of these sums. Write $F(t)=\Pr(T\le t)$, $Q=1-F$ and $f=F'$. We count path lengths by their numbers of variables. Throughout this note $\Phi,\phi$ denote the standard normal distribution function and density.

**Lemma.** Fix $A>0$. Suppose each path has length at most $D$, with $(\log n)^9\le D\le n$. Uniformly for all these forests and all $t\ge1$ with $\min(F(t),Q(t))\ge n^{-A}$,
$$
 f(t)\ge\frac{1-o(1)}{\sqrt D}\ \phi(\Phi^{-1}(Q(t))).
\tag{H1}
$$
In particular, when $n^{-A}\le Q(t)\le o(1)$,
$$
 -(\log Q)'(t)\ge(1-o(1))\sqrt{\frac{2\log(1/Q(t))}{D}}.
\tag{H2}
$$
Here and below the $o(1)$ is uniform subject to the displayed bounds. For any fixed $C>0$ there is also the estimate
$$
 f(t)\le C_A'\sqrt{\frac{\log n}{D}}\,Q(t)+n^{-A}
 \qquad\left(|t-D|\le C\sqrt{D\log n}\right),
\tag{H3}
$$
where $C_A'$ may depend on $C$. No restrictions on the number or depths of the branching points are required. The estimate (H3) is strengthened in (H8) below for trees with a prescribed ratio of size to height.

## A Gaussian representation

We use the [Gaussian isoperimetric inequality](https://perso.math.univ-toulouse.fr/ledoux/files/2024/01/Gaussian-isoperimetry.pdf) of Sudakov–Tsirelson and Borell. For the standard Gaussian measure $\gamma$ and the Euclidean $r$-neighborhood $E_r$ of a measurable set $E$,
$$
 \gamma(E_r)\ge \Phi(\Phi^{-1}(\gamma(E))+r).
$$
The key point is to represent the exponential forest by independent standard normals with nearly optimal Lipschitz constants for its long path sums. Fix an arbitrarily large constant $B$. We will construct a set $\mathcal G$ of Gaussian measure at least $1-n^{-B}$ on which every path sum has Lipschitz constant $(1+o(1))\sqrt D$. The Lipschitz inequality is between any two points of $\mathcal G$, with no convexity assumption on this set. Taking a maximum preserves the bound.

Start by designating, at each nonleaf, a child of largest subtree size. Chain the vertex to this designated child. The resulting disjoint chains partition the vertices. A root-to-leaf path visits a prefix of each chain it enters, with at most $1+\log_2 n$ such chains. Indeed moving to a nondesignated child at least halves the subtree size. Split each chain from its beginning into blocks of $h=\lceil(\log n)^6\rceil$ consecutive vertices and one possible remainder of fewer than $h$ vertices.

In every full block use a standard normal $Z$ to generate $W=G_h^{-1}(\Phi(Z))$, where $G_h$ is the distribution function of $\Gamma(h,1)$ in rate notation. Independently generate $h$ exponentials $Y_i=-\log(1-\Phi(Z_i))$ from fresh independent standard normals $Z_i$. The block variables are
$$
 X_i=W\frac{Y_i}{\sum_{j=1}^h Y_j}.
$$
These are independent mean-one exponentials, since the normalized exponential vector is uniform on the simplex and independent of the sum, whose law is $\Gamma(h,1)$. This factorization follows by the sum and proportions change of variables, with Jacobian equal to the sum raised to $h-1$. In the remainder of each chain generate independent exponentials directly by $-\log(1-\Phi(Z_i))$. Use separate coordinates for different blocks and chains. There are at most $2n$ normals in total.

For $M=\sqrt{(2B+10)\log n}$ let $\mathcal G$ require that every normal has absolute value at most $M$ and every normalizing sum $\sum Y_i$ in a full block is at least $h/2$. Gaussian tails, a union bound, and $\Pr(\sum Y_i<h/2)\le(e^{1/2}/2)^h$ give $\gamma(\mathcal G^c)\le n^{-B}$ eventually.

## Quantile derivative in a full block

Uniformly on $|Z|\le M$,
$$
 W=(1+o(1))h,\qquad
 \frac{dW}{dZ}=(1+o(1))\sqrt h .
\tag{H4}
$$
Here are details to keep the derivative estimate valid even at the ends of the Gaussian window. Write $G,g$ for the distribution function and density of $(W-h)/\sqrt h$ under a standard normal input. Stirling's formula and the Taylor expansion of $\log(1+x/\sqrt h)$ give
$$
 \log\frac{g(x)}{\phi(x)}=O\!\left(\frac{1+|x|^3}{\sqrt h}\right)
 \qquad(|x|\le 2M).
$$
The gamma exponential bounds at $\pm 2M$ are at most $\exp(-(2-o(1))M^2)$, by expanding $h(u-\log(1+u))$ with $u=\pm 2M/\sqrt h$. For $\epsilon=(1+M)^3/\sqrt h$ this gives both
$$
 G(x)=(1+O(\epsilon))\Phi(x),\qquad
 1-G(x)=(1+O(\epsilon))(1-\Phi(x))
 \quad (|x|\le M+1).
$$
Indeed the omitted tails are negligible relative to $\epsilon\Phi(-M-1)$ by the normal tail estimate. The quantile $y=G^{-1}(\Phi(Z))$ is then in $[Z-O(\epsilon),Z+O(\epsilon)]$. For $Z\ge0$ compare the upper tails at the two endpoints using the positive lower bound for $\phi(x)/(1-\Phi(x))$ on $x\ge-1$. For $Z<0$ use the lower tails and symmetry of the normal. Since $M\epsilon=o(1)$, we have $g(y)=(1+o(1))\phi(Z)$, proving (H4) by differentiation.

## Lipschitz constants along a path

A complete block contributes just $W$. A partially traversed block contributes $W P/S$, where $S=\sum Y_i$ and $P$ is a prefix sum of the $Y_i$. On the Gaussian box the derivative of $-\log(1-\Phi(z))$ is $O(1+M)$ by the normal tail bound. Hence both $P$ and $S$ have Lipschitz constant $O(\sqrt h(1+M))$. At any two points of $\mathcal G$,
$$
 \left|\frac{P}{S}-\frac{P'}{S'}\right|
 \le\frac{|P-P'|+|S-S'|}{S}
 \le\frac2h\left(|P-P'|+|S-S'|\right).
$$
Using (H4) gives a squared Lipschitz bound $O(h\log n)$ for the partial contribution, also valid for a chain remainder. There are at most $1+\log_2 n$ partial contributions on a path. All contributions from different blocks have disjoint inputs, so the squares of their Lipschitz constants add by Cauchy–Schwarz. The resulting squared bound for one path is
$$
 (1+o(1))D+O(h(\log n)^2)=(1+o(1))D.
$$
All estimates are uniform in the forest.

## Passing to the density

Write $L_D=(1+o(1))\sqrt D$ for this bound on the Lipschitz constant of $T$. For $\delta>0$, enlarge the event $\{T\le t\}\cap\mathcal G$ by $\delta/L_D$, then intersect again with $\mathcal G$. Gaussian isoperimetry gives
$$
 F(t+\delta)\ge
 \Phi\left(\Phi^{-1}(F(t)-n^{-B})+\frac{\delta}{L_D}\right)-n^{-B}
\tag{H5}
$$
when $F(t)>n^{-B}$. To pass from (H5) to the original density we use a uniform second-derivative estimate. If the forest has $m$ vertices, set
$$
 P_*=\{y\in[0,\infty)^m:\ \sum_{v\in P}y_v\le1
          \text{ for each root-to-leaf path }P\}.
$$
Then $P_*\subset[0,1]^m$ and $F(t)=t^m\int_{P_*}e^{-t\sum y_i}\,dy$. Differentiation gives $|F''(t)|\le5n^2$ for $t\ge1$ since the integrand including its prefactor has second derivative equal to itself times $(m/t-\sum y_i)^2-m/t^2$.

Set $B=4A+40$ and $\delta=n^{-2A-10}$. Write $p=F(t)$ and $I(p)=\phi(\Phi^{-1}(p))$. For $n^{-A}\le p\le1-n^{-A}$ we have $I(p)\gtrsim n^{-A}$ and $I(p-n^{-B})=I(p)+O(n^{-B}\sqrt{\log n})$ by $I'(u)=-\Phi^{-1}(u)$. Expanding the two sides of (H5), using bounded $\Phi''$, gives
$$
 f(t)\ge\frac{I(p-n^{-B})}{L_D}
       -O(n^2\delta+n^{-B}/\delta).
$$
The error is $o(n^{-A-1/2})$, which proves (H1) by symmetry of $I$. The normal Mills ratio yields (H2).

## Upper estimate and anti-concentration

For a leaf $\ell$ at path length $d_\ell$, let $g_\ell$ and $Q_\ell$ denote the density and upper tail of $\Gamma(d_\ell,1)$. Conditional on its own path having sum $s$, the chance $\psi_\ell(s)$ that this leaf is the maximizer is nondecreasing in $s$. Indeed keep the proportions along the path fixed and all other variables fixed. For each competing leaf, subtract their common prefix. The remainder for $\ell$ increases with $s$, and the competing remainder is unchanged. The conditional winning probability is continuous on $s>0$ by dominated convergence, since each competing remainder has a continuous law. Ties have probability zero. Therefore
$$
 f(s)=\sum_\ell g_\ell(s)\psi_\ell(s),\qquad
 Q(s)\ge\sum_\ell Q_\ell(s)\psi_\ell(s).
$$
If $s=D+O(\sqrt{D\log n})$, first omit leaves whose lengths are below $D-C_1\sqrt{D\log n}$ with $C_1$ sufficiently large depending on $A,C$. Their total contribution to $f(s)$ is at most $n^{-A}$, by $g_\ell(s)=\Pr(\operatorname{Pois}(s)=d_\ell-1)$ and the Poisson lower-tail estimate. For all remaining leaves,
$$
 \frac{Q_\ell(s)}{g_\ell(s)}
 = \sum_{j=0}^{d_\ell-1}\prod_{i=1}^{j}\frac{d_\ell-i}{s}
 \gtrsim\sqrt{D/\log n}.
$$
Indeed the first $\lfloor\sqrt{D/\log n}\rfloor$ terms are bounded below by a positive constant, since each factor there is at least $1-O(\sqrt{\log n/D})$. This proves (H3).

## A tree covering estimate

We return to the notation of the main proof, using $h$ for the height bound and $R$ for the number scale in (1). We need deviations depending on $\log R$, which may be much smaller than $\log n$.

For a rooted tree with at most $n$ edges and height at most $h\le n$, put $U(v)=\sum_{w\in(o,v]}(E_w-1)$ and $\mathcal Z=\max_v|U(v)|$. Uniformly for $u\ge0$,
$$
 \Pr\!\left\{\mathcal Z>
 C\left(\sqrt{h(\log(en/h)+u)}
       +(\log(en))^2+u\log(en)\right)\right\}\le e^{-u}.
\tag{H6}
$$
The estimate also applies to a forest of at most $n$ vertices by attaching all roots to a dummy root.

For $r_j=h 2^{-j}$ choose maximal $r_j$-separated sets $P_j$ in the vertex metric, requiring distances strictly larger than $r_j$. Take $P_0=\{o\}$ and stop at the first $J$ with $r_J<1$, so $P_J$ contains all vertices. At each level $|P_j|\le Cn/r_j$. Indeed balls of radius $\lfloor r_j/2\rfloor$ are disjoint and each has at least $\lfloor r_j/2\rfloor+1$ vertices unless it already covers the whole tree. Give each point of $P_j$ a parent in $P_{j-1}$ at distance at most $r_{j-1}$ by maximality. The increment in $U$ along each parent link is a signed sum of at most $r_{j-1}$ independent centered exponentials. The bound $\log\mathbb E e^{\lambda(E-1)}=-\lambda-\log(1-\lambda)\le\lambda^2$ for $|\lambda|\le1/2$ gives the tail estimate $2e^{-s}$ at threshold $C(\sqrt{r_j s}+s)$ by exponential Markov bounds in both signs. Use $s=C_1(\log(en/h)+j)+u$ and sum over links. With $C_1$ large enough the failure probability is at most $e^{-u}$. Summation down a chain gives (H6), since $\sum_j2^{-j/2}\sqrt{1+j}$ converges and $J=O(\log(en))$.

Suppose now that $R\to\infty$, $h\ge(\log n)^9$, $R\le n$ and $\log(en/h)=O(\log R)$. We conclude, for each fixed $A>0$,
$$
 \Pr(\mathcal Z>C_A\sqrt{h\log R})\le R^{-A},
 \qquad
 \mathbb E[\mathcal Z\mid\mathcal E]\le C_A'\sqrt{h\log R}
 \quad\text{whenever }\Pr(\mathcal E)\ge R^{-A}.
\tag{H7}
$$
The constants in (H7) and (H8) can depend on the implied constant in $\log(en/h)=O(\log R)$. For the first bound use $u=A\log R$. For the second take $u=A\log R+j$ and $j=0,1,\ldots$, and sum the resulting thresholds against the conditional tail bounds $e^{-j}$. The error terms involving $\log n$ are absorbed because $h\ge(\log n)^9$.

## The density upper bound at the effective scale

For any of the forests of height at most $h$ under these assumptions, its maximum path sum satisfies
$$
 f(t)\le C_A\sqrt{\frac{\log R}{h}}\,Q(t)
 \qquad (t\ge h/2,\ Q(t)\ge R^{-A}).
\tag{H8}
$$
Use the notation of the upper estimate in the hazard lemma, writing $W$ for the maximizing leaf. The monotonicity of $\psi_\ell$ gives
$$
 f(t)\le \sum_\ell\frac{g_\ell(t)}{Q_\ell(t)}\,\Pr(W=\ell,T>t).
$$
For $t\ge h/2$ the ratio in the summand is at most
$$
 C\left(\frac1{\sqrt h}+\frac{(t-d_\ell)_+}{h}\right).
$$
Indeed if $d_\ell<t/2$ the claim follows from the trivial upper bound one. Otherwise put $b=h^{-1/2}+(t-d_\ell)_+/h$. In the downward product formula after (H3), the first $\lfloor c/b\rfloor+1$ terms are bounded below by a fixed positive constant for small absolute $c$, since each factor is at least $1-O(b)$ and the number of factors is at most $c\sqrt h$. When $b$ is bounded below the trivial upper bound again suffices. Finally, $(t-d_W)_+\le\mathcal Z$ on $T>t$, so (H7) proves (H8). This avoids a union over all $n$ leaves in the moderate-deviation regime.
