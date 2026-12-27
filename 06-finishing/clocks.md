# A uniform bound on the size of a sibling component

**Update.** [The two-segment argument](nonstar.md) uses Sections 1–3 to exclude every nonstar. The [star argument](README.md#the-star-case) uses (3) below. The earlier bounds in Sections 3–5 are retained for comparison.

**Research draft.** In the [tree reconstruction problem](README.md), suppose a connected simple graph has the same labelled finishing matrix as a tree, but differs from it. By the [sibling reduction](extension.md) the extra edges form a graph on the leaves whose components join siblings. Every such component has **bounded order, with an absolute bound independent of the tree**. Every component has fewer than $10^{18}$ vertices. For a star even the total number of leaves is bounded.

Here are the main estimates. Write $s$ for a component order, $d$ for its maximum added degree, and use natural logarithms except when a base is shown.

* If the tree is not a star then $d+1<10\log s$.
* For a star with $N$ leaves let $s_*$ be the largest component order. Then $N<s_*^8$ and for $N\ge10^9$ every component has $d+1<20\log s_*$.

Combining these bounds with [the earlier lower bound on the degree](sparse.md) gives the assertion. This leaves a large finite family of possible **local** graphs. It does not bound the size of a general tree, or decide whether any of the remaining graphs can occur.

## 1. Densities for the last discovery

Fix an added component $S$ of order $s$ with common parent $c$. At $c$ use independent rate-one Poisson clocks along outgoing edges, freezing time during each excursion back to $c$. Excursions into $S$ and into its complement are independent. Write $\tau$ for the time at which all of $S$ has been visited, $F$ for its distribution function, $E=1-F$, and $f=F'$. Write $G$ for the distribution function of the time to cover all leaves outside $S$. There is at least one such leaf. These times have continuous densities. A tie between groups has probability zero. Within a single excursion, keep discoveries in their original order.

Let $f_i(t)\,dt$ denote the probability that $S$ finishes in $dt$ with $i$ last. In particular $f=\sum_{i\in S}f_i$. As in [the local formula](extension.md), for nonempty $A\subseteq S$ let $\lambda_A$ be the rate of excursions hitting $A$, and $h_A(i)$ the rate of excursions first hitting $A$ at $i$, zero off $A$. Write $\lambda_i=\lambda_{\{i\}}$, $m=\min_i\lambda_i$, $M=\max_i\lambda_i$. The [degree estimates](sparse.md) give

$$
2\le m\le M\le d+1\le 2M,\qquad M\le s,
$$

using the exclusion of degree one. Also $M\ge5/2$ by the [cycle exclusion](cycles.md). Directly from the first excursion hitting $i$,

$$
f_i(t)\le \lambda_i e^{-\lambda_i t},\qquad
e^{-mt}\le E(t)\le s e^{-mt}. \tag{1}
$$

Let $F^x$ include an extra independent initial walk from $x\in S$ to $c$, and put $D_x=F^x-F$. With $B=I+L_S$ denoting the identity plus the Laplacian of the added graph on $S$, we have the vector identity

$$
(BD)_i=f_i. \tag{2}
$$

Indeed let $r_A(x)$ be the probability that the initial walk avoids $A$. First-step equations and reversal give $\mathbf 1-Br_A=h_A$, with $B\mathbf 1=\mathbf 1$. Inclusion-exclusion gives

$$
D_x(t)=\sum_{A\ne\varnothing}(-1)^{|A|-1}(1-r_A(x))e^{-\lambda_A t},
\qquad
f_i(t)=\sum_{A\ni i}(-1)^{|A|-1} h_A(i)e^{-\lambda_A t}.
$$

For the second formula, at the first visit to $i$ exclude other vertices still unseen. A term indexed by $A$ requires no previous excursion meeting $A$ and the current excursion first meeting $A$ at $i$. These formulas prove (2).

Write $a=P_{xy}$ for any distinct $x,y\in S$, and $b=P_{ci}$ for any $i\in S$. They are fixed by the tree and $a>b>0$. The probability that the outside wins increases by $sb-(s-1)a$ on starting at any $x$ instead of $c$. This increase is $\int D_x G'$. Apply (2) to the constant vector of increases. For every $i\in S$ we obtain

$$
\int_0^\infty f_i G\,dt=b,\qquad
\int_0^\infty f_i G'\,dt=sb-(s-1)a<b. \tag{3}
$$

The first integral just counts wins by $i$. Thus the conditional time $T_i$ of a win by $i$ has density $f_i G/b$ and satisfies $\mathbb E[G'(T_i)/G(T_i)]<1$.

## 2. A bound for every group of excursions

For any nonempty group of target leaves, let $F$ again be the coverage distribution function in a Poisson excursion process and $E=1-F$. For $t>0$,

$$
t F'(t)\ \ge\ -E(t)\log E(t)\ \ge\ E(t) F(t). \tag{4}
$$

Here is a proof to include arbitrary dependence among the leaves hit in a single excursion. Split the Poisson process into finitely many types according to the subset hit. A type of rate $r$ is absent by time $t$ with probability $q=e^{-rt}$, independently of the others. Failure is an increasing event in the absence indicators.

For a nonnegative random variable $U$, set $\operatorname{Ent}(U)=\mathbb E[U\log U]-\mathbb E[U]\log\mathbb E[U]$, with $0\log 0=0$. For independent coordinates this is bounded by the sum of the expected entropies obtained by varying one coordinate at a time. Indeed decompose entropy as the expected entropy in the last coordinate plus the entropy of the average over that coordinate. Iterate, using convexity to move the averages outside the remaining entropies. Convexity follows from joint convexity of $x\log(x/y)$, the perspective of $x\log x$.

For the failure indicator the one-coordinate entropy is $-q\log q$ when the coordinate is pivotal and otherwise zero. Summing gives $t F'(t)$ by differentiating the multilinear probability in the absence parameters. The full entropy is $-E\log E$, proving (4).

In particular if one target has hitting rate at most $r>0$, then $E(t)\ge e^{-rt}$ and

$$
\frac{F'(t)}{F(t)}\ge\frac{\phi(E(t))}{t}\ge\frac{r}{e^{rt}-1},
\qquad \phi(u)=\frac{-u\log u}{1-u}. \tag{5}
$$

We used that $\phi$ increases on $(0,1)$, by $\log u\le u-1$.

## 3. A tree with more than one internal vertex

At least one internal edge leaves $c$. Some outside leaf can be reached only by an excursion beginning with this edge, so its hitting rate is at most one. By (5),

$$
G'/G\ge 1/(e^t-1).
$$

It follows that $G(t)=(1-e^{-t})H(t)$ with $H$ nondecreasing. This is the constraint we need on the rest of the graph.

**The slowest rate.** We claim

$$
\frac{2m}{m+1}s^{-1/m}<1. \tag{6}
$$

Otherwise we show $\int f(G'-G)\,dt\ge0$, contradicting the sum of (3). Write $H$ as a mixture of steps $\mathbf 1_{[u,\infty)}$, including its right limit at zero as an atom there. Here $0\le H\le1$ since it increases to one. It suffices to prove, for every $u\ge0$,

$$
(1-e^{-u}) f(u)+\int_u^\infty (2e^{-t}-1)f(t)\,dt\ \ge\ 0. \tag{7}
$$

The first term is the jump contribution to $\int f\,dG$. This decomposition also follows directly by expanding $dG=e^{-t}H\,dt+(1-e^{-t})\,dH$.

Divide (7) by $E(u)$ and put $v=-\log E(u)$, $w_0=(\log s)/m$, $w=w_0+v/m$. By (1), $u\le w$ and for $t\ge u$,

$$
\Pr(\tau>t\mid\tau>u)\le\min(1,e^{-m(t-w)}).
$$

Thus $\tau$ given $\tau>u$ is stochastically bounded above by $w$ plus an exponential of rate $m$. Let $K(z)=\int_0^1 e^{-zr}\,dr$. By (4) and monotonicity of $K$, the left side after division is at least

$$
vK(w)+\frac{2m}{m+1}e^{-w}-1.
$$

This also holds at $u=0$, when $v=0$. Since $K(w)\ge e^{-w_0}K(v/m)$, the first term is at least $m e^{-w_0}(1-e^{-v/m})$. Using $m\ge1$, the full expression is at least $2m e^{-w_0}/(m+1)-1$, nonnegative if (6) fails. This proves (6), hence $m<\log_2(e s)$ since $(1+1/m)^m\le e$.

**The fastest rate.** Choose $i$ with $\lambda_i=M$. By (3), (5) and Jensen's inequality for the convex function $1/(e^t-1)$, $\mathbb E T_i>\log 2$. Also

$$
\mathbb E e^{(M-m)T_i}
\le \frac{M}{b}\int_0^\infty e^{-mt}G(t)\,dt
\le \frac{M}{mb}\int_0^\infty E(t)G'(t)\,dt
=\frac{sM}{m}.
$$

Here we integrated by parts and used (1). Jensen now gives $M-m\le\log_2(sM/m)\le 2\log_2 s$. Thus $M<(3\log s+1)/\log 2<5\log s$ for $s\ge11$, as required.

## 4. The star

Let $N$ be the number of leaves and now use $M$ for the largest individual rate **over the entire star**. Choose a maximizing leaf $i$, let $S$ be its component, and let $s_*$ be the maximum component order. Every component has at least eleven vertices by the [finite certificate](certificate.md), and there are at least two components. The star gives $a=1/(N-1)$ and $b=1/N$. Equation (3) becomes

$$
\mathbb E\left[\frac{G'(T_i)}{G(T_i)}\right]=\frac{N-s}{N-1}. \tag{8}
$$

The outside distribution $G$ is a product of the coverage distributions of the other components. The left side sums their expected logarithmic derivatives. By (1) the density of $T_i$ is at most $NM e^{-Mt}$. Hence

$$
V=N e^{-M T_i}\quad\text{has density at most one},
\qquad \Pr(V\le u)\le u\quad(0\le u\le1).
\tag{9}
$$

In particular $\min(1,V)$ stochastically dominates a uniform variable on $[0,1]$.

### Missing leaves in one outside component

Fix any outside component of order $k$ and write $F_0$ for its coverage distribution function. Independently mark each of its unvisited vertices $v$ with probability $\exp(-(M-\lambda_v)t)$. The number $Y$ of marks has mean $kz$, where $z=e^{-Mt}$. For $u\ne v$ the probability of two marks at $u,v$ is

$$
z^2 \exp(D_{uv}t),\qquad D_{uv}=\lambda_u+\lambda_v-\lambda_{\{u,v\}}.
$$

This $D_{uv}$ is the rate of excursions hitting both vertices. Write $p_{uv}$ for the chance from $u$ of reaching $v$ before $c$. It is at most $1/2$ by the one-edge comparison in [the degree bound](sparse.md). After the first hit of the pair the chance of seeing the other is at most $1/2$, so $D_{uv}\le\lambda_{\{u,v\}}/2$, giving $D_{uv}\le2M/3$. Thus the first two inclusion-exclusion terms give

$$
1-F_0(t)\ge \Pr(Y>0)\ge kz\left(1-\tfrac12(k-1)z^{1/3}\right). \tag{10}
$$

A second bound retains the variation of $D_{uv}$. Let $R$ be the inverse of the identity plus the Laplacian of this component. Then $R_{uv}=p_{uv}/\lambda_v$ for $u\ne v$, since the column $R_{*v}$ solves the hitting equations with boundary value $1/\lambda_v$ at $v$ and zero at $c$. Equivalently apply $\mathbf 1-Br_{\{v\}}=h_{\{v\}}$ in this component. By symmetry and $R\mathbf 1=\mathbf 1$,

$$
D_{uv}\le\lambda_u p_{uv}+\lambda_v p_{vu}
=2\lambda_u\lambda_v R_{uv},\qquad
\sum_{v\ne u}D_{uv}\le2M^2.
$$

Use the chord upper bound for the exponential on $[0,2Mt/3]$ and sum over ordered pairs. This gives

$$
\mathbb E Y^2\le kz+k^2z^2+3 k M z^{4/3},\qquad
1-F_0(t)\ge\frac{kz}{1+kz+3M z^{1/3}}. \tag{11}
$$

The second inequality is Cauchy-Schwarz applied to $Y\mathbf 1_{\{Y>0\}}$.

### Two consequences for the star

Put $t_0=(\log N)/M$. Suppose first that $N\ge s_*^8$. For $t\ge t_0$, (10) gives $1-F_0(t)\ge0.98k e^{-Mt}$ because $s_*\ge11$. Using (5), $\phi(u)\ge-u\log u$ and $\log k\le(\log N)/8$ gives

$$
\frac{F_0'(t)}{F_0(t)}
\ge 0.98 k e^{-Mt}\left(M-\frac{\log k}{t}\right)
\ge 0.98\cdot\frac78 M k e^{-Mt}.
$$

For $t<t_0$ the lower bound $\phi(1-F_0(t))/t$ in (5) is at least its value at $t_0$. Thus replace $e^{-Mt}$ in the last expression by $\min(e^{-Mt},1/N)$ to get an all-time bound. Summing over components and taking expectations in (8) using (9) gives

$$
\frac{N}{N-1}\ge 0.98\cdot\frac78\cdot\frac M2.
$$

This contradicts $M\ge5/2$ and $N\ge22$. We conclude $N<s_*^8$.

Next suppose $N\ge10^9$. For $t\ge t_0$ the denominator in (11) is at most $A=2+3M N^{-1/3}$. By (4) and monotonicity of $1-F_0$ we have at every $t>0$

$$
\frac{F_0'(t)}{F_0(t)}
\ge \frac{k}{A}\frac{e^{-M\max(t,t_0)}}{\max(t,t_0)} .
$$

With $U=\min(1,V)$ the right side at $T_i$ is $kM U/[AN(\log N-\log U)]$. This increases with $U$. By (9) and Jensen under the probability density $2u$ on $[0,1]$,

$$
\mathbb E\frac{U}{\log N-\log U}\ge
\int_0^1\frac{u}{\log N-\log u}\,du\ge\frac1{2\log N+1}.
$$

Insert this in (8) and cancel $N-s$. It follows that

$$
M\le \frac{N}{N-1}(2\log N+1)(2+3M N^{-1/3}).
$$

The prefactor is less than $2.06\log N$ and the coefficient of $M$ on the right is less than $0.13$ since $(\log N)N^{-1/3}$ decreases in this range. Moving this term to the left gives $M<5\log N$.

If $s_*\ge\sqrt N$ this already gives $M<10\log s_*$. Otherwise use (11) and $\phi(u)\ge-u\log u$ as in the first argument, with $1/A$ in place of $0.98$ and $1/2$ in place of $7/8$. This gives $M\le4 A N/(N-1)$, hence $M<9$ since $N\ge10^9$. In either case $M<10\log s_*$.

## 5. An explicit cutoff

Let $s$ denote the component order in the nonstar case and the largest component order in the star case. When $s\ge10^{18}$ we have $M\le10\log s$ in both cases. In the star case use the local maximum rate of the largest component, which is bounded by the global maximum. Put $L=\lceil 6(d+1)\log(4sM)\rceil$. Then $L\le13M\log(4sM)$ and $\log(4sM)\le3\log s$. Equation (8) of [the degree bound](sparse.md) gives

$$
s\le L\{2+27M^3\log(4sM)\}
\le13\cdot29\cdot9\cdot10^4(\log s)^6.
$$

At $10^{18}$ the last expression is less than $10^{18}$, even replacing its logarithm by $42$. Since $s/(\log s)^6$ increases thereafter, this is impossible. Thus every component has fewer than $10^{18}$ vertices. The purpose of this coarse cutoff is to make the finiteness assertion effective. The order-ten enumeration is still far from this range.

## Independent check of the identities

[The checker](verify_clocks.py) works with graphs that need not have the same finishing matrix as their underlying tree. For each connected component type through order six it adds a parent and one or two outside paths. The outside distribution is the product of $1-\exp(-t/\ell)$ over the path lengths $\ell$, by gambler's ruin on each path. The program integrates the density expansion exactly and compares both integrals to a full visited-set recursion on the resulting graph. For the second integral it multiplies the vector of outside probability increases by $B$, without assuming the entries are equal. It also checks the two-point rate bounds used in (10) and (11). These [small cases](clocks.txt) test the identities independently of the asymptotic argument.
