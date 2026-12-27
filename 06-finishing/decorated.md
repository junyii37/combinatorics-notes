# Last discoveries for every diverging sublogarithmic mean degree

**Research draft for independent review.** Let $H$ have the law of $G(n,p)$ on $n$ labels conditioned on connectivity, where
$$
 \Lambda=\log n,\qquad d=np\longrightarrow\infty,\qquad d=o(\Lambda).
 \tag{1}
$$
Run simple random walk on $H$ starting at $x$, counting $x$ as visited at time zero. We determine the joint law of any fixed number of last discoveries. The result includes their times in jumps with a deterministic centering, their labels in total variation given the graph, and the number of side branches on their paths toward the high-degree part.

The cover time on the giant component of an unconditioned random graph was studied by [Cooper and Frieze](https://doi.org/10.1002/rsa.20201). In particular their argument uses the optimization of pendant length against multiplicity. Here we work under the connected law, allowing its probability to be very small. We use the breadth-first representation in [van der Hofstad and Spencer, Section 1](https://arxiv.org/pdf/math/0502579#page=3) for that probability. Our local counting and energy estimates are given below. We use [the pruning argument](pruned-recovery.md), abbreviated **P**, for elementary graph estimates, and the deterministic saddle calculation of [the length note](lengths.md), abbreviated **L**.

The parameters can be compared directly to the first-order result of Cooper and Frieze. Write $c=Np$ and $x=1-e^{-cx}>0$ for their giant fraction. Under the formal substitution $n=xN$, $d=cx$, one has $cx-\log c=\log((e^d-1)/d)$ and $cx(2-x)N=n(d+2d/(e^d-1))$. These are the parameters $a$ and $v_n$ below. Conditioning on an exact component size requires a separate argument, and the leading term alone does not specify the fluctuations.

For process approximations see [Prata de Paula, Theorem 3](https://impa.br/wp-content/uploads/2017/08/tese_dout_.alan_prata_paula.pdf#page=22) on independent exponential lifetimes in a fixed late window and [Hartung and Klippel, Section 9](https://arxiv.org/pdf/2610.26363#page=19) on marked late points in fixed-degree random regular graphs. Here the marks record the actual pendant structure.

## 1. Statements

Put
$$
 q=e^{-d},\quad \rho=\frac{dq}{1-q},\quad
 a=-\log\rho=d-\log d+\log(1-q),\quad
 v_n=n(d+2\rho).
 \tag{2}
$$
The parameters for lengths, weights and centering are
$$
\begin{gathered}
 K=\lceil 2\Lambda/d\rceil,\quad m=\frac{\Lambda}{2a},\quad
 A=\frac{a}{m},\quad v=\operatorname{dist}(m,\mathbb Z),\quad
 T=\frac{\Lambda^2}{4a}-av^2,\\
 H_j=(j-m)^2-v^2,\quad Z_n=\sum_{j=1}^K e^{-A H_j},
 \quad \gamma_j=\frac{e^{-A H_j}}{Z_n},\\
 b_n=T+m(\log Z_n+a/d),\quad
 \lambda_j=\frac1j-\frac1{j^2d},\qquad
 \mu_j=n\rho^j .
\end{gathered}
 \tag{3}
$$
Here $T$ is the integer maximum of $j(\Lambda-ja)$, $m\sim K/4\to\infty$ and $T\sim K^2d/16$. Define
$$
 J_n=\{1\le j\le K:|j/m-1|\le(\log\Lambda/\Lambda)^{1/4}+2/m\}.
$$

For the following graph construction use $\alpha=10^{-10}$. Repeatedly delete vertices with fewer than $\alpha d$ remaining neighbors until none can be deleted. The surviving vertices are *high* and the others *low*. This gives the unique largest induced subgraph of minimum degree at least $\alpha d$, since such a subgraph survives every deletion. Degrees mentioned without qualification are in $H$.

A selected label $i$ of length $j$ is defined by these requirements.

* A high vertex $b$ of degree in $[d-2d^{3/4},d+2d^{3/4}]$ has exactly one low neighbor. That neighbor belongs to a tree $S$ of at most $K$ vertices forming a component of the induced low graph. The one edge to $b$ is the only edge out of $S$.
* The unique vertex of $S$ farthest from $b$ is $i$, at distance $j$ from $b$.

Then $i$ is a leaf. Write $D_j$ for the selected labels of length $j$ and $D=\bigcup_{j\in J_n}D_j$. This use of $D_j$ permits branches and differs from P. The selected trees are disjoint and have distinct high roots. For $i\in D_j$, let $C(i)$ be the number of edges from the $j$ low vertices on its root path to vertices off that path. In particular $C(i)=0$ means the path has no side branches. Give each $i\in D$ weight $e^{-\lambda_j b_n}$ at its length and normalize these weights to a probability measure $\sigma_H$. It is defined with high probability.

Write $I_l$ for the $l$-th last discovered label and $N_l$ for the number of jumps at its discovery. Thus $N_1$ is the cover time and $N_1>N_2>\cdots$.

**Theorem 1.** For every fixed positive integer $r$, with high conditional probability over $H$, uniformly over $x$ the following coupling exists. Let $Y_1,\ldots,Y_r$ be independent samples from $\sigma_H$. Independently take $E_1,\ldots,E_r$ independent exponential variables of mean one, and put $X_l=-\log(E_1+\cdots+E_l)$. Then for each fixed $\epsilon>0$,
$$
 \Pr\left(\exists\,l\le r:\quad
 I_l\ne Y_l\quad\text{or}\quad
 \left|\frac{N_l/v_n-b_n}{m}-X_l\right|>\epsilon\right)=o(1).
 \tag{4}
$$
In particular $(N_1/v_n-b_n)/m$ has limiting distribution function $\exp(-e^{-u})$ at $u\in\mathbb R$. The reference law of length and side-branch count for one sample $Y_l$ is within $o(1)$ in total variation of
$$
 \gamma\ \otimes\ \operatorname{Pois}(m\rho).
 \tag{5}
$$
The normalization $v_n$ in (4) can also be replaced by the observed sum of degrees $V$.

**Corollary.** The three length regimes in L, Section 5 hold with (2)–(3). In particular for $d=o(\sqrt{\Lambda})$ the normalized lengths $\sqrt{2A}(j-m)$ have independent standard normal limits, independent of the limiting times. The probability that the last selected path has no side branches equals $e^{-m\rho}+o(1)$. When $d-\log\Lambda$ tends to $+\infty$, a constant $c$, or $-\infty$, this probability tends respectively to
$$
 1,\qquad \exp(-e^{-c}/2),\qquad 0.
$$
Indeed $m\rho\sim\Lambda e^{-d}/2$. A second effect of conditioning, on normalization by $nd$, is described in Section 9.

The conclusions concern the law of the last discoveries. This proof gives neither a graph recognition theorem throughout (1) nor a relative error at each rare label.

## 2. Connectivity on a slightly smaller vertex set

For $N$ in $[n-2K,n]$ write $c_N$ for the unconditioned probability of connectivity of $G(N,p)$ at the same $p$. Uniformly in this interval,
$$
 c_N=(1+o(1))(1-(1-p)^N)^{N-1}.
 \tag{6}
$$
Here and in the ratio below the error is relative. We recall the exploration argument for precision in this range.

Start breadth-first search from a fixed root. At each stage pop one queued vertex and test its edges to all unseen vertices. All these bits are fresh. Thus each nonroot can use its own independent list of $N$ Bernoulli trials, stopping on the first success, with unused trials filled independently. To be connected every list needs a success. Conditional on this event, of probability $(1-(1-p)^N)^{N-1}$, the first successes are independent truncated geometric variables on $1,\ldots,N$. The queue survives exactly when for each $1\le t<N$ at least $t$ of the $N-1$ successes occur by stage $t$. This is the exploration representation of van der Hofstad and Spencer cited above.

For $t\le 1/p$ the mean number of successes by $t$ is at least $(N-1)pt/2$. The binomial lower tail below $t$ is $e^{-\Omega(dt)}$, summable to $o(1)$. For $1/p<t\le N/2$ the mean is at least $(1-e^{-1})(N-1)$, giving a total error $o(1)$. Finally when $t=N-j>N/2$ the mean number still waiting after $t$ is bounded by
$$
 (N-1)\frac{(1-p)^t(1-(1-p)^j)}{1-(1-p)^N}
 \le 2dj e^{-d/3}.
$$
The chance of at least $j$ still waiting is at most $(2ed e^{-d/3})^j$, again summable to $o(1)$. This proves (6).

Set
$$
 R=\frac{\exp[-dq/(1-q)]}{1-q},\qquad
 z=d e^{-d} R=\rho e^{-\rho}.
$$
For $0\le s\le2K$,
$$
 \frac{c_{n-s}}{c_n}=(1+o(1))R^s.
 \tag{7}
$$
Indeed for $u=-\log(1-p)$ and $f(t)=(t-1)\log(1-e^{-ut})$ the derivative at $n$ is $\log(1-q)+dq/(1-q)+O(\Lambda^3/n)$, and $f''(t)=O(\Lambda^2/n)$ on the interval. Taylor's formula and (6) give (7). In particular we keep $R^s$ even if it is far from one.

### Deterministic normalization of the jump counts

Let $e(H)=V/2$, $M_0=\binom n2$ and $p_t=pe^t/(1-p+pe^t)$. The conditional moment generating function is
$$
 \mathbb E e^{t e(H)}=(1-p+pe^t)^{M_0}\frac{c_n(p_t)}{c_n(p)}
$$
by the independent-edge law. For $|t|\le n^{-2/3}$ use (6) uniformly, since its proof applies unchanged to all $p_t$ there. With $q_n=(1-p)^n$ the log of this expression is
$$
 t\left(M_0p+(n-1)d\frac{q_n}{1-q_n}\right)
    +O(n\Lambda^2t^2)+o(1).
$$
Indeed $p'_t=p_t(1-p_t)$, so the derivative of $(1-p_t)^n$ is $-np_t(1-p_t)^n$, with second derivative $O(\Lambda^2)$. The linear coefficient differs from $v_n/2$ by $O(\Lambda^3)$ using $q_n=q(1+O(d^2/n))$. Exponential Markov at $t=\pm n^{-2/3}$ yields
$$
 |V-v_n|\le n^{3/4}
 \tag{8}
$$
with high conditional probability. It follows that $|V/v_n-1|\Lambda=o(1)$.

## 3. Geometry and spectral estimates

We specify the graph bounds used in the new range, since a factor polynomial in $\Lambda$ times $e^{-cd}$ need no longer tend to zero. Write $U$ for the low set, $H_0$ for the induced high graph and $m_0=\lceil n/d^{3/4}\rceil$.

With high conditional probability the following all hold.

1. The maximum degree is at most $10\Lambda$ and $|U|\le n e^{-(1-2\beta)d}$ with $\beta=10^{-5}$. Every component of the induced low graph has at most $K$ vertices. Each such component is a tree and attaches to any given high vertex by at most one edge.
2. Every $j\le m_0$ vertices span at most $\sqrt d\,j$ edges. For $m_0\le j\le n/2$ every set of $j$ vertices has boundary at least $dj/4$ and volume at most $20dj$.
3. The normalized spectral gap is bounded below by an absolute positive constant on $H_0$ and by $c\Lambda^{-4}$ on $H$.

For the proof use P(4), the elementary conditioning inequality proved there and in [the forest argument](forest-recovery.md), Section 2. For prescribed edges $E$ on a label set $B$ and a decreasing event on the remaining bits its usual probability given $E$ is multiplied in the joint conditional upper bound by at most
$$
 p^{|E|}(1-2(1-p)^{n-1})^{-|B|}.
 \tag{9}
$$
This uses just $d\to\infty$ and $np^2=o(1)$. In the maximum degree bound the correction is now $e^{o(\Lambda)}$, still absorbed by the star bound $n(ed/(10\Lambda))^{10\Lambda}$. For spanning, boundary and volume use P, Section 2. Those estimates keep the correction on large sets. In detail, for the first bound there the summands are at most
$$
 (en/j)^j(ej\sqrt d/(2n))^{\lceil\sqrt d\,j\rceil} e^{4j(1-p)^{n-1}}
$$
when the edge count is feasible. They sum to $o(1)$ since $\log(n/j)\ge(3/4-o(1))\log d$ and the second base has log at most $-\log(n/j)/4$. The boundary estimate follows by a decreasing binomial tail and the sum $\sum_{j\ge m_0}(en/j)^j e^{-dj/16}$. The volume upper bound requires $10dj$ distinct incident edges, giving the same sum with $e^{-dj/16}$ replaced by $(e/10)^{10dj}$ and a global factor $e^{4n(1-p)^{n-1}}$. These bounds tend to zero.

For $l\le\Lambda^4$ labels, with $j$ of them marked and each mark having fewer than $\alpha d$ neighbors outside those labels, the expected number of connected witnesses with specified spanning tree is bounded by
$$
 n(10d)^l e^{-(1-\beta)jd}.
 \tag{10}
$$
As in P(5) the plane tree shapes and mark choices cost at most $8^l$. The correction in (9) is $e^{o(l)}$ and is absorbed into $10^l$. The external tests are independent before conditioning with the binomial lower-tail bound used in P, since $lp=o(1)$. For witnesses rooted at a fixed label omit the factor $n$ by starting the plane tree there. Requiring a cycle costs an extra factor $l^2p$ by prescribing one more edge.

At every stage of the deletion all vertices of any current deleted component satisfy these external tests for that component. A previously deleted neighbor cannot be outside it. At a first crossing of size $K$ the component has size at most $1+10\Lambda K$ on the maximum degree event. Summing (10) for $l=j>K$ up to that bound costs $o(1)$ by $Kd\ge2\Lambda$. The expected total number of vertices in witnesses with $l=j\le K$ is at most $n e^{-(1-\beta-o(1))d}$. Markov's inequality proves the bound on $|U|$. A cycle in a low component or two incidences of that component with the same high vertex costs at most
$$
 \sum_{j\ge1}2d(j+1)^2(10d)^{j+1}e^{-(1-\beta)jd}=o(1)
$$
using the cyclic bound with $l=j$ or $j+1$ within the size cap. These proofs also hold for the connected graph on any $n-s$ labels, $s\le2K$, retaining the threshold $\alpha d$ and the cap $K$, since the changed mean differs by $O(Kp)$ and all inequalities have slack.

For the spectral gaps use the conductance proof in P, Section 4. For $j\le m_0$ high vertices the high boundary is a fixed positive fraction of their high volume by minimum degree and the internal edge bound. For $m_0\le j\le n/2$ use the improved estimate
$$
 dj/4-\alpha d|U|\ge dj/5,
$$
since every low vertex has fewer than $\alpha d$ final high neighbors. This compares to volume at most $20dj$. The high graph is in particular connected and has degree sum of order $nd$. For the full graph take the side with fewer high vertices, say $j$, and let $b$ be the boundary size. The high graph gives $b\gtrsim dj$, and the high volume on the side is at most $10\Lambda j$. Each low component restricted to this side has size at most $K$, is a tree and has an edge leaving that restricted component. Its internal degrees and its other incidences give total low volume on the side at most $(2K+1)(b+10\Lambda j)$. Thus the volume is $O(\Lambda^2 b)$. The level-set spectral inequality of the forest argument, Section 4, gives the claimed gaps.

## 4. Counting decorations

We count first a marked pendant tree without any degree or high-root requirement. It consists of a root $b$ outside a set $S$ of $s\le K$ vertices, a tree on $S$ attached by just one edge to $b$ and by no other edges to the outside, and a marked vertex $i$ at distance $j$ from $b$. Let $M_j$ be the count for $j\ge1$. Conditional on a prescription of this kind in a connected graph, the graph outside $S$ has exactly the connected law on $n-s$ vertices. The joint probability of the prescribed edges and absences under connectivity is
$$
 p^s(1-p)^{\binom n2-\binom{n-s}2-s}\frac{c_{n-s}}{c_n}.
 \tag{11}
$$
The same expression with $s$ the total size holds for two disjoint such sets, when both roots are outside their union.

Let $\mathcal T(z)$ be the exponential generating function of rooted labelled trees. It satisfies $\mathcal T(z)=z\exp(\mathcal T(z))$ by decomposing into a root and an unordered set of rooted children. At $z=\rho e^{-\rho}$ its value is $\rho<1$, by iteration from zero, or by the smaller positive solution. The number of marked trees on $s$ fixed labels at depth $j$ with a fixed outside root is
$$
 s![u^s]\mathcal T(u)^j.
$$
Indeed the $j$ vertices of the ordered marked path in $S$ each carry a rooted tree made up of the vertex and its side branches. There are no order choices for the side children. Thus by (7), (11) and the label counts,
$$
 \mathbb E M_j=(1+o(1))\, n
   \sum_{s=j}^K [u^s]\mathcal T(u)^j\, z^s
   \le (1+o(1))\mu_j .
 \tag{12}
$$
The error is uniform in $j$ and $s$ before summation. The approximations to the falling factorial and the absence factor have logarithmic errors $O(K^2/n+K^2p+Knp^2)=o(1)$. The count $n\binom{n-1}{s}s!$ supplies the remaining factor $n^{s+1}(1+o(1))$. All these estimates also apply after restricting the tree shapes in the coefficients.

### Typical decorations of a marked path

If the size cap is dropped in the series in (12), the sum is $\rho^j$. Normalize by this value. Each of the $j$ rooted trees on the path then independently has a Poisson number of children of mean $\rho$, whose own rooted subtrees follow the same law. To see this, specifying $k$ children at a root gives mass $z\mathcal T(z)^k/k!$, which after division by $\rho$ equals $e^{-\rho}\rho^k/k!$. For prescribed subtree types their label multinomial factors cancel the factorials in the generating functions. Randomly ordering the children gives the independent product of the normalized subtree weights. Iteration proves the stated description, with finite expected tree size $1/(1-\rho)$ by the geometric series of expected generation sizes.

The total number of side edges leaving the $j$ path vertices consequently has distribution
$$
 p_{jc}=\Pr(\operatorname{Pois}(j\rho)=c).
$$
For $j\in J_n$ we have $j\sim K/4$ uniformly. The expected number of extra vertices is $j\rho/(1-\rho)=o(K)$, so the size cap removes mass $o(1)$. The marked label is uniquely farthest from $b$ except with probability $O(\rho)$. Its own expected number of children is $\rho$. At its ancestor $t\ge1$ steps up the marked path, the expected number of side descendants at distance $t$ is $\rho^t$. Every rival at least as deep gives such a descendant or a child of the marked label. Sum over $t$.

For the outside root $b$ in the remaining connected graph the probability to be low or to have a low neighbor is $o(1)$ by exchangeability and Section 3, since the closed low neighborhood has size at most $(1+\alpha d)|U|$. Also its degree is within $d^{3/4}$ of $d$ with probability $1-o(1)$ uniformly in $s$. The lower tail is bounded by the ordinary binomial tail by positive association. For the upper tail expand $(1+w)^{d_b}$ and apply (9) to each forced star, with $q'=(1-p)^{n-s-1}$. This gives the bound
$$
 (1-2q')^{-1}(1+pw/(1-2q'))^{n-s-1}
$$
on the moment. Take $w=d^{-1/4}/4$ and use exponential Markov at $d+d^{3/4}$, noting $q'=o(d^{-1/4})$. Adding the one attachment edge stays within the required tolerance. The attached tree is deleted completely, by removing its leaves inward, and the high graph on the remaining labels does not change. Thus the retained objects meet the selection requirements except for a relative $o(1)$ loss in expectation. In particular
$$
 \mathbb E |D_j|=(1+o(1))\mu_j \qquad (j\in J_n).
 \tag{13}
$$

### Concentration in total variation

Let $X_{jc}$ count the selected labels of length $j$ with $c$ side edges. Distinct selected trees are disjoint and both roots are outside both trees. Hence for $0\le c\le K$,
$$
 \mathbb E X_{jc}\le(1+o(1))\mu_j p_{jc},\qquad
 \mathbb E[X_{jc}(X_{jc}-1)]\le(1+o(1))\mu_j^2 p_{jc}^2.
 \tag{14}
$$
For the second bound count ordered distinct outside roots, use (11) for the union of the two sets and apply (7) at the total size. The two tree coefficients factor and we may drop both caps in the upper bound. The relative upper errors are uniform even for small $p_{jc}$.

For $j\in J_n$, $\mu_j\ge e^{\Lambda/3}$ eventually. Write $x_c=X_{jc}/\mu_j$ and $p_c=p_{jc}$. From (13)–(14),
$$
 \sum_{c=0}^K\frac{\mathbb E(x_c-p_c)^2}{p_c}
 \le o(1)+2\sum_{c=0}^K(p_c-\mathbb E x_c)
            +\frac{(1+o(1))(K+1)}{\mu_j}=o(1)
$$
as an upper bound. The discarded Poisson tail is $o(1)$ by the bound on the expected number of extra vertices. Cauchy–Schwarz therefore gives
$$
 \sup_{j\in J_n}\mathbb E\sum_{c\ge0}|X_{jc}/\mu_j-p_{jc}|=o(1),
 \tag{15}
$$
using zero counts past the cap. The expectation here comes before taking the supremum over lengths.

### The saddle and the selected-label law

The deterministic argument of L, Section 2 applies with the present $a$ since it uses only $a\sim d$, $m=\Lambda/(2a)$, $K\sim4m$ and the formulas (3). In particular for every fixed $L_0$, uniformly for $|u|\le L_0$,
$$
 \sum_{j=1}^K|\mu_j e^{-\lambda_j(b_n+mu)}-e^{-u}\gamma_j|=o(1),
 \qquad \sum_{j\notin J_n}\gamma_j=o(1).
 \tag{16}
$$
For clarity the exact log of the first summand before subtraction is
$$
 -\frac m j A H_j-\frac m j(\log Z_n+a/d+u)
             +\frac{b_n+mu}{j^2d}.
$$
On $AH_j\le50\log\Lambda$ when $m\ge(\log\Lambda)^2$, or $AH_j\le\sqrt m$ otherwise, it equals $-AH_j-\log Z_n-u+o(1)$. The two tail bounds of L use only the same asymptotics. These central sets lie inside $J_n$.

Combining (15) and (16) at $u=0$ by Markov's inequality gives with high probability
$$
 \sum_{j\in J_n}\sum_{c\ge0}
 \left|X_{jc}e^{-\lambda_j b_n}-\gamma_j p_{jc}\right|=o(1).
 \tag{17}
$$
Consequently the total selected weight is $1+o(1)$ and $\sigma_H$ gives the length and count law $\gamma_j p_{jc}$ to $o(1)$ in total variation. To replace $j\rho$ by $m\rho$, the total variation distance between Poisson laws of means $x,y$ is at most $|\sqrt x-\sqrt y|$. Indeed the sum of square roots of corresponding mass products is $\exp(-(\sqrt x-\sqrt y)^2/2)$ by the exponential series. Apply Cauchy–Schwarz to the difference of squares of the square roots. Also
$$
 \sum_j\gamma_j|j-m|=O(1+A^{-1/2}).
$$
For $A\le1$ compare the Gaussian sums with their integrals, using $Z_n\gtrsim A^{-1/2}$ by the central interval of radius $A^{-1/2}$. For $A>1$ the two nearest integers cost at most one in the mean and points $k$ steps beyond that pair cost $O((k+1)e^{-k^2})$. The mean total variation error is thus $O(\sqrt{\rho/m}+\sqrt{\rho/a})=o(1)$. This proves (5).

## 5. Energy estimates for a bounded number of targets

Give the walk jump rate $V$. Write $\pi_i=d_i/V$ and $W$ for the jump matrix. For a fixed-size set $B$ of marks, kill the walk on reaching $B$. Denote the principal rate of the killed semigroup by $r_B$, the nonnegative eigenfunction of $\pi$-mean one extended by zero by $g_B$, and its kernel by $K_B(i,j,t)$. We suppress braces for singletons. For every fixed bound on $|B|$, all estimates below are uniform over its choices. Put
$$
 \mathcal E(f)=\sum_{\{u,v\}\in E(H)}(f(u)-f(v))^2
$$
and let $\mathcal E_0$ use only the high graph. The Rayleigh quotient for $r_B$ is $\mathcal E(f)/\|f\|_\pi^2$ with $f$ zero at the marks. The following estimates hold on the graph event of Section 3,
$$
\begin{gathered}
 r_B=O(\Lambda),\qquad
 \|g_B-1\|_\pi^2=O(\Lambda^5/V),\qquad \max_i g_B(i)\le1+o(1),\\
 K_B(i,j,t)=e^{-r_B t}\pi_j
 \left(\frac{g_B(i)g_B(j)}{\|g_B\|_\pi^2}+O(n^{-50})\right)
 \qquad (t\ge\Lambda^{10}/V).
\end{gathered}
 \tag{18}
$$
Indeed the constant test on the complement gives $r_B\le2\sum_{i\in B}d_i$. The variance bound follows by applying the full gap to $g_B$, using $\|g_B\|_\pi^2=1+\operatorname{Var}_\pi g_B$. By interlacing after symmetric conjugation the next rate is at least $cV/\Lambda^4$. This gives simplicity and the kernel remainder by bounding the conjugating loss by $1/\min_i\pi_i\le V$. The maximum follows by applying the eigenfunction equation at $\Lambda^{10}/V$ and bounding by the unrestricted kernel, whose centered part has the same small remainder.

Let $\bar g$ be the mean of $g=g_B$ weighted by the degrees $d_y^0$ in the high graph. Then
$$
 |\bar g-1|=O(n^{-1/3}),\qquad
 \mathcal E_0(g)\ge c_0\sum_{y\ \mathrm{high}} d_y^0(g(y)-\bar g)^2
 \tag{19}
$$
for a fixed $c_0>0$, by (18), comparability of the two total volumes and the gap on the high graph. The use of energy in place of a long initial hitting bound is useful when $d$ grows very slowly.

### Single targets

For a high $i$ we have $r_i\ge c d$ by (19) at $i$. For a low $i$, let $l$ be its shortest path length to a high vertex. Retain just such a path and the high energy. The path costs at least $g(b)^2/l$ at its high endpoint $b$, and (19) costs at least $c_0\alpha d(g(b)-\bar g)^2$. Minimizing over $g(b)$ gives
$$
 r_i\ge\frac{1-O(n^{-1/3})}{l+C/d}
 \quad\text{with}\quad C=(c_0\alpha)^{-1}.
 \tag{20}
$$
Here and below we divide by $\|g\|_\pi^2$ from (18).

Suppose two paths to distinct high vertices have a common initial part of $h$ edges from $i$ and then two disjoint arms of lengths $r,s$ with only low vertices before the two high endpoints. The same argument retaining both high endpoint terms in (19) gives
$$
 r_i\ge\frac{1-O(n^{-1/3})}{h+rs/(r+s)+C/d}.
 \tag{21}
$$
Indeed minimizing over the two endpoint values adds $C/d$ to each arm length. Combining the arms in parallel gives $(r+C/d)(s+C/d)/(r+s+2C/d)\le rs/(r+s)+C/d$. Minimizing at the fork adds the initial length $h$ in series. These minimizations follow directly from $\min_v ((u-v)^2/r+(v-w)^2/s)=(u-w)^2/(r+s)$.

### Simultaneous selected targets

For every bounded set $B\subset D$, let $j_i\in J_n$ denote the length at $i\in B$. We prove
$$
 r_B=\sum_{i\in B}\lambda_{j_i}+o(1/(m^2d)),\qquad
 g_B(y)=1+o(1)\quad
 (y\text{ outside the marked trees}).
 \tag{22}
$$
For the proof let $b_i$ be the high root and $k_i=d_{b_i}^0=d_{b_i}-1\sim d$ uniformly. The upper test takes value one on the graph except at the roots and their attached trees. At root $b_i$ take the minimizer $t_i$ of
$$
 t^2/j_i+k_i(t-1)^2,
$$
interpolate linearly to zero at the leaf, and extend constantly on every side branch. All $0\le t_i\le1$. An edge joining two such roots has actual energy no larger than the two separately charged contributions, since $(t_i-t_j)^2\le(t_i-1)^2+(t_j-1)^2$. There are no other low neighbors at those roots. The squared norm is $1-O(K\Lambda/V)$, so
$$
 r_B\le\sum_{i\in B}\frac{1}{j_i+1/k_i}+O(n^{-1/3})
      \le\sum_{i\in B}1/j_i+O(n^{-1/3}).
 \tag{23}
$$

Write $F=\mathcal E_0(g_B)$. The lower energy bound $F+\sum_i g_B(b_i)^2/j_i$, together with (18)–(19) and (23), gives
$$
 F\le O(n^{-1/3})+\frac{C_1}{m}\sqrt{F/d},\qquad
 F=O(1/(m^2d)).
 \tag{24}
$$
Indeed $|1-g_B(b_i)|\le O(n^{-1/3})+O(\sqrt{F/d})$ from (19). The second claim follows by solving the quadratic inequality. In particular all high values differ from one by $O(1/(md))$. On any unmarked low tree the minimum principle gives the same lower bound as on its high boundary since $g_B$ is superharmonic there. The upper bound in (18) then gives the second assertion of (22).

At any marked root, Cauchy–Schwarz and (19) imply
$$
 \sum_{z\sim b_i:\,z\ \mathrm{high}}|g_B(z)-1|
 \le O(d n^{-1/3})+
       \sqrt{k_i F/(c_0\alpha d)}
 =O(1/(m\sqrt d)).
$$
On summing the energies of the high stars at the roots, each star therefore costs at least
$$
 k_i(g_B(b_i)-1)^2-o(1/(m^2d)),
$$
by expanding the square and dropping the nonnegative squared neighbor deviations. Doubly counted edges between roots cost $O(1/(m^2d^2))$ in total, since there are only boundedly many. Adding the path energies proves the matching lower bound in (23) up to $o(1/(m^2d))$. Finally
$$
 \frac1{j_i+1/k_i}
 =\frac1{j_i}-\frac1{j_i^2d}+o(1/(m^2d))
$$
uniformly. This proves (22). The error times $b_n+O(m)$ is $o(1)$.

## 6. Excluding all other labels

For every fixed $L_0>0$ put $t=b_n-mL_0$. We prove with high conditional probability that
$$
 \sup_x\Pr_x(\text{some label outside }D\text{ is unseen at }t)=o(1).
 \tag{25}
$$
On the event of Section 3 the probability of missing a single target $i$ is at most $2e^{-r_i t}$ by (18), also when starting there. The total over high vertices is at most $2n e^{-c d t}=o(1)$ since $dt\sim\Lambda^2/4$. Low vertices with $l<K/32$ have $r_it\ge3\Lambda$ by (20). For every $K/32\le l\le K$ the bound in (20) gives
$$
 e^{-r_i t}\le C_2 e^{-t/l}\le C_2 e^{-\lambda_l t},
 \tag{26}
$$
since $t/(l^2 d)=O(1)$. All expected counts below may be restricted to the graph event when using this bound.

If the low component of $i$ has just one high exit, it is one of the objects in $M_l$. For $l\in J_n$ the expected number of these objects missing from $D_l$ is at most $\mathbb E(M_l-|D_l|)=o(\mu_l)$ by (12)–(13). For other lengths use $(1+o(1))\mu_l$. Summation of (26) by (16) gives total expected cost $o(1)$.

### Components with more than one high exit

Adjoin to such a component all its high contacts as leaves. This is a tree by Section 3. Let $x_0$ be the nearest point to $i$ of the minimal subtree spanning those contacts and put $h=\operatorname{dist}(i,x_0)$. The point $x_0$ is low, since the high contacts are leaves in this tree and $i$ is low. From $x_0$ choose a shortest route to one high contact and a route to a second contact leaving through a different branch. Write their lengths as $r\le s$. Then $h+r=l\le K$ and (21) applies. Fix any tie convention.

For the count, when $h>0$ the component of $H-x_0$ containing $i$ is a pendant tree attached only to $x_0$. Remove it, retaining $x_0$ as its outside root. As in Section 4, the remaining graph conditional on such a prescription is connected at the same $p$, and its high graph is unchanged by the removal. The low component of $x_0$ in the remaining graph contains at least $r+s-1$ low vertices and at most $K$ on the original graph event. It meets two distinct high labels. For any fixed root $x_0$ the probability of this necessary condition in the remainder, with the size cap, is bounded by
$$
 \sum_{j=r+s-1}^K(10d)^{j+2} e^{-(1-\beta)jd}
 \le e^{-0.999(r+s-1)d}.
$$
Use (10) rooted at $x_0$, retaining the whole low component and the two contacts. The tests are valid because any neighbor outside this witness must be high. The inequality holds for all sufficiently large $d$ since $\log(10d)=o(d)$. When $h=0$ use the same estimate at the original marked vertex directly.

By (12) at length $h$ when $h>0$, or just $n$ choices when $h=0$, the expected number of targets of type $(h,r,s)$ on the graph event is at most
$$
 (1+o(1))\,n\rho^h e^{-0.999(r+s-1)d}.
 \tag{27}
$$
This bounds counts by summing over prescriptions without conditioning on how the fork is chosen. In particular all extra decorations in the initial branch are allowed at their actual connected-law cost.

For $s\ge2$ divide (27) by $\mu_l$. Since $a<d$ and $r\le s$, this ratio is at most
$$
 (1+o(1))e^{ar-0.999(r+s-1)d}\le 2e^{-0.4sd}.
$$
For $s=1$ we have $r=1$, and the ratio is at most $2e^{0.001d}$. In this case (21) improves (26) to
$$
 r_i t\ge t/l+d/60
$$
eventually. Indeed $h+1/2+C/d\le l-1/3$ and $t/(3K^2)\sim d/48$, with a negligible $O(n^{-1/3})$ relative loss. Thus in both cases summation at a fixed $l$ gives $o(1)\mu_l e^{-\lambda_l t}$, uniformly. For each $r$ the value $h=l-r$ is determined, and $\sum_{s\ge2}s e^{-0.4sd}=o(1)$. This avoids a loss proportional to $K$. Equation (16) now makes the total expected cost $o(1)$. Markov's inequality proves (25).

## 7. Joint last discoveries

Fix $L_0>0$ and use normalized time $u=(t-b_n)/m$. We show that the last labels and times agree in the limit with a Poisson process of intensity $\sigma_H(i)e^{-u}\,du$ on label $i$. We give the argument for individual labels, since convergence of the unlabelled counts alone would not imply (4).

First omit any selected tree containing the starting label $x$ from the list of targets. This removes at most one selected label, which we can ignore by (18) and (20) since its miss probability at $b_n-mL_0$ is $e^{-\Omega(\Lambda)}$. Its reference mass is also $e^{-\Omega(\Lambda)}$ by $j\sim m$, $b_n/m\sim\Lambda/2$ and (17). Write $D'$ for the remaining labels. By (25) all labels outside $D'$ have been seen by $b_n-mL_0$ except with probability $o(1)$, uniformly in $x$.

For $i\in D_j\cap D'$ let $w_i=e^{-\lambda_j b_n}$ and $\tau_i$ be its continuous discovery time. For any fixed $k$, distinct $i_1,\ldots,i_k\in D'$ and times $u_1,\ldots,u_k$ from a fixed finite grid in $[-L_0,L_0]$,
$$
 \Pr_x(\tau_{i_b}> b_n+m u_b,\ 1\le b\le k)
 =(1+o(1))\prod_{b=1}^k w_{i_b} e^{-u_b}.
 \tag{28}
$$
To prove this, order the distinct times. Up to the first time kill all $k$ targets, then on each successive interval kill only the targets whose deadlines have not passed. Multiply the kernels by the Markov property. Each interval is at least $\Lambda^{10}/V$ for large $n$. Insert (18). The initial eigenfunction value is $1+o(1)$ by (22) and our choice of $D'$. Consecutive inner products and all squared norms are $1+o(1)$ by (18), and the final mean is one. After extracting exponentials the remainders have absolute row sums $O(n^{-50})$, so the bounded number of products costs $o(1)$ uniformly. The rate on each interval can be replaced by the sum of the $\lambda_j$ for its targets by (22), with $o(1)$ total change in the exponent. Each target's terms then sum to its own rate times its deadline. Use $m\lambda_j=1+o(1)$ uniformly on $J_n$. This proves (28).

### A finite comparison of labelled configurations

Partition $[-L_0,L_0]$ into a fixed finite number of intervals with positive lengths, using right-closed intervals, and include $(L_0,\infty)$ as a final bin. Record the random subset of label-bin pairs for discoveries with $u>-L_0$ at labels of $D'$. Each label appears at most once. For comparison, take independent choices over $i\in D'$, placing a point in a bin $I$ with probability $w_i\int_I e^{-u}\,du$ and placing no point otherwise. These probabilities sum to $e^{L_0} w_i=o(1)$ for each label.

For any fixed $k$, the sum over all $k$-subsets of label-bin pairs of the absolute differences of their inclusion probabilities is $o(1)$. Indeed repeated labels have zero probability in both models. For distinct labels take finite differences in (28) at the bin endpoints. Each error is $o(1)$ times the product of the corresponding $w_i$, uniformly. Sum using the fixed bin count and $\sum_{i\in D'}w_i=1+o(1)$ from (17).

This implies convergence in total variation of the entire subset laws. Here is the elementary justification. For either random subset $Q$, the sum of its $k$-point inclusion probabilities is $\mathbb E\binom{|Q|}{k}$ and has limsup at most $e^{kL_0}/k!$ by comparison with the independent model. For an exact set $S$ of size $s$, expand the exclusion of every further point by inclusion-exclusion through $h-1$ additional points. The error is bounded by the sum of inclusion probabilities for $S$ and $h$ further points, by the alternating binomial identity. On summing over $|S|=s$ the limsup of the error is at most
$$
 \binom{s+h}{s}\frac{e^{(s+h)L_0}}{(s+h)!}
 =\frac{e^{(s+h)L_0}}{s!\,h!}.
$$
For the retained terms the summed discrepancies are $o(1)$, since each fixed-order inclusion probability occurs at most $\binom{s+h}{s}$ times. First let $h$ increase for each fixed $s$, then truncate $s$ by the uniform first moment bound. This proves the assertion.

The independent choices couple to independent Poisson counts with these bin means at cost $O(e^{2L_0}\sum_i w_i^2)=o(1)$. At each label couple the total Bernoulli and Poisson count, differing with probability $O(e^{2L_0}w_i^2)$ by the exponential series, and use the same bin if both counts are one. Independent Poisson counts split according to the normalized bin probabilities by the multinomial formula. Normalizing the weights and restoring the omitted label changes the total intensity by $o(1)$ in absolute sum by (17). Couple by taking the smaller intensity in common in each bin. We obtain the desired labelled Poisson approximation on this fixed grid in total variation.

## 8. From bins to times and jumps

The reference process has independent labels of law $\sigma_H$ independent of its time points, by splitting by these probabilities. The substitution $v=e^{-u}$ turns the time intensity into unit intensity on $(0,\infty)$. Its first $r$ points are the first $r$ partial sums of independent mean-one exponentials, by independent increments and interval survival $e^{-t}$ for an interval of length $t$. Thus its $r$ largest original times have the law in (4).

The probability of any reference time above $L_0$ is at most $e^{-L_0}$. The probability of fewer than $r$ reference points above $-L_0$ is
$$
 e^{-e^{L_0}}\sum_{k=0}^{r-1}e^{kL_0}/k!.
$$
Both become arbitrarily small as $L_0$ increases. For fixed $L_0$ the probability of two or more reference points in some bounded bin is at most one half the sum of the squared bin masses, tending to zero as the mesh decreases. Couple the entire subset on the grid with the reference bin counts by their common probability mass, then sample the continuous paths and reference times conditional on those recorded bins. Outside the indicated failures and the $o(1)$ event in (25), the last $r$ labels agree and the normalized time errors are bounded by the mesh. First fixing the grid, then reducing the mesh for each $L_0$ and increasing $L_0$ proves the continuous-time assertion. Equivalently choose a sequence of grids with $L_0$ increasing and mesh decreasing sufficiently slowly. All the graph estimates needed for each fixed grid hold with probability tending to one and all starting point estimates are uniform. A diagonal choice therefore gives a single sequence of couplings with errors tending to zero in probability on graph events of high probability.

Under the walk marginal, the jump chain and holding times of mean $1/V$ are independent. All labels have been discovered by $t_{\max}=10K\Lambda$ with high probability by the continuous-time assertion. The number of jumps then is at most $2Vt_{\max}$ with high probability by the Poisson variance bound. Conditional on the jump chain, for each $N_l\le2Vt_{\max}$ its continuous discovery time has mean $N_l/V$ and variance at most $2t_{\max}/V=o(1)$. Chebyshev's inequality at these fixed $r$ indices proves (4) with $V$. By (8) and $b_n/m=O(\Lambda)$, replacing $V$ by $v_n$ changes the normalized times by $o(1)$ in probability. This completes Theorem 1. $\square$

## 9. The change at the iterated logarithm

It can be useful to express the size of the correction to a simpler center. Let $a_0=d-\log d$, and use $m_0',b_0$ for $m,b_n$ computed in (3) with $a_0$ in place of $a$, keeping the same $d$ and $K$. We claim
$$
 \frac{v_n b_n/(nd)-b_0}{m_0'}
 =\Lambda e^{-d}(1+o(1))+o(1).
 \tag{29}
$$
Indeed $v_n/(nd)=1+2q/(1-q)$ and $b_n/m_0'\sim\Lambda/2$, which gives the stated main term from the volume change. We check the center difference.

If $d\le2\log\Lambda$ then $A=o(1)$. The sum estimate of L, Section 5 gives
$$
 b_n=\frac{\Lambda^2}{4a}
 +m\left(\tfrac12\log\frac{\pi\Lambda}{2a^2}+\frac a d+o(1)\right)
$$
since $av^2=o(m)$. The same formula holds with $a_0$. As $a_0-a=O(q)$, the difference divided by $m_0'$ is $O((\Lambda+\log\Lambda)q/d)+o(1)=o(\Lambda q)+o(1)$. If $d>2\log\Lambda$, then $q\le\Lambda^{-2}$. The integer maximum $T$ changes by at most $K^2 O(q)$, and $m/m_0'=1+O(q/d)$. Every exponent $AH_j=(T-j(\Lambda-ja))/m$ changes by at most $O(Kq+\Lambda q/d)=o(1)$ uniformly. The same bound holds for the change of $\log Z_n$. These facts give $(b_n-b_0)/m_0'=o(1)$ in this case too, proving (29).

In particular if $d-\log\Lambda\to c\in\mathbb R$, the variable $(N_1/(nd)-b_0)/m_0'$ has a Gumbel limit shifted by $e^{-c}$. At the same scale the number of side branches on the last path converges to a Poisson law of mean $e^{-c}/2$, independently of that shifted limit. Above this window by a diverging amount the shift disappears. Below it by a diverging amount this simpler normalization tends to positive infinity in probability. The centering in (4) covers all these cases.

## 10. Finite checks

The [verification script](verify_decorated.py) checks the exact exploration identity for 60 choices of order and edge probability. On all 27,475 connected labelled graphs of orders two through six it compares the coefficients of the marked-tree and ordered disjoint-pair counts, retaining the number of side edges and the total edge count. It also tests the exact exponential tilt for the number of graph edges and 192 rational fork-energy minima. Run `python3 -ESB verify_decorated.py` with the forest and conditioning verification scripts in the same directory to reproduce the [table](decorated.txt). Its last rows illustrate the deterministic parameter limits at $d=\log\Lambda+c$. These finite checks are separate from the asymptotic proof.
