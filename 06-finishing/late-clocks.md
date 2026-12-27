# Independent clocks for the final discoveries of a random walk

Consider the law of $H=G(n,p)$ conditioned on connectivity, with
$$
 \Lambda=\log n,\qquad d=np\longrightarrow\infty,\qquad d=o(\Lambda).
 \tag{1}
$$
All logarithms are natural. Run ordinary discrete-time simple random walk on $H$ from a specified vertex $x$. Count $x$ as discovered at step zero. Write $N_i$ for the first step at which vertex $i$ is seen, $d_i$ for its degree and $V=\sum_i d_i$. A list of the last $r$ discoveries gives both the labels and their **integer step numbers**, in decreasing order of the step numbers.

Here is a comparison law depending on the observed graph only. Set $L=\lceil\Lambda^{10}\rceil$. With $\tau_i^+$ the first strictly positive return step, put
$$
 s_i=d_i\Pr_i(\tau_i^+>L).
 \tag{2}
$$
Give every label an independent geometric clock $G_i$ on the positive integers with success probability $s_i/V$. Use the last $r$ rings, decreasing in time, breaking ties by smaller label. For definiteness a zero parameter gives time $+\infty$. All parameters are positive on the typical graphs below.

**Theorem 1.** Let $1\le r=r_n\le n$ and write
$$
 \rho=\frac d{e^d-1}.
$$
Uniformly in the start, the total variation distance between the conditional laws given $H$ of the two lists of length $r$ is
$$
 1-e^{-r\rho}+o(1)
 \tag{3}
$$
in probability over the connected graph. In particular the distance vanishes precisely for $r=o(e^d/d)$, and tends to one for $r/(e^d/d)\to\infty$.

The independent law uses only return probabilities before a fixed polylogarithmic number of steps. Section 9 gives a sparse calculation of the parameters to sufficient accuracy. Statement (3) concerns the specified product law. It does not optimize over arbitrary ways to predict the order.

### Relation to earlier work

Independent clocks for late points have a direct precedent. [Prata de Paula, Theorem 3](https://impa.br/wp-content/uploads/2017/08/tese_dout_.alan_prata_paula.pdf#page=22) compares the unvisited process on a fixed rescaled window, under conditions on the chain, with a Bernoulli set whose points have independent exponential lifetimes. [Hartung and Klippel, Section 9](https://arxiv.org/pdf/2610.26363#page=19) treat spatially marked late points and small unvisited components on random regular graphs of fixed degree. Our comparison keeps the individual labels and exact integer steps on an irregular graph, including the error due to forced pairs on pendant trees.

[Miller and Sousi](https://arxiv.org/abs/1309.3265) and [Prévost, Rodriguez and Sousi](https://arxiv.org/abs/2309.03192) study product approximations and the transition in the uncovered set on high-dimensional tori. [Berestycki, Hermon and Teyssier](https://arxiv.org/abs/2202.02255) connect cover-time fluctuations and decorrelation of uncovered sets on bounded-degree vertex-transitive graphs. In the random graph setting [Cooper and Frieze](https://doi.org/10.1002/rsa.20201) studied the cover time of the giant component. Here the graph is conditioned to be connected and individual step numbers are part of the comparison.

We use [the decorated path argument](decorated.md), abbreviated **D**, for the geometry and counts under this conditioning. Equation numbers prefixed D refer to that paper. Our proof uses three features of the walk.

* Deep pendant trees have few contacts with one another during the first $L$ steps. We discard a small collection of trees where a short trip is too likely. This uses averaging over the attachment point under the conditional graph law.
* A discrete competing clock construction gives joint control on the unseen labels at a deterministic step. A second coupling then preserves each subsequent discovery step exactly, with an error tending to zero, when the remaining labels lie in different trees.
* On the scale $r\rho\asymp1$, some missing labels have a unique child. Whenever such a parent is still unseen, so is its child, with the step-one convention for a start at the leaf. This constraint accounts for the entire limiting distance. Pairs of sibling leaves also need to be considered, even though they do not contribute to the limit in (3).

## 1. A deterministic step and the counts it predicts

Put
$$
 a=-\log\rho,\quad K=\lceil2\Lambda/d\rceil,\quad
 m=\Lambda/(2a),\quad \mu_j=n\rho^j,\quad
 \lambda_j=1/j-1/(j^2 d).
$$
Let $R=R_n\ge1$ with $R\rho=O(1)$. Define $t$ by the strictly decreasing equation and $N$ by
$$
 \sum_{j=1}^K\mu_j e^{-\lambda_j t}=R,\qquad N=\lfloor Vt\rfloor.
 \tag{4}
$$
The equation has a positive solution eventually since $\log R=o(\Lambda)$ and $\mu_1=e^{(1-o(1))\Lambda}$. Write $\mathcal L_N$ for the list of **all** labels with discovery steps greater than $N$, together with those steps. Define $\mathcal G_N$ similarly for the geometric clocks.

**Theorem 2.** Under (1) and (4), uniformly in $x$,
$$
 d_{\rm TV}(\mathcal L_N,\mathcal G_N)=1-e^{-R\rho}+o(1).
 \tag{5}
$$
The notation suppresses the conditional laws given $H$. If $R\to\infty$, the two list sizes divided by $R$ tend to one in probability. All these assertions hold with high probability over $H$, meaning that the errors and failure probabilities in the statements tend to zero in probability under the graph law.

### Relevant lengths

The elementary estimates used below are
$$
 t\sim\Lambda^2/(4a),\qquad K\sim4m,\qquad
 \sum_{j:\,|j/m-1|>\epsilon}\mu_j e^{-\lambda_j t}
 \le e^{-c_\epsilon\Lambda}\qquad(\epsilon>0).
 \tag{6}
$$
All length sums run from $1$ to $K$ unless otherwise specified. In fact the maximum of $j(\Lambda-aj)$ over these integers differs from $\Lambda^2/(4a)$ by at most $a/4$. At any fixed smaller multiple of this scale, the nearest integer to $m$ gives a term exponential in $\Lambda$ with positive exponent. At a fixed larger multiple every term is exponentially small since $\lambda_j\ge(1-1/d)/j$ and $K\sim4m$. This proves the first assertion. The identity
$$
 j(\Lambda-aj)=\Lambda^2/(4a)-a(j-m)^2
$$
then gives the last assertion, including the sum over at most $K$ lengths.

Use the central range $J=[0.9m,1.1m]\cap\mathbb Z$. We may test estimates for individual vertices first on the narrower range $[0.95m,1.05m]$, allowing a shift by one edge on passage to a neighboring vertex. Contributions in the difference of the two ranges are exponentially small by (6) in the estimates below.

## 2. Discrete survival estimates

Use the high graph of D, Section 3, obtained by repeatedly deleting vertices of remaining degree below $10^{-10}d$. A vertex outside this induced graph is called low. We work on the events there, in particular with the following properties.

1. The maximum degree is at most $10\Lambda$, $V\asymp nd$, and the high graph has normalized spectral gap bounded below by a positive constant.
2. Each component of the low graph is a tree of size at most $K$, with at most one edge to any one high vertex.
3. For $W$, the ordinary transition matrix, the gap at one is at least $c\Lambda^{-4}$. We use the inner product with weights $\pi_i=d_i/V$.

### The negative spectrum

With high probability the same gap bound up to a constant holds at $-1$. Indeed every bipartition leaves at least $nd/10$ edges with both endpoints on the same side. For a fixed bipartition the number of possible internal edges is at least $n(n-2)/4$. A binomial lower tail costs $e^{-\Omega(nd)}$ and the failure for the fixed partition is decreasing, so positive association bounds the failure probability after conditioning on connectivity by the same estimate. Sum over $2^n$ choices.

For $\|f\|_\pi=1$ let
$$
 u=\langle f,(I+W)f\rangle_\pi
   =V^{-1}\sum_{ij\in E(H)}(f_i+f_j)^2.
$$
The gap at one gives $\operatorname{Var}_\pi |f|\le C\Lambda^4 u$ since $(|f_i|-|f_j|)^2\le(f_i+f_j)^2$. If $u\le c_1\Lambda^{-4}$ for a sufficiently small constant $c_1$, the mean of $|f|$ is at least $3/4$, and the volume of vertices with $|f|<1/2$ is less than $nd/20$. Partition by the sign of $f$. At least $nd/20$ internal edges avoid this exceptional set and each contributes at least one to $Vu$. This contradicts the bound on $u$ for large $n$. The gap follows.

### Killing a sparse set

We use $n^{-\Omega(1)}$ for a polynomially small upper bound, with fixed positive exponent that may decrease a finite number of times. For any set $A$ of size at most $n^{0.8}$ let $W_A$ be the submatrix on its complement, with powers extended by zero elsewhere. Let $\theta_A=1-r_A/V$ be its largest eigenvalue and $g_A$ a corresponding nonnegative eigenfunction extended by zero on $A$, normalized by $\langle \mathbf1,g_A\rangle_\pi=1$. For $A=\varnothing$ use $r_A=0$ and $g_A=\mathbf1$. The $r_A$ are exactly the rates of D, now also used for larger sets. Uniformly,
$$
\begin{gathered}
 0\le r_A\le 2\sum_{i\in A}d_i,\qquad
 \|g_A-1\|_\pi^2\le O(\Lambda^4 r_A/V)=n^{-\Omega(1)},\\
 W_A^l(z,v)=\theta_A^l\pi_v
 \left(\frac{g_A(z)g_A(v)}{\|g_A\|_\pi^2}+O(n^{-50})\right)
                     \quad(l\ge L),\\
 \max_z g_A(z)\le1+n^{-\Omega(1)},\qquad
 g_A(z)=\Pr_z(\tau_A>L)+O(n^{-\Omega(1)}).
\end{gathered}
 \tag{7}
$$
Here $\tau_A$ includes step zero. To prove these bounds use the indicator of the complement in the Rayleigh quotient and apply the full gap at one to $g_A$, as in D(18). After symmetric conjugation, interlacing and the negative spectrum bound put every other eigenvalue in absolute value below $1-c\Lambda^{-4}$. Thus the top eigenvalue is simple and the kernel expansion follows with room for the factor $1/\min_i\pi_i\le V$ and division by $\theta_A^l$. The maximum bound follows by applying $W_A^L$ to $g_A$ and bounding by $W^L g_A$. Summing the kernel over $v$ then gives the last bound. For any fixed bound on $|A|$, the errors in the norm squared, maximum and survival estimates can all be taken to be $n^{-1+o(1)}$.

We write $r_i,g_i$ for the singleton versions. Summing the eigenfunction equation against the stationary measure gives $r_i=\sum_{z\sim i}g_i(z)$. Thus
$$
 s_i=r_i+O(n^{-1+o(1)}),\qquad
 q_i:=\Pr(G_i>N)=(1+O(n^{-1+o(1)}))e^{-r_i t}.
 \tag{8}
$$
The first formula uses $L-1$ in place of $L$ in (7), with the same proof. The second uses $t=O(\Lambda^2)$ and $s_i\le10\Lambda$. Uniformly in the start, $\Pr_x(N_i>N)\le(1+o(1))q_i$ by (7). The same estimates for survival hold if the cutoff $N$ is shifted by at most $2L$ steps.

### Energy at an attachment

We record the consequences of D, Section 5 that we use. For a high label $i$, $r_i\ge c d$. If $i$ is low at distance $j$ from the high graph,
$$
 r_i\ge\frac{1-O(n^{-1/3})}{j+C/d}.
 \tag{9}
$$
If it has two paths to distinct high vertices with a common initial stretch of length $h$ followed by disjoint arms of lengths $u,v$ within the low component up to their endpoints, replace $j$ by $h+uv/(u+v)$ in (9). These follow by keeping the indicated path energies and the high graph energy in the Rayleigh quotient. The latter controls $c d$ times the sum of squared deviations at high endpoints from the high mean, which is $1+O(n^{-1/3})$ by (7) for a bounded number of marks.

For a fixed number $k$ of marks in distinct low components, this lower bound is additive with $C$ replaced by $C_k$. Indeed split the high energy into $k$ equal shares and keep the disjoint path energies. For two siblings in the same tree with a single high attachment, both at depth $j$, one can count them together using $j-1/2$. Their final two edges to the killed set are in parallel. For other marks use separate shares as before.

In particular, for large $n$,
$$
 \max_i q_i\le n^{-1/12}.
 \tag{10}
$$
Indeed $t/K\sim\Lambda/8$ and $dt\asymp\Lambda^2$. At lengths $j\ge K/32$ the right side of the single-path survival bound is at most $C' e^{-\lambda_j t}$, since $t/(j^2d)=O(1)$. For $j<K/32$ it is at most $2e^{-3\Lambda}$.

For a marked vertex at depth $j\in J$ on a tree with a single edge to the high graph, suppose the outside root has no other low neighbors and degree $d+O(d^{3/4})$. Then
$$
 q_i=(1+o(1)) e^{-\lambda_j t}.
 \tag{11}
$$
The proof of D(22)–(24) applies to the single marked path. For clarity, extend the linear interpolation along the path constantly into all its side branches, including any subtree below the mark, and set the other high values to one. Optimizing the root value gives energy $1/(j+1/k)$ for $k$ high neighbors of the root. Conversely, writing $F$ for the energy on the high graph of $g_i$, the root deviates from one by at most $O(\sqrt{F/d}+n^{-1/3})$ by the high gap and (7). The path energy and the upper bound just obtained give $F=O(1/(m^2d))$. The sum of absolute deviations at the $k$ high neighbors is at most $O(\sqrt{kF/d}+kn^{-1/3})$. Expanding the squares on the star thus costs an error $o(1/(m^2d))$ against $k$ times the squared deviation at its center. Minimizing the path and star energies gives $r_i=1/(j+1/k)+o(1/(m^2d))=\lambda_j+o(1/(m^2d))$. Multiplication by $t=O(m^2d)$ proves (11).

## 3. Which labels can still be unseen?

For each low component with exactly one edge to the high graph, regard the high neighbor $b$ as its outside root and use depth from $b$. Call the component a pendant tree. Use the following lists, only retaining a tree if the largest depth lies in $J$.

* If there is a unique deepest vertex, put this leaf in $S$. Put its parent in $P_0$ and pair it with the leaf. The parent has no other child. Here the largest depth is at least three eventually.
* If there are precisely two deepest vertices and they are siblings, put both in $B_0$.

There is one more kind of component to include. Suppose all its edges to the high graph go from a single low vertex $b$ to at least two high vertices. Suppose also that deleting $b$ from the component leaves a single nonempty tree, with a unique deepest vertex as measured from $b$. If the distance of this deepest vertex to the high graph is in $J$, add it to $S$, without a paired parent. Call this the second type of leaf in $S$. All lists will be thinned slightly in Section 4.

We prove, with high graph probability,
$$
\begin{aligned}
 \sum_{i\in S}q_i&=(1+o(1))R,\qquad
 \sum_{p\in P_0}q_p=(1+o(1))\rho R+o(1),\\
 \sum_{i\in B_0}q_i&=(1+o(1))\rho R+o(1),\qquad
 \sum_{i\notin S\cup P_0\cup B_0}q_i=o(1).
\end{aligned}
 \tag{12}
$$
Moreover $|S\cup P_0\cup B_0|\le n^{0.7}$ eventually and
$$
 \max_{p\in P_0}\frac{q_p}{q_{y(p)}}=o(1)
 \tag{13}
$$
where $y(p)$ denotes its paired leaf. An empty maximum here means zero. For (13), use (9) at the parent and the upper test interpolating from one at the root to zero at the leaf. For parent depth $j$ this gives
$$
 r_p-r_{y(p)}
 \ge\frac{1-O(n^{-1/3})}{j+C/d}
        -\frac{1+O(n^{-1/3})}{j+1}
 \ge c/m^2
$$
eventually. Now (8) applies.

### Single-exit trees

We recall the counting argument of D, Section 4. Count a prescribed pendant tree of at most $K$ vertices marked at distance $j$ from its outside root, initially without requiring that root to be high. Its expectation, summed over labels and with any restriction on the tree shape, is
$$
 (1+o(1))\mu_j
 \Pr(\text{the marked path with its side trees meets the restriction}).
 \tag{14}
$$
In this probability use the $j$ vertices of a directed path after the outside root. Attach independent Poisson offspring trees of mean $\rho$ at each of those vertices, using the existing vertex as the root of its side tree. Require also that the total size is at most $K$. This formula uses the connectivity ratio D(7) and the generating function $\mathcal T=z e^{\mathcal T}$ at $z=\rho e^{-\rho}$. Its multiplicative error is uniform before summing over shapes. For two disjoint trees with both roots outside them, the product bound with factor $1+o(1)$ holds by the same argument using the combined size at most $2K$. The same-root contribution has an additional factor $O(1/n)$.

Conditional on a prescription, the remainder has exactly the connected law with the same $p$. The prescribed tree is removed by peeling inward from its leaves, with no change to the surviving high graph of the remainder. With probability $1-o(1)$ the outside root there is high with no low neighbor and degree within $d^{3/4}$ of $d$, uniformly over the sizes, by the root estimate of D, Section 4. This property is independent of the internal prescription at fixed size. For such roots (11) holds on the original graph event of Section 2. The remaining roots cost only a bounded factor at central lengths by (9).

Here are the needed marked path probabilities at depths $j\in J$, first ignoring the cap. Refer to an ancestor by its distance $u\ge1$ back from the mark, excluding the outside root. A rival at depth at least $j$ through this ancestor requires a side descendant at distance $u$ there. The expected number of these descendants is $\rho^u$.

* With probability $1-O(\rho)$ the mark is the unique deepest leaf.
* With probability $\rho+O(\rho^2)$ the mark has one child, a leaf, which is the unique deepest vertex. Indeed the offspring test alone has probability $\rho e^{-2\rho}$, and a rival to the child through an earlier ancestor costs $O(\rho^2)$.
* With probability $\rho+O(\rho^2)$ the mark is a leaf with exactly one sibling, also a leaf, and these are the only deepest vertices. Use one side child at its parent, no children at the two leaves and the sum over $u\ge2$ for more distant rivals.
* The remaining probability is $O(\rho^2)$. In fact exclude a side descendant reaching depth $j$ through an ancestor at $u\ge2$, two or more children at the mark or two or more side children at its parent. Also exclude a child with its own child, a sibling with its own child, or both a child and a sibling. Each exclusion costs $O(\rho^2)$ in total. The remaining cases are on the preceding list.

The cap changes these estimates by $o(\rho^2)$ uniformly in $J$. Raise $\rho^{-1/2}$ to the number of extra vertices in the $j$ side trees. For one side tree with root excluded, its moment $u$ is the smallest positive solution of $u=\exp(\rho(\rho^{-1/2}u-1))$, at most two for small $\rho$ by iteration. Thus the cap costs at most $2^j\rho^{(K-j)/2}=e^{-\Omega(\Lambda)}$.

For each of the first three classes, denote by $X_j$ the count with a high outside root satisfying the typical root requirements. Its expectation is asymptotic to $\mu_j$, $\rho\mu_j$ or $\rho\mu_j$ respectively, away from the one-step boundary of $J$. Distinct counted components are disjoint with their outside roots outside the union. The two-prescription bound therefore gives
$$
 \mathbb E X_j^2\le (1+o(1))(\mathbb E X_j)^2+2\mathbb E X_j .
$$
The last term includes the possible two marks in the same sibling pair. In applying (14) the high-root condition ensures that each tree is an entire low component, since it has just one exit. These expectations are all $e^{\Omega(\Lambda)}$ in $J$, so the expected relative absolute deviations tend to zero uniformly.

Multiply these deviations by the deterministic weights $e^{-\lambda_j t}$ and sum before applying Markov's inequality. By (4), (6) and (11), the contributions of the first three classes to (12) are as stated, with the atypical roots negligible by (9) and (14). The last class costs $O(\rho^2 R)=o(1)$ in expectation on the graph event. All labels at depths outside the narrower central range cost $o(1)$ in expectation by (6), (9), (14) and the small-length bound following (10). The one-step boundary convention therefore has no effect.

### Several exits from the low component

We give the refinement of D, Section 6 needed here. Adjoin all high contacts to the low tree as leaves. From $i$ follow the path to the nearest point $b$ on the subtree spanning the contacts. Denote this initial length by $h$. From $b$ take a shortest arm to a high vertex of length $u\ge1$, and an arm in another direction of length $v\ge u$ to a second high vertex. Then $j=h+u$ is the distance to the high graph.

On the graph event, the expected number of labels of this type for given $h,u,v$ is at most
$$
 (1+o(1))\, n\rho^h e^{-0.999(u+v-1)d}.
 \tag{15}
$$
Indeed remove the initial pendant tree rooted outside at $b$ when $h>0$, using (14). When $h=0$ take any $b$. In the remainder the low component at $b$ contains at least $u+v-1$ vertices, with two high contacts. Apply the rooted witness estimate D(10) summed over sizes from $u+v-1$ to $K$. This is exactly the count D(27). It remains valid with a shape restriction on the removed pendant tree by retaining the restriction in (14).

For $v\ge2$ the ratio of (15) to $\mu_j$ is at most $2\exp((0.001u-0.999(v-1))d)$. At $v\ge3$ summing over $u,v$ thus costs $O(e^{-1.98d})$ relative to $\mu_j$, since $h=j-u$ is fixed by $u$. At $v=2$ the ratio is at most $2e^{-0.997d}$. At $u=v=1$ it is at most $2e^{0.001d}$. Thus we can discard lengths outside the narrower central range by (6) and (9), since $d=o(\Lambda)$. The same counting estimates over $J$ and (14) prove the size bound in (12) by Markov's inequality since $\mu_j\le e^{0.55\Lambda}$ there.

At central lengths with $v=2$ or $v=1$ the two-arm improvement replaces $j$ by $j-u^2/(u+v)\le j-1/3$ in (9). Since $t/j^2\ge (0.8+o(1))d$ for $j\in J$, this saves at least $d/5$ in the exponent against $e^{-\lambda_j t}$ eventually. Consequently $v=2$ costs $o(1)$ after summing with (4). The whole $v=1$ contribution is $o(R)$.

When $v=1$ and $j$ is central, $h=j-1>0$. If the low component of $b$ in the remainder has size at least two, use $e^{-1.998d}$ instead of $e^{-0.999d}$ in (15) by starting the same witness sum at two. This gives a total $o(1)$ after the two-arm saving. Otherwise the only way to miss the second type of leaf in $S$ is failure of the unique deepest condition on the removed tree. By (14) this gives an additional $O(\rho)$ factor in (15), again sufficient for total $o(1)$. This proves (12) since high vertices contribute at most $n e^{-\Omega(dt)}$.

## 4. Short trips between trees

Let $\mathcal A=S\cup P_0\cup B_0$. We can discard whole groups of labels belonging to the same low component so that, for some fixed $\xi>0$,
$$
 \Pr_z(\tau_{\mathcal A\setminus U_i}\le L)\le n^{-\xi}
 \quad\text{for }i\in\mathcal A,\quad z=i\text{ or }z\sim i,
 \tag{16}
$$
where $U_i$ denotes the low component of $i$. Equations (12)–(13) still hold for the retained lists. All times in this statement concern the ordinary walk.

To see this, for each marked object in Section 3 remove its prescribed pendant tree, leaving the outside root $b$. For the second type in $S$, remove just the pendant tree attached at the low fork $b$. In all cases the mark and all its neighbors lie in the removed tree, at central lengths. All other groups of interest are in the remainder, in low components of size between $m/2$ and $K$. Their low status and components there are unchanged by removal, since the tree can always be peeled off first. Let $A'$ be the union of all such components in the remainder, using the same threshold $10^{-10}d$.

On hitting $b$, delete from the walk all future excursions into the prescribed tree and back. The projected jump sequence in the remainder is ordinary simple random walk, since repeated choices of that excursion precede a uniform choice among the remaining neighbors. Thus reaching any of the other groups within $L$ steps costs at most $\Pr_b(\tau_{A'}\le L)$ in the remainder.

For the connected law on $n-s$ labels, $s\le K$, the expected size of $A'$ is at most $n^{0.8}$ eventually. Indeed D(10), with the original threshold, gives the upper bound
$$
 n\sum_{m/2\le j\le K} j(10d)^j e^{-(1-10^{-5})jd}
 \le n^{0.8},
$$
since $md\sim\Lambda/2$. For each remainder with maximum degree at most $10\Lambda$, summing occupation probabilities and using reversibility gives
$$
 \frac1{n-s}\sum_b\Pr_b(\tau_{A'}\le L)
 \le\frac{(L+1)10\Lambda}{n-s}|A'|.
$$
This degree restriction is necessary on the original graph event. By exchangeability, for each fixed $b$ the probability over the remainder of satisfying the restriction but having hitting probability larger than $n^{-1/20}$ is at most $n^{-0.14}$ eventually.

Discard the marked trees failing this bound, with all their associated labels. Count the loss with (14), dropping every condition at $b$ except this failure and the remainder degree bound. For the second type of leaf use (14) at length $j-1$, now without requiring the fork test. This costs at most a factor $\rho^{-1}=n^{o(1)}$ compared with $\mu_j$. With (8)–(9) and (4) the total discarded $q$-weight in expectation on the graph event is at most $n^{-0.14+o(1)}$, hence negligible. The test for a given tree is the same for all its marks. This proves (16) with $\xi=1/20$ and the retained versions of (12)–(13).

## 5. Joint survival and a comparison conditional on rare events

Work for now from stationarity. Write
$$
 E_0=P_0\cup B_0,\qquad
 U_N=\{i:N_i>N\}.
$$
For a fixed integer $k\ge0$, take any $I\subset E_0$ of size $k$. Call it admissible if it does not contain both members of any sibling pair in $B_0$. Its labels then lie in distinct low components. For every admissible $I$ put $Y_I=\{y(p):p\in I\cap P_0\}$. We will show
$$
\begin{aligned}
 \Pr_\pi(I\subset U_N)&=(1+o(1))\prod_{i\in I}q_i,\\
 \mathcal L_\pi(U_N\cap S\mid I\subset U_N)
   &\ \text{is within }o(1)\text{ in total variation of }\Pi_I,
\end{aligned}
 \tag{17}
$$
where $\Pi_I$ includes $Y_I$ for certain and independently includes all other $i\in S$ with probabilities $q_i$. The errors are uniform for each fixed $k$. We will also show
$$
 \sum_{\substack{|I|=k\\ I\text{ inadmissible}}}
 \Pr_\pi(I\subset U_N)=o(1),
 \tag{18}
$$
where the sum is over subsets of $E_0$.

### Survival of the exceptional labels

Uniformly for admissible $I$, (7) and (16) give
$$
 r_I=\sum_{i\in I}\sum_{z\sim i}g_I(z)
     =\sum_{i\in I}s_i+O(n^{-\Omega(1)}).
$$
For the first identity sum the eigenfunction equation against $\pi$. For the second, use the short survival probability from each neighbor. Ignoring the other marks costs at most $n^{-\xi}$, and replacing $L$ by $L-1$ in (7) is allowed. Summing the kernel from stationarity gives $\theta_I^N(\|g_I\|_\pi^{-2}+O(n^{-50}))$, proving the first assertion of (17), including empty $I$.

For an inadmissible $I$, count a pair of siblings occurring together as a single unit of depth $j$. Use the additive energy estimate following (9), with the $j-1/2$ improvement on such a unit. Consequently
$$
 \Pr_\pi(I\subset U_N)
 \le C_k e^{-d/5}\prod_{\text{units }u}e^{-\lambda_{j(u)}t}.
$$
Here a singleton has its ordinary depth and $k$ is fixed. In fact replacing $C/d$ by $C_k/d$ in (9) changes the exponent by $O_k(1)$, and at least one unit gives the improvement. The sum of the single-label reference weights over $E_0$ is bounded with high probability. This follows from the same count as (12) or from the upper test $r_i\le(1+O(n^{-1/3}))/j$ on each of these pendant trees and $t/(j^2d)=O(1)$. The sum over possible double units is at most the same bound. Summing the display proves (18).

### A walk conditioned to miss the specified labels

For the second part of (17), write $g=g_I$, $\theta=\theta_I$, and let $\widetilde W$ be the stochastic matrix
$$
 \widetilde W(z,v)=\frac{W(z,v)g(v)}{\theta g(z)}
$$
on the set where $g>0$. Consider this chain with initial law $\pi_z g(z)$. Its path law up to step $N$ has density
$$
 \mathbf1_{\{I\subset U_N\}}\,\theta^{-N}g(X_N)
$$
relative to ordinary stationary walk, by cancellation. This holds also on paths with $g(X_N)=0$, since an avoiding trajectory cannot cross between the positive and zero components. By (7) the relative density against the conditional path law given $I\subset U_N$ is bounded above by $1+o(1)$ and integrates to one. Thus the two laws differ in total variation by $o(1)$. Each leaf in $Y_I$ is outside the positive component since its only neighbor is killed.

Let $S'=S\setminus Y_I$. With probability $1-o(1)$ the initial state $z$ satisfies
$$
 \Pr_z(\tau_{I\cup S'}\le L)\le n^{-1/10}.
 \tag{19}
$$
Indeed its initial density relative to $\pi$ is at most two. The average of the left side is at most $2(L+1)\pi(I\cup S')\le n^{-0.3+o(1)}$. We can condition the initial state on (19) at negligible cost. We will prove the required comparison uniformly from every such state.

### One step in the observed discovery history

Observe only first visits to $S'$. For a gap starting at $z$, now either the initial state or a newly discovered label, let $E$ be the as yet unseen labels in $S'$. Write $A=I\cup E$. The probability, conditional on no discovery in the first $l$ steps of this gap, that the next step makes a discovery at $i\in E$ is
$$
 p_i(l)=\frac{g(i)}{\theta}\,
 \frac{\displaystyle\sum_{v\sim i}W_A^l(z,v)/d_v}
      {\displaystyle\sum_v W_A^l(z,v)g(v)}.
 \tag{20}
$$
This follows from the endpoint factors of the transformed walk. By (16), (19) and (7), at every possible gap start $g_A(z)=1+O(n^{-\Omega(1)})$. Also $g(i)=1+O(n^{-\Omega(1)})$ for $i\in E$. The exclusion of $Y_I$ matters here.

For $l\ge L$ substitute (7) in (20) and cancel the common power $\theta_A^l$. The denominator then equals $1+O(n^{-\Omega(1)})$ by the norm bounds and the estimate at $z$. Each surviving neighbor of $i$ has probability at most $n^{-\xi}$ of reaching any other mark by step $L$ in the ordinary walk, by (16). Thus
$$
 p_i(l)=\frac{s_i+O(n^{-\Omega(1)})}{V}
 \quad(l\ge L).
 \tag{21}
$$
The terms come from $\pi_v/d_v=1/V$ and $\sum_{v\sim i}g_A(v)=s_i+O(n^{-\Omega(1)})$.

For $l<L$ use the bound on the path density of the transformed chain from $z$ through step $L$, which is at most two since $g(z)=1+O(n^{-\Omega(1)})$ and $k$ is fixed. Therefore the chance of any discovery in that part of the gap is $O(n^{-\Omega(1)})$. In particular the conditional survival denominator in computing this probability step by step stays at least $1/2$. It follows that
$$
 \sum_{0\le l<L}p_i(l)\le 4\Pr_z(\tau_i\le L).
$$
For a fixed $i$ sum over all possible starts of gaps before its discovery. The initial start uses (19). Other starts occur at most once each and
$$
 \sum_{z\in S'\setminus\{i\}}\Pr_z(\tau_i\le L)
 \le d_i\sum_{l=0}^L \Pr_i(X_l\in S'\setminus\{i\})
 \le d_i(L+1)n^{-\xi}
$$
by reversibility of the ordinary walk and (16). In particular the total short-gap cost for this label is polynomially small on **every** possible observed history.


### Independent thresholds in discrete time

For a given step of the current gap abbreviate $p_i=p_i(l)$ and $p=\sum_{i\in E}p_i$. Throughout the observed history $p$ is polynomially small, by the short-gap bound or by (21) and $|S|\le n^{0.7}$. For this step assign label $i$ an increment
$$
 a_i=p_i\frac{-\log(1-p)}{p},
$$
with $a_i=0$ for $p=0$. Start with independent mean-one exponential thresholds, one for each $i\in S'$. Spend the increments linearly during a unit interval. Stop spending on **all** labels as soon as any threshold is reached, record that label at the integer end of the step and discard the unused parts of this step's increments. Continue for the next step with the unspent thresholds, using the updated gap and remaining set.

Indeed, conditional on the winner and fraction of the step used, all remaining threshold residuals are independent mean-one exponentials by memorylessness. This is also true after a step with no crossing. The chance of no crossing is $e^{-\sum_i a_i}=1-p$ and the unconditional chance for label $i$ to win this step is $p_i$. Hence the construction generates exactly the observed discovery history of the transformed chain.

For each $i$ put $b_i=-\log(1-s_i/V)$. Let $T_i$ be the smaller of $N$ and the step of discovery of $i$ in the threshold construction. The total spent on $i$ through step $T_i$, including just the part used in its discovery step if applicable, differs from $T_i b_i$ by $n^{-\Omega(1)}$. Here are the error estimates.

* On the short parts of all gaps, $a_i\le2p_i$ and the preceding sum proves the bound. The reference contribution there is at most $(|S|+1)L b_i=n^{-\Omega(1)}$.
* On the long parts, $p\le n^{-0.28}$ eventually, so $a_i=b_i+O(n^{-\Omega(1)}/V)$ by (21). We use at most $N=O(V\Lambda^2)$ steps. Unused fractions at discoveries cost at most $O(|S|\,\max_i d_i/V)=n^{-\Omega(1)}$ on these parts.

On the same thresholds let the independent comparison include $i$ at step $N$ if the threshold exceeds $Nb_i$. If the actual status and this comparison disagree, the threshold lies within $n^{-\Omega(1)}$ of $Nb_i$. This follows from the two one-sided estimates at the stopped step, using monotonicity of $l b_i$ in $l$. The probability for this label is at most $O(n^{-\Omega(1)})q_i$. Since $\sum_{i\in S}q_i=O(R)=n^{o(1)}$, the chance of any disagreement is $o(1)$. Including $Y_I$ deterministically proves (17).

## 6. The exceptional labels and the total variation cost

The following law on surviving labels will be useful.

1. Include labels of $S\cup B_0$ independently with probabilities $q_i$.
2. For $p\in P_0$ include $p$ with probability $q_p/q_{y(p)}$ if $y(p)$ is included, and otherwise omit $p$. These decisions use fresh independent coins.

All other labels are omitted. By (13) this law is well-defined eventually. Write $U^*$ for its random set. We claim
$$
 d_{\rm TV}\big(\mathcal L_\pi(U_N),\mathcal L(U^*)\big)=o(1).
 \tag{22}
$$

### Inverting the inclusion probabilities

Labels outside $\mathcal A$ cost $o(1)$ in the actual law by (8) and (12). For any $I\subset E_0$, the model probability of including all of $I$ is $\prod_{i\in I}q_i$, and for admissible $I$ the conditional law on $S$ is exactly $\Pi_I$. For fixed $k$, the sum of the model probabilities over inadmissible $I$ of size $k$ tends to zero. Indeed the sum of products over sibling pairs is at most $\max_i q_i\sum_{i\in B_0}q_i=o(1)$, and the remaining factors sum to a bounded quantity.

For the actual law define a finite measure on subsets of $S$ by
$$
 M_I(D)=\Pr_\pi(U_N\cap S=D,\ I\subset U_N).
$$
Define $M_I^*$ in the same way for the model. Then (17), (18) and the bounded sum of products over $k$-subsets give
$$
 \sum_{I\subset E_0,\ |I|=k}\|M_I-M_I^*\|_1=o(1).
 \tag{23}
$$
For either random set $U$, the limsup of $\mathbb E\binom{|E_0\cap U|}{k}$ is at most $C^k/k!$ with $C$ a common upper bound on $\sum_{E_0}q_i$. These estimates hold on graph events of probability tending to one for any fixed finite number of orders.

For the event $E_0\cap U=J_0$, $|J_0|=j$, use alternating inclusion-exclusion on the other labels through $h-1$ further required inclusions. The error in the resulting measure on subsets of $S$ has norm at most the sum for $h$ further inclusions, by the alternating binomial identity on each outcome. Summed over $J_0$ this is at most
$$
 \binom{j+h}{j}\mathbb E\binom{|E_0\cap U|}{j+h}.
$$
For fixed $h$ all the included terms agree in summed norm up to $o(1)$ by (23), each order $k$ occurring with multiplicity $\binom{k}{j}$. The limsup of each error is at most $C^{j+h}/(j!\,h!)$. Take $h$ large and then use the first moment to truncate $j$ at a large constant. This proves (22).

### The overlap with independent clocks

Let $U^G=\{i:G_i>N\}$. The mass in either model of having no surviving parent in $P_0$ is
$$
 A_0=\prod_{p\in P_0}(1-q_p)=e^{-\rho R}+o(1).
 \tag{24}
$$
On this event, ignoring labels outside $\mathcal A$ in the independent law at cost $o(1)$, the two subprobability laws on $S\cup B_0$ have densities
$$
 F=\prod_{p:\,y(p)\text{ included}}(1-q_p/q_{y(p)})
 \quad\text{and}\quad A_0
$$
respectively, relative to their common product law on those labels. Since paired leaves are distinct, the factors of $F$ are independent in that law, with values in $[0,1]$. In particular $\mathbb EF=A_0$ and
$$
 \operatorname{Var}F
 \le\sum_{p\in P_0} q_{y(p)}(q_p/q_{y(p)})^2=o(1)
$$
by telescoping the products of second moments and squared means, then using (12) and (13). The restricted laws therefore agree in summed absolute error $o(1)$. We may further exclude the simultaneous survival of any sibling pair at cost $o(1)$ as above. By (22), the actual and independent surviving sets admit a coupling with common mass at least $A_0-o(1)$ consisting of **identical sets in distinct low components**, with all surviving labels in $\mathcal A$.

Conversely the independent law has probability $1-A_0-o(1)$ of some surviving parent with its child already discovered. Indeed the probability of any surviving parent and child together is at most $\sum_p q_p q_{y(p)}=o(1)$. Survival of a parent without its child is impossible in the walk, since a visit to a paired leaf uses its parent, except for a start there, in which case the parent is seen at step one. This gives the matching lower bound for the sets from every start.

Finally, if $R\to\infty$, the number in $S$ under the model is $(1+o_{\mathbb P}(1))R$ by (12) and the product variance bound. The remaining counts are bounded in probability. This proves the size assertions for the walk from stationarity by (22), and directly for the independent comparison.


## 7. From surviving labels to exact discovery steps

For the upper bound in (5) first work from stationarity. On the common mass of Section 6 restrict further to sets $D$ of size at most $(R+1)\Lambda=n^{o(1)}$, at cost $o(1)$ by the first moment. We will compare the two tails after step $N$, retaining the **original integer times**.

### A short interval after the cut

Temporarily ignore discoveries in the next $L$ steps of the walk, retaining the state at step $N+L$. The chance of changing the answer is at most
$$
 \sum_i\Pr_\pi(N<N_i\le N+L)
 \le C\sum_i q_i\big(L\,\max_i d_i/V+n^{-50}\big)=o(1).
$$
Indeed subtract the two singleton survival formulas from (7), with the same principal coefficient. Without conditioning on any behavior during this interval, the state at its end can be replaced by a fresh stationary state with error $o(1)$, uniformly given the past through step $N$, by (7) with $A=\varnothing$. Thus a comparison conditional on the surviving set can now start with a fresh walk at $N+L$. This argument bounds the cost of the replacement **averaged** over the old histories, which suffices for the coupling. For the independent clocks, ignoring these $L$ steps and restarting the survivors costs $o(1)$ by the corresponding geometric bound and memorylessness.

### Coupling the remaining gaps

For any fixed $D$ as above, from the fresh stationary state we can impose (19) with $I=\varnothing$ and $S'=D$ at cost $o(1)$. In particular that state is not in $D$. After each discovery of a label in $D$, the other remaining labels belong to different low components from the new state. Consequently (20), (21) and their short-gap estimates apply throughout, with $I=\varnothing$.

Use a maximal coupling at each integer step until a discrepancy or the deterministic horizon
$$
 M_*=\lceil 100 K\Lambda V\rceil.
$$
During the first $L$ steps of any gap, the error is at most the sum of the two probabilities of any discovery in that part, bounded by $n^{-\Omega(1)}+L|D|\max_i d_i/V$. There are at most $|D|+1$ gaps. For later steps the error per step is at most
$$
 |D|\,O(n^{-\Omega(1)})/V
     + O\big((|D|\max_i d_i/V)^2\big).
$$
The second term allows for simultaneous rings and the corresponding correction to the probabilities of single rings. The summed error is $o(1)$ since $|D|=n^{o(1)}$. By (7)–(9) the probability of an incomplete list at the horizon is $o(1)$ in either original law, even by summing over all labels, since $r_i,s_i\ge1/(2K)$ eventually. Thus the two lists, including the steps, can be made identical with probability at least $A_0-o(1)$. The lower bound of Section 6 already uses only the surviving labels.

### Arbitrary starts

From any start ignore the first $L$ steps and begin counting discoveries afresh at step $L$. If this changes the list after $N$, one of at most $L+1$ labels visited early is still unseen at $N$ in the restarted walk. Conditional on the first $L$ steps the probability of this is $O((L+1)\max_i q_i)=o(1)$ by (7)–(10). The restart state can be coupled to stationarity at cost $o(1)$.

Apply the stationary arguments at the shifted cutoff $N-L$, adding back $L$ to each time in the list. All the estimates hold unchanged, since the shift changes individual survival probabilities by a multiplicative $1+O(L\max_i d_i/V)$ and leaves all horizon bounds valid. The shifted independent list differs in total variation by $o(1)$ from the original one, by coupling the survival indicators with summed discrepancy $O(RL\max_i d_i/V)$ and using identical geometric residuals. This completes the proof of Theorem 2 including the sizes.


## 8. Passing to a fixed number of discoveries

Suppose first that $r\to\infty$ with $\rho r$ bounded. For fixed $0<\epsilon<1$ apply Theorem 2 with $R=(1+\epsilon)r$. With probability tending to one both lists have at least $r$ entries. Keeping only the first $r$ in decreasing order therefore gives the upper bound
$$
 1-e^{-(1+\epsilon)r\rho}+o(1)
$$
on the distance, using a fixed default when there are too few entries.

For a lower bound, apply the estimates instead with $R=(1-\epsilon)r$. In the independent law with probability $1-o(1)$ there are at most $r$ rings after $N$. The event that some parent in $P_0$ rings after $N$ with its child already seen by $N$ then gives an observable event on the last $r$ entries. Specifically, a recorded parent has time greater than $N$ and its paired child is absent among the recorded times greater than $N$. For the walk this is impossible, even if the list is truncated, since a child still to be discovered when the parent is first visited will appear later in time. For the independent law this event has probability at least
$$
 1-e^{-(1-\epsilon)r\rho}-o(1)
$$
by (24). Letting $\epsilon$ decrease to zero proves (3) in this range.

For bounded $r$ use $R=\rho^{-1/2}$ in the upper bound from Theorem 2. For $r\rho\to\infty$ project to the last $\lfloor C/\rho\rfloor$ entries for any fixed $C>0$, giving a lower limit at least $1-e^{-C}$. Let $C$ increase. Subsequence selection now gives the assertion for all sequences, uniformly in the start. This proves Theorem 1.

## 9. Computing the clock parameters

The parameters in (2) can be replaced in both theorems by values computed in $n^{1+\eta}\log^{O(1)} n$ arithmetic operations on the typical graphs, for any fixed $\eta>0$. We describe the computation and its stability.

For target $i$, let $w_l(z)=\Pr_z(\tau_i\le l)$, initialized by the indicator of $i$. At each step average the preceding values over neighbors and restore the value one at $i$. In this recurrence compute lower approximations $\widehat w_l$ by dropping values smaller than $n^{-\eta}$ after each step. By the contraction in the maximum norm,
$$
 0\le w_l(z)-\widehat w_l(z)\le l n^{-\eta}.
$$
By stationarity and the union bound,
$$
 \sum_z d_z w_l(z)\le(l+1)d_i .
$$
Thus the sum of the degrees over the support of $\widehat w_l$ is at most $n^\eta(l+1)d_i$. Accumulating contributions from this support and clearing only touched entries gives the stated bound summed over all targets and all steps up to $L-1$. Use
$$
 \widehat s_i=d_i-\sum_{z\sim i}\widehat w_{L-1}(z),
 \qquad 0\le\widehat s_i-s_i\le d_i L n^{-\eta}.
$$
For a discrete implementation, first fix a rational $\eta'$ strictly between zero and $\min(\eta,1)$ and apply this argument at $\eta'$ with threshold $2^{-\lceil\eta'\lceil\log_2 n\rceil\rceil}$. Also replace the return horizon in (2) by $L'=\lceil\log_2 n\rceil^{10}$. The proof of (7) applies at $L'-1$ as well, giving the first estimate in (8) with either horizon. This avoids requiring the exact rounding of a power of a natural logarithm. For exact recurrence arithmetic a common denominator at step $l$ divides $(\Delta!)^l$, where $\Delta=\max_i d_i$. Hence the bit lengths are polylogarithmic as well.

At the cutoff in (4) the relative error is $O(n^{-\eta'}\log^{O(1)} n)$, so the sum of the absolute changes tends to zero by (12). For matching surviving sets with size at most $(R+1)\Lambda$, the residuals couple by common uniforms at each step until $M_*$ with summed error at most
$$
 (R+1)\Lambda\,M_*\,\max_i|\widehat s_i-s_i|/V=o(1).
$$
The horizon estimate still holds. Thus the perturbed independent list is within $o(1)$ of the original independent list in Theorem 2. The same argument of projection and truncation as in Section 8 proves (3) with the perturbed parameters, also in the regime of distance tending to one.


## 10. Finite checks

The [rate calculation](late_parameters.py) accepts simple adjacency sets, a user-specified positive integer duration and a rational tolerance. Zero tolerance gives (2) exactly at that duration. It computes the rates before division by $V$. The asymptotic choice of a tenth power in the duration is for estimates and can be very large on finite inputs.

The [checker](verify_late.py) makes the following comparisons with exact rational arithmetic.

* On all 771 connected labelled graphs of orders two through five, compare the backward recurrence to first returns obtained by propagating a forward walk, at every duration one through seven. Also test the truncation error and the degree sum over the retained support, with tolerance $1/3$.
* On a 17-vertex example with two killed states and a nonconstant explicit eigenfunction, compute each gap distribution directly in the transformed chain. Compare 8,376 individual next-label probabilities with (20).
* Enumerate 1,536 configurations of models with three parent pairs and two sibling labels. Recover the masses by inversion of the inclusion measures in Section 6. Check the two bounds on the overlap using the forced-child event and the second moment of $F$.

Run the following from the directory containing this paper. The [transcript](late-clocks.txt) records the counts. These are checks of finite identities and estimates. They do not test convergence on growing random graphs.

~~~sh
python3 -ESB verify_late.py | diff -u late-clocks.txt -
~~~
