# How often can two walks finish together?

**Research draft for independent review.** Let $G$ be a finite connected simple graph of order $n\ge2$. Pick a vertex uniformly and start two independent simple random walks there. Each walk stops when it first completes a visit to every vertex, counting its start at time zero. Write $h(G)$ for the probability of equal stopping vertices. This is a statistic of the finishing matrix
$$
 P_{xy}=\Pr_x(y\text{ is the last new vertex}),\qquad
 h(G)=\frac1n\sum_{x,y}P_{xy}^2 .
$$
Independence here is conditional on the common start. All logarithms are natural.

## 1. The extremal probability

**Theorem 1.** Over connected simple graphs of order $n$,
$$
 \max_G h(G)=
 1-\left(\frac4{\sqrt3}+o(1)\right)\frac{\sqrt{\log n}}n.
 \tag{1}
$$
A complete graph on $n-l$ vertices with a path of $l\sim\sqrt{3\log n}$ edges attached at a single vertex attains this asymptotic bound.

**Theorem 2.** If $1-h(G)=O(\sqrt{\log n}/n)$ along a sequence, then the graph contains a pendant path of length $l=\Theta(\sqrt{\log n})$. Its endpoint $y$ is last from a uniform start with probability $1-O(\sqrt{\log n}/n)$. If the sequence attains the constant in (1), this path has $l\sim\sqrt{3\log n}$, and $\max_{x,z:\ z\ne y}P_{xz}=o(1)$.

A pendant path here runs from a leaf to the first vertex of degree at least three, with all internal vertices of degree two. Its length counts edges.

The opposite extremum is $1/(n-1)$, by Cauchy–Schwarz in each row. Equality requires uniformity on each row off the diagonal, characterized by [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505) as the cycles and complete graphs. The question of reconstructing $G$ from $P$ was posed by [Philip Weiss](https://mathoverflow.net/questions/519774). A [separate computation](finite.md) concerns how much information is retained by $h$ at small orders. The proof of (1) uses no computation.

Write
$$
 T=\log n,\qquad D_x=1-\sum_zP_{xz}^2,\qquad
 D=\sum_x D_x=n(1-h(G)).
$$
The problem is to minimize $D$. On the example, a short path makes premature discovery of its endpoint unlikely from the clique, but the starting points inside the path have substantial uncertainty. These two costs are of orders $T/l$ and $l$. The main issue is to prove that an arbitrary graph must pay both costs with the right constants, even when more than one vertex is a likely last discovery.

We use the continuous-time walk with rate one across each incident edge. Its sequence of visited vertices is simple random walk. Its generator is $-L$ for the combinatorial Laplacian $L$, and counting measure is reversible. A clock on a set counts only the time spent in that set.

## 2. The example

Write $m=n-l$, let $o$ be the attachment vertex in $K_m$, and let $y$ be the other endpoint of the path. For this section put $p_x=P_{xy}$ and $q_x=1-p_x$. A walk from the clique can fail to end at $y$ only if it reaches $y$ before the clique is covered. In clique time, the trace on the clique is the rate-one walk on $K_m$. Excursions from $o$ along the path occur at rate one per unit of time at $o$ and reach $y$ with probability $1/l$ by gambler's ruin. The trace clocks are independent of these path proposals by the independent exponential clocks on the outgoing edges.

The expected clique cover time is $H_{m-1}=\sum_{k=1}^{m-1}1/k$, since with $k$ unseen vertices their total discovery rate is $k$. The expected time at $o$ up to this cover, summed over all clique starts, is $H_{m-1}$ by symmetry. Counting successful path proposals up to that time gives
$$
 \sum_{x\in K_m}q_x\le H_{m-1}/l,\qquad
 \sum_{x\in K_m} D_x\le 2H_{m-1}/l.
 \tag{2}
$$
Also $q_o\le(1+H_{m-1})/((m-1)l)$ by conditioning the trace on its first jump, since the initial holding time has mean $1/(m-1)$ and the new vertex is uniform over the other $m-1$ vertices.

For the vertex at distance $j$ from $o$ along the path, $p_x=(1-j/l)p_o$. Indeed if the walk reaches $o$ first, the path will be covered by any later visit to $y$, and the clique still has the same discovery problem as from $o$. If it reaches $y$ first it cannot finish there. This also gives $p_y=0$. Hence
$$
 \sum_{x\notin K_m}D_x
 \le \sum_{j=1}^l(1-(1-j/l)^2p_o^2)
 =\left(\frac23+o(1)\right)l
$$
for $l\sim\sqrt{3T}$. Combining with (2) gives $D\le(4/\sqrt3+o(1))\sqrt T$.

## 3. Occupation identities

In proving the converse it suffices to consider any sequence with $D=O(\sqrt T)$. We first collect some facts that hold on every graph.

### Resistance and hitting times

Write $\tau_v$ for the first hit of $v$ and $R_{uv}$ for effective resistance with unit edge conductances. For $i,j\ne v$, denote by $G_v(i,j)$ the expected time at $j$ before $\tau_v$ from $i$. It is the inverse of the principal block of $L$ off $v$, by integration of the killed semigroup. It is symmetric, with
$$
 G_v(i,j)=R_{jv}\Pr_i(\tau_j<\tau_v)
 =\tfrac12(R_{iv}+R_{jv}-R_{ij}).
 \tag{3}
$$
Indeed the diagonal is the voltage at the source of a unit current to $v$, hence $G_v(j,j)=R_{jv}$. The first equality follows by stopping at $j$. The resistance between $i$ and $j$ is the quadratic form of $G_v$ on $e_i-e_j$, yielding the second. The nonnegativity proves the resistance triangle inequality. For any real $f$ on the vertices,
$$
 |f_i-f_j|^2\le R_{ij}\sum_{ab\in E(G)}(f_a-f_b)^2 .
 \tag{4}
$$
This is Cauchy–Schwarz in the Laplacian inner product after grounding one vertex. For a set $A$, let $M_A(i,j)$ denote the expected $A$-time from $i$ until hitting $j$. Summing (3), with zero at $j$, gives
$$
 M_A(i,j)=\tfrac12\big(|A|R_{ij}+b_j-b_i\big),
 \qquad b_i=\sum_{x\in A}R_{ix}.
 \tag{5}
$$
In particular $\mathbb E_i\tau_j\le nR_{ij}$.

### Reversing an unfinished visit

Fix a target $y$. In what follows the notation for this column is
$$
 p_x=P_{xy},\qquad q_x=1-p_x,\qquad
 c=\sum_{v\sim y}p_v .
$$
At every $x\ne y$ we have $(Lp)_x\ge0$. Conditioning on the first step proves this, since remembering that $x$ was seen at time zero can only help $y$ be last. Also $(Lp)_y=-c$ and $\sum_x(Lp)_x=0$. Consequently
$$
 \sum_{ij\in E(G)}(p_i-p_j)^2\le c,\qquad
 |p_i-p_j|\le c\quad(ij\in E(G)).
 \tag{6}
$$
The energy follows from $p^{\mathsf T}Lp$ and $0\le p\le1$. For a strict drop on an edge, sum $Lp$ over the vertices above an intermediate level. All outward drops are nonnegative and sum to at most $c$.

Use the finite path measure $\mathcal E_y$ that adds one copy of the walk law from each neighbor $v$ of $y$, stopped on hitting $y$. It describes excursions away from $y$ with their rates per unit time at $y$. Call the excursion successful if it covers $V\setminus\{y\}$ before returning to $y$. The mass of success is $c$. Put $\sigma$ equal to the earlier of the return to $y$ and coverage of $V\setminus\{y\}$. For every $A\subseteq V\setminus\{y\}$,
$$
 Q_A:=\sum_{x\in A}q_x
 =\mathcal E_y\!\left[\int_0^\sigma\mathbf1_A(X_s)\,ds\right].
 \tag{7}
$$
To see this for a single $x$, compute the probability from $x$ that the walk jumps to $y$ while some other vertex is still unseen. Integrate over the time $s$ of that jump and sum over its preceding neighbor $v$. The jump rate is one. Reverse the trajectory up to $s$, preserving both the no-hit and incomplete-coverage conditions. By the symmetry of the rates this gives exactly the occupation integral from $v$ at $x$. Sum over $v$ and $x$.

Two consequences will be useful. First,
$$
 c\le 1/R_{xy}\qquad(x\ne y).
 \tag{8}
$$
Indeed every successful excursion hits $x$. The mass of those hitting $x$ is the current into $y$ for the voltage $\Pr_i(\tau_x<\tau_y)$ with boundary values one and zero, hence $1/R_{xy}$. Second, for $c>0$, from $y$ the expected $A$-time to cover $A$ is at most $Q_A/c$. Run successive excursions until the first successful one, stopping it as soon as it covers the other vertices. By (7) the mean $A$-time per attempt up to its stopping point is $Q_A/d_y$ and success has probability $c/d_y$. Summing over attempts gives the claim.


## 4. A column large on many vertices

If $p_x=P_{xy}$ and $b\ne y$, then
$$
 p_x\le\Pr_x(\tau_b<\tau_y),\qquad
 p_b\ge p_x\Pr_b(\tau_x<\tau_y)
 \quad(x\ne y).
 \tag{9}
$$
For the second inequality, after reaching $x$ without seeing $y$, keeping the past can only help. When $p_x>0$, (3) and (9) give
$$
 R_{by}\le \frac{p_b}{p_x^2}R_{xy}.
 \tag{10}
$$
This is also true for $b=y$.

Set $\delta=T^{-1/8}$. Each row has maximum entry at least $1-D_x$. All but $O(\sqrt T/\delta)=o(n)$ rows therefore have an entry at least $1-\delta$. At most two different columns can contain such entries for large $n$. Otherwise take $x_i,y_i$, $1\le i\le3$, with distinct $y_i$ and $P_{x_i y_i}\ge1-\delta$. Set $R_*=\max_i R_{x_i y_i}$ and assume the maximum is attained at $i=1$. For $i\ne j$, (10) gives
$$
 R_{x_j y_i}\le \delta R_* /(1-\delta)^2.
$$
Apply the triangle inequality along $x_1,y_2,x_3,y_1$ to get a contradiction.

Hence fix a column $y$ for which
$$
 A=\{x:p_x\ge1-\delta\},\qquad
 H=\{x:p_x\ge1-2\delta\}
 \quad\text{satisfy}\quad |A|\ge n/3.
$$
Here $y\notin H$ and $c>0$, since a positive probability of finishing at $y$ makes $G-y$ connected. For every row,
$$
 D_x\ge 2p_x q_x .
 \tag{11}
$$
It follows that $Q_H=O(\sqrt T)$ and $|H\setminus A|=O(\sqrt T/\delta)=o(n)$.

### A time cost for many targets

Suppose $B$ consists of at least $\kappa n$ vertices, with fixed $\kappa>0$, and all possible arrivals at its vertices before return to $y$ come from a set $J\subseteq V\setminus\{y\}$. An initial vertex may already be seen. Put
$$
 t_0=(1-T^{-1/4})T .
$$
Uniformly over initial vertices, the probability of covering $B$ before return to $y$ with at most $t_0$ units of $J$-time is at most
$$
 (1-e^{-t_0})^{|B|-1}\le
 \exp(-(\kappa n-1)e^{-t_0})=o(n^{-K})
 \tag{12}
$$
for every fixed $K$. Use one independent rate-one Poisson process in $J$-time per possible target in $B$. Accept its proposals when the current vertex is adjacent to the target. Run all remaining transitions by separate clocks. This gives the correct process since each allowed edge has rate one. All initially unvisited targets require at least one proposal. The identical argument works on an unrestricted walk when every neighbor of $B$ is in $J$. We will also use the following variant. If $|B|\ge n/T$, then with probability $1-o(1)$ at least two members of $B$ remain unseen by $t_0$ units of $J$-time. Allow one additional arbitrary member to lack a proposal and take a union bound. The error is at most $n\exp(-(|B|-2)e^{-t_0})=o(1)$.

First take $B=J=V\setminus\{y\}$. Every successful excursion covers $B$, so (7) and (12), multiplied by the starting mass at most $n$, give
$$
 n\ge Q_J\ge t_0(c-o(n^{-2})).
$$
Thus $c=O(n/T)$. By the energy bound in (6) at most $c/\delta^2=o(n)$ vertices of $A$ have a neighbor outside $H$. Use the rest of $A$ for $B$ with $J=H$. Repeating the argument gives
$$
 Q_H\ge t_0(c-o(n^{-2})),\qquad c=O(1/\sqrt T).
 \tag{13}
$$
Now (6) implies that **every** neighbor of $A$ lies in $H$ for large $n$.

### A cost for the transition away from the target

Any path from $y$ to $A$ must go from $p=0$ to $p\ge1-\delta$ in steps of size at most $c$. In particular
$$
 \sum_{x\notin H}D_x\ge\frac{1/3-o(1)}c .
 \tag{14}
$$
Here is a general form of the argument. Suppose that on $V\setminus H$ we have $D_x\ge f(p_x)-e_n$ with $e_n=o(1)$ and $f$ nonnegative, uniformly bounded and uniformly Lipschitz on $[0,1]$. Take a simple path and use each edge giving a new running maximum, up to level $1-2\delta$. Assign the increase of that maximum, capped at this level, to the vertex just before the step. Each such vertex is outside $H$ and is used once. Each increase is at most $c$, and throughout its interval the value of $f$ differs from that at the assigned vertex by $O(c)$. Therefore
$$
 c\sum_{x\notin H}D_x\ge\int_0^1 f(s)\,ds-o(1).
 \tag{15}
$$
Use $f(s)=2s(1-s)$ and (11) for (14). Since $D=O(\sqrt T)$, we have proved
$$
 c=\Theta(1/\sqrt T),\qquad Q_H/c=O(T).
 \tag{16}
$$

## 5. A set with small resistance diameter

By (7) and (16), starting from $y$ the expected $A$-time to cover $A$ is $O(T)$. We will use this to find groups of vertices close in resistance. The scale is $T/n$.

### A covering by boundedly many resistance balls

For any fixed $\eta,\epsilon>0$, all but at most $\eta n$ members of $A$ can be covered by a bounded number of balls of radius $\epsilon T/n$, uniformly in $n$.

Indeed discard vertices with $q_i>K\sqrt T/n$ for a sufficiently large fixed $K$, using $Q_A=O(\sqrt T)$. For two remaining points $i,j$, (3), (8) and (9) give
$$
 \begin{aligned}
 R_{ij}
 &=R_{iy}\Pr_j(\tau_y<\tau_i)+R_{jy}\Pr_i(\tau_y<\tau_j)\\
 &\le (q_i+q_j)/c=O_K(T/n).
 \end{aligned}
 \tag{17}
$$
Take a maximal set of remaining points separated by more than $\epsilon T/n$. Their balls cover the remainder. On this set $b_i$ of (5) has oscillation $O_K(T)$ by the resistance triangle inequality. Split into boundedly many groups with $b_i$-range at most $|A|\epsilon T/(2n)$ each. For each group all directed mean hitting times in $A$-time between distinct members are at least $\epsilon T/12$ by (5).

Apply the lower bound of [Matthews](https://doi.org/10.1214/aop/1176991686). For clarity, randomly order a group of $k$ vertices independently of the walk. Compare the times to cover the first $j-1$ and the first $j$ of them. With probability $1/j$ the added vertex is unvisited when the first $j-1$ have been covered, by symmetry of the order. This event is known at the earlier stopping time. For $j\ge2$ the walk is then at another group member, so the expected increment in $A$-time is at least $\epsilon T/(12j)$. The bound $O(T)$ on the expected total implies a uniform bound on $k$. This proves the assertion.


### Choosing the set

Fix $\eta=1/12$. For each fixed $\epsilon>0$ one of the balls just obtained contains at least $\kappa_\epsilon n$ vertices of $A$ for a constant $\kappa_\epsilon>0$. Thus there exist sets
$$
 F\subseteq A,\qquad |F|\ge n/T,\qquad
 \max_{i,j\in F}R_{ij}=o(T/n).
 \tag{18}
$$
For instance minimize the diameter among sets of at least $n/T$ members of $A$. For every fixed $\epsilon>0$ this minimum is eventually at most $2\epsilon T/n$ by the triangle inequality. Every neighbor of $F$ lies in $H$.

For $z\ne y$ let $H_z(i)$ be the expected **$H$-time** from $i$ to the set $\{y,z\}$. From $i,j\in F$, going first to $j$ and restarting gives
$$
 H_z(i)\le M_H(i,j)+H_z(j).
$$
Consequently with $m_z=\min_{i\in F}H_z(i)$,
$$
 \max_{i\in F}H_z(i)\le m_z+o(T)
 \tag{19}
$$
by (5) and (18), uniformly over all $z$, including $z\in F$.

## 6. Charging for another likely last discovery

For $x\notin F$ set $\alpha_x=\Pr_x(\tau_y<\tau_F)$. When $\alpha_x>0$, let $u_x$ be the conditional distribution of the last new vertex from $x$, given that $y$ is reached before $F$. This is a probability vector on $V\setminus\{y\}$, since all of $F$ is still unseen at that hit. Define
$$
 U=\max_{x\notin F:\,\alpha_x>0}\sum_{z\ne y}u_x(z)^2 .
 \tag{20}
$$
This maximum includes $x=y$. The key estimate is
$$
 Q_H\ge(1+U-o(1))cT,\qquad
 \limsup_{n\to\infty} U<1 .
 \tag{21}
$$

### One selected excursion

Fix an $x$ attaining (20). Perform its conditional experiment, and write $Z$ for the last new vertex of the **full** walk with its original marks. Thus $Z$ has law $u=u_x$. After the first hit of $y$, consider the first excursion from $y$ reaching $F$. The conditioning concerns only the past up to the hit of $y$. This excursion therefore has law $\mathcal E_y$ restricted to hitting $F$ before return and divided by the mass
$$
 c_F=\mathcal E_y(\tau_F<\tau_y)\ge c .
$$
Indeed by the strong Markov property each successive attempt has law $\mathcal E_y/d_y$, until one reaches $F$.

Write $S$ for the $H$-time of the selected excursion up to **its own** stopping point $\sigma$ in (7). For this stopping rule, coverage is counted anew from the start of the excursion. Other attempts may also spend time in $H$, so (7) gives
$$
 \mathbb E S\le Q_H/c_F\le Q_H/c=O(T).
 \tag{22}
$$
The entrance in $F$ always occurs before $\sigma$, since none of $F$ was seen earlier and $|F|\ge2$ for large $n$. Once the excursion reaches $F$, its probability of success is at least $1-\delta$. Indeed even starting at the entrance with no earlier visits would give that lower bound for discovering $y$ last.

### A time at which many targets are still possible

Start an $H$-clock at the entrance into $F$. Continue the walk without stopping and let $\theta$ be the first visit to $F$ at or after the clock reads $t_0$ from (12). This is a stopping time. The inverse clock can be taken right-continuous. Let $E$ be the event that $\theta$ occurs before $\sigma$ and some member of $F$ is still unseen then. By the variant of (12), with probability $1-o(1)$ at least two vertices of $F$ are unseen at clock time $t_0$. The next visit to $F$ can mark at most one of them. On success there cannot be a return to $y$ before $F$ is covered. Together these give
$$
 \Pr(E)=1-o(1).
 \tag{23}
$$
There is no conditioning on success in the law at the entrance.

On $E$ let $B_\theta$ be the set of vertices other than $y$ still unseen **in this excursion** at $\theta$. Because no vertex of $F$ was seen earlier than the entrance, at least one vertex of $F$ remains unvisited even with all the original marks. Thus $Z\in B_\theta$ on $E$. For each fixed $z\ne y$ put $a_z=\Pr(E,\ z\in B_\theta)$. We have
$$
 a_z\ge u(z)-\Pr(E^c).
 \tag{24}
$$


### A lower bound on the time still needed

Start at the random entrance into $F$ and measure the $H$-time until hitting $\{y,z\}$. On the event in (24) this is at least $t_0$ plus the remaining time to $\{y,z\}$ after $\theta$. This event is known at $\theta$, when the current vertex belongs to $F$. By the strong Markov property and (19),
$$
 m_z+o(T)\ge\max_{i\in F} H_z(i)\ge a_z(t_0+m_z).
 \tag{25}
$$
In particular, uniformly over $z$,
$$
 m_z\ge t_0 u(z)-o(T).
 \tag{26}
$$

On $E$ the conditional mean remaining $H$-time until $\sigma$, given the history at $\theta$, is at least $\max_{z\in B_\theta}m_z$. Indeed the excursion must hit $y$ or discover each particular remaining vertex before it can stop. The maximum is taken using only the known set. By (26) it is at least $t_0\max_{z\in B_\theta}u(z)-o(T)$. We may **now** bound this maximum of probabilities below pathwise by $u(Z)$ on $E$. The future hitting calculation was never conditioned on which vertex finishes last. Hence
$$
 \begin{aligned}
 \mathbb E S
 &\ge t_0\Pr(E)+t_0\,\mathbb E[\mathbf1_E u(Z)]-o(T)\\
 &\ge t_0\left(1+\sum_{z\ne y}u(z)^2-o(1)\right)-o(T).
 \end{aligned}
$$
Combining with (22) proves the first assertion of (21).

Finally if $U\to1$ along a subsequence, some $z=z_n$ has $u(z)\ge U\to1$, so $a_z\to1$. From (25), $(1-a_z)m_z\ge(1-o(1))T$, forcing $m_z/T\to\infty$ (or an immediate contradiction if $a_z=1$). But $\mathbb E S\ge a_z m_z$ by the same conditional bound on remaining time, contradicting (22). This completes (21).

## 7. Matching the two costs

For $x\notin F$, on reaching $F$ before $y$ the walk ends at $y$ with conditional probability at least $1-\delta$, by restarting at the entrance. Thus $\alpha_x\le q_x\le\alpha_x+\delta$. The row restricted to $z\ne y$ is the sum of $\alpha_x u_x$ and a nonnegative vector of total mass at most $\delta$, interpreting the first term as zero when $\alpha_x=0$. Hence
$$
 D_x\ge1-p_x^2-U(1-p_x)^2-O(\delta).
$$
Use (15) with $f(s)=1-s^2-U(1-s)^2$, a uniformly Lipschitz nonnegative function with integral $(2-U)/3$. On $H$ use (11) and (21). We obtain
$$
 \begin{aligned}
 D&\ge 2(1-2\delta)Q_H+\frac{(2-U)/3-o(1)}c\\
 &\ge 2(1+U)cT+\frac{2-U}{3c}-o(\sqrt T)\\
 &\ge 2\sqrt{\frac{2(1+U)(2-U)}3}\,\sqrt T-o(\sqrt T).
 \end{aligned}
 \tag{27}
$$
The error estimate uses (16). Since $(1+U)(2-U)=2+U(1-U)\ge2$, this proves the required lower bound on $D$. The example in Section 2 now proves Theorem 1. $\square$

## 8. A pendant path is necessary

Continue to assume only $D=O(\sqrt T)$. By the row decomposition of Section 7,
$$
 \max_{x,z:\ z\ne y}P_{xz}\le\sqrt U+\delta .
$$
For $x\in F$ this follows directly from $p_x\ge1-\delta$. By (21) the right side is bounded away from one for large $n$. Since $D_x=\sum_z P_{xz}(1-P_{xz})$, summing over $z\ne y$ gives
$$
 \sum_x q_x=O(\sqrt T).
 \tag{28}
$$
In particular, $y$ is last with probability $1-O(\sqrt T/n)$ from a uniform start. Fix a starting point $a$ with $q_a=O(\sqrt T/n)$. For each fixed $\eta>0$, all vertices with $p_v\le1-\eta$ have degree $O_\eta(\sqrt T)$. Indeed by (6) all their neighbors have $q\ge\eta/2$ eventually and (28) applies.

We first show $y$ is a leaf. If it had two or more neighbors, each would have $p_v\le c=o(1)$. From $a$ at the first visit to any of these neighbors, at least one other is unseen. The next step goes directly to $y$ with probability at least a constant times $1/\sqrt T$, by the degree bound. This contradicts the choice of $a$.

Follow the path $v_0=y,v_1,\ldots$ until the first vertex $v_l$ whose degree differs from two after leaving $y$. The internal vertices are cuts. At each such vertex $v$, the column is harmonic, since on leaving it every covering walk must return to it to reach the opposite side. Thus
$$
 p_{v_j}=jc\quad (0\le j\le l)
 \tag{29}
$$
by $p_{v_1}=c$. In particular $l\le1/c=O(\sqrt T)$. The graph cannot be just a path, which would give $l=n-1$. Hence $v_l$ has degree at least three.

We claim $lc=1-o(1)$. Otherwise on a subsequence $p_{v_l}\le1-\eta$ for some fixed $\eta>0$. All neighbors of $v_l$ then have $p\le1-\eta/2$ eventually. Let $W$ be its neighbors other than $v_{l-1}$, so $|W|\ge2$. From $a$, which is outside the path, at the first visit to $W$ there is still an unseen member of $W$. With probability at least a constant depending on $\eta$ times
$$
 \frac1{\sqrt T}\cdot\frac1{\sqrt T}\cdot\frac1l
$$
the next two steps go to $v_l$ and $v_{l-1}$, followed by a hit of $y$ before returning to $v_l$. The last factor is gambler's ruin and is one if $l=1$. This event leaves another member of $W$ unseen, again contradicting $q_a=O(\sqrt T/n)$. This proves the claim and gives $l=\Theta(\sqrt T)$ by (16).

If $D=(4/\sqrt3+o(1))\sqrt T$, equality to first order in (27) forces $U(1-U)=o(1)$. By (21) we have $U=o(1)$, hence $\max_{x,z:\ z\ne y}P_{xz}=o(1)$. The two terms in the second line of (27) must be asymptotically equal by the equality condition in the arithmetic-geometric mean inequality. Therefore $c\sim1/\sqrt{3T}$ and $l\sim\sqrt{3T}$. This proves Theorem 2. $\square$

The argument leaves the exact maximizing graph at each large order open.


## 9. More walks and two prediction problems

For real $s\ge2$ define
$$
 h_s(G)=\frac1n\sum_{x,z}P_{xz}^{\,s}.
$$
At integral $s$ this is the probability of a common last vertex in $s$ independent runs from the same uniform start. Two other quantities measure the accuracy of predicting the last vertex when told the starting label, or when required to make one fixed prediction:
$$
 g(G)=\frac1n\sum_x\max_z P_{xz},\qquad
 b(G)=\max_z\frac1n\sum_x P_{xz}.
$$

**Theorem 3.** For each fixed real $s\ge2$,
$$
 \max_G h_s(G)
 =1-\left(\frac{2s}{\sqrt{s+1}}+o(1)\right)
       \frac{\sqrt{\log n}}n.
 \tag{30}
$$
For each of $g,b$ the corresponding constant is $\sqrt2$:
$$
 \max_G g(G)=1-(\sqrt2+o(1))\frac{\sqrt{\log n}}n,\qquad
 \max_G b(G)=1-(\sqrt2+o(1))\frac{\sqrt{\log n}}n.
 \tag{31}
$$
Any sequence attaining the stated leading term must have a pendant path as in Theorem 2, now of length $l\sim\sqrt{(s+1)T}$ in (30) or $l\sim\sqrt{2T}$ in (31). These lengths on the construction of Section 2 suffice.

**Proof.** On that construction, bounding each score using just the column of $y$ gives
$$
 \begin{aligned}
 n(1-h_s)&\le sH_{m-1}/l+(s/(s+1)+o(1))l,\\
 n(1-g)&\le n(1-b)\le H_{m-1}/l+(1/2+o(1))l.
 \end{aligned}
$$
Use $1-p_x^s\le s q_x$ on the clique and sum the powers of $(1-j/l)p_o$ on the path. Choosing the stated lengths proves attainability.

For any competing sequence with a loss of order $O(\sqrt T/n)$ in the score under consideration we have $D=O(\sqrt T)$. Indeed $h_s\le h_2$ and $1-\sum_zP_{xz}^2\le2(1-\max_zP_{xz})$. Hence (16), (21), the row decomposition of Section 7 and the structural conclusions through (29) are available. In particular $lc=1-o(1)$.

On $H$, the row loss for $h_s$ is at least $1-(1-q_x)^s-q_x^s\ge(s-o(1))q_x$. In the row decomposition outside $H$ we have $\sum_z u_x(z)^s\le U$. Adding a nonnegative vector of mass at most $\delta$ to $\alpha_x u_x$ can increase the sum of powers by at most $s\delta$, by the derivative bound on $[0,1]$. Apply the reasoning of (15) to this row loss with $f(t)=1-t^s-U(1-t)^s$. Its integral is $(s-U)/(s+1)$. Combining the two estimates yields
$$
 n(1-h_s)\ge s(1+U)cT+\frac{s-U}{(s+1)c}-o(\sqrt T).
$$
Now $(1+U)(s-U)=s+U(s-1-U)\ge s$. The arithmetic-geometric mean inequality gives (30). Equality to first order forces $U=o(1)$ by (21), hence $1/c\sim\sqrt{(s+1)T}$.

For $g$, the row loss on $H$ is $q_x$ exactly for large $n$. Outside $H$, put $r=\sqrt U$. No other entry of the row exceeds $r(1-p_x)+\delta$. Use (15) for the row loss with
$$
 f(t)=1-\max(t,r(1-t)),\qquad
 \int_0^1 f(t)\,dt=\frac{1+r-r^2}{2(1+r)}.
$$
Thus
$$
 n(1-g)\ge(1+r^2)cT+\frac{1+r-r^2}{2(1+r)c}-o(\sqrt T).
$$
The product of the two coefficients equals
$$
 \frac12\left(1+\frac{r^3(1-r)}{1+r}\right)\ge\frac12 .
$$
Again (21) excludes $r$ tending to one, so equality to first order requires $r=o(1)$ and $1/c\sim\sqrt{2T}$. This proves (31) including the claim for $b$, since $b\le g$. $\square$


## 10. An exact formula on the construction

Take the clique of order $m\ge3$ with the path of length $l\ge1$ from $o$ to $y$. Put $\beta=1/(1+lm)$. For an ordinary clique vertex $x\ne o$ the exact entries are
$$
 P_{xy}=\prod_{k=1}^{m-2}\frac{k}{k+\beta},\qquad
 P_{oy}=\frac{l(m-1)}{1+l(m-1)}P_{xy}.
 \tag{32}
$$
For starts on the path interpolate linearly between $P_{oy}$ and zero. The remaining row mass is uniform over the ordinary clique vertices other than the starting point. This follows by symmetry since the hub and internal path vertices are cuts.

To see (32), fix $k$ ordinary vertices. From $o$, the probability of reaching $y$ before any of them is
$$
 \frac{1/l}{1/l+km/(k+1)}
 =\frac{k+1}{1+k(1+lm)} .
$$
Indeed, per unit of time at $o$, successful path excursions have rate $1/l$. Excursions to the specified set before returning to $o$ have rate $k+(m-1-k)k/(k+1)$ by symmetry of first hits. From an ordinary vertex outside the set, hitting $o$ first has probability $1/(k+1)$. Multiply by this factor and apply inclusion-exclusion on the $m-2$ initially unseen ordinary vertices. This yields
$$
 P_{xy}
 =\sum_{k=0}^{m-2}(-1)^k\binom{m-2}k\frac{\beta}{\beta+k}
 =\beta\int_0^1 t^{\beta-1}(1-t)^{m-2}\,dt,
$$
giving the product. For $P_{oy}$ use harmonicity at $o$ and linearity along the path, giving $(m-1)(P_{xy}-P_{oy})=P_{oy}/l$.

### Checks and scope

Run `python3 -ESB verify_collision.py`. The [checker](verify_collision.py) propagates excursion mass on successive sets of visited vertices and compares the occupation identity (7) against an independent inclusion-exclusion computation of $P$. On all connected labelled graphs of orders three through five, including those with cut vertices, it also checks resistance, voltage and stopping inequalities. For the construction it compares all entries given by (32) with full first-hit computations through order nine. The [transcript](collision.txt) records the counts. None of the finite checks is used in the proofs.
