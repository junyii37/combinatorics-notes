# Real powers of finishing probabilities

**Research draft for independent review.** 27 December 2026

**Abstract.** A simple random walk on a connected graph stops at its last new vertex. We maximize the sum of the $s$-powers of its stopping probabilities, averaged over the starting point. For each fixed real $s>1$ the sharp leading constant is given by a finite list of independent exponential clocks, whose length is bounded in terms of $s$ alone. A clique with a pendant path attains this constant precisely for $s\ge s_*$, with $1.28837950<s_*<1.28837951$. At $s_*$ the first correction favors one additional vertex with degree proportional to $n/\log n$. An integer minimization gives the optimal loss up to a negative power of the graph order for every fixed $s>1$. An entropy minimum describes the limit as $s$ decreases to one.

Let $G$ be a finite connected simple graph on $n\ge2$ vertices. Write $P_{xz}$ for the probability that $z$ is the last new vertex of a simple random walk from $x$, counting the start as visited. For a fixed real exponent $s>1$ put
$$
 h_s(G)=\frac1n\sum_{x,z} P_{xz}^{\,s},\qquad
 D_s(G)=n(1-h_s(G)),\qquad T=\log n .
$$
All logarithms are natural. For integer $s\ge2$, $h_s$ is the chance that $s$ independent walks from a common uniform starting point all finish at the same vertex. Independence is conditional on the start. The matrix $P$ also appears in [Philip Weiss's question on graph reconstruction](https://mathoverflow.net/questions/519774).

The minimum of $D_s$ has order $\sqrt T$. A dense graph with a pendant path illustrates the two costs. Increasing the length of the path makes it harder for a walk in the dense part to discover the leaf too soon. It also supplies more starting points with substantial uncertainty about the last discovery. A second likely stopping vertex can reduce the latter cost while increasing the former. Our finite model measures both effects.

We include the necessary arguments on pendant paths and integer lengths, adapted from the companion drafts [How often can two walks finish together?](https://github.com/junyii37/combinatorics-notes/blob/main/06-finishing/collision.md) and [Beyond the leading term for two last discoveries](https://github.com/junyii37/combinatorics-notes/blob/main/06-finishing/fine-collision.md). The proof of the variational formula is independent of any numerical optimization. Several scalar comparisons use exact rational calculations with short verifiers.

## 1. A finite optimization

Choose $m\ge1$ states of weights $\alpha_a>0$ summing to one, a specified initial state, and $k\ge0$ labels to be marked. The parameters are symmetric nonnegative numbers $r_{ab}=r_{ba}$ for distinct states and numbers $g_{za}\ge0$ with $g_z=\sum_a g_{za}>0$ for each label $z$. In state $a$ two kinds of events are possible.

* Move to $b\ne a$ at rate $r_{ab}/\alpha_a$.
* At rate $g_{za}/\alpha_a$, mark $z$ and choose a new state $b$ with probabilities $g_{zb}/g_z$. The new state may equal $a$. Keep this rate even after $z$ has been marked.

The events use independent exponential clocks. Require the graph on the states with conductances
$$
 c_{ab}=r_{ab}+\sum_z \frac{g_{za}g_{zb}}{g_z}
 \qquad(a\ne b)
 \tag{1}
$$
to be connected, with a single state allowed. For each state count the total time spent there. Start with zero times and no marks, and stop at the first time $\tau$ at which **each state has received at least one unit of time and every label has been marked**. Write $\rho_z$ for the probability that the first mark of $z$ causes the stop. The probabilities sum to at most one because the stop can also occur while meeting a time requirement. Exact ties have probability zero. All expectations are finite, since from each initial state there is positive probability of completing all tasks in a sufficiently long fixed interval.

Define
$$
 I_s=\inf \mathbb E\tau\left(s-\sum_z\rho_z^s\right)
 \tag{2}
$$
over the choices above. We have $s-1\le I_s\le s$ by $\tau\ge 1$ and by the single state with no labels.

**Theorem 1.** For each fixed real $s>1$,
$$
 \lim_{n\to\infty}\frac{\min_G D_s(G)}{\sqrt{\log n}}
   =2\sqrt{\frac{s I_s}{s+1}} .
 \tag{3}
$$
The infimum (2) is a minimum. One may use $m\le s/(s-1)$ and $k\le e^{L_s}$, where any $L_s>1/(s-1)$ satisfying
$$
 L_s e^{-(s-1)L_s}<\frac{(s-1)^2}{s}
 \tag{4}
$$
suffices. Given a minimizing model, a graph attaining (3) to first order consists of $m$ large cliques, edges between them, $k$ further vertices, and a pendant path in the initial clique. The interclique edge counts and the degrees of the further vertices are proportional to $n/\log n$ when their coefficients are positive. Section 8 specifies the construction.

**Theorem 2.** For every $s>1$ all minimizers in (2) have just one state. Thus one can minimize over $0\le k\le e^{L_s}$ and positive numbers $\lambda_1,\dots,\lambda_k$ using
$$
 \begin{aligned}
 M&=1+\int_1^\infty\left[1-\prod_i(1-e^{-\lambda_i u})\right]\,du,\\
 p_i&=\int_1^\infty \lambda_i e^{-\lambda_i u}
                      \prod_{j\ne i}(1-e^{-\lambda_j u})\,du,\\
 I_s&=\min M\left(s-\sum_i p_i^s\right).
 \end{aligned}
 \tag{5}
$$
There is a unique transition $s_*$ such that $I_s<s$ for $1<s<s_*$, and $I_s=s$ for $s\ge s_*$. For $s>s_*$ every sequence achieving (3) has a pendant path of length asymptotic to $\sqrt{(s+1)\log n}$ whose tip $y$ satisfies $\max_{x,z\ne y}P_{xz}=o(1)$, where $x$ ranges over all starts.

The integrals in (5) are finite sums after product expansion. They describe independent exponential first-arrival times competing with a fixed time of one. More generally (1) allows multiple states and a mark that also changes the state. Both features arise naturally under the reduction from a general graph. Sections 15–16 identify $s_*$ exactly as the unique root of
$$
 \sup_{t>0}(t+e^{-t})e^{-(s-1)t}=s,
 \qquad 1.28837950<s_*<1.28837951.
$$
At equality a single state with zero labels or with one label at the maximizing rate gives precisely the minimizing models. A single label cannot in general achieve $I_s$, even when the rate is optimized, as shown for $s=1.1$ in Section 14. Sections 11–13 give the single-state reduction, using an explicit family of many different rates near one.

Sections 2–3 establish the path structure used in the proof of Theorem 1. Theorems 3–5 in Sections 18–24 give the next-order estimates for every fixed $s>1$, with the selection of a single label at $s_*$ and an integer minimization above it. Section 25 gives a finite algorithm with error control for (2). Theorem 6 in Section 26 treats the limit as $s\downarrow1$.

## 2. Occupation and a large column

Write $D=D_2$ and $D_x=1-\sum_zP_{xz}^2$, so $D=\sum_xD_x$. We use the continuous-time walk with rate one across each incident edge. Its sequence of visited vertices is simple random walk. The generator is $-L$ for the combinatorial Laplacian $L$, and counting measure is reversible. A clock on a set counts only the time spent in that set.

We prove that every sequence with $D=O(\sqrt T)$ has a pendant path of length of order $\sqrt T$. A pendant path runs from a leaf to the first vertex of degree at least three, with all internal vertices of degree two. We first collect some facts that hold on every graph.

### Resistance and hitting times

Write $\tau_v$ for the first hit of $v$ and $R_{uv}$ for effective resistance with unit edge conductances. For $i,j\ne v$, denote by $G_v(i,j)$ the expected time at $j$ before $\tau_v$ from $i$. It is the inverse of the principal block of $L$ off $v$, by integration of the killed semigroup. It is symmetric, with
$$
 G_v(i,j)=R_{jv}\Pr_i(\tau_j<\tau_v)
 =\tfrac12(R_{iv}+R_{jv}-R_{ij}).
 \tag{6}
$$
Indeed the diagonal is the voltage at the source of a unit current to $v$, hence $G_v(j,j)=R_{jv}$. The first equality follows by stopping at $j$. The resistance between $i$ and $j$ is the quadratic form of $G_v$ on $e_i-e_j$, yielding the second. The nonnegativity proves the resistance triangle inequality. For any real $f$ on the vertices,
$$
 |f_i-f_j|^2\le R_{ij}\sum_{ab\in E(G)}(f_a-f_b)^2 .
 \tag{7}
$$
This is Cauchy–Schwarz in the Laplacian inner product after grounding one vertex. For a set $A$, let $M_A(i,j)$ denote the expected $A$-time from $i$ until hitting $j$. Summing (6), with zero at $j$, gives
$$
 M_A(i,j)=\tfrac12\big(|A|R_{ij}+b_j-b_i\big),
 \qquad b_i=\sum_{x\in A}R_{ix}.
 \tag{8}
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
 \tag{9}
$$
The energy follows from $p^{\mathsf T}Lp$ and $0\le p\le1$. For a strict drop on an edge, sum $Lp$ over the vertices above an intermediate level. All outward drops are nonnegative and sum to at most $c$.

Use the finite path measure $\mathcal E_y$ that adds one copy of the walk law from each neighbor $v$ of $y$, stopped on hitting $y$. It describes excursions away from $y$ with their rates per unit time at $y$. Call the excursion successful if it covers $V\setminus\{y\}$ before returning to $y$. The mass of success is $c$. Put $\sigma$ equal to the earlier of the return to $y$ and coverage of $V\setminus\{y\}$. For every $A\subseteq V\setminus\{y\}$,
$$
 Q_A:=\sum_{x\in A}q_x
 =\mathcal E_y\!\left[\int_0^\sigma\mathbf1_A(X_s)\,ds\right].
 \tag{10}
$$
To see this for a single $x$, compute the probability from $x$ that the walk jumps to $y$ while some other vertex is still unseen. Integrate over the time $s$ of that jump and sum over its preceding neighbor $v$. The jump rate is one. Reverse the trajectory up to $s$, preserving both the no-hit and incomplete-coverage conditions. By the symmetry of the rates this gives exactly the occupation integral from $v$ at $x$. Sum over $v$ and $x$.

Two consequences will be useful. First,
$$
 c\le 1/R_{xy}\qquad(x\ne y).
 \tag{11}
$$
Indeed every successful excursion hits $x$. The mass of those hitting $x$ is the current into $y$ for the voltage $\Pr_i(\tau_x<\tau_y)$ with boundary values one and zero, hence $1/R_{xy}$. Second, for $c>0$, from $y$ the expected $A$-time to cover $A$ is at most $Q_A/c$. Run successive excursions until the first successful one, stopping it as soon as it covers the other vertices. By (10) the mean $A$-time per attempt up to its stopping point is $Q_A/d_y$ and success has probability $c/d_y$. Summing over attempts gives the claim.

### A column large on many vertices

If $p_x=P_{xy}$ and $b\ne y$, then
$$
 p_x\le\Pr_x(\tau_b<\tau_y),\qquad
 p_b\ge p_x\Pr_b(\tau_x<\tau_y)
 \quad(x\ne y).
 \tag{12}
$$
For the second inequality, after reaching $x$ without seeing $y$, keeping the past can only help. When $p_x>0$, (6) and (12) give
$$
 R_{by}\le \frac{p_b}{p_x^2}R_{xy}.
 \tag{13}
$$
This is also true for $b=y$.

Set $\delta=T^{-1/8}$. Each row has maximum entry at least $1-D_x$. All but $O(\sqrt T/\delta)=o(n)$ rows therefore have an entry at least $1-\delta$. At most two different columns can contain such entries for large $n$. Otherwise take $x_i,y_i$, $1\le i\le3$, with distinct $y_i$ and $P_{x_i y_i}\ge1-\delta$. Set $R_*=\max_i R_{x_i y_i}$ and assume the maximum is attained at $i=1$. For $i\ne j$, (13) gives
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
 \tag{14}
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
 \tag{15}
$$
for every fixed $K$. Use one independent rate-one Poisson process in $J$-time per possible target in $B$. Accept its proposals when the current vertex is adjacent to the target. Run all remaining transitions by separate clocks. This gives the correct process since each allowed edge has rate one. All initially unvisited targets require at least one proposal. The identical argument works on an unrestricted walk when every neighbor of $B$ is in $J$. We will also use the following variant. If $|B|\ge n/T$, then with probability $1-o(1)$ at least two members of $B$ remain unseen by $t_0$ units of $J$-time. Allow one additional arbitrary member to lack a proposal and take a union bound. The error is at most $n\exp(-(|B|-2)e^{-t_0})=o(1)$.

First take $B=J=V\setminus\{y\}$. Every successful excursion covers $B$, so (10) and (15), multiplied by the starting mass at most $n$, give
$$
 n\ge Q_J\ge t_0(c-o(n^{-2})).
$$
Thus $c=O(n/T)$. By the energy bound in (9) at most $c/\delta^2=o(n)$ vertices of $A$ have a neighbor outside $H$. Use the rest of $A$ for $B$ with $J=H$. Repeating the argument gives
$$
 Q_H\ge t_0(c-o(n^{-2})),\qquad c=O(1/\sqrt T).
 \tag{16}
$$
Now (9) implies that **every** neighbor of $A$ lies in $H$ for large $n$.

### A cost for the transition away from the target

Any path from $y$ to $A$ must go from $p=0$ to $p\ge1-\delta$ in steps of size at most $c$. In particular
$$
 \sum_{x\notin H}D_x\ge\frac{1/3-o(1)}c .
 \tag{17}
$$
To see this, we use the following elementary comparison. Suppose that on $V\setminus H$ we have $D_x\ge f(p_x)-e_n$ with $e_n=o(1)$ and $f$ nonnegative, uniformly bounded and uniformly Lipschitz on $[0,1]$. Take a simple path and use each edge giving a new running maximum, up to level $1-2\delta$. Assign the increase of that maximum, capped at this level, to the vertex just before the step. Each such vertex is outside $H$ and is used once. Each increase is at most $c$, and throughout its interval the value of $f$ differs from that at the assigned vertex by $O(c)$. Therefore
$$
 c\sum_{x\notin H}D_x\ge\int_0^1 f(s)\,ds-o(1).
 \tag{18}
$$
Use $f(s)=2s(1-s)$ and (14) for (17). Since $D=O(\sqrt T)$, we have proved
$$
 c=\Theta(1/\sqrt T),\qquad Q_H/c=O(T).
 \tag{19}
$$

## 3. From a small resistance diameter to a pendant path

By (10) and (19), starting from $y$ the expected $A$-time to cover $A$ is $O(T)$. We will use this to find groups of vertices close in resistance. The scale is $T/n$.

### A covering by boundedly many resistance balls

For any fixed $\eta,\epsilon>0$, all but at most $\eta n$ members of $A$ can be covered by a bounded number of balls of radius $\epsilon T/n$, uniformly in $n$.

Indeed discard vertices with $q_i>K\sqrt T/n$ for a sufficiently large fixed $K$, using $Q_A=O(\sqrt T)$. For two remaining points $i,j$, (6), (11) and (12) give
$$
 \begin{aligned}
 R_{ij}
 &=R_{iy}\Pr_j(\tau_y<\tau_i)+R_{jy}\Pr_i(\tau_y<\tau_j)\\
 &\le (q_i+q_j)/c=O_K(T/n).
 \end{aligned}
 \tag{20}
$$
Take a maximal set of remaining points separated by more than $\epsilon T/n$. Their balls cover the remainder. On this set $b_i$ of (8) has oscillation $O_K(T)$ by the resistance triangle inequality. Split into boundedly many groups with $b_i$-range at most $|A|\epsilon T/(2n)$ each. For each group all directed mean hitting times in $A$-time between distinct members are at least $\epsilon T/12$ by (8).

Apply the lower bound of [Matthews](https://doi.org/10.1214/aop/1176991686). For clarity, randomly order a group of $k$ vertices independently of the walk. Compare the times to cover the first $j-1$ and the first $j$ of them. With probability $1/j$ the added vertex is unvisited when the first $j-1$ have been covered, by symmetry of the order. This event is known at the earlier stopping time. For $j\ge2$ the walk is then at another group member, so the expected increment in $A$-time is at least $\epsilon T/(12j)$. The bound $O(T)$ on the expected total implies a uniform bound on $k$. This proves the assertion.

### Choosing the set

Fix $\eta=1/12$. For each fixed $\epsilon>0$ one of the balls just obtained contains at least $\kappa_\epsilon n$ vertices of $A$ for a constant $\kappa_\epsilon>0$. Thus there exist sets
$$
 F\subseteq A,\qquad |F|\ge n/T,\qquad
 \max_{i,j\in F}R_{ij}=o(T/n).
 \tag{21}
$$
For instance minimize the diameter among sets of at least $n/T$ members of $A$. For every fixed $\epsilon>0$ this minimum is eventually at most $2\epsilon T/n$ by the triangle inequality. Every neighbor of $F$ lies in $H$.

For $z\ne y$ let $H_z(i)$ be the expected **$H$-time** from $i$ to the set $\{y,z\}$. From $i,j\in F$, going first to $j$ and restarting gives
$$
 H_z(i)\le M_H(i,j)+H_z(j).
$$
Consequently with $m_z=\min_{i\in F}H_z(i)$,
$$
 \max_{i\in F}H_z(i)\le m_z+o(T)
 \tag{22}
$$
by (8) and (21), uniformly over all $z$, including $z\in F$.

### A competing last vertex

For $x\notin F$ set $\alpha_x=\Pr_x(\tau_y<\tau_F)$. When $\alpha_x>0$, let $u_x$ be the conditional distribution of the last new vertex from $x$, given that $y$ is reached before $F$. This is a probability vector on $V\setminus\{y\}$, since all of $F$ is still unseen at that hit. Define
$$
 U=\max_{x\notin F:\,\alpha_x>0}\sum_{z\ne y}u_x(z)^2 .
 \tag{23}
$$
This maximum includes $x=y$. We show
$$
 Q_H\ge(1+U-o(1))cT,\qquad
 \limsup_{n\to\infty} U<1 .
 \tag{24}
$$

Fix an $x$ attaining (23). Perform its conditional experiment, and write $Z$ for the last new vertex of the **full** walk with its original marks. Thus $Z$ has law $u=u_x$. After the first hit of $y$, consider the first excursion from $y$ reaching $F$. The conditioning concerns only the past up to the hit of $y$. This excursion therefore has law $\mathcal E_y$ restricted to hitting $F$ before return and divided by the mass
$$
 c_F=\mathcal E_y(\tau_F<\tau_y)\ge c .
$$
Indeed by the strong Markov property each successive attempt has law $\mathcal E_y/d_y$, until one reaches $F$.

Write $S$ for the $H$-time of the selected excursion up to **its own** stopping point $\sigma$ in (10). For this stopping rule, coverage is counted anew from the start of the excursion. Other attempts may also spend time in $H$, so (10) gives
$$
 \mathbb E S\le Q_H/c_F\le Q_H/c=O(T).
 \tag{25}
$$
The entrance in $F$ always occurs before $\sigma$, since none of $F$ was seen earlier and $|F|\ge2$ for large $n$. Once the excursion reaches $F$, its probability of success is at least $1-\delta$. Indeed even starting at the entrance with no earlier visits would give that lower bound for discovering $y$ last.

### A time at which many targets are still possible

Start an $H$-clock at the entrance into $F$. Continue the walk without stopping and let $\theta$ be the first visit to $F$ at or after the clock reads $t_0$ from (15). This is a stopping time. The inverse clock can be taken right-continuous. Let $E$ be the event that $\theta$ occurs before $\sigma$ and some member of $F$ is still unseen then. By the variant of (15), with probability $1-o(1)$ at least two vertices of $F$ are unseen at clock time $t_0$. The next visit to $F$ can mark at most one of them. On success there cannot be a return to $y$ before $F$ is covered. Together these give
$$
 \Pr(E)=1-o(1).
 \tag{26}
$$
There is no conditioning on success in the law at the entrance.

On $E$ let $B_\theta$ be the set of vertices other than $y$ still unseen **in this excursion** at $\theta$. Because no vertex of $F$ was seen earlier than the entrance, at least one vertex of $F$ remains unvisited even with all the original marks. Thus $Z\in B_\theta$ on $E$. For each fixed $z\ne y$ put $a_z=\Pr(E,\ z\in B_\theta)$. We have
$$
 a_z\ge u(z)-\Pr(E^c).
 \tag{27}
$$

### A lower bound on the time still needed

Start at the random entrance into $F$ and measure the $H$-time until hitting $\{y,z\}$. On the event in (27) this is at least $t_0$ plus the remaining time to $\{y,z\}$ after $\theta$. This event is known at $\theta$, when the current vertex belongs to $F$. By the strong Markov property and (22),
$$
 m_z+o(T)\ge\max_{i\in F} H_z(i)\ge a_z(t_0+m_z).
 \tag{28}
$$

On $E$ the conditional mean remaining $H$-time until $\sigma$, given the history at $\theta$, is at least $\max_{z\in B_\theta}m_z$. The excursion must hit $y$ or discover each particular remaining vertex before it can stop. Thus $\mathbb E S\ge a_z m_z$ for any fixed $z$. Uniformly in $z$, (27) and (28) imply $m_z\ge u(z)T-o(T)$. On $E$ the maximum over the unseen set dominates $m_Z$. Thus $\mathbb E S\ge t_0\Pr(E)+\mathbb E[\mathbf1_E m_Z]\ge(1+U-o(1))T$, since $\mathbb E u(Z)=U$. This gives the first bound of (24) by (25).

If $U\to1$ along a subsequence, some $z=z_n$ has $u(z)\ge U\to1$, so $a_z\to1$. From (28), $(1-a_z)m_z\ge(1-o(1))T$, forcing $m_z/T\to\infty$ or an immediate contradiction if $a_z=1$. This contradicts (25) and proves (24).

### Finding the path

For $x\notin F$, on reaching $F$ before $y$ the walk ends at $y$ with conditional probability at least $1-\delta$, by restarting at the entrance. Thus $\alpha_x\le q_x\le\alpha_x+\delta$. The row restricted to $z\ne y$ is the sum of $\alpha_x u_x$ and a nonnegative vector of total mass at most $\delta$, interpreting the first term as zero when $\alpha_x=0$.

Thus
$$
 \max_{x,z:\ z\ne y}P_{xz}\le\sqrt U+\delta .
$$
For $x\in F$ this follows directly from $p_x\ge1-\delta$. By (24) the right side is bounded away from one for large $n$. Since $D_x=\sum_z P_{xz}(1-P_{xz})$, summing over $z\ne y$ gives
$$
 \sum_x q_x=O(\sqrt T).
 \tag{29}
$$
In particular, $y$ is last with probability $1-O(\sqrt T/n)$ from a uniform start. Fix a starting point $a$ with $q_a=O(\sqrt T/n)$. For each fixed $\eta>0$, all vertices with $p_v\le1-\eta$ have degree $O_\eta(\sqrt T)$. Indeed by (9) all their neighbors have $q\ge\eta/2$ eventually and (29) applies.

We first show $y$ is a leaf. If it had two or more neighbors, each would have $p_v\le c=o(1)$. From $a$ at the first visit to any of these neighbors, at least one other is unseen. The next step goes directly to $y$ with probability at least a constant times $1/\sqrt T$, by the degree bound. This contradicts the choice of $a$.

Follow the path $v_0=y,v_1,\ldots$ until the first vertex $v_l$ whose degree differs from two after leaving $y$. The internal vertices are cuts. At each such vertex $v$ the column is harmonic, since on leaving it every covering walk must return to it to reach the opposite side. Thus
$$
 p_{v_j}=jc\quad (0\le j\le l)
 \tag{30}
$$
by $p_{v_1}=c$. In particular $l\le1/c=O(\sqrt T)$. The graph cannot be just a path, which would give $l=n-1$. Hence $v_l$ has degree at least three.

We claim $lc=1-o(1)$. Otherwise on a subsequence $p_{v_l}\le1-\eta$ for some fixed $\eta>0$. All neighbors of $v_l$ then have $p\le1-\eta/2$ eventually. Let $W$ be its neighbors other than $v_{l-1}$, so $|W|\ge2$. From $a$, which is outside the path, at the first visit to $W$ there is still an unseen member of $W$. With probability at least a constant depending on $\eta$ times
$$
 \frac1{\sqrt T}\cdot\frac1{\sqrt T}\cdot\frac1l
$$
the next two steps go to $v_l$ and $v_{l-1}$, followed by a hit of $y$ before returning to $v_l$. The last factor is gambler's ruin and is one if $l=1$. This event leaves another member of $W$ unseen, again contradicting $q_a=O(\sqrt T/n)$. This proves the claim and gives $l=\Theta(\sqrt T)$ by (19).

## 4. Reduction to a cover problem

Consider any sequence with $D_s=O(\sqrt T)$. The inequality
$$
 \min(1,s-1)(1-u)\le1-u^{s-1}\le\max(1,s-1)(1-u)
 \quad(0\le u\le1)
$$
shows $D_2=O_s(\sqrt T)$, by multiplying by $u=P_{xz}$ and summing. Section 3 therefore supplies a pendant path from a leaf $y$ to the first branching vertex $o$, of length $\ell=\Theta(\sqrt T)$. Writing $p_x=P_{xy}$, $q_x=1-p_x$ and $c$ for $p$ at the neighbor of $y$, we have
$$
 p_o=\ell c=1-o(1),\qquad \sum_x q_x=O(\sqrt T).
 \tag{31}
$$
Let the core be the connected graph remaining when the path is deleted except for $o$. It has order $N=n-\ell$. Denote the cover time of the core alone from $o$ by $B$ and the last-vertex law by $\pi$. Use $Q$ for the sum of $q_x$ over the core. For a core start $x$, restarting at the first hit of $o$ and forgetting past visits gives $q_x\le q_o$.

Let $B^\dagger$ be $B$ stopped early by an independent rate-$1/\ell$ clock running only at $o$. Then
$$
 \ell Q=\mathbb E B^\dagger\le\mathbb E B
        \le\mathbb E B^\dagger+q_o\mathbb E B .
 \tag{32}
$$
Indeed, by the excursion reversal identity (10), $Q$ equals expected time in the core on a single excursion away from $y$, stopped at return or coverage of all vertices except $y$. The excursion has mass one as $y$ is a leaf. It reaches $o$ with probability $1/\ell$, having then seen the rest of the path except $y$. In core time the subsequent walk runs on the core alone. Excursions along the path occur independently at rate one in $o$-time, and each reaches $y$ with probability $1/\ell$. This gives the identity. The early stop has probability $q_o$, and restarting the core from scratch there gives the last inequality.

Thus $\mathbb E B=O(T)$. The row loss for core starts is $(s+o(1))q_x$ uniformly by $q_x\le q_o=o(1)$ and $\sum_{z\ne y}P_{xz}^s\le q_x^s$. From distance $j$ along the path measured from $o$, the chance of hitting $y$ before $o$ is $j/\ell$. In that case the subsequent terminal law is $\pi$, since the walk reaches $o$ with the whole path marked. On hitting $o$ first it ends at $y$ with probability $p_o$. The row therefore differs in $\ell^1$ distance by at most $2q_o$ from $(1-j/\ell)\mathbf e_y+(j/\ell)\pi$. Using the derivative bound $s$ for $u^s$ on $[0,1]$, Riemann summation and (32) give
$$
 D_s=\frac{s\mathbb E B}{\ell}
       +\frac{\ell}{s+1}\left(s-\sum_z\pi_z^s\right)
       +o(\sqrt T).
 \tag{33}
$$
This computation also applies to the constructions below once $\ell=\Theta(\sqrt T)$, $q_o=o(1)$ and $\mathbb E B=O(T)$ are verified.

The main step is
$$
 \liminf_{n\to\infty}
 \frac{\mathbb E B}{T}\left(s-\sum_z\pi_z^s\right)\ge I_s.
 \tag{34}
$$
We prove it for every sequence just considered. The arithmetic-geometric mean inequality in (33) then proves the lower bound in (3).

## 5. Large classes of typical vertices

Here all graph quantities refer to the core. Write $R_{ij}$ for effective resistance with unit edge conductances. Removing a pendant path does not change resistance within the core. Fix $K$ with $\mathbb E B\le KT$.

### Degrees

There exists a fixed $\epsilon>0$ such that all but $O(n^{9/10})$ core vertices have degree at least $\epsilon n$. To see this, omit the $O(n^{9/10})$ vertices with $q_i>n^{-9/10}\sqrt T$, using (31). For any remaining $i,j$ the Green identity and first-hit argument of (20) give
$$
 R_{ij}\le (q_i+q_j)/c=O(Tn^{-9/10}).
$$
For unrestricted core hitting times and $b_i=\sum_{v\text{ in core}}R_{iv}$ we have
$$
 \mathbb E_i\tau_j=\tfrac12(N R_{ij}+b_j-b_i).
 \tag{35}
$$
By the triangle inequality the oscillation of the remaining $b_i$ is $O(Tn^{1/10})$. Separate those remaining vertices of degree below $\epsilon n$ into bins of $b_i$-width $1/(2\epsilon)$. For two distinct members of a bin, $R_{ij}\ge1/\deg i$ by the unit current leaving $i$. Thus for large $n$ every such directed hitting time in (35) has mean at least $1/(5\epsilon)$.

The Matthews argument of Section 3 bounds the size of each bin by $\exp(1+5\epsilon KT)$. In fact a random ordering of a bin of size $r$ gives expected time at least $(\sum_{j=2}^r1/j)/(5\epsilon)$ to cover it. With $O_\epsilon(Tn^{1/10})$ bins, the degree assertion follows by taking $5\epsilon K<1/2$. Write $H$ for the vertices of degree at least $\epsilon n$, called typical vertices below. Write $D$ for the remaining vertices, so $|D|=O(n^{9/10})$.

### Starting in the typical set

A brief reduction allows the starting point to be specified in $H$, with at most three original marks. The root $o$ has core degree $d\ge2$. For each of its neighbors $z$, conditioning on the first jump gives
$$
 \sum_{w\sim o}\mathbb E_w\tau_z\le d KT .
$$
Summing over $z\sim o$ and pairing the two directions by (35) gives
$$
 \frac{N}{2}(d-1)\sum_{z\sim o}\frac1{\deg z}
 \le \frac{N}{2}\sum_{z,w\sim o} R_{zw}\le d^2 KT,
$$
where both $z,w$ in the middle sum are neighbors of $o$. Hence a uniform neighbor has degree at least $n/T^2$ except with probability $O(1/T)$. Its next neighbor then belongs to $H$ with probability $1-o(1)$, by the size of $D$.

Condition on the vertex sequence $e$ of these first two jumps. Let $a_e$ be its probability, $B_e$ the remaining cover time and $\pi^{(e)}$ the remaining terminal law. The expected time to the two jumps is nonnegative. By concavity of $P\mapsto s-\sum P_i^s$ and Cauchy–Schwarz,
$$
 \frac{\mathbb E B}{T}\left(s-\sum_z\pi_z^s\right)
 \ge
 \left[\sum_{e\text{ ending in }H} a_e
 \sqrt{\frac{\mathbb E B_e}{T}
              \left(s-\sum_z(\pi_z^{(e)})^s\right)}\right]^2.
 \tag{36}
$$
The included weights sum to $1-o(1)$. Select one such prefix whose conditional product is at most the left side plus $o(1)$. It suffices to prove (34) for the remaining cover from this fixed typical start with these deterministic marks. Denote its time and terminal law by $B'$ and $\pi'$ and choose $K'$ with $\mathbb E B'\le K'T$, possible since $s-\sum(\pi'_z)^s\ge s-1$.

Starting at a typical vertex $i$, immediately after its first jump the point probabilities are at most $1/(\epsilon n)$. By symmetry of the transition kernel this remains true at all elapsed times after the first jump. In particular for every unmarked $z$,
$$
 \Pr_i(\tau_z\le u)\le \frac{1+u\deg z}{\epsilon n}.
$$
The first term counts direct hits by the first jump, and the second bounds expected later arrivals. Taking $u=2K'T$ proves
$$
 \deg z\ge c_0 n/T
 \quad\text{for every unmarked }z
 \tag{37}
$$
with a fixed $c_0>0$. Also for each fixed $K_0$ the expected time in $D$ up to time $K_0T$ is at most $K_0T|D|/(\epsilon n)=o(T)$.

### Partition and lower time requirements

Take a subsequence realizing the lower limit in (34) and extract further subsequences as needed. We partition $H$ into a bounded number of classes. Select a maximal family of typical vertices with each pair having fewer than $\epsilon^2 n/2$ common neighbors. Its cardinality $r$ is bounded because Cauchy–Schwarz on the sum of their neighbor indicators gives $r^2\epsilon^2 n\le r n+r^2\epsilon^2 n/2$. Every other typical vertex has at least $\epsilon^2n/2$ common neighbors with a representative, hence resistance $O(1/n)$ to it by parallel paths of length two.

Pass to a subsequence with a fixed number of representatives and all pairwise $nR_{ij}/T$ converging in $[0,\infty]$. Merge representatives when this limit is zero, an equivalence relation by the triangle inequality. Assign each typical vertex to its representative's class. Within each resulting class $H_a$ the resistance diameter is $o(T/n)$, and between different classes resistance is $\Omega(T/n)$.

The trace on $H$ is the walk in $H$-time, obtained by suppressing the intervals spent in $D$. It has symmetric rates and the same resistances on $H$. For completeness, harmonic extension of a potential from $H$ to $D$ gives the expected potential at the next entrance in $H$. The outgoing currents on $H$ then equal the generator currents of the trace, by conditioning on the first step. The energy is unchanged under this identification since $D$ has zero net currents. Minimizing energy at fixed boundary values gives the resistance claim.

The total jump rate across each pair of distinct classes in the trace, summed over source vertices, is $O(n/T)$. Indeed the voltage separating their representatives by one has energy $O(n/T)$. The resistance inequality for potential differences shows that it is uniformly within $o(1)$ of the boundary values on each respective class. Each unit of conductance between these classes thus costs $1-o(1)$ in energy. In particular there are only $O(n/T)$ direct edges crossing any such pair. As $|D|=o(n)$ and typical degrees are at least $\epsilon n$, every class has at least $(\epsilon-o(1))n$ vertices.

After extraction suppose $|H_a|/n\to\alpha_a>0$, with $\sum_a\alpha_a=1$. We may fix the initial class and the finite limits $c_{ab}$ of the total trace rates from $H_a$ to $H_b$, scaled by $T/n$ for $a\ne b$.

Each class requires at least $(1-o(1))T$ time there by coverage, with probability tending to one. More precisely this holds on $\{B'\le K_0T\}$ up to an exceptional probability $o(1)$ for every fixed $K_0$. Delete the vertices incident to direct interclass edges and the at most three initial marks from the target list in $H_a$. A positive proportion of $n$ remain, and each can only be reached from $H_a\cup D$. In that set's clock, use independent rate-one Poisson proposals for each target, accepting only when adjacent. Every target needs a proposal. By time $(1-T^{-1/4})T$ the probability all have one is $o(1)$, as in (15). Subtracting the $o_P(T)$ time in $D$ proves the assertion.

## 6. From the trace to the finite process

### Occupation within a class

Write $X$ for the trace on $H$, $L_i(t)$ for its time at a typical vertex $i$ through trace time $t$, and $L_a^{\rm cl}(t)$ for its total time on class $H_a$. We claim that for any fixed $K_0$, uniformly for all $i\in H_a$,
$$
 \mathbb E\sup_{0\le t\le K_0 T}
 \left| L_i(t)-\frac{L_a^{\rm cl}(t)}{|H_a|}\right|
       =o(T/n).
 \tag{38}
$$

For $i,j$ in the same class take a unit current potential $f$ from $i$ to $j$ in the trace. Its energy and oscillation both equal $R_{ij}=o(T/n)$. With the trace generator equal to minus its Laplacian,
$$
 M_t=f(X_t)-f(X_0)+L_i(t)-L_j(t)
$$
is a martingale. It follows first that $|\mathbb E(L_i(t)-L_j(t))|\le R_{ij}$. Averaging within each class gives $\max_i \mathbb E L_i(K_0T)=O_{K_0}(T/n)$. The expected quadratic variation of $M$ through $K_0T$ is at most
$$
 2R_{ij}\max_v \mathbb E L_v(K_0T).
$$
Indeed sum squared jumps times their rates and expected occupation times, counting each conductance twice. Doob's inequality gives $\mathbb E\sup_{t\le K_0T}|M_t|=o(T/n)$. This proves (38) by averaging over $j$. Every estimate here is uniform in the initial typical vertex.

For later use define normalized class times
$$
 \ell_a^{(n)}(v)=L_a^{\rm cl}(Tv)/T .
$$
For any nonnegative deterministic rates $b_i$ supported on $H_a$ and summing to $b$, (38) implies
$$
 \sum_{i\in H_a} b_i L_i(Tv)=
 \frac{Tb}{|H_a|}\,\ell_a^{(n)}(v)+o_P(bT/n)
 \qquad(0\le v\le K_0),
 \tag{39}
$$
uniformly on this interval. When $b=0$ the expression vanishes identically.

### Retaining possible last discoveries

Fix $\delta>0$ and retain the unmarked vertices $z$ with $\pi'_z\ge\delta$. There are at most $1/\delta$ of them. The total $s$-power of discarded probabilities is at most $\delta^{s-1}$. After extraction assume their number is constant and index them as labels $1,\dots,k$.

Write $d_{za}$ for the number of neighbors of $z$ in $H_a$. Every retained vertex satisfies
$$
 c_0/2\le (T/n)\sum_a d_{za}=O_\delta(1).
 \tag{40}
$$
The lower bound follows from (37) and the bound on $|D|$. To prove the upper bound, suppose the middle expression diverges along a subsequence. Count direct jumps to $z$ from $H$, using one rate-one clock run only when the current vertex is a typical neighbor. This is a valid choice of independent Poisson driver, with all other edges supplied by separate clocks. Its first proposal threshold is a mean-one exponential. On the event that $z$ is last and $B'\le K_0T$, the observation up to and including that final hit uses at most the first threshold of clock time. But the clock time there is the sum of $L_i$ on typical neighbors, which by (39) and the lower class time requirements is at least
$$
 (1-o(1))(T/n)\sum_a d_{za}
$$
except on an event of probability tending to zero. This cannot diverge with probability bounded below. Choose $K_0$ large enough that $\Pr(B'>K_0T)<\delta/2$. This contradiction proves (40). In particular all retained vertices belong to $D$.

Pass to limits $d_{za}T/n\to g_{za}$, so $g_z=\sum_a g_{za}\ge c_0/2$. The same argument shows that in any graph satisfying the class and cover assumptions, a typical unmarked vertex has last probability $o(1)$ uniformly.

### Marked transitions

Record a mark $z$ on a trace excursion whenever its first step out of $H$ goes directly to the retained vertex $z$. Record the mark even on return to the same starting vertex, leaving the state unchanged if necessary. This records all hits of retained vertices relevant to our lower bound, except on an event of vanishing probability. Indeed, for each fixed $K_0$, the expected number of jumps from $D$ to a retained vertex up to original time $K_0T$ is at most
$$
 K_0T\,k|D|/(\epsilon n)=o(1)
$$
by the density bound after the first jump from a typical vertex. We will compare with actual coverage on $B'\le K_0T$.

For an excursion beginning with a direct jump to $z$, the return class is $H_b$ with probability $g_{zb}/g_z+o(1)$. Indeed at $z$ at most $|D|=o(n/T)$ neighbors lie outside $H$, and (40) applies. The total rate from $H_a$ of such excursions returning to $H_b$, summed over source vertices and scaled by $T/n$, tends to
$$
 g_{za}g_{zb}/g_z .
$$
Subtracting these contributions from $c_{ab}$ for distinct classes leaves nonnegative symmetric limits $r_{ab}$. The resulting event types are the marked moves, including returns, and all unmarked moves between distinct classes. All other transitions leave the recorded variables unchanged.

### Convergence of the event sequence

On bounded intervals of normalized time the recorded events, together with the class times $\ell_a^{(n)}$, converge to the process of Section 1. We justify the convergence by coupling. Use an independent unit-rate Poisson process for each of the finitely many event types, with source class, destination class and mark (or no mark) all specified. Its clock runs at the total rate of that type from the current trace vertex. At a ring choose the landing vertex in proportion to the corresponding rates. Unrecorded motion has its own drivers. This has the trace law by the elementary competing exponentials construction, including excursions returning to their starting vertex.

By (39) each of these clocks through normalized time $v$ is
$$
 \gamma\,\ell_a^{(n)}(v)+o_P(1)
$$
uniformly on compact intervals, where $\gamma$ is $r_{ab}/\alpha_a$ or $g_{za}g_{zb}/(\alpha_a g_z)$ as appropriate. Use the same finite family of drivers at all orders. Along any subsequence one can extract a further subsequence with all clock errors tending to zero almost surely on each bounded interval. Until the first recorded event only the initial class time increases, at unit speed. Hence the first event and its time converge to the one specified by the limiting rates, up to any fixed horizon not itself an event. Repeat from each event using the current clock readings. This induction is valid because the next driver thresholds are almost surely distinct in their predicted ringing times, a driver of limiting rate zero cannot fire before any fixed horizon eventually, and there are almost surely only finitely many limiting events there. It also gives uniform convergence of the class times. This proves the convergence claim, without assuming that the occupation times are independent of the drivers.

The limiting graph (1) must be connected. Otherwise some class is unreachable from the initial class in every bounded horizon, in contradiction with the lower time requirement there and $\Pr(B'\le K_0T)\ge1-K'/K_0$ for large fixed $K_0$.

## 7. The lower bound for the constant

The normalized mean satisfies
$$
 \liminf \frac{\mathbb E B'}T\ge\mathbb E\tau .
 \tag{41}
$$
To see this, use the trace process with requirements $1-\xi$ in place of one for $0<\xi<1$, and truncate its normalized stopping time at $K_0$. Except on an event of probability tending to zero, this truncated time is at most $B'/T$. When $B'>K_0T$ this is automatic. Otherwise the class requirements and all retained marks are met by actual coverage, by Sections 5–6. If coverage occurs within an excursion the trace records its event at the time of departure, which uses no more time. The truncated functional converges to the corresponding one for the limiting process by the coupling above. Indeed a positive fixed time requirement is almost surely not equal to a class clock at any event, since all positive holding times are continuous exponentials given the sequence of event types. Send $K_0$ to infinity and $\xi$ to zero by monotone convergence.

For each retained vertex,
$$
 \limsup \pi'_z\le\rho_z .
 \tag{42}
$$
If $z$ finishes last, on the same good event with $B'\le K_0T$, at its first recorded mark all other retained marks and all relaxed time requirements have been met. This has a limiting probability computed by the same coupling. The only error remaining after taking the limit is at most $K'/K_0$. Taking $K_0\to\infty$ and $\xi\downarrow0$ gives (42), since simultaneous distinct marks or exact ties with the time requirements have probability zero.

Equations (36), (41), (42) and the discarded mass bound give
$$
 \liminf\frac{\mathbb E B}T\left(s-\sum_z\pi_z^s\right)
 \ge \mathbb E\tau\left(s-\sum_z\rho_z^s\right)-K'\delta^{s-1}
 \ge I_s-K'\delta^{s-1}.
$$
The constant $K'$ was fixed before choosing $\delta$. Taking $\delta\downarrow0$ proves (34).

## 8. Realization by simple graphs

Fix any finite model of Section 1 and a length $\ell\sim b\sqrt T$ for a positive constant $b$. Make cliques of sizes $\alpha_a n+o(n)$ with total size $n-\ell-k$. For each pair of distinct states add $\lfloor r_{ab}n/T\rfloor$ edges between their cliques. For each label $z$ introduce a vertex adjacent to $\lfloor g_{za}n/T\rfloor$ vertices of clique $a$. There are no other edges in the core. The required endpoints can all be chosen distinct within each clique because the total number needed there is $O(n/T)$. By (1) the graph is connected at large orders. Take an ordinary vertex $o$ of the initial clique and attach there a path of length $\ell$ to a new tip $y$.

For the core walk starting at $o$ we claim
$$
 \frac{\mathbb E B}T\to\mathbb E\tau,\qquad
 \sum_z\pi_z^s\to\sum_{z=1}^k\rho_z^s .
 \tag{43}
$$
Trace onto the union of the cliques. Their resistance diameters are $O(1/n)$ by parallel paths. The trace between classes has the prescribed limiting rates, since an excursion to a label returns immediately in the trace with clique probabilities proportional to its incident edge counts. The local-time proof and event convergence of Section 6 apply uniformly in the initial clique vertex, without needing a prior cover-time estimate. The original time spent at the finitely many labels in a bounded normalized interval is $o_P(T)$ by the density estimate of Section 5.

The same lower time requirements hold for the cliques. Conversely each clique is covered by $(1+\xi)T$ units of its own time except with probability $o(1)$ for each fixed $\xi>0$. Indeed a still-unvisited vertex can be reached from any vertex of that clique at rate one. The union bound for missing any vertex is at most $n e^{-(1+\xi)T}$, using direct clique proposals. Thus the normalized cover time is squeezed by the modeled stopping times with requirements $1\pm\xi$, up to negligible errors on bounded horizons. The same comparisons apply to a specified label causing completion at its first mark. Letting $\xi\downarrow0$ gives convergence in law and the desired limiting probabilities for these labels. Positive holding times have continuous distributions, so the two stopping times with perturbed requirements converge to the same time almost surely.

For uniform integrability, choose a sufficiently large fixed horizon that the limiting process with requirements two has positive probability of completion before that horizon from every initial state. By convergence, for all large graphs the walk can cover the entire core within $K_1T$ time with probability bounded below by a fixed positive constant, uniformly over starts. A start at a label first exits into a clique after a negligible holding time. Restarting at multiples of $K_1T$ and forgetting all marks gives a geometric upper tail. This proves mean convergence. The same diverging arrival-clock argument as for (40) shows that the largest terminal probability on the cliques tends to zero. Their total $s$-power therefore vanishes, proving (43).

Finally the expected time at $o$ until core coverage from $o$ is $O(T/n)$. This expectation is maximal from $o$ by stopping at its first hit and restarting. Through time $K_1T$ it is $O(T/n)$ by the initial holding time and the density bound after the first jump. On failure to cover by then the maximal remaining expectation is multiplied by a probability bounded away from one. This proves the estimate. The chance $q_o$ of a successful path excursion before core coverage is at most this expected local time divided by $\ell$, so $q_o=o(1)$.

We may now use (33). The graph constructed from this model has limiting normalized loss
$$
 \frac{s\mathbb E\tau}{b}+\frac{b}{s+1}
                       \left(s-\sum_z \rho_z^s\right).
$$
Optimize over $b>0$ and then over models. This proves the other inequality in (3).

## 9. Attainment and the number of labels

For a model with mean $A=\mathbb E\tau$, put $U=\sum_z\rho_z^s$. For each label define its sum of rates over the states by
$$
 \Lambda_z=\sum_a g_{za}/\alpha_a.
$$
If $z$ causes the stop, its Poisson clock in every state must have had no event during the first unit in that state. Using independent local clocks sampled in advance gives
$$
 \rho_z\le e^{-\Lambda_z}.
 \tag{44}
$$
Let $\sigma_z$ be the time that would suffice if the mark of $z$ were unnecessary but its moves were retained. Whether $z$ is still unmarked is known at $\sigma_z$, and this is exactly the event of probability $\rho_z$ that $z$ causes the actual stop, ignoring null ties. On this event the conditional mean remaining time is at least $1/\Lambda_z$, since no instantaneous rate to mark $z$ exceeds $\Lambda_z$. Therefore, for $p=\rho_z>0$,
$$
 A-\mathbb E\sigma_z\ge p/\Lambda_z\ge p/\log(1/p).
 \tag{45}
$$
One can remove the label from the model, adding its contribution in (1) to $r_{ab}$. This retains the state process, discards only the requirement of that mark, and can only increase the other terminal probabilities. It gives the same mean as $\sigma_z$. A label with $p=0$ may thus be removed freely. For $p>0$ the change in the product in (2) is at most
$$
 A p^s-\frac{p(s-1)}{\log(1/p)} .
 \tag{46}
$$
Whenever $A$ is bounded we can remove sufficiently small terminal probabilities successively with no increase of the product or mean.

Here is a compactness argument establishing attainment despite the originally unrestricted transition rates. Take graphs minimizing the loss in (3). By (33), (34) and equality of the two asymptotic bounds, the product on the left side of (34) tends to $I_s$. Extract the typical classes and the limits $\alpha_a,c_{ab}$ and the initial class as in Section 5, **before** choosing the retained labels. For each $\delta\downarrow0$ use Sections 6–7 along further subsequences to obtain models with these same parameters, mean at most $K'$ and product at most $I_s+K'\delta^{s-1}$. All their label totals $g_z$ are bounded below by $c_0/2$ by (40), with $c_0$ independent of $\delta$.

Remove small probabilities as in (46) using a fixed cutoff $p_0>0$ with $K'p^{s-1}\log(1/p)<s-1$ for $0<p<p_0$. This leaves at most $1/p_0$ labels. Every retained $\Lambda_z$ is bounded above by $\log(1/p_0)$ by (44). The $g_z$ lower bounds persist, as do $\alpha_a,c_{ab}$. With a fixed label count on a subsequence the remaining parameters therefore have a convergent subsequence, yielding a valid model with connected rates (1). Its product is the limit of the products. Indeed event times and marks converge on bounded intervals by the same Poisson coupling as in Section 6. From every start the limiting process has positive probability of finishing within a sufficiently long fixed interval. Thus a common geometric bound on the tails holds eventually, as in Section 8. This gives continuity of the means as well as of the terminal probabilities and proves attainment.

In a minimizing model $A\le s/(s-1)$, while $A\ge m$ by the unit time requirements. Formula (46) now permits the cutoff $p_0=e^{-L_s}$ under (4), proving all size bounds of Theorem 1.

## 10. The clique constant for large exponents

In a one-state model the label clocks are independent with rates $\lambda_z=g_{z1}$. Thus $\tau$ is the maximum of one and their first arrivals. Integrating the tail and the event densities gives exactly (5).

We first derive a general bound. On the disjoint events where the various labels cause the stop, the additional times $\tau-\sigma_z$ in (45) are bounded by $\tau-m$, since every $\sigma_z\ge m$. On all other events there is no additional time. Consequently
$$
 A\ge m+\sum_{z:\rho_z>0}\frac{\rho_z}{\log(1/\rho_z)} .
 \tag{47}
$$
For an integer $j\ge1$ suppose
$$
 e^{-(s-1)t}\frac{1+jt}{1+(j-1)t}\le s
 \qquad(t>0).
 \tag{48}
$$
Then every model with $m\ge j$ has product at least $s$. Indeed, with probability $\rho_z$ set $X=\rho_z^{s-1}$ and put $X=0$ on the remaining mass. This gives $\mathbb E X=U$. At each positive value of $X$, with $t=\log(1/\rho_z)$, (48) says $j+1/t\ge s/(s-X)$. The comparison at zero uses $j\ge1$. By (47) and Jensen's inequality,
$$
 A\ge\mathbb E\frac{s}{s-X}\ge\frac{s}{s-U}.
$$

Writing $\gamma=s-1$, the left side of (48) has logarithmic derivative
$$
 \frac1{(1+jt)(1+(j-1)t)}-\gamma .
$$
It follows that (48) holds for $j=1$ when $s\ge1.392$ and for $j=2$ when $s\ge1.216$. To check the stated rational thresholds it suffices to test each at equality in $s$, since increasing $s$ decreases the left side and increases the right side. For $j=1$ at $\gamma=0.392$ the maximum is $e^{\gamma-1}/\gamma$. For $j=2$ use the positive root of $(1+2t)(1+t)=1/\gamma$. At $\gamma=0.216$ it lies between $0.791$ and $0.793$. For either comparison an upper bound on $e^{-x}$ is the reciprocal of $\sum_{i=0}^5x^i/i!$ for $x>0$. These inequalities prove the two assertions using rational arithmetic. The comparison at $j=2$ is strict for every $t$ and also on the missing mass since $j>1$. Hence every model with at least two states has product strictly above $s$ for $s\ge1.216$.

To give a strict comparison in the opposite direction, a single label of rate $t$ has product $(1+e^{-t}/t)(s-e^{-st})$. It is less than $s$ exactly when
$$
 e^{-(s-1)t}(t+e^{-t})>s .
$$
For $t=3.3$ and $s=1.288$ the left side exceeds $0.3865(3.3+0.0368)>1.288$, using the Taylor polynomials for $e^{-x}$ of degrees seven and fifteen at $x=0.9504$ and $3.3$, respectively. This proves strict improvement for $1<s\le1.288$.

The quotient $I_s/s$ is nondecreasing since this is true of every product divided by $s$ in (2). It is continuous on $s>1$. On any compact subinterval the infimum can be restricted to bounded $A$ since the model with no labels gives $s$. On such a family the derivatives of the products are uniformly bounded, using $\sum_z\rho_z^s|\log\rho_z|\le 1/(e(s-1))$ with zero terms interpreted continuously. Thus the claimed threshold $s_*$ exists. It is strictly below $1.392$ because the test for $j=1$ there is strict and its explicit maximum varies continuously.

Finally let $s>s_*$ and $t\in(s_*,s)$. In a sequence attaining (3), abbreviate $U_r=\sum_z\pi_z^r$. Formula (34) applies also with exponent $t$, as the assumption $D_t=O(\sqrt T)$ follows from the same comparability with $D_2$. Hence
$$
 1+o(1)=\frac{\mathbb E B}{T}(1-U_s/s)
 \ \ge\ \frac{\mathbb E B}{T}(1-U_t/t)
   +\frac{\mathbb E B}{T}(1/t-1/s)U_s.
$$
The first term on the right is at least $1-o(1)$. Thus $U_s=o(1)$ and $\mathbb E B/T\to1$. Equality to leading order in (33) forces $\ell\sim\sqrt{(s+1)T}$. The row estimates of Section 4 now give the claimed uniform bound on the non-tip entries. This proves the stability assertion in Theorem 2.

In particular the clique with a pendant path attains the sharp constant precisely for $s\ge s_*$. For a competing sequence of such graphs (31) forces the path length to be of order $\sqrt T$, since there is only one pendant path when the clique has at least three vertices, and an entire path cannot satisfy (31). The empty-list computation in Section 8 gives $\mathbb E B/T\to1$ and $\sum_z\pi_z^s\to0$, so (33) gives the constant at least $2s/\sqrt{s+1}$.

## 11. Excluding several states

We now prove that for every $s>1$ all models with two or more states have strictly larger product than the one-state infimum. We first derive a lower bound from the probability of a mark during the first unit at each state. A second bound uses the expected time to collect those units. The comparison for small $s-1$ will use one particular list with many rates.

### A lower bound from the possible winners

In this section write $B$ for the expected time to meet all the unit time requirements, with marks still making their moves, but without requiring any marks. For a label $z$ put
$$
 t_z=\Lambda_z,\qquad a_z=e^{-t_z},\qquad
 h_z=\min_i\mathbb E_i[\text{time to first mark of }z].
$$
Here $i$ ranges over initial states. We have $h_z\ge1/t_z$ by the upper bound on instantaneous rate. With $A=\mathbb E\tau$, the same calculation as in (45) gives
$$
 A\ge B+\sum_z\rho_z h_z .
 \tag{49}
$$
Indeed on the event of a last mark $z$ the time without that requirement is at least the time needed for the unit requirements. At that stopping time the absence of $z$ is known, so the conditional expected extra time is at least $h_z$. These events are disjoint.

Call a label available if its marking clocks in the first unit of each state's local time have no rings. The availability events are independent over labels, with probabilities $a_z$. This holds by sampling the independent local clocks in advance, even though their later use influences the state trajectory. A terminal label must be available. The vector of terminal probabilities therefore belongs to the convex hull of the following finite set of vectors. Take any ordered sublist of labels, possibly empty, and use the probabilities of choosing its first available member. To verify the convex hull assertion, take any linear functional on the coordinates. Its value on $\rho$ is at most the expected maximum of zero and the coefficients of available labels. This latter value is attained by ordering just the positive coefficients decreasingly. The assertion follows by separation of a point from a closed convex set.

For $t>0$ put
$$
 a=e^{-t},\qquad
 Y_s(t)=\frac{a}{1-(1-a)^s},\qquad
 X_s(t)=a^{s-1}Y_s(t),\qquad q_s(t)=Y_s(t)/t.
 \tag{50}
$$
For a given ordered sublist let $R_z$ be the probability no earlier label is available. Its probability of choosing $z$ is $R_z a_z$. Give this index weight $R_z^s[1-(1-a_z)^s]$. These weights sum to at most one by telescoping. The missing weight is assigned to a dummy choice with $X=Y=q=0$ and $h=0$. Then the sum of powers for this sublist is exactly $\mathbb E X$, evaluated with the new weights, and $\sum R_z a_z h_z\ge\mathbb E(Yh)$ since $R_z\ge R_z^s$.

Mix these distributions according to the convex combination above. By convexity of the sum of powers, $U=\sum\rho_z^s\le\mathbb E X$. By (49), $A\ge\mathbb E(B+Yh)$. Thus
$$
 A(s-U)\ge\left(\mathbb E\sqrt{(B+Yh)(s-X)}\right)^2.
 \tag{51}
$$
This follows from Cauchy–Schwarz. It suffices to bound the product inside the square root pointwise.

### The extra time required by a second state

We claim that whenever $m\ge2$,
$$
 B+Yh\ge L(q),\qquad
 L(q)=\min\{3+q,\ 2+19q/10\}.
 \tag{52}
$$
For $m\ge3$ use $B\ge m$ and $h\ge1/t$. It remains to treat two states.

From a start in state $i$ the mean time to collect one unit there is $1/\alpha_i$. In fact, for the hitting-time means $f_j$ to $i$ and the state generator $\mathcal G$, $(\mathcal G f)_j=-1$ for $j\ne i$. Stationarity implies $(\mathcal G f)_i=(1-\alpha_i)/\alpha_i$. The generator martingale stopped after a unit in $i$ gives the assertion, since the position then equals $i$. Stopping is justified by integrability, as in Section 1. From an arbitrary start one adds the time to reach $i$.

Write the two weights as $u\ge v=1-u$ and their conductance (1) as $c>0$. Then
$$
 B\ge\max\{1/v,\ 1/u+v/c\}.
 \tag{53}
$$
Indeed the first bound always holds. From a start in the second state the time to the first has mean $v/c$. From a start in the first the corresponding bound $1/v+u/c$ is at least as large. Thus if $u\ge2/3$ we can again use $B\ge3$.

For $1/2\le u\le2/3$ fix a label $z$ and put $g=g_z$, $b=g_{z1}/g$ and $t=t_z$. Denote its two mean first-mark times by $h_1,h_2$. The first-step equations, multiplied by the state weights, read
$$
 c(h_1-h_2)+gb\overline h=u,\qquad
 c(h_2-h_1)+g(1-b)\overline h=v,
 \qquad \overline h=b h_1+(1-b)h_2 .
$$
Indeed in the state generator the mark would continue at a new state with expected value $\overline h$. For the first mark it instead stops. Hence $\overline h=1/g$ and $h_1-h_2=(u-b)/c$. Since $(u-b)b\le u^2/4$ and $(b-u)(1-b)\le v^2/4$,
$$
 h=\min(h_1,h_2)\ge\frac1g-\frac{u^2}{4c}
       \ge\frac1{ut}-\frac{u^2}{4c},
$$
using $t=g[b/u+(1-b)/v]$.

As $Y\le1$, (53) yields
$$
 B+Yh\ge \frac1v-\frac{u(u-v)}{4v^2}+\frac q u
             \ge\frac12+3u+\frac q u .
 \tag{54}
$$
For the first inequality minimize $\max(1/v,1/u+v x)-u^2x/4$ over $x=1/c\ge0$. Its minimum is at $x=(u-v)/(uv^2)$ since $v>u^2/4$. The second inequality follows from $4-5u\ge6v^2$ on this interval.

For $q=0$ the last expression in (54) is at least two. At $q=10/9$ it is at least $1/2+2\sqrt{10/3}>3+10/9$. On the intervening interval compare by linearity in $q$, and for larger $q$ use $1/u\ge1$. This proves (52), including the dummy choice by $B\ge2$.

## 12. An upper bound uniform near one

A comparison near $s=1$ needs a one-state example whose loss divided by $s-1$ stays bounded. Fixed finite lists have a positive probability that all labels arrive before time one, so cannot serve. We use a countable list of positive rates, with independent exponential arrivals. Its largest arrival will be almost surely finite, attained and larger than one. Write $A$ for the expected maximum and $\rho$ for the probabilities of being last. Set $H(\rho)=-\sum_z \rho_z\log\rho_z$, using $0\log0=0$.

**Lemma.** There is such a list with
$$
 A<17/8,\qquad H(\rho)<391/100 .
 \tag{55}
$$
Consequently, for $\gamma=s-1>0$ the one-state infimum divided by $\gamma$ is at most
$$
 R(\gamma)=\frac{17}{8}
   \left(1+\frac{1-\exp(-391\gamma/100)}{\gamma}\right),
 \qquad R(0)=10.43375 .
 \tag{56}
$$
Indeed retain successively larger finite portions. Their mean with the time requirement one is at most $A$, and their winning probabilities are at least the corresponding $\rho_z$. Pass to the limit in this upper bound and use Jensen's inequality $\sum_z \rho_z^{1+\gamma}\ge e^{-\gamma H(\rho)}$.

### The list

Use $N_j$ labels of rate $t_j$ for each group $j\ge0$. For the first four take
$$
 \begin{array}{c|rrrr}
 j&0&1&2&3\\ \hline
 N_j &25&1\,300\,000&3\cdot10^{26}&4\cdot10^{100}\\
 t_j &9/5&13&60&230 .
 \end{array}
$$
For $j\ge4$ take $t_j=2500\cdot8^{j-4}$ and $N_j=\lceil(7/2)e^{t_j}\rceil$. Then $\sum_j N_j e^{-t_j}$ diverges, while $\sum_j N_j e^{-t_j(1+w)}$ is finite for every $w>0$. Thus some arrival exceeds one almost surely by independence, and only finitely many exceed each fixed level above one almost surely. This gives a unique finite maximum almost surely.

Write $F_j(w)$ for the probability that all arrivals through group $j$ occur by $1+w$, and $P_j$ for the chance that the last arrival belongs to group $j$ in the full list. We give the bounds and then detail their rational verification. With $A_3$ the expected maximum through the first four groups including the requirement one, we have
$$
 \begin{gathered}
 A_3<2.1248,\qquad
 P_1<0.03259,\qquad P_2<0.00186,\qquad P_3<0.000241,\\
 F_3(0)<1/(4\cdot 10^6),\qquad
 (\log F_3)'(0)<1500 .
 \end{gathered}
 \tag{57}
$$

For $j\ge4$, $7/2\le N_j e^{-t_j}\le N_j/(e^{t_j}-1)\le4$. Also $(\log F_{j-1})'(w)$ is nonincreasing for $w\ge0$ since its summands are $N_i t_i/(e^{t_i(1+w)}-1)$ for $i<j$. At zero it is at most $(3/5)t_j$, by (57) and induction using $(3/5+4)/8<3/5$. Hence
$$
 F_{j-1}(w)\le\frac{1}{4\cdot10^6}
                  e^{-7(j-4)/2}\, e^{3t_j w/5}.
$$
Counting a late arrival in group $j$ after all previous groups by its density,
$$
 P_j\le \int_0^\infty
         N_j t_j e^{-t_j(1+w)}F_{j-1}(w)\,dw
     \le d_j:=\frac{10}{4\cdot10^6}e^{-7(j-4)/2}.
$$
The increase in expected maximum on adding this group is at most $d_j/t_j$, by integrating the probability of a new excess over $1+w$ when all earlier groups have arrived. Since $e^{-7/2}<1/32$, summing gives $A<17/8$.

For the entropy, compare with probabilities uniform within each group and with group masses
$$
 (b_0,b_1,b_2,b_3)=(0.965,0.0326,0.0019,0.0003),\qquad
 b_j=2^{3-j}/5000\quad(j\ge4).
$$
By the log-sum inequality $H(\rho)\le\sum_j P_j\log(N_j/b_j)$. This follows also by first identifying all atoms beyond a finite restriction and then passing to the limit. For $j\ge4$, $\log(N_j/b_j)\le1.01t_j$, using $\log 20000<10$ and $\log2<1$. For $0\le j\le3$ upper bounds are respectively
$$
 (h_0,h_1,h_2,h_3)=(3.255,17.502,67.232,239.757).
$$
Consequently
$$
 H(\rho)\le h_0+\sum_{j=1}^3 P_j(h_j-h_0)
          +1.01\sum_{j\ge4}d_jt_j<3.91
$$
by (57) and the same geometric comparison.

### Checking the four groups

All constants in (57) and the entropy calculation are verified by the [one-state checker](check_one_state.py) with rational arithmetic. Set $d_j'=5t_j$ and $x=e^{-w/5}$ for $j\le3$, and write $r_j=e^{-t_j}$,
$$
 P(x)=F_3(w)=\prod_{j=0}^3(1-r_j x^{d_j'})^{N_j}.
$$
The tail integral and the density for a win in group $j=1,2,3$ give
$$
 A_3=1+5\int_0^1\frac{1-P(x)}x\,dx,\qquad
 P_j\le d'_j\frac{N_j r_j}{1-r_j}
                \int_0^1x^{d'_j-1}P(x)\,dx .
 \tag{58}
$$
The latter drops groups beyond the first four. Use the following vectors with $l_0<r_0<u_0$ and, for $j\ge1$, $l_j<(N_j-1)r_j$ and $u_j>N_j r_j/(1-r_j)$.
$$
 \begin{aligned}
 l&=10^{-6}(165298,2938425,2626953,5179992),\\
 u&=10^{-6}(165299,2938435,2626954,5179993).
 \end{aligned}
$$
For $j\ge1$, the inequalities $-y/(1-y)\le\log(1-y)\le-y$ show that the corresponding factor of $P$ lies between $\exp(-u_j x^{d_j'})$ and $\exp(-l_j x^{d_j'})$. Bound these exponentials respectively by the Taylor polynomials for $e^{-y}$ at zero of degrees 33 from below and 34 from above. The lower bound is positive on $[0,6]$ since $6^{34}/34!<e^{-6}$. Multiply by the first factor evaluated with $u_0$ for the lower product and $l_0$ for the upper one. The script integrates the resulting polynomials in (58) term by term, rounding each integrated coefficient upwards on the grid $10^{-20}\mathbb Z$. The bound on $F_3(0)$ uses $(1-l_0)^{25}\exp(-l_1-l_2-l_3)$. For all the scalar exponential bounds the script repeatedly halves the argument until it lies in $[0,1]$, uses Taylor degrees 49 and 50 and squares back with outward rounding on $10^{-160}\mathbb Z$. This proves the lemma. $\square$

## 13. Comparing the bounds

For every fixed model the ratio of its product to $\gamma=s-1$ is nonincreasing in $\gamma$. Indeed
$$
 \frac{s-\sum_z\rho_z^s}{s-1}
 =1+\frac{1-\sum_z\rho_z}{\gamma}
      +\sum_z\rho_z\frac{1-\rho_z^\gamma}{\gamma}
 \tag{59}
$$
and each term is nonincreasing. The function $R$ in (56) is nonincreasing as well. Use consecutive points $\beta<\gamma$ of the grid
$$
 0,\ 0.005,\ 0.010,\ 0.020,\ 0.040,\ 0.075,\ 0.125,\ 0.180,\ 0.216 .
$$
At $s=1+\gamma$ the following inequalities hold for every $t>0$ and for the dummy choice,
$$
 L(q_s(t))\frac{s-X_s(t)}{\gamma}>R(\beta).
 \tag{60}
$$

Here are details of the finite calculation. We have $1/s\le Y_s(t)\le1$ by Bernoulli's inequality and $s>1$. For $0<t\le1/20$ use $L(q_s(t))\ge L(20/s)$ and $s-X_s(t)\ge\gamma$. For $t\ge6$ use $L\ge2$ and $X_s(t)\le e^{-6\gamma}$, also valid for the dummy choice. The checker verifies both resulting inequalities. On $[1/20,6]$ both $X_s$ and $q_s$ decrease with $t$. Indeed $[1-(1-a)^s]/a$ decreases with $a$ by concavity. On a closed interval $[u,v]$ test
$$
 L(q_s(v))(s-X_s(u))>\gamma R(\beta)
$$
with rational lower and upper bounds in the appropriate directions. Bisect each unresolved interval and repeat. The numbers of final intervals in the eight cases are $83,57,57,54,55,47,30,16$, with maximum bisection depth eleven. The script uses the exponential bounds of Section 12. For $(1-e^{-t})^s$ enclose the base on the grid $10^{-18}\mathbb Z$ and evaluate the rational power by integer root bounds on the same grid. Run `python3 -ESB check_one_state.py` to reproduce [the transcript](check_one_state.txt).

By (51)–(52), (60) bounds the product divided by $\gamma$ strictly above $R(\beta)$ for every model with at least two states. By monotonicity this strict comparison holds on the entire interval $(\beta,\gamma]$ for the corresponding normalized objectives. The one-state infimum there is at most $R(\beta)$ by (56). Combined with (48) above $s=1.216$, this proves the single-state assertion of Theorem 2 for every $s>1$.

## 14. More than one label can be necessary

Even among one-state models, a single label cannot in general deliver the infimum. For $k$ equal rates $\lambda>0$ in (5) put $a=e^{-\lambda}$. Then the product is
$$
 \left(1+\frac1\lambda\sum_{i=1}^k
       \frac{1-(1-a)^i}{i}\right)
 \left(s-\frac{[1-(1-a)^k]^s}{k^{s-1}}\right).
 \tag{61}
$$
This follows by substituting $v=e^{-\lambda u}$ in the integral for $M$ and using symmetry for the terminal probabilities.

For $s=11/10$, take $k=2$ and $\lambda=1$. Then $0.36<a<0.37$, $M=1+2a-a^2/2<1.68$, and each terminal probability is $a-a^2/2>0.295$. Since $0.295^{11}>0.26^{10}$, the product is less than $1.68(1.1-2\cdot0.26)<1$. A single label always gives product at least one at this exponent. For its rate $t\le0.1$, use $e^{-t}\ge1-t$ and $s-e^{-st}\ge0.1$. For $t\ge3$ use $e^{-st}<0.1$. The remaining check is a finite rational comparison. On each interval $[x,y]=[j/20,(j+1)/20]$ for $2\le j\le59$, bound the product below by
$$
 \left(1+\frac{\sum_{i=0}^{15}(-y)^i/i!}{y}\right)
 \left(\frac{11}{10}-
    \frac1{\sum_{i=0}^{15}(11x/10)^i/i!}\right).
$$
Both factors are positive, and their product exceeds one in all 58 intervals, as verified by the [rational checker](check_powers.py). This check uses only Taylor bounds. It also verifies the numerical comparisons in Section 10. Run `python3 -ESB check_powers.py` to reproduce [the transcript](check_powers.txt). No finite numerical optimization enters the variational proof.

## 15. The exact transition

**Completion of Theorem 2.** Let $s_0$ be the unique solution $s>1$ of
$$
 \sup_{t>0}(t+e^{-t})e^{-(s-1)t}=s .
 \tag{62}
$$
Then $s_*=s_0$ and
$$
 1.28837950<s_*<1.28837951.
$$
At the threshold a single state with no labels and a single state with one optimally chosen label both attain the minimum. No model with more than one state, or with at least two labels in one state, attains that minimum there. The numerical bounds and one scalar estimate below use the [rational threshold certificate](check_threshold.py).

The left side of (62) is nonincreasing and continuous for $s>1$, since the tail tends uniformly to zero locally in $s$. Its value tends to infinity as $s\downarrow1$ and equals one at $s=2$, where the supremum is at the limit $t\downarrow0$. Hence there is a unique solution. Section 16 explains the numerical enclosure. For $1<s<s_0$ some $t$ yields
$$
 (1+e^{-t}/t)(s-e^{-st})<s,
$$
so a single label suffices to prove $I_s<s$. By monotonicity of $I_s/s$ and the model with no labels, the remaining task is $I_{s_0}=s_0$. For the rest of the proof write $s=s_0$ and $\gamma=s-1$.

### Removing the slowest arrival

The two-state test (48) is strict at this $s>1.216$, so every model with at least two states has product strictly greater than $s$. We may use the independent exponential formula (5). We prove by induction on $k$ that for $k$ independent exponentials $X_i$ with arbitrary positive rates $\lambda_i$,
$$
 M(s-U)\ge s,\qquad
 M=\mathbb E\max(1,X_1,\ldots,X_k),\quad
 U=\sum_i p_i^s,
 \tag{63}
$$
where $p_i$ is the chance $X_i$ is the largest of these variables and exceeds one. The empty case is immediate, and the one-variable case is (62).

For $k\ge2$ choose a smallest rate, call it $t$, and denote its winning probability by $p$. For the other variables write $t_j$ for the rates, $q_j$ for the winning probabilities. We have $0<q_j\le p<1$ since conditioning on the other arrivals and exchanging the two independent unit exponential samples favors the slower clock. Equivalently the integrals for the probabilities have common factor $\prod_i(1-e^{-\lambda_i x})$ multiplying $\lambda_i/(e^{\lambda_i x}-1)$, decreasing in $\lambda_i$.

Put
$$
 V=\sum_j q_j^s,\quad
 A=V/p^\gamma,\quad w=A/(1-p),\quad
 L=\log(1/p),\quad z=p^\gamma/s,\quad y=1-U/s .
$$
Then $0<w\le1$, $U=p^\gamma(p+A)$ and $y=1-z(p+A)>0$.

Write $M_0,U_0$ for the corresponding quantities after deleting the slowest clock. By its exponential residual mean $M=M_0+p/t$. For each rival $j$ set
$$
 G_j(x)=\prod_{h\ne j}(1-e^{-t_hx}),\qquad
 B_j=\int_1^\infty e^{-(t+t_j)x}G_j(x)\,dx,
$$
where the product ranges over the other rivals only. The winning probability of $j$ after deletion is $q_j+t_j B_j$.

A useful pair inequality is
$$
 (p+t B_j)(q_j+t_j B_j)\le (t+t_j)B_j.
 \tag{64}
$$
Indeed for independent $X,Y$ of rates $t,t_j$ the factors on the left are $e^{-t}\mathbb E G_j(1+X)$ and $e^{-t_j}\mathbb E G_j(1+Y)$. The product of the two evaluations of $G_j$ is at most $G_j(1+\min(X,Y))$ because $G_j$ is increasing and bounded by one. The minimum has rate $t+t_j$. This proves (64) and in particular
$$
 B_j\ge\frac{p q_j}{t(1-q_j)+t_j(1-p)},\qquad
 t_jB_j\ge \frac{p q_j}{2-p-q_j}.
 \tag{65}
$$

By convexity of the power and (65),
$$
 U_0\ge U-p^s+s p\sum_j \frac{q_j^s}{2-p-q_j}.
$$
Take the weighted mean with weights $q_j^s/V$. The weighted mean of $q_j$ is at least $(V/(1-p))^{1/\gamma}=p w^{1/\gamma}$. In fact the variable equal to $q_j$ with probabilities $q_j/(1-p)$ and zero on the remaining mass has $(1+\gamma)$-moment at least its $\gamma$-moment to the power $(1+\gamma)/\gamma$. Dividing these moments gives the assertion. Since $\gamma>1/4$, we have $w^{1/\gamma}\ge w^4$. Jensen's inequality for $1/(2-p-x)$ now yields
$$
 U_0\ge U-p^s+\frac{spV}{D}=U-spd,\qquad
 D=2-p(1+w^4),\qquad
 d=z(1-sA/D).
 \tag{66}
$$
The induction hypothesis therefore gives
$$
 M\ge\frac1{y+pd}+\frac p t,
 \tag{67}
$$
where $y+pd\ge1-U_0/s>0$. If $d\le0$, (67) implies $M>1/y$ immediately. Otherwise $M>1/y$ follows from
$$
 d(t-py)<y^2.
 \tag{68}
$$

### Bounding the rate by the winning probabilities

When the slowest arrival exceeds one but does not win, one possible reason is that exactly one rival occurs later. Thus by (65),
$$
 e^{-t}-p\ge t\sum_j B_j
 \ge tp\sum_j\frac{q_j}{t+t_j}.
$$
Write $q_j=p e^{-u_j}$ with $u_j\ge0$. Since $t\le L$ and $t_j\le\log(1/q_j)=L+u_j$,
$$
 \frac{q_j}{t+t_j}
 \ge \frac{q_j^s}{p^\gamma}\frac{e^{\gamma u_j}}{2L+u_j}
 \ge \frac{q_j^s}{p^\gamma}\min\left(\frac1{2L},\gamma\right).
$$
The last step uses $e^{\gamma u}\ge1+\gamma u$. Put
$$
 b=\max(2,1/(\gamma L)),\qquad h=\frac{A}{b+A/2}.
$$
We obtain
$$
 L-t\ge\log(1+(t/L)A/b)
       \ge(t/L)\log(1+A/b)\ge(t/L)h,
$$
where the last two bounds use concavity and $\log(1+x)\ge x/(1+x/2)$ for $x\ge0$. Consequently
$$
 t\le t_+=\frac{L^2}{L+h}.
 \tag{69}
$$

## 16. The scalar comparison

It suffices to prove
$$
 y^2> z(1-sA/D)_+(t_+-py)_+
 \tag{70}
$$
for $L>0$, $0<w\le1$, where
$$
 p=e^{-L},\quad A=(1-p)w,\quad
 z=e^{-\gamma L}/s,\quad y=1-z(p+A),\quad D=2-p(1+w^4).
$$
For $L\ge3$ put $E=L/[Lb+A(1+L/2)]$, so $t_+=L-AE$. If either positive part in (70) vanishes there is nothing to prove. Otherwise the left side minus the right side equals
$$
 1-z(L+p)+
 zA\left[E-2+z(p+A)+\frac{s}{D}(t_+-py)\right].
 \tag{71}
$$
The first term $1-z(L+p)$ is nonnegative by (62). The bracket is positive. Indeed $b=2$, $6/17\le E\le1/2$, $p<1/20$, $s/D\ge0.644$ and $t_+-py>0$. The bracket is thus at least
$$
 (6/17)(1-0.644)-2+0.644(3-1/20)>0.
$$
As $A>0$ this proves strict positivity.

For $0<L\le3$ the comparison is uniform, even allowing $w=0$. The following compact rational check proves this part. Consider any closed box $L\in[l_0,l_1]$, $w\in[w_0,w_1]$ in $[0,3]\times[0,1]$ of positive side lengths. Set $g=0.288$, $s_-=1+g$. With outward exponential bounds $p_-\le e^{-l_1}$ and $p_+\ge e^{-l_0}$, clipped at one, form
$$
 \begin{aligned}
 z_+&\ge e^{-g l_0}/s_-,&
 y_-&=1-z_+[p_++(1-p_+)w_1],\\
 A_-&=(1-p_+)w_0,&D_+&=2-p_-(1+w_0^4),\\
 h_-&=\frac{A_-}{\max(2,1/(g l_0))+A_-/2},&
 t_{\max}&=\frac{l_1^2}{l_1+h_-}.
 \end{aligned}
$$
Use $h_-=0$ for $l_0=0$. These are bounds in the indicated directions by monotonicity. In particular $p+(1-p)w$ increases in both arguments. Test $y_->0$, $D_+>0$ and
$$
 y_-^2>z_+\big(1-s_- A_-/D_+\big)_+
                 \big(t_{\max}-p_-y_-\big)_+.
$$
Bisect both sides of any unresolved box. The verifier starts at the full rectangle and finishes after 4,525 terminal boxes with maximum depth ten. All operations are rational, as detailed below. This proves (70) and the induction. Since the induction is strict for two or more labels, the equality statements follow from the one-variable test.

### Numerical enclosure and reproducibility

For $s=1+\gamma$ the derivative in $t$ of the expression in (62) has the sign of
$$
 1-\gamma t-(1+\gamma)e^{-t}.
$$
This expression is strictly concave and starts negative. For $\gamma=0.28837950$ it changes from positive to negative between $3.3034370709$ and $3.3034370711$. For $\gamma=0.28837951$ the corresponding interval is $[3.3034369320,3.3034369330]$. Hence the maximum on $[0,\infty)$ occurs at zero or at the root in the stated interval. Evaluation over that interval uses monotonicity of $t+e^{-t}$ and $e^{-\gamma t}$ separately. It gives a value above $1+\gamma$ for the first parameter and below $1+\gamma$ for the second.

Run `python3 -ESB check_threshold.py` to reproduce [the transcript](check_threshold.txt). The standard-library script verifies both root intervals, the strict numerical comparisons and the entire box calculation. To enclose $e^{-x}$ for rational $0\le x\le4$ it uses the degree-43 and degree-42 Taylor polynomials about zero as lower and upper bounds, by the sign of the remainder, then rounds them outwards on the grid $10^{-19}\mathbb Z$.

## 17. A second certificate by polynomial expansion

For a shorter finite identity, the box calculation in Section 16 can alternatively be replaced by checking the signs of 288 polynomial coefficients. We include the reduction so that the scalar step can be reproduced independently of interval subdivision.

For $5/2\le L\le3$ the bracket in (71) is positive directly. In fact $1/21\le p\le1/12$, $s/D\ge0.65$, $z\ge0.32$ and $E\ge 1/(2+0.9A)$. The exponential estimates follow, for instance, by Taylor bounds as in Section 16. The bracket is at least
$$
 \frac{8A}{25}+\frac{1-0.65A}{2+0.9A}-2+0.65\cdot\frac{29}{12}
  =\frac{3456 A^2-4755 A+1700}{1200(9A+20)}>0 ,
$$
using the negative discriminant. It remains to consider $0<L\le5/2$.

On $0\le x\le5/2$ write
$$
 P_\pm(x)=1\pm x/2+x^2/12,\qquad
 Q_\pm(x)=1\pm x/2+x^2/10\pm x^3/120 .
$$
These are positive, and $Q_-/Q_+\le e^{-x}\le P_-/P_+$. Indeed the derivatives of $x+\log(Q_-/Q_+)$ and $x+\log(P_-/P_+)$ are respectively $-x^6/(14400 Q_-Q_+)$ and $x^4/(144 P_-P_+)$.

Put $g=36/125$, $P=P_+(L)$, $P'=P_-(L)$, $Q=Q_+(L)$, $Q'=Q_-(L)$, $Z=P_-(gL)$ and $Z'=(1+g)P_+(gL)$. Primes here distinguish polynomials. Substitute the bounds
$$
 p\le P'/P,\qquad p\ge Q'/Q,\qquad z\le Z/Z',\qquad
 b\le 1/(gL)+11/18 .
$$
The last bound follows from $L\le5/2$. For use in (70) define
$$
 \begin{aligned}
 a&=Lw,\qquad D_0=2P-P'(1+w^4),\\
 Y&=Z'P-Z(P'+a),\\
 N&=P(1+11gL/18)+gLa/2,\qquad R=N+ga .
 \end{aligned}
$$
Then $A\ge a/P$, $y\ge Y/(Z'P)>0$, $t_+\le LN/R$. Also $A/D\ge a/D_0$, since $w(1-p)/(2-p(1+w^4))$ is nonincreasing in $p$. All denominators are positive for $L>0$, and $D_0\ge2a$. Therefore (70) follows from positivity of
$$
 \mathcal P(L,w)=Y^2D_0RQ
  -Z\big(D_0-(1+g)a\big)
        \big(LNZ'P^2 Q-Q'YRP\big).
$$
Indeed this is the numerator after using the lower bound on $y$ and the upper bounds on $d$ and $t_+-p y$ in (68), with $t$ replaced by $t_+$. If the latter upper bound is negative the assertion is immediate.

For $(u,v)=(0,4/5),(4/5,1)$ expand
$$
 (1+X)^{17}(1+Y_0)^7
 \mathcal P\left(\frac{5X}{2(1+X)},\frac{u+vY_0}{1+Y_0}\right).
$$
In the first expansion every coefficient of $X^i Y_0^j$ for $0\le i\le17$, $0\le j\le7$ is positive. In the second the only zero is at $(i,j)=(0,7)$, all others positive. This proves positivity on the indicated rectangles including their upper endpoints, by taking the highest powers in the corresponding variable. The second rectangle's excluded corner is $L=0,w=1$. The [independent expansion checker](expand_threshold.py) verifies the coefficient statements exactly by the binomial theorem. Its [output](expand_threshold.txt) is reproduced with `python3 -ESB expand_threshold.py`.

## 18. Integer lengths and random time requirements

We can approximate the minimum loss to within a negative power of $n$, including when there are several competing last vertices. In this refinement the time requirement of one is replaced by a random variable independent of the label clocks.

Let $\boldsymbol t=(t_1,\ldots,t_r)$ be a finite list of positive rates, possibly empty. Take independent exponentials $X_i$ of rates $t_i$. Independently let $Y_n$ be the maximum of $n$ mean-one independent exponentials. Write
$$
 \begin{aligned}
 M_n&=\mathbb E\max(Y_n/T,X_1,\ldots,X_r),\\
 p_{n,i}&=\Pr(X_i>\max(Y_n/T,\max_{j\ne i}X_j)),\qquad
 U_n=\sum_i p_{n,i}^s.
 \end{aligned}
 \tag{72}
$$
Use $M,p_i,U$ for the corresponding quantities with $Y_n/T$ replaced by one, as in (5). For a positive integer $k$ define
$$
 \begin{aligned}
 S_s(k)&=\sum_{j=1}^k(j/k)^s,\\
 \Psi_{n,s}(k,\boldsymbol t)&=k+1-(1+U_n)S_s(k)
                                       +\frac{s T M_n}k,\\
 \Psi_{n,s}^*&=\inf_{k,\boldsymbol t}\Psi_{n,s}(k,\boldsymbol t),
 \qquad \kappa_s=\frac{\min(1,s-1)}{100}.
 \end{aligned}
 \tag{73}
$$

**Theorem 3.** For every fixed $s>1$ the infimum in (73) is a minimum for all sufficiently large $n$, with $k=\Theta_s(\sqrt T)$ and all necessary rate lists in finitely many compact boxes depending only on $s$. We have
$$
 \min_G D_s(G)=\Psi_{n,s}^*+O_s(n^{-\kappa_s}).
 \tag{74}
$$
On every graph sequence attaining the leading constant, for every fixed $0<a<1$ there are at most $n^{a+o(1)}$ vertices of degree at most $an$. For every exact optimizer at sufficiently large $n$, write $y=v_0,\ldots,v_\ell=o$ from the tip of the pendant path towards the core, $w=P_{y,\cdot}$ and $d=\deg(o)-1$. Then $d\ge n^{\kappa_s/2}$. With $L_s$ as in (4), list the vertices $z_i$ for which $w_{z_i}\ge e^{-L_s}/2$ and set $t_i=T\deg(z_i)/n$. This list satisfies
$$
 \begin{aligned}
 \Psi_{n,s}(\ell,\boldsymbol t)&=\Psi_{n,s}^*+O_s(n^{-\kappa_s}),\\
 \sum_i|w_{z_i}-p_{n,i}|+\sum_{z\notin\{z_1,\ldots,z_r\}} w_z^s
      &=O_s(n^{-\kappa_s}/\sqrt T).
 \end{aligned}
 \tag{75}
$$
The degree assertion means a bound by $n^\beta$ eventually for every fixed $\beta>a$.

### Exact evaluation and compactness

Write $H_n=\sum_{j=1}^n 1/j$ and $t_S=\sum_{i\in S}t_i$. By the independent spacings of ordered exponentials, $Y_n$ has mean $H_n$ and transform
$$
 \phi_n(a)=\mathbb E e^{-aY_n/T}=\prod_{j=1}^n\frac{j}{j+a/T}.
$$
Indeed until all the independent arrivals have occurred the successive waiting times have rates $n,n-1,\ldots,1$. Expanding the products in (5) conditional on the random requirement gives
$$
 M_n=\frac{H_n}{T}+\sum_{S\ne\varnothing} b_S,\qquad
 p_{n,i}=t_i\sum_{S\ni i}b_S,\qquad
 b_S=\frac{(-1)^{|S|+1}}{t_S}\,\phi_n(t_S).
 \tag{76}
$$

An empty list and $k$ near $\sqrt T$ give cost $O_s(\sqrt T)$. We have $M_n\ge H_n/T\ge1$ and $S_s(k)\le k/(s+1)+1$ by an integral comparison. Since $U_n\le1$, every competitive choice therefore has $k=\Theta_s(\sqrt T)$ and bounded $M_n$. Each rate is at least $1/M_n$. To bound the rates above fix an integer $j>1/(s-1)$. For all sufficiently large $n$,
$$
 p_{n,i}\le\phi_n(t_i)\le (1+t_i/(2j))^{-j}.
$$
To see this partition the factors in $\phi_n$ into $j$ groups in each of which the sum of $1/(hT)$ over its indices $h$ is at least $1/(2j)$. This is possible by greedy grouping since the total is at least one and the largest term tends to zero. Use the constant and linear terms in each reciprocal product.

Deleting a label of probability $p=p_{n,i}$ lowers $M_n$ by $p/t_i$ by its exponential residual time and can only increase the other probabilities. Thus the change in (73) is at most
$$
 S_s(k)p^s-\frac{sTp}{k t_i}.
$$
Since $t_i\le2j p^{-1/j}$ this is strictly negative for all sufficiently small $p>0$, uniformly over competitive lists. Repeated deletion leaves boundedly many rates in a compact subinterval of $(0,\infty)$. Continuity proves attainment. On such compact boxes
$$
 M_n=M+O(1/T),\qquad p_{n,i}=p_i+O(1/T).
 \tag{77}
$$
Indeed $\mathbb E|Y_n-T|=O(1)$ from the exponential spacings and $H_n=T+O(1)$. The winning event for $X_i$ can change only if it lies between the two requirements, and its density is bounded. Also the functions in (76) have uniformly bounded first derivatives on such boxes, using $|\phi_n'(a)|\le H_n/T$.

### Returning from conditional starts

Take a sequence attaining the leading constant. The row $w$ equals the last-vertex law $\pi$ on the core from $o$, extended by zeros, because the trip from $y$ to $o$ marks the whole path. Put
$$
 A=\mathbb E B/T,\qquad U_w=\sum_z w_z^s.
$$
By (33)–(34), $A(s-U_w)=I_s+o(1)$. We claim that along any subsequence there is a further subsequence such that the following hold.

* There is only one limiting class of typical vertices in Section 5.
* The largest $k$ tip-row entries converge to the winning probabilities of some minimizing one-state list of size $k$. The remaining maximum tends to zero and $A$ tends to the mean of that same list.

Write $a_e,B_e,\pi^{(e)}$ as in (36) and call a prefix good if it ends at a typical vertex. The conditional products
$$
 L_e=\frac{\mathbb E B_e}{T}\left(s-\sum_z(\pi_z^{(e)})^s\right)
$$
on good prefixes are uniformly at least $I_s-o(1)$. Otherwise the offending products would have bounded normalized means because the factor in parentheses is at least $s-1$. The proof of (34) in Sections 5–7 applied to those deterministic starts with their initial marks would be a contradiction. By (36) and $\sum_{\rm good}a_e\to1$, the products converge to $I_s$ in probability over good prefixes. The concavity step in (36) must also have vanishing gap since $A$ is bounded away from zero. This gap before multiplication by $A$ equals
$$
 \sum_e a_e\sum_z\left[(\pi_z^{(e)})^s-w_z^s-
                 sw_z^{s-1}(\pi_z^{(e)}-w_z)\right].
$$
Each summand inside the two sums is nonnegative and bounded below by a positive constant whenever $|\pi_z^{(e)}-w_z|\ge\delta$ for any fixed $\delta>0$, by strict convexity and compactness. Choose a good prefix with $L_e\to I_s$ and $\|\pi^{(e)}-w\|_\infty\to0$. The power sums agree up to $o(1)$ by discarding coordinates with both masses below $\delta$, whose total contribution is at most $2\delta^{s-1}$. Hence the normalized means agree up to $o(1)$ as well.

Order the conditional probabilities decreasingly and extract limits $p_i$ for every fixed index, and $A_0$ of $A$. The power sum converges to $\sum p_i^s$ by the same tail estimate. Retain the first $k$ indices with positive limits, or all positive limits if fewer. Sections 5–7 give a model with mean $M_k\le A_0$ and terminal probabilities $\rho_{i,k}\ge p_i$ on the retained indices. This use with a fixed list needs only that its limiting masses be positive. Its product lies between $I_s$ and $A_0(s-\sum_{i\le k}p_i^s)$, with indices beyond the positive limits contributing zero.

If infinitely many limits are positive, the products converge to $I_s$, so $M_k\to A_0$ and $\rho_{i,k}\to p_i$ for each fixed index. Removing a label of sufficiently small positive limiting mass would reduce the products by a fixed positive amount for all large $k$ by (46), a contradiction. Thus there are only finitely many positive limits. Retaining all of them gives a minimizing model with exactly those probabilities and mean $A_0$. The strict comparison in Sections 10–13 excludes any second class. This proves the claims, including the case of an empty list. By the strict deletion estimate (46), all positive masses of a minimizing one-state list are at least $e^{-L_s}$. The vertices with positive limits are therefore exactly the vertices specified in (75) eventually, with the same identification in the unconditioned row.

### How many vertices have small degree?

Work on the extracted subsequence with the chosen deterministic prefix. Suppose that for some $0<a<b<\beta<1$ at least $n^\beta$ vertices have degree at most $an$. There is a deterministic set $R$ of at least $n^\beta/2$ such vertices in the core outside the initial marks. Use independent unit-rate clocks for proposals to each $z\in R$, run only during time spent at neighbors of $z$. Write $E_z$ for their independent mean-one exponential first thresholds. Put
$$
 R_+=\{z\in R:E_z\ge bT\},\qquad h=\mathbb E|R_+|\ge n^{\beta-b}/2 .
$$
With probability tending to one,
$$
 \sup_i\left|
  \frac{|N(i)\cap R_+|}{|R_+|}-\frac{|N(i)\cap R|}{|R|}
       \right|=o(1).
$$
Indeed the size and all $n$ neighbor counts differ from their means by at most $h^{2/3}$ except with probability $o(1)$ by binomial concentration and a union bound. This uniform statement applies along the trajectory despite its dependence on the thresholds.

Choose $\xi>0$ with $(1+\xi)a<b$. Coverage by $(1+\xi)T$ requires at least $bT$ time in the neighborhood of each member of $R_+$. But the integral up to that horizon of the deterministic fraction $|N(i)\cap R|/|R|$ along the trajectory is at most
$$
 \left((1+\xi)a+o_P(1)\right)T .
$$
Indeed time outside the typical set $H$ is $o_P(T)$ and (39) in its single class applies to these deterministic fractions, whose sum is at most $an$. Averaging over $R_+$ gives a contradiction with probability tending to one.

Thus $B'/T>1+\xi$ with probability tending to one on this subsequence. In (41) we can now also lower bound the normalized time by $1+\xi$ with vanishing exceptional probability. The limiting lower bound on its mean becomes $\mathbb E\max(1+\xi,\tau)>A_0$, since in the finite one-state model all marks occur by time one with positive probability. This contradicts the choice of the conditional prefix. The degree assertion in Theorem 3 follows by the subsequence criterion.

## 19. A uniform estimate away from the path

Write $y=v_0,\ldots,v_\ell=o$ from the leaf towards the core, $B_0=V\setminus\{v_0,\ldots,v_\ell\}$, $W_0=N(o)\cap B_0$ and $d=|W_0|\ge2$. Put $\eta=n^{-1/4}$. The following bounds use only (31), so far without a degree assumption. We have
$$
 \max_{i\in B_0} q_i=O(c\eta).
 \tag{78}
$$

Choose $a\in B_0$ with $q_a=O(\sqrt T/n)$. By (11) and (20), $R_{iy}\le1/c$ and $R_{ia}\le(q_i+q_a)/c$ for $i\ne y$. Thus $\sum_i R_{ia}=O(T)$. Every vertex $v$ with $R_{va}\ge\eta/4$ has degree $O(T/\eta)$. In fact there are only $O(T/\eta)$ vertices with $R_{ia}\ge\eta/16$. At all others the voltage with value one at $v$ and zero at $a$ is at most $1/2$ by (7). Each edge to them from $v$ costs at least $1/4$ of energy, while the total energy is $1/R_{va}\le4/\eta$.

Suppose $R_{ia}\ge\eta$ for some $i\in B_0$. For $f(v)=\Pr_v(\tau_a<\tau_i)$, one must pass through $o$ from $y$ to reach either target. Symmetry of the Green function killed at $i$ gives
$$
 f(o)=f(y)=\frac{R_{iy}}{R_{ia}}\Pr_a(\tau_y<\tau_i)
 \le \frac{q_a}{c\eta}=O(T/(n\eta)).
 \tag{79}
$$
By (7) we have $R_{oa}\ge(1-f(o))^2R_{ia}\ge\eta/2$ eventually, so $\deg(o)=O(T/\eta)$. If any $v\in W_0$ had $R_{va}<\eta/4$, we would have $f(v)\ge1/2$ by the same inequality. Harmonicity at $o$ would imply $f(o)\ge1/(2\deg(o))$, contradicting (79). Thus all vertices of $W_0$ have degree $O(T/\eta)$.

From $a$, at the first hit of $W_0$ at least one of its members remains unseen. Take the next step to $o$, then to $v_{\ell-1}$, then hit $y$ before returning to $o$. The probability is at least a constant times $\eta^2/(T^2\ell)$ by gambler's ruin, exceeding $q_a$ eventually. This contradiction gives $R_{ia}<\eta$ for all $i\in B_0$. Stopping at $a$ and using (6) gives
$$
 q_i\le q_a+\Pr_i(\tau_y<\tau_a)
 \le q_a+R_{ia}/R_{ya}=O(c\eta)
$$
as $R_{ya}=\ell+R_{oa}$. This proves (78).

The probability rows are harmonic at cut vertices since each cover must return to such a vertex after leaving it. Interpolate along the path and use harmonicity at $o$. For the effective length $\lambda=\ell+1/d$,
$$
 \begin{aligned}
 P_{o,\cdot}&=\frac{1}{1+\ell d}w
                 +\frac{\ell}{1+\ell d}\sum_{i\in W_0}P_{i,\cdot},\\
 P_{v_j,\cdot}&=(1-j/\lambda)w+(j/\lambda)\mathbf e_y
                        +O_{\ell^1}(c\eta)
                 \qquad(0\le j\le\ell),\\
 1/c&=\lambda+O(\eta).
 \end{aligned}
 \tag{80}
$$
Indeed the average of the rows on $W_0$ is within $O(c\eta)$ of $\mathbf e_y$ in $\ell^1$ by (78). For the last assertion use the column of $y$ in the first identity and $p_o=\ell c$.

Put $Q_0=\sum_{x\in B_0}q_x$. The total row loss on $B_0$ equals $s Q_0+O_s((c\eta)^{\min(1,s-1)}Q_0)$ by Taylor's formula near one and the bound $q_x^s$ on the combined powers of the other entries.

For $v=1/\lambda$ put
$$
 A_\ell(v)=\sum_{j=0}^{\ell}(jv)^s,\qquad
 R_\ell(v)=\sum_{j=0}^{\ell}(1-jv)^s .
$$
Using (80), $|c-v|=O(\eta/\ell^2)$ and $Q_0/c=O(T)$ gives
$$
 D_s=\ell+1-A_\ell(v)-U_w R_\ell(v)+s v Q_0/c
       +O_s(n^{-\kappa_s}).
 \tag{81}
$$
Indeed the error from replacing each path row by its approximation is $O_s(c\eta)$, uniformly including the endpoints.

## 20. Hitting times from a dense set

Continue along the extracted subsequence of Section 18. For clock sets put
$$
 (J,F_0)=
 \begin{cases}
 (B_0,\ \{i\in B_0\setminus W_0:\deg i>4n/5\}),& d\le\sqrt n,\\
 (B_0\cup\{o\},\ \{i\in B_0:\deg i>4n/5\}),& d>\sqrt n .
 \end{cases}
$$
By the degree estimate $|F_0|=n-O(n^{0.95})$. Every neighbor of $F_0$ belongs to $J$. By (80), in the second case $q_o/c=O(\eta+1/d)=O(\eta)$. Two members of $F_0$ have more than $3n/5$ common neighbors. By parallel paths of length two and (8) the maximum ordinary mean travel time between members is at most four.

Start the unrestricted walk at $y$ and write $Z$ for its last discovery, of law $w$. Consider the first excursion reaching $B_0$. Upon arrival there the whole path is seen and no member of $B_0$ was seen earlier. By (78) its probability of failure to cover before returning to $y$ is $O(c\eta)$. Write $S$ for the $J$-time of this excursion up to the earlier of return and completion. By (10) and the geometric sum over successive attempts to cover within an excursion,
$$
 \mathbb E S\le Q_J/c\le Q_0/c+O(\eta).
 \tag{82}
$$
Indeed earlier attempts could not succeed and contribute nonnegative time.

### Proposals after the first entrance

At the first entrance into $F_0$ in the unrestricted walk, use independent unit-rate Poisson proposals in $J$-time for each of the other $|F_0|-1$ vertices of $F_0$, as in (15). The $J$-time to cover $F_0$ is at least the maximum of their first thresholds. Add independent thresholds to make $n$ in total, giving a maximum of law $Y_n$. The maximum changes on this addition with probability $O(n^{-1/20})$ by symmetry.

In any fixed multiple of $T^2$ units of $J$-time after entrance, expected time spent in $J\setminus F_0$ is $O(T^2 n^{-1/20})$. Indeed the first jump lands directly in $J$ with point probabilities at most $5/(4n)$ and the symmetric trace there preserves this bound at subsequent times. By Markov's inequality the two clocks of $J$ and $F_0$ therefore differ by at most $n^{-1/64}$ through that horizon except with probability $O(n^{-1/32})$. Since $\Pr(Y_n<T-2\log T+1)\le\exp(-T^2/e)$, the $F_0$-time $C_0$ from entrance to covering $F_0$ satisfies
$$
 \Pr(C_0<T-2\log T)=O(n^{-1/32}).
 \tag{83}
$$
A coverage later than the horizon in $J$-time can only improve this lower bound. All these statements hold conditionally on the history up to the entrance.

### Survival probabilities

For $z\ne y$ write $L_z$ for the $F_0$-time to hit $\{y,z\}$ and $m=m_z=\min_{i\in F_0}\mathbb E_iL_z$. The maximum over such starts is at most $m+4$ by comparison through a minimizing start. Put $S_i(u)=\Pr_i(L_z>u)$ and $R_i(u)=\mathbb E_i(L_z-u)_+$. Strong Markov on survival to the indicated $F_0$-time gives
$$
 m S_i(u)\le R_i(u)\le (m+4)S_i(u),\qquad
 R_i(u)\le(m+4)e^{-u/(m+4)} .
 \tag{84}
$$
The last inequality follows from $R_i'=-S_i$ almost everywhere. Also $S_i(u)\le R_i(u-1)$ for $u\ge1$.

On success of the selected excursion, $Z=z$ forces $L_z\ge C_0$ from the first entrance into $F_0$. Hence with $u=T-2\log T-1$,
$$
 w_z\le\max_{i\in F_0} S_i(u)+O(n^{-1/32}+c\eta).
$$
If $w_z\ge n^{-1/64}$, we must have $m>4$ by (84) at $u-1$, since $8e^{-(u-1)/8}=o(n^{-1/64})$. Thus $z\notin F_0$. Now use $S_i(u)\le(1+4/m)e^{-u/(m+4)}$ to deduce $m+4\ge u/\log(3/w_z)$. Consequently on any family of vertices with maximum $w_z=o(1)$, for every fixed $K>0$ and all sufficiently large $n$,
$$
 w_z\ge n^{-1/64}\quad\Longrightarrow\quad
 z\notin F_0,\qquad m_z\ge KT w_z^{s-1}.
 \tag{85}
$$
Indeed $m>(m+4)/2$ and $w_z^{s-1}\log(3/w_z)$ tends uniformly to zero.

## 21. Coupling the label clocks

Let $z_1,\ldots,z_r$ be the vertices in (75). Use temporary rates
$$
 \widehat t_i=\frac{T |N(z_i)\cap F_0|}{|F_0|}.
 \tag{86}
$$
They converge to the corresponding rates in the minimizing list of Section 18. Indeed $|H\triangle F_0|=O(n^{0.95})=o(n/T)$, so (40) applies with the same limits. In particular they remain in a compact subinterval of $(0,\infty)$. By the derivative bounds after (77), replacing them with $t_i=T\deg(z_i)/n$ changes $M_n$ and the winning probabilities by at most $O(Tn^{-1/20})$.

### Separate clocks on the same trajectory

At first entrance into $F_0$, let $I$ index the vertices not yet seen among the $z_i$. Conditional on the history to this point, the first direct jump from $F_0$ to each $z_i$ uses a fresh independent mean-one exponential threshold $E_i$ in the time spent at its neighbors in $F_0$. These clocks can be taken independent of the target proposals for $F_0$ in Section 20 because the destinations are disjoint. Write $X_i=E_i/\widehat t_i$. We claim that except with probability $O(n^{-1/32})$, all first hit times of the vertices in $I$ after this entrance in the $F_0$-clock differ from $T X_i$ by at most $O(Tn^{-1/8})$. The bound is uniform in the entrance history.

Trace on $F_0$ and let $b$ be the indicator of $N(z_i)\cap F_0$ there, $\bar b$ its average. For the trace Laplacian solve $Lf=b-\bar b$. Subtract the equations at a maximum and a minimum of $f$. At least $n/2$ common direct neighbors inside $F_0$ each contribute at least the oscillation of $f$ to the difference of Laplacians. All other terms contribute nonnegatively. Thus $\operatorname{osc} f\le2/n$. Its energy is at most $(2/n)\sum b=O(1/T)$. Choose $K_1$ fixed and sufficiently large that $\Pr(\max_i T X_i>K_1T^2/2)=O(n^{-2})$, including the empty case. Up to $K_1 T^2$ units of trace time the maximal expected occupation of a vertex is $O(T^2/n)$ by the mean local-time comparison in the proof of (38), since the resistance diameter is at most $4/n$. The generator martingale for $f$ therefore has expected quadratic variation $O(T/n)$. By Doob's inequality, writing $Y$ for the trace,
$$
 \sup_{u\le K_1T^2}\left|\int_0^u b(Y_v)\,dv-\frac{\widehat t_i u}{T}\right|
 \le n^{-1/8}
 \tag{87}
$$
except with probability $O(T n^{-3/4})$.

We must exclude first hits not coming directly from $F_0$. The aggregate rate over starting vertices of $F_0$ of excursions using an edge from an exterior vertex to $z_i$ is at most $|V\setminus F_0|$. In fact the total expected occupation at each exterior vertex, summed with excursion rates over starting points, equals one. The killed Green matrix outside $F_0$ is the inverse principal Laplacian block. Multiplying by the vector counting edges to $F_0$ gives the all-ones vector, since the block applied to that vector counts those edges. Symmetry gives the occupation assertion. Counting each possible exterior jump to $z_i$ by its rate proves the bound. The expected number of offending excursions begun by time $K_1T^2$ is therefore $O(T^2n^{-1/20})$ using the same maximal expected occupation on $F_0$. Inverting (87) on the remaining event proves the claim.

### A lower bound for the mean and an upper bound for the terminal masses

For the sublist $(\widehat t_i)_{i\in I}$ let $M_{n,I},p_{n,i,I}$ be given by (72), with missing probabilities zero. Write
$$
 \overline M=\mathbb E M_{n,I},\qquad b_i=\mathbb E p_{n,i,I},
 \qquad W=\sum_{z\notin\{z_1,\ldots,z_r\}}w_z^s=o(1).
$$
For each fixed $K>0$,
$$
 w_{z_i}\le b_i+O(n^{-1/64}),\qquad
 Q_0/c\ge T(\overline M+K W)-O_K(n^{-\kappa_s}).
 \tag{88}
$$

Indeed $Z=z_i$ requires $i\in I$ because no member of $F_0$ was seen before the entrance. On success, the hit of $z_i$ must follow the other required hits and the $J$-time to that hit is at least the maximum of the first thresholds for the dense targets. Except with probability $O(n^{-1/32})$, this maximum is $Y_n$ and the two clocks differ by at most $n^{-1/64}$ through $K_1T^2$ in $J$-time. Thus for a hit by that horizon the required comparisons with the other $T X_j$ and $Y_n$ hold up to $O(n^{-1/64})$ by the coupling. The hits occur within that horizon on the same good events since $T X_i\le K_1T^2/2$ and the two clocks agree to the stated accuracy. Conditional on the history to entrance, the $X_i$ are independent with uniformly bounded densities and independent of $Y_n$. The probability of any near tie of the stated size is $O(n^{-1/64})$. Adding also the probability of failure proves the first assertion of (88).

For the second assertion split the selected excursion when $F_0$ and all retained vertices have been visited and the walk is again in $F_0$, or at the end of the excursion if earlier. Count a current visit to $F_0$ when the requirements are first met. This is a stopping time. On success its preceding $J$-time dominates both the dense-set proposal maximum and the first hit times in the $F_0$-clock of the vertices indexed by $I$. Hence its expected preceding time is at least $T\overline M-O(T n^{-1/64})$. Indeed $\max(Y_n,\max_{i\in I}T X_i)$ has second moment $O(T^2)$, so Cauchy–Schwarz bounds the contribution from the exceptional events of probability $O(n^{-1/32})$. The coupling error $O(Tn^{-1/8})$ is smaller.

When the split occurs in $F_0$ before the excursion ends, let $R$ be the then unseen set. The conditional expected remaining $J$-time is at least $\max_{z\in R}m_z$, since every such $z$ must be hit unless the walk first returns to $y$, and $J$-time dominates $F_0$-time. Take this maximum to be zero if the excursion has ended. The bound uses only the set known at the stopping time.

We can now compare the maximum with the value at the actual last vertex. On success an unretained last discovery $Z$ with $w_Z\ge n^{-1/64}$ lies outside $F_0$ by (85). Except on a further event of probability $O(Tn^{-1/20})$, it is still unseen at the split. Indeed if the partial coverage ends at a retained vertex, the next jump lands in $F_0$ except with that probability by (86), the size of the complement and the strong Markov property. If partial coverage ends in $F_0$, there is no wait. Thus (85) gives an additional $KTW$ up to an error
$$
 O_K\left(T n^{-(s-1)/64}+T c\eta+T^2 n^{-1/20}\right).
$$
The three terms cover the discarded power below the cutoff, failure of the selected excursion and the extra jump. Together with (82) this proves (88).

## 22. The integer comparison

With $U_{n,I}=\sum_i p_{n,i,I}^s$ put
$$
 \Delta=\mathbb E U_{n,I}-\sum_i b_i^s+
                      \sum_i(b_i^s-w_{z_i}^s)_+ .
$$
The first difference is nonnegative by convexity. By (88),
$$
 U_w\le\mathbb E U_{n,I}-\Delta+W+O(n^{-1/64}).
$$
For any list define a function of $v\in[1/(\ell+1),1/\ell]$ by
$$
 G(v,\boldsymbol t)=\ell+1-A_\ell(v)-U_n R_\ell(v)+sTv M_n .
$$
Evaluate it at $v=1/\lambda$ from (80). Inserting (88) into (81) gives
$$
 D_s\ge \mathbb E G(v,(\widehat t_i)_{i\in I})+
      c_2\sqrt T\,(\Delta+W)-O(n^{-\kappa_s})
 \tag{89}
$$
for some $c_2>0$. Indeed $R_\ell(v)=\Theta(\sqrt T)$, $Tv=\Theta(\sqrt T)$ and we may choose $K$ in (88) sufficiently large that $sTvK-R_\ell(v)$ is bounded below by a positive constant times $\sqrt T$.

For fixed rates $G$ is concave in $v$. Its values at $1/\ell$ and $1/(\ell+1)$ are exactly $\Psi_{n,s}$ at lengths $\ell,\ell+1$ respectively. At the latter endpoint the missing term of index $\ell+1$ contributes zero. In fact $-\partial_v^2G$ on the open interval is bounded below by a positive constant times $\ell^3$, using just $A_\ell(v)$. The gap above its linear interpolant is therefore at least a constant times
$$
 \ell^3(v-1/(\ell+1))(1/\ell-v)\gg 1/(\ell d)
$$
at the given $v=1/(\ell+1/d)$, since $d\ge2$. Let $\theta=\ell(1-1/d)/(\ell+1/d)\ge1/3$ be the interpolation weight of $1/\ell$. We obtain
$$
 \begin{aligned}
 D_s\ge {}&\theta\mathbb E\Psi_{n,s}(\ell,(\widehat t_i)_{i\in I})
       +(1-\theta)\mathbb E\Psi_{n,s}(\ell+1,(\widehat t_i)_{i\in I})\\
   &+c_3\left[\sqrt T\,(\Delta+W)+1/(\ell d)\right]-O(n^{-\kappa_s})
 \end{aligned}
 \tag{90}
$$
for a constant $c_3>0$. This proves the required lower bound for (74) on the extracted subsequence.

### Realization to polynomial accuracy

Take a minimizing length $k$ and rate list $\boldsymbol t$ in (73). Make a clique of order $m=n-k-r$ and give $z_i$ precisely $\lfloor t_i m/T\rfloor$ neighbors there, choosing disjoint sets. Attach the path at an ordinary vertex $o$ of the clique. The core walk starting at $o$ satisfies
$$
 \mathbb E B\le T M_n+O_s(n^{-\kappa_s}),\qquad
 w_{z_i}\ge p_{n,i}-O_s(n^{-1/64}),\qquad
 q_o=O_s(T/(nk)).
 \tag{91}
$$

To see this, work in clique time. Use the coupling of Section 21 with $F_0$ the clique and with all labels required. There are no indirect hits. The errors from rounding the degrees change the rates by $O(T/m)$, negligible by (76). Direct rate-one proposals to clique targets in clique time suffice to cover each target when its first proposal arrives, if it is still unmarked. Thus the clique cover occurs **by** the maximum of the first thresholds. Adding independent thresholds to reach $n$ gives the upper bound $Y_n$ on the clique-clock time to see the clique. These thresholds are independent of the label drivers.

The total clique-clock time for the core cover is bounded above, apart from the coupling error, by $\max(Y_n,\max_i T X_i)$. The second moment of the actual time is $O_s(T^2)$ by the geometric tail bound of Section 8, uniform on compact boxes by subsequences. Cauchy–Schwarz on the exceptional event of probability $O_s(n^{-1/32})$ bounds its contribution by $O_s(Tn^{-1/64})$. Each visit to a label costs an additional mean $O_s(T/n)$ in ordinary time, and the combined rate of such visits in clique time is bounded. Thus their expected contribution is $O_s(T^2/n)$. This gives the first estimate of (91). If $T X_i$ is last in the independent comparison, the actual label $z_i$ is last apart from the coupling and near-tie errors as in (88), now in the reverse direction. This proves the second estimate. The last follows from the local-time argument at the end of Section 8.

By (32), core losses total at most $s\mathbb E B/k$. On the other $k$ vertices use the approximation from Section 4, written from $y$ as $(j/k)\mathbf e_y+(1-j/k)w$ within $2q_o$ in $\ell^1$. The missing endpoint $j=k$ contributes zero in this approximation. Keeping just the $r$ label probabilities in the non-tip powers, (91) gives
$$
 D_s\le k+1-(1+U_n)S_s(k)+\frac{sTM_n}{k}
                                          +O_s(n^{-\kappa_s}).
$$
This is the required upper estimate.

### Consequences for exact optimizers

By (90) and the construction,
$$
 1/(\ell d)=O(n^{-\kappa_s}),\qquad
 \Delta+W=O(n^{-\kappa_s}/\sqrt T).
$$
The first bound gives $d\ge n^{\kappa_s/2}$ eventually. Each $b_i$ for a retained vertex is bounded below by a positive constant by (88). The Jensen gap in $\Delta$ for this coordinate is
$$
 \mathbb E\big[p_{n,i,I}^s-b_i^s-sb_i^{s-1}(p_{n,i,I}-b_i)\big].
$$
The integrand is nonnegative and equals $(s-1)b_i^s$ on $i\notin I$. Thus the probability that $I$ omits any retained label is $O(n^{-\kappa_s}/\sqrt T)$. It follows that $b_i$ differs from the full-list probability by that order. Also $w_{z_i}$ differs from $b_i$ by at most that order by (88) and the last sum in $\Delta$.

Finally $\theta\ge1/3$ and every value of $\Psi_{n,s}$ in (90) is at least the infimum. On the event that $I$ is full, which has probability tending to one, the value at length $\ell$ is deterministic. Hence that value exceeds the infimum by at most $O(n^{-\kappa_s})$. This gives (75), since replacing $\widehat t_i$ by $t_i$ has smaller error.

All bounds proved on further subsequences here hold with constants depending only on $s$ for exact graph optimizers. Otherwise one may begin with a sequence on which the relevant ratio to the stated error diverges. By Theorem 1 it attains the leading constant and so admits the extraction and bounds just proved, a contradiction. This proves Theorem 3. $\square$

## 23. The first correction and the threshold cases

For $F=M(s-U)$ from the deterministic one-state model, set
$$
 b=\sqrt{\frac{s(s+1)M}{s-U}},\qquad
 \mathcal L_T(\boldsymbol t)=2\sqrt{\frac{s F T}{s+1}}+\frac{1-U}{2}.
$$
Let $U_*$ be the largest $U$ among the lists minimizing $F$.

**Theorem 4.** For every fixed $s>1$,
$$
 \begin{aligned}
 \min_G D_s(G)
   &=\min_{\boldsymbol t}\mathcal L_T(\boldsymbol t)+O_s(T^{-1/2})\\
   &=2\sqrt{\frac{s I_s T}{s+1}}+\frac{1-U_*}{2}+o(1).
 \end{aligned}
 \tag{92}
$$
On exact graph optimizers we have
$$
 \sum_z w_z^s\to U_*,\qquad
 \ell/\sqrt T\longrightarrow\frac{\sqrt{s(s+1)I_s}}{s-U_*}.
 \tag{93}
$$
If $s>s_*$, then for all sufficiently large $n$
$$
 \Psi_{n,s}^*=\min_{k\in\mathbb Z_{\ge1}}
         \left(k+1-S_s(k)+\frac{sH_n}{k}\right).
 \tag{94}
$$
At $s=s_*$, let $t_*$ be the unique positive maximizer in (62) and $r_*=e^{-t_*}$. Then $U_*=r_*^s$ and for all sufficiently large $n$
$$
 \Psi_{n,s}^*=\min_{k\in\mathbb Z_{\ge1},\ t>0}
   \left(k+1-(1+\phi_n(t)^s) S_s(k)
            +\frac{s}{k}\left(H_n+\frac{T\phi_n(t)}{t}\right)\right).
 \tag{95}
$$

First, minimizers of $\mathcal L_T$ for $T\ge1$ lie in a common finite collection of compact boxes. Comparison with the empty list bounds $F$ and hence $M$. By (46), deleting a label with sufficiently small winning probability $p$ decreases $F$ by at least $(s-1)p/(2\log(1/p))$. This strictly improves $\mathcal L_T$ since the increase in the constant term is at most $p^s/2$. As in Section 18 this gives compactness. The same applies to leading minimizers and proves existence of $U_*$.

For $k=\Theta(\sqrt T)$ and rates in any of the compact boxes, the trapezoidal estimate
$$
 S_s(k)=k/(s+1)+1/2+O_s(1/k)
$$
holds even for $1<s<2$. On an interval of length $h$ the error of trapezoidal integration is at most $h^2/8$ times the absolute integral of the second derivative by the linear interpolation kernel, and $(x^s)''$ is integrable on $[0,1]$. Substituting in (73), using (77) and completing the square gives
$$
 \Psi_{n,s}(k,\boldsymbol t)=\mathcal L_T(\boldsymbol t)
         +\frac{s-U}{(s+1)k}(k-b\sqrt T)^2+O(T^{-1/2}).
 \tag{96}
$$
Choosing a nearest integer to $b\sqrt T$ proves the first line of (92) by (74).

For any sequence of lists in the compact boxes within $o(1)$ of either minimum, every subsequential limit is a leading minimizer by (96), so $\limsup U\le U_*$. Comparing to a leading minimizer with $U=U_*$ forces $U\to U_*$ and gives the second line of (92). The graph lists in (75) lie in such compact boxes by Section 18. Therefore (75) and (96) imply (93).

For $s>s_*$ every one-state minimizer of $F$ is empty. If a nonempty list gave $F=s$, its product at any $u\in(s_*,s)$ would be strictly below $u$, since $1-\sum p_i^s/s$ increases strictly with the exponent for this list. Thus by compactness an optimal list in (73) is eventually empty, proving (94). For $s=s_*$, Sections 15–16 leave the empty list and the single rate $t_*$ as leading minimizers. The correction selects the single rate since it gives strictly larger $U$. Hence the minimizing lists in (73) and the graph lists in (75) eventually have one member converging to $t_*$. Now (76) gives (95). $\square$

## 24. Integer rounding at the transition

Set $s=s_*$ throughout this section. The single special rate selected at the transition moves the center for integer rounding. To exhibit the shift use $H=H_n$ in place of $T$ for the time scale and parametrize a single rate in (95) by $t=x T/H$. Define functions
$$
 \begin{aligned}
 r(x)&=e^{-x},& M(x)&=1+r(x)/x,& U(x)&=r(x)^s,\\
 F(x)&=M(x)(s-U(x)),&
 b(x)&=\sqrt{s(s+1)M(x)/(s-U(x))}.
 \end{aligned}
$$
Evaluate subscripted values and derivatives at $x=t_*$, so $U_*=r_*^s$ and $b_*=\sqrt{s+1}M_*$. Set
$$
 \begin{gathered}
 a=\frac{s-U_*}{(s+1)b_*},\qquad
 \beta=\frac{F''_*}{2\sqrt{s+1}},\qquad f=\frac{sU_*}{2},
 \qquad u_0=-\frac{f}{2\beta},\\
 c_n=b_*\sqrt H+b'_* u_0,\qquad
 \omega=\frac{a\beta}{\beta+a(b'_*)^2}.
 \end{gathered}
 \tag{97}
$$
We have $\beta>0$. Indeed
$$
 F(x)-s=\frac{r(x)}{x}
      \left[s-(x+e^{-x})e^{-(s-1)x}\right].
$$
The maximum of $(x+e^{-x})e^{-(s-1)x}$ at $t_*$ is nondegenerate by the derivative sign in Section 16. In particular the upper zero of the strictly concave function $1-(s-1)x-se^{-x}$ is a strict crossing with nonzero derivative.

**Theorem 5.** Write $\|c_n\|_{\mathbb Z}$ for distance to the nearest integer. At $s=s_*$,
$$
 \begin{aligned}
 \min_G D_s(G)={}&\frac{2s\sqrt H}{\sqrt{s+1}}+\frac{1-U_*}{2}\\
  &+\frac1{\sqrt H}\left(\omega\|c_n\|_{\mathbb Z}^2
          -\frac{s(1+U_*)}{12b_*}-\frac{f^2}{4\beta}\right)
     +O(H^{-s/2}).
 \end{aligned}
 \tag{98}
$$
Every exact optimizer has $\ell\in\{\lfloor c_n\rfloor,\lceil c_n\rceil\}$ eventually. Its single vertex $z$ identified by (75) satisfies
$$
 \frac{H\deg(z)}n=t_*+O(H^{-1/2}),\qquad
 w_z=r_*+O(H^{-1/2}),\qquad
 \sum_{j\ne z}w_j^s=O(n^{-\kappa_s}/\sqrt H).
$$

In particular the center for rounding has a nonzero constant shift. Exact interval calculations described in Section 27 give
$$
 1.529570<b_*<1.529572,\qquad
 0.29286<b'_*u_0<0.29287,\qquad
 0.24077<\omega<0.24078.
$$

For $x$ in a compact interval around $t_*$, $\phi_n(xT/H)=e^{-x}+O(H^{-2})$. This follows by Taylor expansion of $e^{-xY_n/H}$ at $Y_n=H$ using $\operatorname{Var}(Y_n)=\sum_{j\le n}j^{-2}=O(1)$. Also
$$
 S_s(k)=\frac{k}{s+1}+\frac12+\frac{s}{12k}+O(k^{-s}).
 \tag{99}
$$
To see this, put $h=1/k$ and integrate $g(u)=u^s$ on the mesh of step $h$. On the first cell the trapezoidal error and $h^2(g'(h)-g'(0))/12$ are both $O(h^{s+1})$. On each remaining cell the trapezoidal error minus $h^2/12$ times the increase in $g'$ is bounded in absolute value by a constant times $h^3$ times the integral of $|g'''|$ there. This follows from the linear interpolation kernel of mean $h^2/12$ after subtracting a constant from $g''$. Since $1<s<2$, summing gives $O(h^{s+1})$. Multiplication by $k$ gives (99).

Write $D(x)=2\sqrt{s F(x)/(s+1)}$. Substituting in (95), for $k=\Theta(\sqrt H)$ the objective equals
$$
 \begin{aligned}
 &D(x)\sqrt H+\frac{1-U(x)}2+
     \frac{s-U(x)}{(s+1)k}(k-b(x)\sqrt H)^2\\
 &\hspace{35mm} -\frac{s(1+U(x))}{12k}+O(H^{-s/2}).
 \end{aligned}
 \tag{100}
$$
Any minimizing pair, and the pair from (75) on an exact graph optimizer, has $x\to t_*$ by Theorem 4. Compare with $x=t_*$ and a nearest integer to $b_*\sqrt H$. Since $D$ has a nondegenerate minimum there, the first term of (100) has excess at least a fixed positive constant times $\sqrt H(x-t_*)^2$, while the second can decrease by only $O(|x-t_*|)$. Completing the square gives $x-t_*=O(H^{-1/2})$ and $k-b_*\sqrt H=O(1)$.

Write $u=(x-t_*)\sqrt H$ and $v=k-b_*\sqrt H$. Taylor expansion for bounded $u,v$ gives the first line of (98) plus
$$
 \frac1{\sqrt H}\left[
 a(v-b'_*u)^2+\beta u^2+f u-\frac{s(1+U_*)}{12b_*}\right]
             +O(H^{-s/2}).
$$
Here $D''(t_*)/2=\beta$ as $F_*=s$ and $F'_*=0$. Minimizing the bracket over $u$ replaces its first three terms by $\omega(v-b'_*u_0)^2-f^2/(4\beta)$. The minimizing $u$ is bounded for bounded $v$. Choosing a nearest integer to $c_n$ gives the matching upper bound, proving (98). Any integer outside the two adjacent to $c_n$ has distance at least one from $c_n$ while a nearest integer is within $1/2$. This gap in the bracket dominates the errors in (100) and (75), proving the length assertion. Since $x=H\deg(z)/n$ in (75), the remaining conclusions follow from the bound on $x$ and the estimate of $\phi_n$. $\square$

## 25. Computing the finite minima

The size bounds can be very large, but the leading constant is effectively specified. For fixed $s>1$, (4), (44) and the mean bound in Section 9 allow the deterministic minimization to be restricted to $k\le e^{L_s}$ rates in $[(s-1)/s,L_s]$. Use a rational upper bound on the label count and a rational enclosing interval $[u,v]$ with $u>0$. Expanding (5) gives (76) with $H_n/T$ replaced by one and $\phi_n(a)$ by $e^{-a}$. The bound
$$
 \left|\frac{d}{dx}\frac{e^{-x}}x\right|\le1/u+1/u^2\qquad(x\ge u)
$$
gives an explicit Lipschitz bound for each finite product by summing the absolute bounds on derivatives. The same holds for the powers of the probabilities since their outer derivatives are at most $s$ on $[0,1]$. Thus for computable $s>1$ a sufficiently fine rational mesh and evaluations with outward error bounds approximate $I_s$ to any prescribed accuracy. Only finite sums and one-dimensional elementary functions are required.

The integer formula (73) uses the same type of computation. One can make the bounds in Section 18 explicit by comparison with the empty list at $k=\lceil\sqrt T\rceil$. If its cost is $C$, all competitive lengths satisfy
$$
 \frac{sT}{C+1}\le k\le\frac{s+1}{s-1}(C+1),\qquad
 M_n\le\frac{k(C+1)}{sT}.
$$
For the pruning bound use any integer $j>1/(s-1)$ and $T\ge2j$, which guarantees the greedy grouping in that proof. If $k_{\max}$ is the upper length bound then deletion strictly improves the cost whenever
$$
 2j k_{\max}^2 p^{s-1-1/j}<sT.
$$
This gives a computable cutoff on positive probabilities and hence bounded dimension and rates. Formula (76) now permits the same mesh argument. These are approximation algorithms for the stated finite minima. The asymptotic errors relating these minima to graphs do not furnish explicit starting orders.

## 26. The limiting entropy problem

We study the limit in $s$ **after** the large-graph limit. Independent first arrivals now have a countable list of positive rates $(t_i)$. Call such a list admissible if the maximum of the arrivals is almost surely attained, exceeds one almost surely, has finite mean $A$, and the probabilities $\rho_i$ of attaining it have finite entropy $H(\rho)$. Section 12 gives an example.

**Theorem 6.** With the minimum over admissible lists,
$$
 \lim_{s\downarrow1}\frac{I_s}{s-1}
      =J=\min A(1+H(\rho)),\qquad 5.5<J<10.43375 .
 \tag{101}
$$
In particular
$$
 \lim_{s\downarrow1}\ \lim_{n\to\infty}
 \frac{\min_G n(1-h_s(G))}{\sqrt{(s-1)\log n}}
 =\sqrt{2J}.
$$
For finite one-state lists whose product is $O(s-1)$ the number of labels must tend to infinity, as must the ratio of the largest rate to the smallest. Thus using equal rates cannot attain this order even with a variable number of labels.

### Many different rates are necessary

For any admissible list, restricting to finitely many labels decreases the mean with quota one and can only increase the winning probabilities of retained labels. Passing to the limit along growing restrictions gives
$$
 \frac{I_s}{s-1}\le
 A\left(1+\sum_i \rho_i\frac{1-\rho_i^{\,s-1}}{s-1}\right)
 \le A(1+H(\rho)).
 \tag{102}
$$
By (59) the left side has a limit $J$ as $s\downarrow1$, bounded strictly above by $10.43375$ using (55).

Suppose a family of finite lists satisfies $A(s-\sum_i p_i^s)\le C(s-1)$, where now $A$ includes the quota and $p_i$ are the finite winning probabilities. Write $\gamma=s-1$. We have $A\le C$ and $1-\sum p_i\le C\gamma$. Each rate $t_i\ge1/C$, since its first mark is needed. The chance of no winner among $k$ labels gives
$$
 (1-e^{-1/C})^k\le\prod_i(1-e^{-t_i})
           =1-\sum_i p_i\le C\gamma .
$$
Thus $k\to\infty$. If all rates are at most $L$, the mean is at least $H_k/L$ by comparison with $k$ exponentials of rate $L$, where $H_k$ denotes the harmonic number. Hence the largest rate tends to infinity. On the other hand $(\max p_i)^\gamma\ge\sum p_i^s\ge1-C\gamma$, so some $p_i$ is bounded below by a positive constant. Since $p_i\le e^{-t_i}$ the smallest rate stays bounded above.

### Attainment

Take optimal finite lists along $s\downarrow1$, with $A\le C$ by (102). Extract a subsequence with convergent means. Order the probabilities decreasingly and extract coordinatewise limits $\rho_i^*$, padding by zeros where needed. They sum to one. Indeed the mass beyond $N\ge2$ is at most
$$
 \frac{C\gamma}{1-N^{-\gamma}}
$$
by (59) and $p_i\le1/N$ there. The upper limit is at most $C/\log N$. Together with the vanishing missing mass this proves the assertion. By (59) and Fatou's lemma,
$$
 J\ge(\lim A)(1+H(\rho^*)).
 \tag{103}
$$

For each index with $\rho_i^*>0$ extract a limiting rate by $1/C\le t_i\le-\log p_i$, using a diagonal subsequence. The model restricted to any fixed finite set of these limiting rates has mean at most $\lim A$ and winning probabilities at least the corresponding $\rho_i^*$. This follows by deletion and continuity in the finite list. Run all limiting clocks together. The times to complete growing finite restrictions increase to the supremum including one, so this supremum has mean at most $\lim A$. For each retained $i$ the events of winning decrease to the event that its arrival is the largest and exceeds one, since exact ties between distinct labels or with one have probability zero. Thus these events have probabilities at least $\rho_i^*$. They must have exactly those probabilities, which sum to one. In particular the list is admissible by (103). It cannot be finite since any finite list has a positive probability that every arrival occurs before one. Equations (102)–(103) prove the minimum formula.

### A scalar lower bound

In (51) for a single state, $B=1$ and $h=1/t$. Thus
$$
 \frac{I_s}{s-1}\ge
 \inf_{t>0}\ (1+q_s(t))\frac{s-X_s(t)}{s-1}.
$$
The dummy choice is the limit at infinity. For $s\downarrow1$ the minimizing arguments stay in a compact subinterval of $(0,\infty)$. Indeed $q_s(t)\ge1/(st)$ and $(s-X_s(t))/(s-1)\ge1+t/(1+(s-1)t)$ by $X_s(t)\le e^{-(s-1)t}$. Both endpoints are thereby excluded in the limit. On compact intervals the objective converges uniformly by differentiation in $s$. We obtain
$$
 J\ge\min_{t>0}\left(1+\frac1t\right)
              \left[1+t-(e^t-1)\log(1-e^{-t})\right].
$$
The function inside the minimum is strictly larger than $11/2$. Use $-\log(1-z)\ge2z/(2-z)$ and then $e^t\ge P=1+t+t^2/2+t^3/6$. It suffices to have
$$
 (1+1/t)\left(1+t+\frac{2(P-1)}{2P-1}\right)>\frac{11}{2}.
$$
After clearing positive denominators this is $p(t)=2t^5+t^4+t^3-12t^2+3t+6>0$. For $x\ge0$ we have
$$
 \begin{aligned}
 p(1+x)&=2x^5+11x^4+25x^3+17x^2-4x+1>0,\\
 (1+x)^5p(1/(1+x))&=6x^5+33x^4+60x^3+43x^2+9x+1>0 .
 \end{aligned}
$$
This proves the lower bound and Theorem 6. $\square$

## 27. Checks on small instances

The [finite checker](check_models.py) uses exact fractions. These examples test identities independently of the scalar certificates in Sections 12–13 and Sections 16–17. They are unnecessary for the limiting arguments.

For 45 graphs built from cliques of orders three to five, up to two extra vertices and paths of lengths one to three, compute the full finishing matrix and cover means by visited-set recursion. For a fixed proper visited set, solve the linear equations for all positions in the set. A jump outside it uses an already solved larger set or gives a final vertex. The coefficient matrix is the corresponding principal block of the Laplacian. For the killed process add the rate $1/\ell$ to the root diagonal. The program compares the path rows and the root with harmonic interpolation, the row at $y$ with the core law and the killed mean with (32).

We also test a randomized variant of the state model from Section 1. In each local clock require $d$ arrivals of an independent rate-$d$ Poisson process in place of the unit requirement. This gives independent gamma quotas of mean one, with a finite recursion at fixed arrival counts and recorded labels. For a one-state list, an independent formula for the mean and the probability that label $i$ causes the stop is
$$
 A_d=1+\sum_{S\ne\varnothing} b_S,\qquad
 \rho^{(d)}_i=t_i\sum_{S\ni i} b_S,\qquad
 b_S=\frac{(-1)^{|S|+1}}{t_S}
                \left(\frac d{d+t_S}\right)^d ,
$$
where $t_S=\sum_{i\in S}t_i$. This follows by expanding (5) at a random quota in place of one and integrating against its gamma law. The program verifies equality on 124 instances. In two states without labels, at $d=1$ the time to the first proposal is an independent mean-one exponential. Conditional on that proposal occurring in state $j$, the expected additional time is $\alpha_j/c_{12}+1/\alpha_{3-j}$ by the local-time identity in Section 11. The distribution of that state from $i$ is
$$
 \alpha_j+\frac{\mathbf1_{\{i=j\}}-\alpha_j}
                   {1+c_{12}/(\alpha_1\alpha_2)}
$$
by integrating the transition probabilities. This checks 18 starting cases. The program also verifies monotonicity of the mean and remaining terminal probabilities on removing a mark while keeping its contribution to the conductance, on 162 comparisons with randomized quotas. Run `python3 -ESB check_models.py` to reproduce [the transcript](check_models.txt).

The [integer checker](check_rounding.py) verifies (76) against the direct first-step recursion for up to eight unit-rate arrivals and four additional labels with rational rates, in 248 cases. With $s=2$ it checks the exact remainder above the chord in (90), equal to
$$
 (1+U_n)\left(\sum_{j=1}^{\ell}j^2\right)
           (v-1/(\ell+1))(1/\ell-v)
$$
on 2,325 instances.

The same checker verifies the numerical bounds in Section 24. Starting from the enclosure in Section 16, the derivative sign gives $3.3034369320<t_*<3.3034370711$. For the interval calculations one can use
$$
 b'_*=-\sqrt{s+1}\,r_*(1+1/t_*)/t_*,
 \qquad F''_*=\frac{r_*}{t_*}e^{-(s-1)t_*}(s-1-sr_*).
$$
The first follows from $F'_*=0$, the second from the derivative sign function at its zero. The checker bounds exponentials by Taylor degrees 45 and 46 rounded outwards on $10^{-19}\mathbb Z$, and square roots by integer square roots on $10^{-18}\mathbb Z$. Run `python3 -ESB check_rounding.py` to reproduce [the transcript](check_rounding.txt).
