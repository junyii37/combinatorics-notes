# The minimum entropy of the last discovery

Let $G$ be a finite connected simple graph on $n\ge2$ vertices. Run simple random walk from $x$, counting $x$ as discovered at step zero. Write $P_x$ for the distribution of the last new vertex and $H$ for Shannon entropy in nats. Given a uniformly chosen starting point, how small can the average remaining uncertainty be? The answer is of order $(\log n)/n$, with a constant specified by a single countable list of rates.

We prove a joint limit including Shannon entropy and powers approaching one. For a probability vector $u$ put
$$
 F_g(u)=
 \begin{cases}
 \displaystyle\frac{1-\sum_i u_i^{1+g}}{g},&g>0,\\[4pt]
 \displaystyle H(u)=-\sum_i u_i\log u_i,&g=0,
 \end{cases}
 \qquad D_g(G)=\sum_x F_g(P_x).
 \tag{1}
$$
Use $0\log0=0$ and natural logarithms throughout. Write
$$
 T=\log n,\quad W=\int_0^T e^{-g v}\,dv,\qquad S=\sqrt{TW}.
 \tag{2}
$$
Thus $W=(1-e^{-gT})/g$ for $g>0$ and $W=T$ at $g=0$.

Take a countable list of positive rates $t_i$ and independent exponential times $X_i$ of those rates. A list is admissible if its maximum $X$ is almost surely attained, $X>1$ almost surely, $A=\mathbb E X<\infty$ and the law $\rho$ of its maximizing index has finite entropy. Define
$$
 J=\min_{\text{admissible lists}} A(1+H(\rho)).
 \tag{3}
$$
By [Real powers of finishing probabilities](real-powers.md), Section 26, this is a minimum and $5.5<J<10.43375$. We refer to that paper as **R**. References such as R(10) indicate its equations. We use the fixed-power comparison and the variational limit there. Our notation $D_g$ in (1) includes division by $g$ for positive $g$.

**Theorem 1.** For every sequence $g=g_n\ge0$ tending to zero, including the constant sequence zero,
$$
 \min_{|V(G)|=n} D_g(G)
 \sim \sqrt{2J}\,S .
 \tag{4}
$$
In particular, if $U$ is the uniform start and $Z$ the last discovery, then
$$
 \min_{|V(G)|=n}H(Z\mid U)\sim\sqrt{2J}\,\frac{\log n}{n}.
 \tag{5}
$$
All minima over graphs here and below use connected simple graphs. If $g>0$ and $g\log n\to\lambda\in(0,\infty)$, (4) gives
$$
 \min_G\left(n-\sum_{x,z}P_{xz}^{1+g}\right)
 \longrightarrow\sqrt{2J\lambda(1-e^{-\lambda})}.
 \tag{6}
$$
When $g\log n\to\infty$ with $g\to0$, the same minimum is asymptotic to $\sqrt{2Jg\log n}$.

Every sequence attaining the asymptotic minimum in (4) has a pendant path of length $\Theta(S)$, ending at its first branching vertex. In the proof we give necessary relations for its length, the entropy or power sum of its tip row and the time required to cover the remaining graph.

### Why the order of limits matters

For fixed $g>0$ the approximation in R has an error exponent that depends on $g$. It does not justify substituting a sequence tending to zero. The basic obstruction is visible in one highly concentrated row. A mass $q$ split off from its largest entry costs at least
$$
 q\int_0^{\log(1/q)}e^{-gv}\,dv.
$$
At $q$ near $1/n$ this introduces the scale $W$. Along a long pendant path the cost per vertex is instead of constant order. Their balance gives $S$. For the lower bound we first show that most of the required cover time can be charged to rows on the $W$ scale. The upper bound must make the last discovery in the dense part sufficiently predictable even on rare events.

## 1. A dominant column

Consider any sequence of graphs with $D_g(G)=O(S)$. In all remaining arguments $g\to0$. We have $W\to\infty$, $\sqrt T\le S\le T$ eventually and $T/S=S/W\ge1$. The identity
$$
 F_g(u)=\sum_{i:u_i>0}u_i\int_0^{\log(1/u_i)}e^{-gv}\,dv
 \tag{7}
$$
shows that $F_g$ decreases in $g$ and that $F_1(u)=1-\sum u_i^2\le F_g(u)$ eventually. If a row has one entry $1-q$ with $0\le q\le n^{-\beta}$ for any $0<\beta\le1$, (7) on the other entries gives
$$
 F_g(u)\ge \beta W q.
 \tag{8}
$$
This uses that the integral up to $\beta T$ is at least $\beta$ times the integral up to $T$.

We use continuous time with jump rate one on every edge in each direction. The embedded walk and its discovery order are unchanged. Write $R_{ij}$ for effective resistance with unit edge conductances, and $\tau_i$ for first hitting time including the initial state. For a vertex set $D$, time in $D$ means the occupation time of that set. The following facts of R, Sections 2–3 are exact or independent of the fixed-power hypothesis.

* For $p_i=P_{iy}$, $q_i=1-p_i$ and $c=\sum_{i\sim y}p_i$, the edge energy of $p$ is at most $c$, and each edge difference is at most $c$ in absolute value. For $i\ne y$, $R_{iy}\le1/c$ if $c>0$.
* For $i,j\ne y$ and $p_i>0$, R(12)–(13) and R(20) give
$$
 R_{jy}\le(p_j/p_i^2)R_{iy},\qquad R_{ij}\le(q_i+q_j)/c .
 \tag{9}
$$
* Take the measure $\mathcal E_y$ adding one stopped walk from each neighbor of $y$, stopped upon hitting $y$. The mass covering all other vertices before hitting $y$ is $c$. For $D$ excluding $y$ put $Q_D=\sum_{i\in D}q_i$. Under this measure the integral of the time in $D$ up to return or coverage, whichever happens first, is $Q_D$, by reversal of the unfinished path in R(10). In particular, if $c>0$, the expected time in $D$ for a walk from $y$ to cover $D$ is at most $Q_D/c$ by running independent excursions.

### First use of the time bound

Set $\delta=T^{-1/8}$. Except in $O(S/\delta)=o(n)$ rows there is an entry at least $1-\delta$, by $F_1(u)\ge1-\max_i u_i$. At most two columns contain such entries for large $n$. Indeed if $P_{x_i y_i}\ge1-\delta$ for three distinct $y_i$, take the largest $R_{x_i y_i}$, say $R_{x_1 y_1}$. The three resistances along $x_1,y_2,x_3,y_1$ are each at most $\delta R_{x_1 y_1}/(1-\delta)^2$ by (9), also allowing zero for coincidences. This contradicts the triangle inequality. Fix a column $y$ with at least $n/3$ such rows. Then $c>0$, since the existence of a walk finishing at $y$ implies $G-y$ is connected.

Let $t_0=T-T^{3/4}$. If $B\subseteq V(G)\setminus\{y\}$ has at least $n/5$ members and, apart from the initial neighbor, every arrival at a member of $B$ before return to $y$ must come from $D$ excluding $y$, then
$$
 Q_D\ge t_0(c-o(n^{-2})).
 \tag{10}
$$
Indeed in $D$-time use separate independent unit-rate proposals to each vertex of $B$, accepting only from adjacent vertices. Aside from the initial point each needs at least one proposal. The chance of coverage before return with at most $t_0$ such time is at most $(1-e^{-t_0})^{|B|-1}$ per starting neighbor, smaller than any inverse power of $n$. Apply the excursion identity. The same argument for $|B|\ge n/T$ on an unrestricted walk shows that with probability tending to one at least two members are still missing after $t_0$ of this time, if all neighbors are in $D$. Allow a second arbitrary vertex to lack a proposal and sum over it.

First use (10) with $B=D=V(G)\setminus\{y\}$, giving $c=O(n/T)$. Among the vertices with $q_i\le\delta$, at most $c/\delta^2=o(n)$ have any neighbor with $q_j>2\delta$, by the energy bound. Apply (10) to the others with $D=\{i:q_i\le2\delta\}$. Here $F_1(P_i)\ge2p_i q_i\ge q_i$ eventually, so $Q_D=O(S)$ and $c=O(S/T)=O(1)$.


### A polynomially small cutoff

Use now
$$
 D=\{i:q_i\le n^{-1/4}\},\qquad
 A_0=\{i:q_i\le n^{-1/4}/2,\ N(i)\subset D\},
$$
where $N(i)$ is the neighbor set. Among the original $n/3$ or more rows, at most $O(S n^{1/4})$ fail the new value test and at most $4c n^{1/2}$ passing it can fail the neighbor test. Thus $|A_0|\ge n/4$ eventually. By (8), (10),
$$
 Q_D=O(S/W)=O(T/S),\qquad c=O(1/S).
$$
Conversely a path from $y$ to $A_0$ must have at least a constant times $1/c$ distinct vertices with $p_i\in[1/4,3/4]$ as its steps in $p$ are bounded by $c$. At each of these $F_1(P_i)\ge2p_iq_i\ge3/8$. We have proved
$$
 c=\Theta(1/S),\qquad Q_D/c=O(T).
 \tag{11}
$$
The second use of the time bound is essential because the total loss here may be as large as order $T$.

## 2. Concentration at the tip of a pendant path

We explain how the small-diameter argument of R, Section 3 applies with (11). The change of sets matters because $D$ now imposes a power of $n$ as cutoff. Its members need not have all their neighbors in $D$.

### A large set with small resistance diameter

There is a subset $F\subset A_0$ with $|F|\ge n/T$ and resistance diameter $o(T/n)$. To see this, retain in $A_0$ only points with $q_i\le C T/(nS)$. For $C$ sufficiently large (11) leaves at least $n/6$ points. By (9) and (11) their pairwise resistances are $O(T/n)$. Take any fixed $\eta>0$ and a maximal family of these points separated by resistances greater than $\eta T/n$. Write
$$
 b_i=\sum_{v\in A_0}R_{iv}.
$$
By the triangle inequality these $b_i$ have range $O(T)$. Split them into a bounded number of bins of width $|A_0|\eta T/(2n)$. Within each bin the directed mean hitting times in $A_0$-time between distinct family members are at least $\eta T/16$, by the formula $(|A_0|R_{ij}+b_j-b_i)/2$ of R(8).

The expected $A_0$-time from $y$ to cover $A_0$ is $O(T)$ by (11). Thus each bin has bounded size. Indeed the [Matthews bound](https://doi.org/10.1214/aop/1176991686), in the random-order form of R, Section 3, gives the lower bound $(\eta T/16)\sum_{j=2}^k1/j$ for a bin of size $k$. The family therefore has bounded size for each fixed $\eta$, so one of its balls of radius $\eta T/n$ contains at least $n/T$ retained points eventually. Minimizing the diameter of such subsets proves the claim. By construction every neighbor of $F$ lies in $D$.

For $z\ne y$ put $m_z$ equal to the minimum, over starts in $F$, of the expected $D$-time to hit $\{y,z\}$. The maximum of these expectations is at most $m_z+o(T)$, uniformly in $z$, since travel between any two members of $F$ has mean at most $n$ times their resistance.

### No second nearly certain label

For any start outside $F$ condition on reaching $y$ before $F$, when this event has positive probability. We show that the last new vertex under any such conditioning has all its point masses bounded away from one, uniformly. Otherwise choose a sequence of starts, conditionings and labels $z$ with conditional final probability tending to one. Necessarily $z\ne y$.

After reaching $y$ consider the first excursion reaching $F$. Keep the original marks for the final vertex, but define $\sigma$ in this selected excursion by counting coverage anew from its start, stopping at return to $y$ or coverage of all other vertices. The excursion has the normalized restriction of $\mathcal E_y$ to hitting $F$, of mass at least $c$ before normalization. Thus its expected $D$-time to $\sigma$ is at most $Q_D/c=O(T)$, and once it enters $F$ it covers all other vertices before return with probability $1-o(1)$ by the definition of $F$.

Continue the trajectory even if stopped. At the first visit to $F$ at or after $t_0$ units of $D$-time since entering $F$, some vertex of $F$ remains unseen with probability $1-o(1)$. This follows from the two-missing version of (10), since at most one new member of $F$ can be seen while waiting for that visit. No member of $F$ was marked before entrance. Consequently with probability $a_z=1-o(1)$ this observation occurs before $\sigma$, with a member of $F$ still missing and $z$ still unvisited in the excursion. Use here only that the original last discovery is $z$ with probability $1-o(1)$. The three requirements defining $a_z$ are observable at this time.

The strong Markov property now gives
$$
 m_z+o(T)\ge a_z(t_0+m_z),\qquad Q_D/c\ge a_z m_z .
$$
The first bound considers the time from the entrance to $\{y,z\}$, the second the remaining time until $\sigma$. They contradict (11) as $a_z\to1$. This proves the assertion.

On reaching $F$ before $y$, the chance to finish at $y$ is at least $1-n^{-1/4}$ by restarting there and forgetting marks. The same estimate holds for a start in $F$. It follows that all entries of $P$ outside column $y$ are bounded by $1-\epsilon$ for some fixed $\epsilon>0$. Thus $F_1(P_i)\ge\epsilon q_i$ by summing $P_{iz}(1-P_{iz})$ over $z\ne y$. In particular
$$
 \sum_i q_i=O(S),\qquad \min_i q_i=O(S/n).
 \tag{12}
$$

### The path and its first branching vertex

A vertex with $q_i$ bounded below by a fixed positive constant has degree $O(S)$, by the edge difference bound and (12). Choose $a$ minimizing $q_i$. If $y$ had two or more neighbors, each would have $p_i\le c$ and degree $O(S)$. From $a$ at the first hit of this neighbor set one could jump straight to $y$, leaving another of its neighbors unvisited. The probability is at least a constant times $1/S$, contradicting (12). So $y$ is a leaf.

Write $y=v_0,\ldots,v_\ell=o$ up to the first vertex of degree other than two after the leaf. By harmonicity at the internal cuts, $p_{v_j}=jc$ for $0\le j\le\ell$. Indeed on leaving a cut the walk must return to it to complete coverage, so marking it initially has no effect on the final law from the next step. Thus $\ell\le1/c=O(S)$ and the whole graph cannot be a path. The vertex $o$ has at least two neighbors other than $v_{\ell-1}$. If $q_o$ were bounded below along a subsequence, these neighbors and $o$ would all have degree $O(S)$. From $a$ at the first hit of this set of neighbors, take two steps to $o$ and $v_{\ell-1}$, then hit $y$ before returning to $o$. The start is outside the path since all vertices on the path have $q_i\ge q_o$ on this subsequence. Another neighbor remains unseen. By gambler's ruin the probability is at least a constant times $1/(S^2\ell)$, again contradicting (12). Thus
$$
 q_o=o(1),\qquad \ell c=1-o(1),\qquad \ell=\Theta(S).
 \tag{13}
$$


## 3. Most starts must pay for the cover

Remove the path except for $o$ to obtain the core $B$. Write $B_0=B\setminus\{o\}$ and $W_0=N(o)\cap B$. We first need
$$
 \max_{i\in B_0}q_i=O(c n^{-1/4}),\qquad Q_B=O(T/S).
 \tag{14}
$$
The argument of R, Section 19 permits the logarithmic losses here. We include the details.

Set $\eta=n^{-1/4}$ and choose $a\in B_0$ with $q_a=O(S/n)$. By (9), $\sum_iR_{ia}=O(S^2)=O(T^2)$, including $y$ by the bound $1/c$. If $R_{va}\ge\eta/4$ then $\deg v=O(T^2/\eta)$. Indeed use the voltage one at $v$ and zero at $a$, of energy at most $4/\eta$. All but $O(T^2/\eta)$ vertices have resistance to $a$ below $\eta/16$, hence voltage at most $1/2$ by the resistance inequality. Each edge from $v$ to one of them costs at least $1/4$ of energy.

Suppose $R_{ia}\ge\eta$ for some $i\in B_0$. For $f(v)=\Pr_v(\tau_a<\tau_i)$, by the symmetry of the Green matrix killed at $i$,
$$
 f(o)=f(y)=\frac{R_{iy}}{R_{ia}}\Pr_a(\tau_y<\tau_i)
 \le \frac{q_a}{c\eta}=O(T^2/(n\eta)).
$$
The equality at $o$ holds because both targets lie beyond $o$ from $y$. By the resistance inequality $R_{oa}\ge(1-f(o))^2 R_{ia}\ge\eta/2$ eventually. If any member of $W_0$ had resistance to $a$ less than $\eta/4$, its voltage would be at least $1/2$ and harmonicity at $o$ would give $f(o)\ge1/(2\deg o)$, a contradiction. Thus all members of $W_0$ and $o$ have degree $O(T^2/\eta)$. At the first hit of $W_0$ from $a$ take the same two steps and path event used for (13). This leaves another member unvisited with probability at least a constant times $\eta^2/(T^4\ell)$, larger than $q_a$. This contradiction gives $R_{ia}<\eta$ for every $i\in B_0$.

Restarting upon hitting $a$ and using the three-point voltage formula R(6),
$$
 q_i\le q_a+\Pr_i(\tau_y<\tau_a)
     \le q_a+R_{ia}/R_{ya}=O(c\eta)
$$
since $R_{ya}\ge\ell$. This proves the first assertion of (14), and (8) with $\beta=1/4$ proves the second after adding $q_o\le1$.

### Charging the time on a prescribed set

In the core alone, start at $o$ and let $\tau$ be the cover time. Write $w$ for the final law there. It is also $P_y$ on the whole graph, with zero extensions, since the walk from $y$ reaches $o$ having seen the entire path. For $U\subseteq B$ let $B(U)$ be the occupation time of $U$ up to $\tau$. We will use the subset version of R(32),
$$
 \ell Q_U\le\mathbb E_o B(U)\le\ell Q_U+q_o\mathbb E_o\tau .
 \tag{15}
$$
Indeed a single excursion from $y$ reaches $o$ with probability $1/\ell$ and has then seen the path. In core time it runs until coverage or an independent exponential clock of rate $1/\ell$ in the local time at $o$, whichever occurs first. This follows by thinning the rate-one departures down the path according to whether they reach the tip. The excursion identity for $U$ gives exactly $\ell Q_U$ for the expected stopped occupation. The chance of stopping early is $q_o$. Restarting at $o$ and forgetting all marks bounds the mean loss. Applying this at $U=B$ with (13)–(14) gives $\mathbb E_o\tau=O(T)$.

### Uniform control off the attachment point

**Lemma 2.** For $i,j\in B_0$ we have
$$
 R_{ij}=O(T/n),\qquad
 q_i=O(T/(n S)),\qquad \deg_B i=\Omega(n/T).
 \tag{16}
$$
For every fixed $s>1$ we also have
$$
 \liminf \frac{\mathbb E_o\tau}T\left(s-\sum_z w_z^s\right)\ge I_s ,
 \tag{17}
$$
where $I_s$ is the minimum R(5).

**Proof.** First, all but $O(n^{9/10})$ core vertices have degree at least $\epsilon n$ for a fixed $\epsilon>0$. In fact by (14) we may omit $O(n^{9/10})$ points to leave $q_i\le C(T/S)n^{-9/10}$. Their pairwise resistances in the core are $O(T n^{-9/10})$ by (9) and (11), unchanged by deletion of a pendant path. For $b_i=\sum_{v\in B}R_{iv}$ the range is $O(Tn^{1/10})$ there. Among those with degree below $\epsilon n$, binning into $b_i$-intervals of width $1/(2\epsilon)$ gives directed mean hitting times at least $1/(5\epsilon)$ between distinct points in each bin by R(35), since $R_{ij}\ge1/\deg i$. If $\mathbb E_o\tau\le KT$, the Matthews argument bounds each bin by $\exp(1+5\epsilon KT)$ points. Take $5\epsilon K<1/2$.

Call the vertices of degree at least $\epsilon n$ typical. With probability $1-o(1)$ the first two jumps from $o$ in the core end at a typical vertex. Indeed $d=\deg_B o\ge2$. For each neighbor $z$ the first-step equation gives $\sum_{i\sim_B o}\mathbb E_i\tau_z\le dKT$ for the hitting time $\tau_z$. Sum over $z\sim_B o$ and pair the two directions by the commute identity to get
$$
 \tfrac12 |B|(d-1)\sum_{z\sim_B o}1/\deg_B z\le d^2 KT.
$$
The first neighbor thus has degree at least $n/T^2$ except with probability $O(1/T)$, and from there the second jump is typical with probability $1-o(1)$.

Now fix any $z\in B_0$ and consider the position after a third jump. The first jump misses $z$ with probability at least $1/2$. The second hits it with probability $o(1)$ by the first-neighbor degree test, and after a typical second vertex the third jump has point masses at most $1/(\epsilon n)$. Put
$$
 C_0=\{i\in B_0:q_i\le C T/(n S)\}.
$$
For sufficiently large fixed $C$, (14) gives $|B\setminus C_0|\le\epsilon n/10$. Thus with probability at least $1/4$ the first three jumps avoid $z$ and the third vertex belongs to $C_0$. By $\mathbb E_o\tau_z\le KT$, some such vertex $a$ has $\mathbb E_a\tau_z\le4KT$.

For every $a\in C_0$ we have $b_a=O(T)$ by (9), (11), (14), where $b_a$ sums resistances in the core. For the particular $a$ just found,
$$
 |B|R_{az}=2\mathbb E_a\tau_z+b_a-b_z=O(T).
$$
The points of $C_0$ themselves have resistance diameter $O(T/n)$ by (9). As $z$ was arbitrary, this proves the first assertion of (16). The degree assertion follows by retaining the energy of a unit current at its source in the core.

For the middle assertion take the unit current potential from $i$ to $j$ in the core. Its oscillation is $R_{ij}$ and applying the generator martingale at the integrable stopping time $\tau$ gives
$$
 |\mathbb E_o B(\{i\})-\mathbb E_o B(\{j\})|\le R_{ij}.
$$
One may first stop at $\tau\wedge t$ and let $t$ grow, using boundedness of the potential and integrability of $\tau$. Averaging over $j\in B_0$ and using $\mathbb E_o\tau=O(T)$ gives $\mathbb E_o B(\{i\})=O(T/n)$ for every $i\in B_0$. Now (15) gives (16).

We justify (17) by specifying exactly the inputs used from R. Its Sections 5–7 prove the lower comparison R(34) for a core with order asymptotic to $n$ and mean cover time $O(T)$ from a root of degree at least two, once the typical degree bound and two-jump test above are available. Here is the reduction. For a prefix $e$ of the first two jumps, write $a_e$ for its probability and $\tau_e,w^{(e)}$ for the remaining cover time and conditional terminal law with the prefix marked. Concavity of $s-\sum_z w_z^s$ in $w$ and Cauchy–Schwarz bound the product in (17) from below by
$$
 \left(\sum_{e\ {\rm ending\ at\ a\ typical\ vertex}}a_e
 \sqrt{\frac{\mathbb E\tau_e}T
          \left(s-\sum_z(w_z^{(e)})^s\right)}\right)^2 .
$$
The weights sum to $1-o(1)$. It suffices to check each inner product uniformly up to $o(1)$, and a violating sequence must have $\mathbb E\tau_e=O_s(T)$ since the second factor is at least $s-1$.

The remaining argument of R from the paragraph before R(37) through R(42) starts precisely with such a fixed typical vertex, at most three initial marks, at most $O(n^{9/10})$ atypical vertices and this bounded normalized mean. For clarity, after passage to subsequences it traces the walk on typical vertices and partitions them into finitely many classes with within-class resistance diameter $o(T/n)$. Each class needs at least $(1-o(1))T$ time by coverage, from independent proposals to a linear number of targets. At fixed $\delta>0$ retain vertices of conditional terminal mass at least $\delta$. The local time comparison R(38) and the convergence of the marked transitions give a finite model of R(1) with expected time at most the limiting normalized mean and terminal probabilities at least the respective limiting retained masses. The discarded power is at most $\delta^{s-1}$. Thus R(2), followed by $\delta\downarrow0$, bounds the limiting product below by $I_s$. Neither the length of our removed path nor a bound on $D_s$ from R enters this conditional argument. This proves (17). $\square$

## 4. The sharp lower bound

Set
$$
 A_n=\mathbb E_o\tau/T,\qquad b_n=\ell/S,\qquad h_n=F_g(w).
$$
Here $A_n=O(1)$ and $b_n$ is bounded above and away from zero. For any fixed $s>1$, eventually $g\le s-1$, so (7) and (17) give
$$
 \liminf A_n(1+h_n)
 \ge\liminf A_n\frac{s-\sum_z w_z^s}{s-1}
 \ge \frac{I_s}{s-1}.
$$
Taking $s\downarrow1$ **after** this lower bound, R(101) yields
$$
 \liminf A_n(1+h_n)\ge J.
 \tag{18}
$$

For the core, (16) gives $q_i\le n^{-1+o(1)}$ uniformly on $B_0$. Hence (8) applies with $\beta=1-o(1)$. By (15) with $U=B$ and $q_o=o(1)$,
$$
 \frac1S\sum_{i\in B} F_g(P_i)
 \ge (1-o(1))\frac W S Q_{B_0}
 =\frac{A_n}{b_n}-o(1).
 \tag{19}
$$
Indeed $Q_B=(1+o(1))\mathbb E_o\tau/\ell$, $W/S\le1$, and $WT=S^2$.

For the path, at distance $j$ from $o$ put $u=j/\ell$. The exact row is $(1-u)P_o+u w$ by gambler's ruin and harmonicity. Put $h_g(a)=F_g((a,1-a))$. If a distribution has an atom of mass $a$ and conditional law $v$ off it, its loss is $h_g(a)+(1-a)^{1+g}F_g(v)$. At $g=0$ this is the entropy chain rule. Separating the coordinate $y$, which has mass zero in $w$, and using concavity on the remaining law gives
$$
 F_g((1-u)P_o+uw)
 \ge h_g((1-u)p_o)+u^{1+g}h_n.
 \tag{20}
$$
In fact the multiplier of $h_n$ obtained by concavity is $u(1-(1-u)p_o)^g\ge u^{1+g}$. This argument incurs no error depending on the alphabet size.

The functions $h_g$ converge uniformly to the binary entropy $h$ as $g\to0$, by monotonicity and continuity on the compact interval, or by (7). The sum of $u^{1+g}$ over $j=1,\ldots,\ell$ is asymptotic to $\ell/2$, so $h_n=O(1)$ since $D_g(G)=O(S)$. Also $p_o\to1$ and $\int_0^1 h(u)\,du=1/2$. Summing (20) and using (19) gives
$$
 \frac{D_g(G)}S\ge\frac{A_n}{b_n}+\frac{b_n}2(1+h_n)-o(1)
 \ge \sqrt{2A_n(1+h_n)}-o(1).
 \tag{21}
$$
Together with (18) this proves the lower bound in (4). For any sequence attaining it, equality in the last comparison up to $o(1)$ forces
$$
 A_n(1+h_n)\to J,\qquad
 b_n-\sqrt{2A_n/(1+h_n)}\to0 .
 \tag{22}
$$
The core and path then each contribute $(\sqrt{J/2}+o(1))S$ to $D_g$. In particular at $g=0$ the entropy of the tip row stays bounded and balances the required core cover time.

## 5. A truncation with vanishing entropy error

Fix an admissible list in (3). As there, write $X$ for the largest of the exponential times $X_i$, $A$ for its expectation and $\rho_i$ for the probability that its index $I$ equals $i$. Write
$$
 \psi_g(v)=\int_0^v e^{-gu}\,du,\qquad
 F_g(p)=\sum_{i:p_i>0}p_i\psi_g(\log(1/p_i)).
$$
Use the sequence $g_n$ and the scales $T,W,S$ of (2).

**Proposition 2.** For every such sequence and fixed $b>0$, there are graphs of order $n$ with a pendant path of length $\ell\sim bS$ for which
$$
 \lim_{n\to\infty}\frac{\sum_x F_g(P_x)}{S}
 = \frac{A}{b}+\frac{b}{2}(1+H(\rho)).
 \tag{U1}
$$
Choosing $b=\sqrt{2A/(1+H(\rho))}$ and taking the infimum over admissible lists gives the upper constant $\sqrt{2J}$, where $J=\inf A(1+H(\rho))$.

Put $M_i=\sup_{j\ne i}X_j$. Since $X>1$ almost surely and $\Pr(X_i\le1)>0$, independence gives $M_i>1$ almost surely. In particular
$$
 \rho_i=\mathbb E e^{-t_iM_i}>0,\qquad
 1/A\le t_i\le h_i:=-\log\rho_i,\qquad
 \sum_i \rho_i t_i\le H(\rho).
$$
For $u>0$, conditioning on $M_i$ gives
$$
 \Pr(I=i,\ X\le1+u)
 \le t_i u\,\mathbb E[e^{-t_iM_i}\mathbf1_{\{M_i\le1+u\}}].
$$
After division by $u$ each term tends to zero and is dominated by $t_i\rho_i$. Thus
$$
 F(u):=\Pr(X\le1+u)=o(u)\quad(u\downarrow0),
 \qquad F(u)\le u H(\rho)\quad(u\ge0).
 \tag{U2}
$$

Let $R(a)=\sum_{h_i>a}\rho_i h_i$ and set
$$
 L=\max\{\sqrt T,\ T\sqrt{R(\sqrt T)}\},\qquad
 \mathcal I_n=\{i:h_i\le L\},\qquad k=|\mathcal I_n|.
$$
Then $L=o(T)$ and $k\le e^L=n^{o(1)}$. All retained rates are at most $L$, and
$$
 T\Pr(I\notin\mathcal I_n)\le T R(\sqrt T)/L
                       \le\sqrt{R(\sqrt T)}=o(1).
 \tag{U3}
$$

Let $Y_n$ be the maximum of $n$ independent mean-one exponentials, independent of the entire rate list's arrival times. We have $\Pr(Y_n>T+v)\le e^{-v}$ for $v\ge0$. For any deterministic $0\le e_n\le1$,
$$
 \Pr(TX\le Y_n+e_n)=o(1/T).
 \tag{U4}
$$
Indeed $(Y_n-T+e_n)_+$ is stochastically dominated by $1+E$ for a mean-one exponential $E$. The probability in (U4) is at most $\mathbb E F((1+E)/T)$. Multiply by $T$ and apply (U2) and dominated convergence. Thus even charging the full $T=\log n$ nats of uncertainty on this event costs $o(1)$ in expectation.

## 6. Clique and extra vertices

Choose $\ell$ nearest to $bS$. Make a clique $C$ of size $m=n-\ell-k$, with an ordinary vertex $o$. For each $i\in\mathcal I_n$ add a vertex $z_i$ adjacent to a set $D_i\subset C\setminus\{o\}$ of size $d_i=\lfloor t_i m/T\rfloor$. These sets can overlap. The bounds on $t_i$ ensure $m/(2AT)\le d_i<m$ for large $n$. The resulting core is $B$. Attach at $o$ the path of length $\ell$ to a leaf $y$, writing its vertices as $y=v_0,\ldots,v_\ell=o$.

Use rate one on each incident edge, so the embedded walk is simple random walk. In the core alone write $\tau$ for the cover time and $Z$ for the last vertex. We show, uniformly over clique starts $x$,
$$
 \mathbb E_x\tau\le AT+o(T),\qquad
 \Pr_x(Z\ne z_I)=o(1/T),\qquad
 H_x(Z)\le H(\rho)+o(1),
 \tag{U5}
$$
where the middle estimate refers to a coupling and counts an omitted index as a failure. We will also get $\mathbb E_o\tau=AT+o(T)$.

### Coupling in clique time

Start in $C$ with no other vertices marked. In clique time, which suppresses the periods at the added vertices, use separate unit-rate Poisson proposals to each clique target, accepting when the current vertex is different. Their first thresholds have maximum at most $Y_n$ after adding fresh independent exponentials to make $n$ in total. Thus by clique time $Y_n$ every member of $C$ has been seen. Use independent unit-rate Poisson drivers for jumps to $z_i$, running in time spent on $D_i$, and set their first thresholds to $t_i X_i$. Complete the independent family $(X_i)$ with fresh draws for the omitted indices. This implements the walk because all allowed directed jumps have rate one, with a uniform return to $D_i$ upon leaving $z_i$. In particular $Y_n$ is independent of $(X_i)$.

The trace on $C$ has symmetric rates containing the direct clique rates. Write $V_u$ for this trace and $L_j(u)$ for its time at $j$ by time $u$. We give quantitative estimates uniform in the chosen sets. For the positive trace Laplacian $\mathcal L$ solve $\mathcal L f=\varphi-\bar \varphi$, where $\varphi$ is an indicator on $C$ and $\bar \varphi$ its uniform average. At a maximum and minimum of $f$ the difference of the direct clique Laplacians is $m\operatorname{osc} f$ and the remaining rates contribute nonnegatively. Thus $\operatorname{osc}f\le1/m$ and the energy $f^{\mathsf T}\mathcal L f\le |\operatorname{supp} \varphi|/m$. The martingale
$$
 f(V_u)-f(V_0)+\int_0^u(\varphi(V_v)-\bar \varphi)\,dv
$$
first gives $\sup_x \mathbb E_x L_j(u)\le(u+1)/m$ by taking $\varphi=\mathbf1_{\{j\}}$. Its expected quadratic variation for any such $\varphi$ is at most twice the energy of $f$ times the largest expected occupation of a vertex, hence at most $2(u+1)/m$.

Fix $K>6A+6$. Doob's inequality through clique time $KT^2$ and a union bound give
$$
 \max_{i\in\mathcal I_n}\ \sup_{u\le KT^2}
 \left|\int_0^u\mathbf1_{D_i}(V_v)\,dv-\frac{t_i u}{T}\right|
 \le 2n^{-1/8}
 \tag{U6}
$$
except with probability $O(k T^2 n^{-3/4})$, where rounding contributes at most $KT^2/m$. Also $\Pr(\max_{i\in\mathcal I_n}T X_i>KT^2/2)\le k e^{-K T/(2A)}$. Inverting the clocks, outside these exceptions every retained first hit in clique time differs from $T X_i$ by at most $e_n=3AT n^{-1/8}$. The bound does not need independence of (U6) from its drivers. The probability of any two retained $T X_i$ within $2e_n$ of each other is at most $4k^2e_n$ by independence and the density bounds $t_i/T\le1$. All these exceptions together have probability $O(n^{-1/10})$.

By (U3)–(U4), with probability $1-o(1/T)$ the actual last vertex is $z_I$. Indeed the retained ideal winner stays last among those vertices and arrives after clique coverage. For the entropy, use the indicator of coupling failure. On success $Z$ is known from $I$, and on failure there are at most $n$ possibilities. With $h$ binary entropy and failure probability $\epsilon$ this gives
$$
 H_x(Z)\le H(\rho)+h(\epsilon)+\epsilon T=H(\rho)+o(1).
$$
It also gives $\sup_{x\in C}\Pr_x(Z\in C)=o(1/T)$.

### Means and local time at the root

Let $\sigma$ be the amount of clique time up to $\tau$. Outside the exceptions in the clock estimates through (U6) and its inversion, $\sigma\le\max(Y_n,TX+e_n)$, whose expectation is at most $AT+1+e_n$ since $X>1$ and $\mathbb E(Y_n-T)_+\le1$. Uniformly over clique starts the chance of $\sigma\le K_0 T$ is bounded below by a fixed positive constant for some fixed $K_0$, by Markov's inequality for this upper bound and the vanishing failure probability. Restarting at multiples of $K_0 T$ in clique time and forgetting marks gives a geometric tail, hence $\sup_x\mathbb E_x\sigma^2=O(T^2)$. For a start at an added vertex first enter $C$, which takes zero clique time. Cauchy–Schwarz now bounds the exceptional contribution to $\mathbb E_x\sigma$ by $o(T)$. The total rate of entrances to added vertices is at most $k$ in clique time. Each costs a mean holding time at most $2AT/m$, so the expected time outside $C$ before coverage is $O(kT^2/m)=o(1)$ from clique starts. This proves the mean estimate in (U5). Moreover on the same event with $I$ retained, $\sigma\ge TX-e_n$ by the first hit of the winning label. Since $X$ has the same integrable law for every $n$, discarding the vanishing exceptional probability costs $o(T)$ in expectation. Hence $\mathbb E_o\tau=AT+o(T)$.

Write $L_o=L_o(\sigma)$ for occupation of $o$ up to core coverage. Then
$$
 \sup_{x\in B}\mathbb E_x L_o=O(T/n),\qquad
 \sup_{x\in B}\mathbb E_x L_o^2=O(T^2/n^2).
 \tag{U7}
$$
Sum the bound $(K_0 T+1)/m$ on expected occupation per block using the geometric tail. For the second moment, conditional on any past before coverage the remaining expected occupation is bounded by the first supremum, since forgetting previous marks only delays coverage. Integrating over the first of two ordered occupation times gives at most twice the square of this supremum.

## 7. Total cost

For $x\in B$ let $q_x=1-P_{xy}$. In core time the full walk follows the core walk, with independent path excursions from $o$ at rate one per unit of occupation of $o$. Each reaches $y$ with probability $1/\ell$. If the leaf is seen before core coverage, the last vertex is the core terminal $Z$. Otherwise it is $y$. Thus for $D\subseteq B$ the exact identity is
$$
 \sum_{z\in D}P_{xz}
 =\mathbb E_x[(1-e^{-L_o/\ell})\mathbf1_{\{Z\in D\}}].
 \tag{U8}
$$
Here the expectation uses the core walk. In particular $\sup_{x\in B} q_x=O(T/(nS))$ by (U7).

For the leading coefficient, reversibility gives
$$
 \sum_{x\in B}\mathbb E_x L_o=\mathbb E_o\tau .
 \tag{U9}
$$
Indeed for each deterministic time $u$, reverse the core walk up to $u$. Counting measure is reversible, and incomplete coverage is unchanged under reversal. Consequently $\sum_x\Pr_x(V_u^{\rm core}=o,\tau>u)=\Pr_o(\tau>u)$, where $V^{\rm core}$ is the walk in ordinary time. Integrate in $u$. Since $u-u^2/2\le1-e^{-u}\le u$ for $u\ge0$, (U7)–(U9) give
$$
 Q:=\sum_{x\in B}q_x
 =\frac{\mathbb E_o\tau}{\ell}+O\left(\frac{T^2}{nS^2}\right)
 \sim\frac{AT}{bS}.
$$
In particular $Q$ is bounded away from zero and $QW\sim AS/b$.

### Core rows

Write $h_g(q)=F_g((1-q,q))$. We first bound the contribution from distinguishing the leaf from the rest of the graph. The first atom contributes at most $-(1-q)\log(1-q)\le q$. Averaging $\psi_g(\log(1/q_x))$ over $q_x>0$ with weights $q_x/Q$ and using concavity of $\psi_g$ and $\log$ gives
$$
 \begin{aligned}
 \sum_{x\in B}h_g(q_x)
 &\le Q\bigl(1+\psi_g(\log(|B|/Q))\bigr)\\
 &\le Q\bigl(1+W+\max(0,\log(1/Q))\bigr).
 \end{aligned}
$$
Here $\psi_g$ has slope at most one. Conversely whenever $q_x>0$, $\log(1/q_x)\ge T-O(\log T)$ by (U7)–(U8). By concavity and $\psi_g(0)=0$, the second atom alone contributes at least $(1-O((\log T)/T))q_x W$. Thus the binary costs sum to $(1+o(1))QW$.

We must also bound the cost of identifying the last vertex when it lies in $B$. Fix an integer $r\ge1$. Eventually $z_1,\ldots,z_r$ are all present. Put
$$
 E_r=B\setminus\{z_1,\ldots,z_r\},\qquad
 \eta_r=\Pr(I>r),\qquad Q_r=\sum_{x\in B}\sum_{z\in E_r}P_{xz}.
$$
By (U5), (U7), (U8) and Cauchy–Schwarz, for each clique start
$$
 \sum_{z\in E_r}P_{xz}
 \le \frac{(\mathbb E_xL_o^2)^{1/2}}{\ell}\Pr_x(Z\in E_r)^{1/2}
 \le C_1\frac{T}{nS}\sqrt{\eta_r+o(1)}
$$
with $C_1$ independent of $r$. For the $k$ other core starts use $q_x=O(T/(nS))$. It follows that $\limsup_n Q_r/Q\le C_2\sqrt{\eta_r}$ with $C_2$ independent of $r$.

For a grouping of a probability vector $p$ with group masses $a_j$ and conditional laws $p^{(j)}$,
$$
 F_g(p)=F_g(a)+\sum_{j:a_j>0}a_j^{1+g} F_g(p^{(j)}).
$$
This follows by expansion for $g>0$ and by the entropy chain rule for $g=0$. Also $F_g$ on at most $n$ atoms is at most $W$ by concavity of $\psi_g$ and the entropy bound $\log n$. Group first by the leaf versus the core, then by $z_1,\ldots,z_r$ and $E_r$ within the core. Since $a^{1+g}\le a$ for $0\le a\le1$,
$$
 0\le\sum_{x\in B}\bigl(F_g(P_x)-h_g(q_x)\bigr)
 \le Q\log(r+1)+Q_r W .
$$
Divide by $QW$, let $n\to\infty$ and then $r\to\infty$. This shows
$$
 \sum_{x\in B}F_g(P_x)=(1+o(1))QW\sim (A/b) S.
$$

### Path rows

The row $P_y$ is the law of the core terminal from $o$, since the initial trip to $o$ marks the path. Hence $H(P_y)\le H(\rho)+o(1)$ by (U5), and $H(P_o)\le h(q_o)+q_o T=o(1)$ with $h=h_0$. At distance $j$ from $o$ along the path, $1\le j\le\ell$, the row is exactly
$$
 P_{v_{\ell-j}}=(1-j/\ell)P_o+(j/\ell)P_y
$$
by gambler's ruin. On reaching $o$ first, any partial marks on the path are immaterial since a later visit to $y$ covers the full path. Entropy of a mixture is at most the entropy of the mixing choice plus the mean component entropy. Since $F_g\le H$, we obtain
$$
 \begin{aligned}
 \sum_{j=1}^{\ell} F_g(P_{v_{\ell-j}})
 &\le\sum_{j=1}^{\ell} h(j/\ell)
   +\frac{\ell-1}{2} H(P_o)+\frac{\ell+1}{2} H(P_y)\\
 &\le \frac{\ell}{2}(1+H(\rho))+o(S)
 \end{aligned}
$$
using $\int_0^1 h(u)\,du=1/2$.

For $0<u\le1$ put $j=\lceil u\ell\rceil$. By (U5), $q_o=o(1)$ and the row formula, the probabilities of $y$ and each fixed $z_i$ in this row converge to $1-u$ and $u\rho_i$ respectively. If $p_n\to p$ then $p_n\psi_g(\log(1/p_n))\to-p\log p$, with the value zero at zero by the upper bound $-p_n\log p_n$. Fatou's lemma on these atoms and then in $u$ gives
$$
 \liminf_{n\to\infty}\frac{1}{\ell}\sum_{j=1}^{\ell}F_g(P_{v_{\ell-j}})
 \ge\int_0^1 (h(u)+uH(\rho))\,du=\frac{1+H(\rho)}2 .
$$
Together the core and path costs prove (U1). $\square$

This proves the matching upper bound in (4), completing the proof of Theorem 1.

## 8. What must an asymptotically optimal core look like?

The countable optimization describes both an example and the limiting behavior of general near-minimizers. Continue to use rate one per edge. The cover time in the following statement is that of the core from its attachment point $o$.

**Theorem 3.** Assume $D_g(G)/S\to\sqrt{2J}$. List the vertices of $B$ by decreasing $w$-probability as $z_1,z_2,\ldots$, breaking ties arbitrarily, and pad the probabilities by zeros. Along every subsequence there is a further subsequence and an admissible list $(t_i)$ minimizing (3), with mean $A$ and winning probabilities $\rho_i$, such that
$$
\begin{gathered}
 \sum_i|w_{z_i}-\rho_i|\to0,\qquad
 F_g(w)\to H(\rho),\qquad
 \frac{T\deg_B z_i}{n}\to t_i\quad\text{for each fixed }i,\\
 \mathbb E_o\tau/T\to A,\qquad
 \ell/S\to \sqrt{2A/(1+H(\rho))}.
\end{gathered}
 \tag{23}
$$
Along this further subsequence the core cover time divided by $T$, jointly with the index of its last vertex, converges in distribution to $(X,I)$ of the minimizing list. For every fixed $0<a<1$, on the original sequence the number of vertices of degree at most $an$ is at most $n^{a+o(1)}$. In particular the core edge density tends to one. This statement does not assume uniqueness of the minimizing list.

### Retaining information when conditioning on the first jumps

Take a subsequence on which $A_n\to A_0$, $h_n\to h_{\infty}$ in the notation of Section 4. By (18), (22) we have $A_0(1+h_{\infty})=J$ and $A_0>0$. Extract limits $\rho_i$ of the ordered probabilities at every fixed index. They sum to one because, with $\psi_g(u)=\int_0^u e^{-gv}\,dv$,
$$
 \sum_{i>k}w_{z_i}\le \frac{F_g(w)}{\psi_g(\log k)},\qquad k\ge2 .
 \tag{24}
$$
Indeed every term in that tail has mass at most $1/k$. The upper limit of the bound tends to zero as $k\to\infty$. Hence convergence holds in total variation and $H(\rho)\le h_{\infty}$ by Fatou's lemma on the terms of (7).

We use the two-jump prefix $e$ from Lemma 2. Write $A_e=\mathbb E\tau_e/T$ for its normalized conditional mean. We claim
$$
 \mathbb E_e\|w^{(e)}-w\|_2^2\to0 .
 \tag{25}
$$
Fix $0<\gamma<1$. By (17) and its conditional proof applied to $s=1+\gamma$, the concavity comparison there gives
$$
 A_n\left(1+\sum_e a_e F_\gamma(w^{(e)})\right)
 \ge I_{1+\gamma}/\gamma-o(1).
 \tag{26}
$$
Indeed the Cauchy–Schwarz lower bound still holds before using concavity, and the conditional comparison is uniform over typical prefixes. The second derivative of $u^{1+\gamma}/\gamma$ is $(1+\gamma)u^{\gamma-1}\ge1$ on $(0,1]$. Thus
$$
 \tfrac12\sum_e a_e\|w^{(e)}-w\|_2^2
 \le F_\gamma(w)-\sum_e a_e F_\gamma(w^{(e)}).
$$
Eventually $F_\gamma(w)\le h_n$. By (22), (26) the upper limit of the left side is at most $(J-I_{1+\gamma}/\gamma)/A_0$. Let $\gamma$ tend to zero and use R(101). This proves (25).

Given any deterministic sequence of typical prefixes for which $\|w^{(e)}-w\|_2\to0$, we have $\liminf A_e\ge A_0$. In proving this we can pass to a subsequence with $A_e$ bounded. The conditional probabilities converge to $\rho$ in total variation by coordinate convergence and (24) for $w$. In particular for fixed $\gamma>0$ we have $F_\gamma(w^{(e)})\to F_\gamma(\rho)$. The conditional comparison gives
$$
 (\liminf A_e)(1+F_\gamma(\rho))\ge I_{1+\gamma}/\gamma .
$$
Letting $\gamma\downarrow0$ yields the claim since $H(\rho)\le h_{\infty}$. Therefore by (25), $A_e\ge A_0-o_{\mathbb P}(1)$ in the sense that its negative deviation vanishes in probability. Since $\mathbb E_e A_e\le A_n$ and $A_e\ge0$, it follows that $A_e\to A_0$ in probability and in mean absolute deviation. The time spent before completing the prefix has expectation $o(T)$.

### A single class and the limiting rates

Now fix typical prefixes as in the preceding argument with $A_e\to A_0$. Extract the class partition of R, Section 5, on a further subsequence. Its geometry can be fixed independently of the prefixes, by first choosing the representatives as there and extracting the pairwise resistance limits. We show it has only one class.

Indeed for fixed $0<\gamma\le0.005$, the lower bound in R, Section 13 on models with two or more classes, divided by $\gamma$, is at least $10.43375$. If there were several classes, applying that bound in the conditional comparison, and letting the retained mass threshold decrease to zero for this fixed $\gamma$, would give
$$
 A_0(1+F_\gamma(\rho))\ge10.43375.
$$
But $A_0(1+F_\gamma(\rho))\le J<10.43375$. Thus there is one class.

For each $i$ with $\rho_i>0$ the vertex $z_i$ is eventually unmarked in the chosen prefix, since otherwise its conditional last probability would vanish. By R(40), its rate $T\deg_B z_i/n$ has a positive lower bound and a finite upper bound depending on $i$. Indeed at most $O(n^{9/10})=o(n/T)$ neighbors can lie outside the typical class. Extract limits $t_i$ simultaneously on the positive coordinates. For each finite initial segment of these rates, the conditional comparison R(41)–(42) now gives
$$
 \mathbb E\max(1,X_1,\ldots,X_k)\le A_0,\qquad
 \Pr(X_i>\max(1,\max_{j\ne i,\ j\le k}X_j))\ge\rho_i \quad(i\le k).
 \tag{27}
$$
The comparison holds with any fixed finite list of positive limiting masses. The one class can have no move to another class, and the separate marks have independent exponential first arrivals of rates $t_i$. Their rates depend only on the chosen graph sequence and labels, not the prefix.

Letting the segments increase, the expectations converge by monotonicity. The events that index $i$ wins decrease to the event that $X_i>1$ and it beats every other label, with ties of probability zero. Their limiting probabilities sum to at least one by (24) and (27), so they equal $\rho_i$ and the maximum is almost surely attained above one. The list must be infinite, since a finite list could all arrive before one. It is admissible, and
$$
 J\le \mathbb E[X]\,(1+H(\rho))
    \le A_0(1+h_{\infty})=J.
$$
Consequently $A=A_0$, $H(\rho)=h_{\infty}$ and the list minimizes (3). This proves (23) by (22).


### Cover time and winning index

Use the same conditional starts. For any fixed $i\le k$ and $u>0$ we have
$$
 \limsup\Pr(\tau_e/T\le u,\ z_i\text{ last}\mid e)
 \le\Pr(X_i\le u,\ X_i>1,\ X_i>X_j\ \text{for }1\le j\le k,\ j\ne i).
 \tag{28}
$$
Indeed in the coupling of R, Section 6 on a fixed horizon, if the actual last vertex is $z_i$, its first mark in the trace must be last among the retained marks and must occur after the relaxed class requirement $1-\xi$, with probability of exceptions tending to zero. Its trace time is at most the full time. Use continuity of the limiting exponential clocks at $u$ and let $\xi\downarrow0$. The bound for the complementary time interval $(u,\infty)$ holds as well. To see it, first restrict to $\tau_e\le K_0T$, at cost $O(1/K_0)$ by the mean bound. Up to this horizon the elapsed time differs from the typical trace time by $o_{\mathbb P}(T)$ by the first-jump density estimate in R, Section 5. This includes the final portion of a trace excursion. Use the coupling for the interval with arbitrarily small slack at $u$ and send $K_0$ to infinity.

Now let $k\to\infty$. The two bounds sum to $\rho_i$ and the actual winning probability tends to $\rho_i$, so both bounds are attained in the limit. Summing with the tightness of the index law proves the conditional convergence. It holds along every deterministic choice of typical prefixes with the two required convergences, since the extracted rate limits and the one class are common to them. By (25) and the mean comparison, such bounds therefore hold in probability over the random prefixes. Averaging and adding back their negligible elapsed time proves the joint claim.

### The low-degree count

An admissible minimizing list has $\operatorname{ess\,inf} X=1$. If its maximum were bounded below by a constant strictly above one, multiplying all rates by a suitable constant greater than one would keep the list admissible, preserve its winners and lower its mean. Thus
$$
 \mathbb E\max(1+\xi,X)>A\qquad(\xi>0).
 \tag{29}
$$
Suppose at least $n^\beta$ vertices have degree at most $an$ along a subsequence, for constants $0<a<\beta<1$. Make all the preceding extractions and take a deterministic typical prefix with $A_e\to A$ and the conditional convergence just proved. The core contains at least $n^\beta/2$ vertices of this degree bound outside the initial marks. Let $R$ be their set.

Use independent unit-rate proposal clocks for these targets, each running in the time spent at the target's neighbors. Choose $a<a'<\beta$ and $\xi>0$ with $(1+\xi)a<a'$. Among the targets let $R_+$ be those whose first thresholds exceed $a'T$. Independently across targets this has probability $n^{-a'}$, with expected count at least $n^{\beta-a'}/2$. Binomial concentration and a union bound over all vertices give, with probability tending to one,
$$
 |R_+|>0,\qquad
 \sup_v\left|\frac{|N_B(v)\cap R_+|}{|R_+|}
             -\frac{|N_B(v)\cap R|}{|R|}\right|=o(1).
$$
For instance take errors in the raw counts of at most the two-thirds power of the expected total. This uniform estimate holds along the actual walk even though it depends on the same clocks.

Integrate the deterministic second fraction on that trajectory up to time $(1+\xi)T$. On the single typical class the sum of its values is at most $an$, by summing degrees on $R$. By R(39) and negligible time outside the class, the integral is at most $((1+\xi)a+o_{\mathbb P}(1))T$. The same bound holds for the first fraction, which would require an integral at least $a'T$ for coverage by this time. Thus with probability tending to one $\tau_e/T>1+\xi$, contrary to (29) and the conditional convergence to $X$. This proves the degree count on the original sequence by the subsequence argument. The edge density conclusion follows by letting $a\uparrow1$. $\square$

## 9. Rare outcomes and the small degrees

Keep the notation and the extracted subsequence of Theorem 3. Write $i$ for the rank of the core vertex $z_i$. Put
$$
 a_i=\mathbb E[X\mathbf1_{\{I=i\}}],\qquad \sum_i a_i=A.
$$
**Corollary 4.** Pad finite rows by zeros. For every fixed $d>0$, uniformly over core vertices $x$ with $\deg_B x\ge dn$,
$$
 \sum_i\left|\frac{n\ell}{T}P_{x z_i}-a_i\right|\longrightarrow0 .\tag{30}
$$
Thus on the rare event of finishing away from the tip, the limiting rank distribution for such starts is $a_i/A$. It weights the winning index by the duration of the cover. This law has finite entropy. Indeed, conditional on $I=i$, the random variable $M_i=\sup_{j\ne i}X_j$ has its law tilted by the decreasing function $e^{-t_i M_i}$. The exponential residual then gives $\mathbb E[X\mid I=i]\le\mathbb E M_i+1/t_i\le2A$, so $a_i/A\le2\rho_i$. This proves finiteness for the limiting law. We make no assertion of convergence of the conditional entropies.

### Summing over core starts

Take two independent core walks $U,V$ from $o$. Write $L(t)$ for the occupation of $o$ by $U$ through time $t$ and $\tau_U$ for its cover time. If $\tau_U>t$, mark all vertices visited by $U$ through $t$, then finish coverage using $V$. Call the last vertex under this rule $Z_t$.

From a core start $x$ the non-tip terminal probabilities are expectations of $1-e^{-L_o(\tau)/\ell}$ times the indicator of the corresponding core winner, as in (U8) on any pendant graph. Integrate the derivative of the discount along root occupation. Before the cover this gives the measure $e^{-L_o(t)/\ell}\mathbf1_{\{U^{(x)}_t=o\}}dt/\ell$ for a core walk $U^{(x)}$ from $x$. Only paths at $o$ at integration time $t$ contribute. Reversing the path before $t$ under counting measure, and keeping the independent future, gives
$$
 \ell\sum_{x\in B}P_{xz}
 =\int_0^\infty
 \mathbb E\left[e^{-L(t)/\ell}\mathbf1_{\{\tau_U>t,\ Z_t=z\}}\right]dt .\tag{31}
$$
The reversed prefix has the same visited set and hence the same condition of incomplete coverage.

Fix $i$ and $r>0$, put $t=rT$, and let $\sigma$ be the first time $V$ visits $U_t$. Then $\sigma=o_{\mathbb P}(T)$. Indeed $U_t$ is typical with probability tending to one. Condition on the first two jumps and the three holding times up to the third departure. These holding times have bounded mean. The second destination is typical with probability tending to one by Section 3. From it the third jump gives a law of maximum atom at most $1/(\epsilon n)$, a bound preserved under the symmetric core semigroup until time $t$. The same holds for the second vertex after departure from $o$ in $V$. The one limiting class has resistance diameter $o(T/n)$, so travel between typical vertices has mean $o(T)$ uniformly.

The probability that $V$ visits $z_i$ through $\sigma$ tends to zero. This vertex is marked in the two-jump prefix with vanishing probability by (25) and $w_{z_i}\to\rho_i>0$, since a marked label has zero conditional winning probability. After a typical prefix the probability of a hit in the next $\delta T$ is bounded by $(1+\delta T\deg_B z_i)/(\epsilon n)=O_i(\delta)+o(1)$, as before R(37). Use $\Pr(\sigma>\delta T)=o(1)$ and then send $\delta$ to zero.

Follow $U$ to $t$ and continue at $U_t$ with the part of $V$ after $\sigma$. This is an ordinary core walk from $o$ by the strong Markov property conditional on $U$. If it covers after $t$ with last vertex $z_i$, and $V$ has avoided $z_i$ through $\sigma$, then $Z_t=z_i$. Adding the extra marks from $V$ before $\sigma$ cannot change that winner. On $\{\tau_U>t\}$ the cost of omitting the discount in the integral is at most $\mathbb E[1-e^{-L(\tau_U)/\ell}]=q_o=o(1)$. Thus by the joint convergence in Theorem 3 the integrand for $z_i$ has lower limit at least $\Pr(X>r,I=i)$.

Fatou's lemma after $t=rT$ gives $\liminf(\ell/T)\sum_{x\in B}P_{xz_i}\ge a_i$. The total over $i$ tends to $A$ by (15), (23) and $q_o=o(1)$. Consequently the aggregated vectors converge in $\ell^1$.

### High degrees

For $x\in B$ let $p_x$ now stand for its vector on the non-tip outcomes and $\bar p_x$ for the average of those vectors over its neighbors in the whole graph. By the first-step comparison, $p_x(z)\ge\bar p_x(z)$ for $z\ne x$ and $q_x\le\sum_z\bar p_x(z)$. The latter inequality follows by using the same comparison for the tip probability.

Whenever $\deg_B x/n\to1$, the vector $(n\ell/T)\bar p_x$ tends in $\ell^1$ to $(a_i)$. Indeed the aggregated sum just computed loses at most $o(n)$ terms bounded in norm by $O(T/(nS))$ by (16), apart from $o$ itself with $q_o=o(1)$. At $o$ the additional path neighbor has $q=q_o+c=o(1)$. All these errors vanish on multiplication by $\ell/T$. Since $x\ne z_i$ eventually for each fixed $i$ by (23), the coordinate lower bounds and total upper bound give the same convergence for $(n\ell/T)p_x$.

The density conclusion of Theorem 3 supplies a set of $n-o(n)$ nonroot vertices of degrees uniformly $(1-o(1))n$. The last convergence is uniform over this set by the sequential criterion. For any vertex of degree at least $dn$, all but a vanishing fraction of its neighbors are in this set. The same exceptional-mass estimates show that its scaled neighbor average converges as well. Repeating the coordinate comparison proves (30). $\square$

### No additional vertices of bounded degree rate away from the root

**Corollary 5.** For every fixed $C>0$ there exists a finite $k$ such that eventually
$$
 \{z\in B\setminus\{o\}:T\deg_B z/n\le C\}\subseteq \{z_1,\ldots,z_k\}.
$$
Otherwise select an extra vertex of diverging rank on a further subsequence and extract its rate limit $0<t\le C$ by (16). The two-jump prefix avoids it with probability at least $1/2-o(1)$ by the proof of (16). Choose deterministic typical prefixes avoiding it with $A_e\to A$ and $\|w^{(e)}-w\|_2\to0$. Retain this extra vertex along with any fixed initial segment of positive coordinates in the one-class trace comparison. R(40) is already supplied by its degree bounds. R(41) requires only direct-hit recording, boundedly many retained vertices and these rate bounds, so it yields
$$
 A\ge\mathbb E\max(1,X_1,\ldots,X_j,Y)
$$
for every fixed $j$, where $Y$ is an independent exponential of rate $t$. Indeed through time $K_0 T$ the expected number of indirect jumps from atypical sites into the $j+1$ retained labels is $o(1)$, by the bound $1/(\epsilon n)$ on each atom after a typical prefix and the $O(n^{9/10})$ exceptional sites. Sending $j\to\infty$ gives $A\ge\mathbb E\max(X,Y)>A$, a contradiction since the increase equals $\mathbb E[e^{-tX}]/t$. In particular at any $C$ unequal to a limiting rate, the count on the left converges to $\#\{i:t_i\le C\}$. This count is finite as infinitely many independent exponentials of rates bounded above would have infinite supremum. $\square$

## 10. Finite checks

Three programs use exact rational arithmetic. Run them from the directory containing this paper with Python 3.

* [Core occupations](check_shannon_core.py) solves the walk on visited sets before cover, with and without killing at the attachment point. On all 771 connected labelled graphs of orders two through five it tests occupation reversal, resistance bounds and the inequalities for every nonempty subset at two killing rates. The [transcript](check_shannon_core.txt) records 46,338 subset comparisons.
* [Clique constructions](check_shannon_upper.py) compares occupations against terminal distributions, checks the estimates for the clique and verifies the linear interpolation along every path in 36 examples. See the [transcript](check_shannon_upper.txt).
* [The two-walk identity](check_shannon_rare.py) propagates the killed process forward through the marked sets of the core, then compares (31) with the backward recursion on the entire graph including its path. This gives 498 equalities and 2,442 first-step comparisons on 129 examples. See the [transcript](check_shannon_rare.txt).

These tests check finite identities and bounds. The limiting arguments use the estimates in the proof.
