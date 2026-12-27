# Splitting the hub under uniform leaf deletion

This continues [the all-spider minimum](arbitrary.md) and [the local limit for unequal arms](profile.md). It extends the sharp minimum to a class of trees with several branching vertices. Throughout, $D_k$ is the probability that two independent survivors are at distance less than $k$.

## 14. Replacing the hub by a bounded tree

Take a tree $K$ with at most $b$ vertices for a fixed $b$. Attach $r\ge3$ disjoint paths of arbitrary positive lengths $l_i$, each by one endpoint at a specified vertex $v_i$ of $K$. Denote the resulting tree by $T$ and the spider obtained by contracting $K$ by $T^0$. Assume that every leaf of a nonsingleton $K$ receives at least one arm. Throughout this extension $N=\sum_i l_i$ counts edges of $T^0$. The actual number of edges in $T$ differs by at most $b-1$, so this convention changes the asymptotic scales by factors $1+o(1)$.

Use $A,B,L,R,t_*,V$ of Section 1 and $z,a_i,\beta=b_z$ of Section 11 for the contracted spider. In particular $1\le k=o(\sqrt N)$, and $a_i$ are the individual Poisson tails at the unique threshold at which their sum is one. Let $\mu$ be the probability measure on $K$ putting mass $a_i$ at $v_i$, added over arms.

For four independent samples $x_1,\ldots,x_4$ from $\mu$, write $d_{ij}=d_K(x_i,x_j)$. Define $J_4$ to be half the range of the three numbers
$$
d_{12}+d_{34},\qquad d_{13}+d_{24},\qquad d_{14}+d_{23}.
$$
This is the integer length of the middle segment in the connecting tree, zero when all three sums agree. Put $B_j=2j^2-2j+1$ for $j\ge1$ and $B_0=0$, so $B=B_k$.

**Theorem 3.** We have $D_k(T)=O(V)$ if and only if $D_k(T^0)=O(V)$. In this regime
$$
D_k(T)=D_k(T^0)+\beta^2\mathbb E\,\Psi_k(J_4)+o(V),
\quad
\Psi_k(h)=\frac{2Ah-B+B_{(k-h)_+}}{3}.
\tag{33}
$$
Here $\Psi_k(0)=0$, $\Psi_k(h)=2h^2/3$ for $0<h<k$, and $\Psi_k(h)=(2Ah-B)/3>0$ for $h\ge k$.

Consequently the sharp asymptotic minimum is still $V$ for this class, including any prescribed fixed $K$ with free placement of the arms. Near equality is equivalent to
$$
z\sim t_*,\qquad R\sum_i a_i^2\to1,\qquad
(1-\max_{v\in K}\mu(v))/k\to0.
\tag{34}
$$
In particular, at a fixed distance threshold an asymptotically optimal sequence must place almost all the Poisson tail mass at one vertex. If $k\to\infty$ the third condition is automatic.

**Example.** Split the hub into two adjacent vertices receiving masses $p,1-p$. Then $J_4=1$ exactly for a two-two split of the samples, with probability $6p^2(1-p)^2$. For collisions the extra term is $2\beta^2p^2(1-p)^2$. If the original spider is asymptotically optimal and $p\to1/2$, the new collision probability divided by the old one tends to $25/24$.

### Clocks and contraction

Give each vertex an independent rate-one exponential waiting time which starts when it becomes a leaf. Stop when one vertex remains. Memorylessness gives exactly the uniform deletion rule. Viewed from a vertex $v$ held in place, a neighboring branch disappears after the maximum of the disappearance times of its subbranches plus the waiting time of its root, with an empty maximum equal to zero. This follows by induction from the leaves. In particular the last two incoming branch times at $v$ determine survival there. With at least two incoming branches, $v$ survives exactly when their largest and second largest times differ by less than its own waiting time. Indeed the second largest time is when $v$ would become a leaf.

Write $T_i$ for the time to remove arm $i$ with its attachment held in place. These are the independent completion times of Section 2. With $v\in K$ held, arm $i$ sends the time
$$
T_i+\xi_i(v),\qquad
\xi_i(v)=\sum_{w\in[v_i,v]\setminus\{v\}} E_w,
\tag{35}
$$
where $E_w$ are the core waiting times and $[v_i,v]$ is the path in $K$. In each incoming direction take the maximum over all arms in that direction. An arm attached at $v$ is a separate direction. This follows from the branch recursion and the assumption on the leaves of $K$.

For positive depths on arm $i$, hold $v_i$ and write
$$
M_i'=\max_{j\ne i}(T_j+\xi_j(v_i)),\qquad
M_i=\max_{j\ne i}T_j.
$$
Survival on that open arm requires $T_i>M_i'$. Otherwise the whole arm is already gone before its attachment can be a leaf on its side. On $T_i>M_i'$ the remaining tree at $M_i'$ is a path from $v_i$ into arm $i$, with residual length $d$ given by $l_i$ minus the count of its Poisson process at $M_i'$. The final depth has law $\operatorname{Bin}(d,1/2)$.

We first transfer the rough bound from $T$ to $T^0$. On $T_i>M_i$, condition on the other arm times and the count on arm $i$ up to $M_i$. Given the core clocks apart from $E_{v_i}$, the chance of no ring on arm $i$ until $M_i'$ is $e^{-(M_i'-M_i)}$. Averaging over those clocks gives at least $2^{-b}$ since $M_i'-M_i\le\sum_{w\ne v_i} E_w$ with the sum over $K$. With no such ring the residual length is unchanged. The unused waiting time at $v_i$ is independent. The events for distinct winning labels are disjoint. Thus the law of the survivor projected from $T$ to $T^0$ dominates $2^{-b}$ times the spider law at every vertex, including the hub.

Put $k'=\max(1,k-b+1)$. For $k>b$ the distance in $T$ exceeds the projected distance by at most $b-1$. For $k\le b$, use coincidence and Cauchy–Schwarz in the fiber of the hub, which has at most $b$ vertices. This proves
$$
D_k(T)\ge 2^{-2b} D_{k'}(T^0)/b.
\tag{36}
$$
The quantities $R,V,t_*$ for $k'$ are comparable to those for $k$ since $1\le k/k'\le b$. The numbers $z,a_i$ do not depend on the distance threshold. The first equivalence in (21) therefore implies $D_k(T^0)=O(V)$ whenever $D_k(T)=O(V)$.

## 15. The survivor distribution on the core

Now assume $D_k(T^0)=O(V)$. Use $H,s_-,u_i$ from Section 11 and put $w=(\log R)^2$. We have $\beta w=o(1)$. The following exceptional events have combined probability $o(V)$.

* The sum of core waiting times exceeds $w$.
* The second largest unshifted time $S$ is below $s_-+2w$.
* An arm outside $H$ has $T_i\ge s_-$.

For the first use $2^b e^{-w/2}$ by the exponential moment at $1/2$. The second follows from the estimate before (23) since the expected number still unfinished at $s_-+2w$ is at least $R^{1/24}e^{-\beta w/3}$ by integrating the hazard lower bound up to $z$. The last is (23).

For positive depths the joint masses (28) still hold on $i\in H$ up to discarding total mass $o(V)$. Indeed in (27) replace $M_i$ inside the Poisson mass by $M_i'$ while keeping $M_i\ge s_-$ and restricting the core clocks other than $E_{v_i}$ to have sum at most $w$. The replacement is a nonnegative shift of at most $w$. It has size $o(1)$ in the rescaled time, so (24) is unchanged to relative error $o(1)$ on bounded windows. The bounds (26) and the geometric bound in (27) still apply since all the relevant masses decrease for $s\ge s_-$. The truncations remove only exceptional events, because on $T_i>M_i'$ we have $S=M_i$ and $I=i$. This proves the assertion by the same binomial thinning. In particular the same-arm positive-depth contribution is exactly the second term in (29) up to $o(V)$.

For $v\in K$ set
$$
c_v=1-\sum_{C\text{ component of }K-v}\mu(C)^2
=\Pr(v\in[x_1,x_2]).
$$
We claim that, again up to discarding total mass $o(V)$, the survivor mass at $v$ is
$$
\beta(c_v+o(1)).
\tag{37}
$$
This is an additive estimate within the parentheses even for $c_v$ tending to zero.

### Two incoming directions

Condition on the core clocks other than $E_v$, restricting their sum to be at most $w$. Write $\xi_i=\xi_i(v)$ and $f_i=P_{l_i-1}$. For the largest and second largest incoming directions take their maximizing labels $i,j$ respectively, necessarily in distinct directions. Write their shifted times as $s+d,s$ with $d>0$. The conditional contribution to survival at $v$ has density in $s,d$
$$
e^{-d} f_i(s+d-\xi_i) f_j(s-\xi_j)\,\mathcal P_{ij}(s,d).
\tag{38}
$$
Here $e^{-d}$ is the probability $E_v>d$. Extend each completion-time density and distribution function by zero at negative times. The product $\mathcal P_{ij}$ runs over $h\ne i,j$. Its factor is $1-Q_{l_h}(s+d-\xi_h)$ for arms in the direction of $i$ and $1-Q_{l_h}(s-\xi_h)$ for every other arm. This directly enforces both maximizing labels, even when the two largest individual shifted times come from the same direction.

Restrict to $i,j\in H$, $s\ge s_-$ and $0<d\le w$. This loses at most $o(V)$ in total mass. Off the exceptional events the largest shifted time is at least $s_-+2w$, survival requires $d\le E_v\le w$, and both unshifted times are at least $s_-$. Write $y=\beta(s-z)$. For bounded $y,d$, (23)–(25) and $\beta w=o(1)$ give
$$
\mathcal P_{ij}(s,d)=\exp(-e^{-y})+o(1)
$$
uniformly. The densities divided by $\beta a_i,\beta a_j$ tend uniformly to $u_i e^{-u_i y},u_j e^{-u_j y}$ in the sense of differences tending to zero. By (25) we can replace both $u$'s by one after summing with weights $a_i a_j$. The total weight of ordered pairs in distinct directions is $c_v-\sum_{i:v_i=v}a_i^2=c_v+o(1)$, up to (23).

For clarity, after dividing out $\beta a_i a_j$ and changing variables to $y,d$, there is an integrable bound independent of the clocks in the truncation. The logarithmic derivatives of the two densities are at most $-\beta/6$ on $[s_--w,\infty)$ and have magnitude at most $5\beta$ up to $z$ there, by $1/3\le u_i,u_j\le4$. For $y\ge0$ use $C e^{-d-y/3}$. For $y<0$ the two density ratios cost at most $C e^{10|y|}$. Each product factor is at most $1-Q_{l_h}(s+w)$. For $y\le-1$ integration of the hazard lower bound gives
$$
\mathcal P_{ij}\le \exp\left(-(1-a_i-a_j)\exp((|y|-\beta w)/6)\right).
$$
This supplies an integrable bound on the left as well, together with $e^{-d}$. Thus the resulting mass divided by $\beta$ is
$$
c_v\int_0^\infty e^{-d}\,dd
\int_{\mathbb R}e^{-2y}\exp(-e^{-y})\,dy+o(1)=c_v+o(1).
$$
Averaging the core clocks proves (37). The truncations above use $o(V)$ for errors in probabilities of events, so the argument also works when $\beta$ is much smaller than $V$.

## 16. A four-point calculation

It remains to count close pairs other than pairs on the same open arm. On positive depths $1\le j<k$ the total mass of the arms attached at $v$ is $2\beta(\mu(v)+o(1))$, uniformly, by (25), (28) and $k\beta=o(1)$. Here and below the discarded events cost $o(V)$ in the final probability. Together with (37), this describes the relevant masses to additive error $o(\beta)$ per vertex of $K$ and per aggregated depth. At most $O_b(k^2)$ depth and attachment pairs are relevant, so the net error is $o(k^2\beta^2)=o(V)$. In the count using depth sums, accidentally including the same open arm costs only $O(k^2\beta^2\sum a_i^2)=o(V)$.

There is a convenient way to evaluate this count. Independently mark four points $x_i$ as above. At each sample add a distinct infinite ray, even at repeated locations. Take the doubly infinite path between rays one and two and the one between rays three and four. The expected number of times the first path visits a core vertex $v$ is $c_v$. At each positive depth its expected number of vertices over $v$ is $2\mu(v)$. The locations for the two paths are independent. Thus the remaining contribution divided by $\beta^2$ is the expected number of ordered pairs at distance less than $k$, one vertex on each path, up to $o(V)/\beta^2$.

For a fixed placement the minimal tree connecting the four rays has either one four-way junction or two three-way junctions joined by a segment of length $h$. Suppress degree-two vertices while retaining lengths. The three distance sums show $h=J_4$, since pairing the rays on their own sides avoids the segment and each other pairing crosses it twice. Take $h=0$ in the four-way case. By exchangeability average over the three pairings.

* For the pairing that stays on the two sides the distance between path points is $h$ plus their distances from the respective junctions. Counting on the two lines gives $B_{(k-h)_+}$.
* For either crossing pairing the lines share a segment of $h$ edges. Each of its $h+1$ vertices contributes $A$ partners. On the two outside rays of the first line a vertex $j$ steps beyond the segment contributes $2(k-j)-1$ partners when $1\le j<k$. The count is $(h+1)A+2(k-1)^2=B+hA$.

The mean is $B+\Psi_k(h)$. Adding back the same-arm contribution and comparing with (29) proves (33). Since $h\le b-1$ the correction is $O_b(\beta^2)=O_b(V)$, completing both directions of the order bound.

By (21) and nonnegativity of $\Psi_k$, near equality requires the first two conditions of (34). Then $\beta^2/V\sim1/(3B)$ by (2). If $k\to\infty$ the correction is negligible. For bounded $k$, its vanishing in units of $V$ is equivalent to $\Pr(J_4>0)\to0$. This in turn is equivalent to $\max_v\mu(v)\to1$. Indeed if two vertices carry masses bounded away from zero there is a positive probability of sampling each exactly twice, and the number of vertices is bounded. The converse follows by taking all four samples at the same vertex. Applying this argument to subsequences proves (34). To attain the bound, use $r\sim R$ balanced arms, put one at each leaf of $K$ and all remaining arms at a single vertex. The bounded number of exceptions has total mass $o(1)$ by (21).

The argument allows an arbitrary fixed bound on the number of core vertices. It does not provide a lower bound of this order for unrestricted trees.
