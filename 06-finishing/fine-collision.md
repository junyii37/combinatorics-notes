# Beyond the leading term for two last discoveries

**Research draft for independent review.** Run two independent simple random walks from the same uniformly chosen vertex of a connected simple graph $G$ on $n$ vertices. Each stops on covering the graph, counting its starting point at time zero. Let $h(G)$ be the probability of identical stopping vertices. We refine the [leading-term and stability theorem](collision.md). Throughout, all logarithms are natural and
$$
 T=\log n,\qquad H_n=\sum_{j=1}^n\frac1j .
$$

## 1. Integer lengths and the first correction

**Theorem 1.** Over all connected simple graphs on $n$ vertices,
$$
 \min_G n(1-h(G))=
 \min_{k\in\mathbb Z_{\ge1}}\left\{
 \frac{2k}{3}+\frac12+\frac{2H_n-1/6}{k}\right\}
 +O(n^{-1/100}).
 \tag{1}
$$
Writing $b_n=\sqrt{3H_n-1/4}$ and $\|b_n\|_{\mathbb Z}$ for its distance to the nearest integer, we obtain in particular
$$
 \min_G n(1-h(G))
 =\frac43 b_n+\frac12+
 \frac{2\|b_n\|_{\mathbb Z}^2}{3b_n}+O(1/\log n).
 \tag{2}
$$
The $1/2$ term precedes the oscillation due to the integer path length. For all large $n$ each exact maximizer of $h$ has a pendant path from its most probable final vertex to the first branching vertex. Its length is either $\lfloor b_n\rfloor$ or $\lceil b_n\rceil$. The branching vertex has at least $n^{1/200}$ neighbors outside the path.

The construction for the upper bound on the minimum is once again a clique with a path attached. These estimates leave open whether this construction is exactly extremal. The error in (1) is much smaller than any fixed negative power of $\log n$, but it need not be smaller than the difference between close competitors.

### Other powers and prediction

Write $P_{xz}$ for the probability of ending at $z$ when starting from $x$. For fixed real $s\ge2$, let
$$
 h_s=\frac1n\sum_{x,z}P_{xz}^{\,s}.
$$
In particular $h=h_2$. Define the prediction accuracies with and without knowledge of the starting point by
$$
 g=\frac1n\sum_x\max_zP_{xz},\qquad
 b=\max_z\frac1n\sum_xP_{xz}.
$$
For $s=1$ or $s\ge2$ put
$$
 F_{n,s}(k)=k+1-\sum_{j=1}^k(j/k)^s+\frac{sH_n}k,
 \qquad M_{n,s}=\min_{k\in\mathbb Z_{\ge1}}F_{n,s}(k).
 \tag{3}
$$

**Theorem 2.** For fixed $s\ge2$,
$$
 \min_G n(1-h_s)=M_{n,s}+O_s(n^{-1/100}).
 \tag{4}
$$
For the two prediction problems,
$$
 \begin{aligned}
 \min_G n(1-b)&=M_{n,1}+O(n^{-1/100}),\\
 \min_G n(1-g)&=M_{n,1}+O\big(e^{-\sqrt T/200}\big).
 \end{aligned}
 \tag{5}
$$
For each maximizing graph the proportion of vertices of degree at most $a n$, for any fixed $0<a<1$, tends to zero. In fact their number is at most $n^{(1+a)/2+o(1)}$.

We prove the claims together. The proof uses a large set of vertices joined by many common neighbors. We estimate both the time to cover that set and the additional cost of a substantial probability of finishing elsewhere. The latter offsets any benefit from concentration on a second likely stopping point. A concavity argument then replaces the effective length of the pendant path by an integer.

## 2. Construction and input from the leading theorem

Integration by the composite trapezoidal rule gives
$$
 F_{n,s}(k)=\frac{s}{s+1}k+\frac12+\frac{sH_n}k+O_s(1/k),
 \tag{6}
$$
since $t^s$ has bounded second derivative on $[0,1]$ for the exponents in use. The formula is exact for $s=1$ without the error term. Every minimizing $k$ is asymptotic to $\sqrt{(s+1)T}$, by first comparing with a nearest integer to this value and then using the strict minimum of the two leading terms after scaling by $\sqrt T$.

Take a clique of order $m=n-k$ and attach a path of length $k$ at its vertex $o$, with leaf $y$. Write $p_x=P_{xy}$ and $q_x=1-p_x$. By [Section 2 of the leading proof](collision.md#2-the-example),
$$
 \sum_{x\in K_m} q_x\le H_{m-1}/k,\qquad q_o=O(T/(nk)).
$$
On the path at distance $j$ from $y$, the probability of finishing at $y$ is $jp_o/k$. Keeping just the column of $y$, and using $1-p^s\le s(1-p)$ on the clique, gives
$$
 n(1-h_s)\le F_{n,s}(k)+O_s(T/n)
$$
for $s\ge2$. For $s=1$ the same bound holds for $n(1-b)$ and hence $n(1-g)$. This proves the required upper estimates.

In all the remaining arguments take a sequence of exact optimizers for any one of the scores in (4) and (5). We use $s=1$ for both prediction problems. The starting input is the [leading theorem and its proof](collision.md#7-matching-the-two-costs). The optimal loss is asymptotic to $2s\sqrt{T/(s+1)}$ after multiplication by $n$. There is a path
$$
 y=v_0,v_1,\ldots,v_l=o,\qquad l\sim\sqrt{(s+1)T},
$$
with $y$ a leaf, internal vertices of degree two and $o$ of degree at least three. Put $B=V\setminus\{v_0,\ldots,v_l\}$, $W=N(o)\cap B$ and $d=|W|\ge2$. Keep $p_x=P_{xy}$ and $q_x=1-p_x$. The other inputs from (16), (21), (27)–(29) and Section 9 of the leading proof are
$$
 \begin{gathered}
 c=p_{v_1}\sim1/l,\qquad p_{v_j}=jc,\qquad
 \sum_{x\in V}q_x=O(\sqrt T),\\
 \max_{x,z:\ z\ne y}P_{xz}=o(1).
 \end{gathered}
 \tag{7}
$$
In particular $q_o=o(1)$ and $q_i\le q_o$ on $B$ by restarting upon reaching $o$ before $y$. For the fixed prediction score the maximizing column must be $y$ for large orders.


## 3. A uniform estimate away from the path

We work with rate one on each incident edge, so the sequence of visited vertices is ordinary simple random walk. Write $R_{uv}$ for effective resistance with unit edge conductances. Set $\eta=n^{-1/4}$. We claim
$$
 \max_{i\in B}q_i=O(c\eta).
 \tag{8}
$$

Choose $a\in B$ with $q_a=O(\sqrt T/n)$ using (7). By (8) and (17) of the leading proof, for every $i\ne y$,
$$
 R_{iy}\le 1/c,\qquad R_{ia}\le(q_i+q_a)/c .
$$
These bounds use only the first-hit comparison with $p$ and the Green identity. Thus $\sum_{i\in V}R_{ia}=O(T)$. Every vertex $v$ at resistance at least $\eta/4$ from $a$ has degree $O(T/\eta)$. Indeed there are only $O(T/\eta)$ vertices at resistance at least $\eta/16$ from $a$. At all other vertices the voltage with boundary values one at $v$ and zero at $a$ is at most $1/2$ by the energy inequality (4) of the leading proof. Every edge from $v$ to such a vertex costs at least $1/4$ of energy, and the total energy is $1/R_{va}\le4/\eta$.

Suppose some $i\in B$ has $R_{ia}\ge\eta$. Let $f(v)=\Pr_v(\tau_a<\tau_i)$, where $\tau_j$ denotes first hitting time. From $y$ one must pass through $o$ to reach either target. Symmetry of the Green function killed at $i$ gives
$$
 f(o)=f(y)=\frac{R_{iy}}{R_{ia}}\Pr_a(\tau_y<\tau_i)
 \le \frac{q_a}{c\eta}=O(T/(n\eta)).
 \tag{9}
$$
By the energy inequality, $R_{oa}\ge(1-f(o))^2R_{ia}\ge\eta/2$ eventually. Hence $\deg(o)=O(T/\eta)$. If any $v\in W$ had $R_{va}<\eta/4$, we would have $f(v)\ge1/2$ by the same inequality. Harmonicity at $o$ would give $f(o)\ge1/(2\deg(o))$, contradicting (9). Therefore every vertex of $W$ has degree $O(T/\eta)$.

From $a$, at the first hit of $W$ at least one member of $W$ remains unseen. Take the next step to $o$, then to $v_{l-1}$, then hit $y$ before returning to $o$. The probability is at least a constant times $\eta^2/(T^2l)$, by gambler's ruin. This exceeds $q_a$ eventually, a contradiction. Thus $R_{ia}<\eta$ for every $i\in B$. Finally, by stopping at $a$ and using the Green formula,
$$
 q_i\le q_a+\Pr_i(\tau_y<\tau_a)
 \le q_a+R_{ia}/R_{ya}=O(c\eta),
$$
as $R_{ya}=l+R_{oa}$. This proves (8).

### All the path rows

Write $w=P_{y,\cdot}$ for the probability row at $y$, with $w_y=0$. The rows are harmonic at cut vertices. Interpolate on the path and then use the equation at $o$. With $e_y$ the unit row at $y$ and $\lambda=l+1/d$ the result is
$$
 \begin{aligned}
 P_{o,\cdot}&=\frac{1}{1+ld}w+\frac{l}{1+ld}\sum_{i\in W}P_{i,\cdot},\\
 P_{v_j,\cdot}&=(1-j/\lambda)w+(j/\lambda)e_y+O_{\ell^1}(c\eta)
 \qquad(0\le j\le l).
 \end{aligned}
 \tag{10}
$$
Indeed the average of the rows on $W$ is within $O(c\eta)$ of $e_y$ in $\ell^1$ by (8). In particular $1/c=\lambda+O(\eta)$. The variable $\lambda$ need not be an integer.

## 4. Almost all vertices have almost full degree

Let $Q_B=\sum_{x\in B}q_x$. In all three problems
$$
 Q_B/c\sim T .
 \tag{11}
$$
To see this, (7) and (10) show that the loss summed along the entire path is $(s/(s+1)+o(1))l$. For powers, the non-$y$ entries have $s$-power sum $o(1)$ uniformly. For either prediction problem, the best single entry in any row differs from $p_x$ by $o(1)$. On $B$ the row loss in either prediction problem is exactly $q_x$. For $s\ge2$ the loss is $s q_x+O_s(q_x^2)$, since the other entries have $s$-power sum at most $q_x^s$. Now use (8) and subtract the path contribution from the known optimal loss of Section 2.

We record the time interpretation. Start at $y$ and run to the first excursion that covers $V\setminus\{y\}$ before returning to $y$. Stop as soon as this coverage is complete. For any $J\subseteq V\setminus\{y\}$ write $Q_J=\sum_{x\in J}q_x$. The expected $J$-time up to this stopping point is $Q_J/c$ by the [reversal identity](collision.md#3-occupation-identities) and the geometric sum over attempts. Here $J$-time counts ordinary continuous time spent at the vertices of $J$. In particular the expected $B$-time to cover $B$ from $y$ is at most $(1+o(1))T$.

Fix $0<a_0<1$ and $(1+a_0)/2<\beta<1$. Suppose at least $n^\beta$ vertices have degree at most $a_0 n$ along a subsequence. After omitting the path and vertices with $R_{ix}>T^2/n^\beta$ for $x=a$ of Section 3, at least $n^\beta/2$ such vertices remain in $B$ by the resistance sum bound. For distinct remaining vertices $i,j$,
$$
 R_{ij}\ge\frac{2}{a_0 n+1}.
$$
Indeed the test function equal to $1,-1$ at $i,j$ and zero elsewhere has energy at most $2a_0 n+2$.

As in (5) of the leading proof the mean $B$-time to hit $j$ from $i$ is
$$
 M_B(i,j)=\tfrac12(|B|R_{ij}+b_j-b_i),\qquad b_i=\sum_{v\in B}R_{iv}.
$$
The remaining $b_i$ have oscillation at most $2n^{1-\beta}T^2$ by the triangle inequality. Grouping them into intervals of width $1/T$ gives a group of at least $n^{2\beta-1-o(1)}$ vertices on which all directed mean hitting times in $B$-time are at least $1/a_0-o(1)$. By the [Matthews lower bound](https://doi.org/10.1214/aop/1176991686), proved in [Section 5 of the leading paper](collision.md#5-a-set-with-small-resistance-diameter), the expected $B$-time to cover this group is at least
$$
 \big((2\beta-1)/a_0-o(1)\big)T.
$$
This contradicts (11), proving the degree assertion. In particular at most $n^{0.95}$ vertices have degree at most $4n/5$ for sufficiently large orders.


## 5. Counting the delay from other possible stopping points

The clock used in this section has to accommodate arrivals through the attachment vertex. Set
$$
 (J,F)=
 \begin{cases}
 (B,\ \{i\in B\setminus W:\deg(i)>4n/5\}),& d\le\sqrt n,\\
 (B\cup\{o\},\ \{i\in B:\deg(i)>4n/5\}),& d>\sqrt n.
 \end{cases}
$$
We have $|F|=n-O(n^{0.95})$ and every neighbor of $F$ lies in $J$. In the second case, (10) gives $q_o/c=O(\eta+1/d)=O(\eta)$. Thus in both cases
$$
 Q_J/c\le Q_B/c+O(\eta).
 \tag{12}
$$
Any two members of $F$ have more than $3n/5$ common neighbors. Using the parallel paths of length two gives $R_{ij}\le4/n$ for $i,j\in F$. For each $z\ne y$, put
$$
 h_z(i)=\mathbb E_i[\text{$J$-time until hitting }\{y,z\}],
 \qquad m_z=\min_{i\in F}h_z(i).
$$
The maximal mean time to travel between two points of $F$ is at most four by the commute identity. Going first to a minimizer therefore gives
$$
 \max_{i\in F} h_z(i)\le m_z+4 .
 \tag{13}
$$

### Coverage first, then the remaining targets

Start an unrestricted walk at $y$ and write $Z$ for its last discovery, of law $w$. Consider its first excursion reaching $B$. On arriving there, the entire pendant path has been seen and none of $B$ has been seen previously. By (8) the probability of failure to cover all remaining vertices before return to $y$ is $O(c\eta)$. Write $S$ for $J$-time in this excursion up to the earlier of return and completion. The previous attempts spent nonnegative $J$-time and could not succeed. Hence by (12) and the time interpretation of Section 4,
$$
 \mathbb E S\le Q_B/c+O(\eta).
 \tag{14}
$$

Beginning at the first entrance into $F$, covering $F$ takes at least the maximum $C$ of $|F|-1$ independent mean-one exponentials in $J$-time. This is the Poisson proposal construction of [Section 4 of the leading proof](collision.md#4-a-column-large-on-many-vertices). It applies because all neighbors of $F$ belong to $J$. The walk is continued without restriction to define the clocks, even if the selected excursion ends early. Their maximum has mean $H_{|F|-1}=H_n-O(n^{-1/20})$ and second moment $O(T^2)$, by the independent exponential spacings or the union bound for its tail.

Let $E$ be the event that this excursion covers $F$ before returning to $y$. Then $\Pr(E^c)=O(c\eta)$ and on $E$ the excursion spends at least $C$ units of $J$-time up to this coverage. The possible future delay is measured at the first completion of $F$. On $E$ let $U$ be the set of remaining unseen vertices. This set is known at this stopping time, whose location belongs to $F$. Put $M=\max_{z\in U}m_z$, taking zero for the empty set. The conditional expected remaining $J$-time in $S$ is at least $M$, since reaching each fixed $z\in U$ or returning to $y$ is necessary. If $Z\notin F$ on $E$, then $Z\in U$, because all of $F$ was still unseen before this excursion and the path had already been covered on entering $B$. Thus
$$
 \frac{Q_B}c\ge H_n+\mathbb E[\mathbf1_E M]-O(n^{-1/20}).
 \tag{15}
$$
Here Cauchy–Schwarz gives $\mathbb E[C\mathbf1_{E^c}]=O(T\sqrt{c\eta})=O(n^{-1/20})$. The comparison using $Z$ is made only after taking the conditional expectation with the known set of possible targets.


### Several time intervals

For every integer $k\ge1$ and real $b_0>0$ with $k\le T$ and $kb_0\le T/2$, we claim
$$
 w_z\le \left(\frac{m_z+4}{b_0}\right)^k+O(n^{-1/4})
 \qquad(z\ne y)
 \tag{16}
$$
uniformly for large orders. Start the first interval at the first entrance into $F$ of the unrestricted walk. Run for $b_0$ units of $J$-time, then wait for the next visit to $F$ (zero wait when already there). Start the second interval there, and so on, including a final wait after interval $k$.

With failure probability smaller than any fixed negative power of $n$, some member of $F$ is still unseen at the end. Indeed use fresh independent Poisson proposals for every target of $F$ during each of the $k$ running intervals. The waits can each mark at most one new member of $F$. The first entrance marks one. Across the running intervals the number of targets receiving no proposal has binomial law with mean $|F|e^{-kb_0}\ge |F|/\sqrt n$. A binomial lower-tail bound makes the probability of at most $k+1$ such targets superpolynomially small. The fresh clocks are valid by the strong Markov property at the interval starts.

Except for this exceptional event and failure of the selected excursion, $Z=z$ implies that the walk avoids both $y$ and $z$ during every running interval. At the start of each interval the current vertex belongs to $F$. By (13) and Markov's inequality, the probability of avoidance during that interval, conditional on the past, is at most $(m_z+4)/b_0$. Multiplying these bounds proves (16). The argument uses the unrestricted law at all stopping times.

### Charging the last vertex

If $m_z\le4$, put $b_0=16$ and $k=\lfloor T/32\rfloor$ in (16). This gives $w_z=O(n^{-(\log2)/32})$, which is smaller than $n^{-1/64}$ eventually. On the other hand the choice $k=2$, $b_0=T/4$ gives
$$
 m_z\ge (T/4)\sqrt{w_z-O(n^{-1/4})}-4
 \qquad(w_z\ge T^{-3/2}).
$$
Since $\max_z w_z=o(1)$, this is at least $T w_z$ for all such $z$ eventually. For $n^{-1/64}\le w_z<T^{-3/2}$ we already have $m_z>4>T w_z$. Hence
$$
 w_z\ge n^{-1/64}\quad\Longrightarrow\quad
 z\notin F,\qquad m_z\ge T w_z .
 \tag{17}
$$
Indeed $m_z=0$ for $z\in F$. Put $V_2=\sum_z w_z^2$. On $E$ with $w_Z\ge n^{-1/64}$, (17) gives $M\ge T w_Z$. The omitted squared mass is at most $n^{-1/64}$ and the exceptional probability is $O(c\eta)$. We deduce
$$
 Q_B/c\ge H_n+T V_2-O(n^{-1/100})
 \tag{18}
$$
from (15), since $T n^{-1/64}=O(n^{-1/100})$.

For the prediction problem we also need a bound when just one target has the largest mass $u=\max_z w_z$. If $u\ge e^{-\sqrt T/100}$, its maximizing label $z$ satisfies
$$
 z\notin F,\qquad m_z\ge 2T u+3\sqrt T .
 \tag{19}
$$
In fact for $u\ge T^{-1/2}$ this follows from the two-interval estimate, since $u=o(1)$. Otherwise choose $b_0=12\sqrt T$ and $k=\lfloor\sqrt T/24\rfloor$. If $m_z\le5\sqrt T$, the first term in (16) is at most $2^{-k}$ for large $n$, which contradicts the lower bound on $u$. This proves (19). Using only the event $E\cap\{Z=z\}$ in (15) gives, for the indicated $u$,
$$
 Q_B/c\ge H_n+2T u^2+3\sqrt T\,u-O(n^{-1/20}).
 \tag{20}
$$


## 6. The integer comparison

Set $A_{l,s}=\sum_{j=1}^l j^s$ and
$$
 C_s(l,v)=l+1-A_{l,s}v^s+sH_n v,\qquad v=1/\lambda .
 \tag{21}
$$
We will lower bound each loss by this expression up to the error claimed in the corresponding theorem.

### Power sums

For $s\ge2$ the total loss on $B$ is $s Q_B+O_s(\eta)$ by the row estimate of Section 4, since $\sum_{B}q_x^2\le O(c\eta)Q_B=O(\eta)$. On the path, approximate each row by (10). Changing a probability vector by $\epsilon$ in $\ell^1$ alters the sum of its $s$-powers by at most $s\epsilon$. With $w_y=0$,
$$
 \sum_{j=0}^l\left(1-\sum_z P_{v_j z}^s\right)
 =l+1-A_{l,s}v^s-\sum_{j=0}^l(1-jv)^s\sum_z w_z^s+O_s(\eta).
$$
Use $\sum_z w_z^s\le V_2$ and $\sum_{j=0}^l(1-jv)^s=l/(s+1)+O_s(1)$. In (18) we can replace $c$ by $v$ after multiplying through by $c$, with an error $O(\eta)$ because $|c-v|=O(\eta/l^2)$. Consequently
$$
 n(1-h_s)\ge C_s(l,v)
 +\left(sTv-\frac{l}{s+1}-O_s(1)\right)V_2-O_s(n^{-1/100}).
 \tag{22}
$$
The coefficient of $V_2$ is positive eventually since $l^2\sim(s+1)T$ and $s\ge2$. Dropping this term gives the required comparison.

### Prediction

For $b$, the best column is $y$, so use (15) without the additional delay and sum $1-jv$ on the path using (10). This gives $n(1-b)\ge C_1(l,v)-O(n^{-1/20})$.

For $g$ the only possible improvement is on the path. The change due to the row errors in (10) is $O(\eta)$ in the sum. The gain in the approximating rows is at most
$$
 \sum_{j=0}^l\big(u-(1+u)jv\big)_+
 \le u+\frac{\lambda u^2}{2(1+u)},
$$
by bounding the summands after the first by an integral. If $u<e^{-\sqrt T/100}$ the entire gain is $O(e^{-\sqrt T/200})$. Otherwise (20) contributes extra terms $2Tv u^2+3\sqrt T\,v u$ to the lower bound on $Q_B$ up to $O(n^{-1/20})$. These cover the displayed gain since $\lambda\sim\sqrt{2T}$. Thus $n(1-g)\ge C_1(l,v)-O(e^{-\sqrt T/200})$.

### Taking an endpoint

For every exponent used here, $C_s(l,v)$ is concave in $v>0$. Since
$$
 \frac1{l+1}\le v\le\frac1l,
$$
its value is at least the smaller of its two endpoint values. These are exactly $F_{n,s}(l+1)$ and $F_{n,s}(l)$ by (3). This proves Theorem 2. $\square$

## 7. The correction for two walks

For $s=2$ we have
$$
 F_{n,2}(k)=\frac{2k}{3}+\frac12+\frac{2H_n-1/6}{k}
 =\frac43 b_n+\frac12+\frac{2(k-b_n)^2}{3k}.
 \tag{23}
$$
This proves (1). The real function on the left decreases up to $b_n$ and increases thereafter. Thus it suffices to compare its values at the two adjacent integers. Replacing $k$ by $b_n$ only in the last denominator incurs $O(b_n^{-2})$, giving (2).

To get the structural assertions, use the exact gap of the quadratic above its chord. Write $r=1/d\le1/2$ and $\alpha=l(1-r)/(l+r)$. Then
$$
 \begin{aligned}
 C_2(l,v)={}&\alpha F_{n,2}(l)+(1-\alpha)F_{n,2}(l+1)\\
 &+\frac{(2l+1)r(1-r)}{6(l+r)^2}.
 \end{aligned}
 \tag{24}
$$
Indeed $\alpha$ is the weight of $1/l$ in the linear interpolation for $v$, and the remainder is $A_{l,2}(v-1/(l+1))(1/l-v)$. By (22) and attainability, the right side of (24) exceeds $M_{n,2}$ by at most $O(n^{-1/100})$ on an optimizer. Each term contributes a nonnegative excess. In particular $1/(ld)=O(n^{-1/100})$, which gives $d\ge n^{1/200}$ eventually. Since $\alpha\ge1/3$, we also have $F_{n,2}(l)-M_{n,2}=O(n^{-1/100})$. An integer outside the two adjacent to $b_n$ has distance at least one from $b_n$, while a nearest integer is within $1/2$. By (23) and $l\sim b_n$, such a length incurs an excess of order at least $1/b_n$, a contradiction. This proves Theorem 1. $\square$


## 8. Checks of the formulas

For the one-dimensional minimization the exact condition on an integer $k$ is
$$
 k(k-1)\le 3H_n-1/4\le k(k+1).
$$
This follows from the two consecutive differences in (23). The [rational checker](verify_fine.py) verifies the condition against direct integer minimization through $n=1000$ and locates five transitions, including the exact equality of the costs at $k=2,3$ when $n=4$. The first $n$ at which the formula strictly favors seven over six is $733\,892$. These checks concern the numerical comparison in (1). No finite threshold for the asymptotic classification is asserted.

A second check evaluates the actual loss of the clique with a path using [the product formula](collision.md#10-an-exact-formula-on-the-construction). It compares the sum of the row losses with the complete matrix on 330 examples and verifies the chord remainder (24) on 9,900 instances. It also compares the integer minimum and the construction at orders $2^{64},2^{128},\ldots,2^{8192}$, doubling the exponent each time. In these large examples both quantities round to the same eight decimal places. This agreement gives no equality claim.

The large-order calculations use rational intervals. With $m=n-k$, put $t=H_{m-2}/(1+km)$. The ordinary clique vertex has $q_x$ between $t/(1+t)$ and $t$ by bounding the reciprocal product between $1+t$ and $e^t$. Use the exact relation to the attachment vertex and sum on the path. For the stated parameters the loss is monotone in $q_x$ on the interval, as checked by comparing each nonzero tip probability on the path with $1/m$. For $H_n$ use the trapezoidal approximation to $1/x$ above $2^{16}$. On the unit interval starting at $j$ the error is between zero and $1/(6j^3)$ by the bound on the second derivative. The program bounds $\log 2$ by the power series for $2\operatorname{arctanh}(1/3)$ with its geometric remainder.

Run `python3 -ESB verify_fine.py` to reproduce the [transcript](fine-collision.txt). The proof is independent of all numerical checks.
