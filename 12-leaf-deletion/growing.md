# Growing central trees

This continues [Sections 14–16](core.md), with notation from [Sections 1–5](arbitrary.md) and [Sections 11–13](profile.md). The fixed-size assumption on the tree replacing the hub can be relaxed. This section uses no further computation.

## 17. A growing core

Let $b=|K|$ and $\Delta=\operatorname{diam}K$. Allow the tree $K$ of Section 14 to depend on $N$, subject to
$$
b=O(R^{3/2}),\qquad \Delta\sqrt b=O(kR).
\tag{39}
$$
In particular the core may be a path of order $O(R^{2/3})$ even for collisions. A core with $O(R^{3/2})$ vertices and logarithmic diameter also satisfies (39). All leaves of a nonsingleton core receive arms as before. We have $R^3=O(N)$, so adding the $b-1$ core edges again changes the scales by relative errors $o(1)$.

**Theorem 4.** Under (39), the sharp asymptotic minimum is $V$ even for prescribed cores with free arm placement and lengths. More precisely
$$
\begin{aligned}
D_k(T)=O(V)\quad&\iff\quad
D_k(T^0)=O(V)\ \text{ and }\ \mathbb E\Psi_k(J_4)=O(B),\\
D_k(T)\sim V\quad&\iff\quad
D_k(T^0)\sim V\ \text{ and }\ \mathbb E\Psi_k(J_4)=o(B).
\end{aligned}
\tag{40}
$$
The right sides can be read entirely from the lengths and attachments by (20)–(21) and the four-point statistic of Section 14. At $k=1$ the last condition is equivalent to $\mathbb E J_4\to0$. It controls both the frequency of separated junctions and their distance.

### Recovering the time scale

The factor in (36) deteriorates with $b$. We first show by a different argument that $D_k(T)=O(V)$ still implies $D_k(T^0)=O(V)$. Throughout this part suppose $D_k(T)=O(V)$.

By Cauchy–Schwarz the probability that the survivor lies in $K$ is $O(\sqrt b/R)=O(R^{-1/4})$, since $V\asymp R^{-2}$. Let $A_i'$ be the event $T_i>M_i'$ in Section 14, with probability $\alpha_i'$. These events are disjoint, their union includes every survivor off the core, and each requires $I=i$ in the unshifted race. Thus
$$
0\le\Pr(I=i)-\alpha_i'\le O(R^{-1/4}).
$$
The argument of Section 2 gives $\max_i\alpha_i'\le R^{-1/5+o(1)}$. To check this, keep $m_i=\max_{j\ne i}l_j$ and replace $M_i$ by $M_i'$. We still have $\mathbb E(M_i'-m_i)^2=O(N)$, as the shift is bounded by the sum of $b$ exponentials with second moment $b(b+1)=O(N)$. Also $\mathbb E M_i'=O(N)$. At $M_i'$ the arm count has the Poisson law of that mean conditionally on $M_i'$. On $A_i'$ thin the remaining length with the binomial law from Section 14. The same second-moment estimate and partition into $k$ consecutive depths therefore give $D_k(T)\gtrsim(\alpha_i')^{5/2}k/\sqrt N$. This proves the claim by (2). In particular the unshifted winning probabilities satisfy the bound needed for Section 3, since $L^{-1/15+o(1)}=R^{-1/5+o(1)}$.

Use $t$ and $\beta_0$ from Section 3 without changing the unshifted times. On $A_i'$ with $M_i\ge t$, the residual length at $M_i'\ge t$ is still dominated by the geometric law with parameter $\beta_0$. Indeed condition on the other arms and the core clocks except the one at $v_i$, then condition the Poisson count at $M_i'$ to be below $l_i$. These disjoint events have total mass $1-o(1)$ by (5) and the bound on the probability of a core survivor. By (8), the probability of a depth below $k/2$ on them is at least a constant times $\min(k\beta_0,1)$. Group by attachment vertex. Two such outcomes in the same group are at distance less than $k$. Hence
$$
k\beta_0=O(\sqrt b/R)=o(1),\qquad t\gtrsim t_*/b.
\tag{41}
$$
Here $\beta_0^2=(\log L)/(400t)$ and $k^2R^2\log L\asymp t_*$ by (2).

In particular $t\gtrsim N^{1/6}$, since $R b=O(N^{5/6})$. As in Section 5, all arms shorter than $(1-t^{-1/4})t$ have total probability $o(1)$ on these events. A fixed positive mass remains on $O(N/t)$ labels and at depths $O(1/\beta_0)$ by the geometric bound. Grouping by label and blocks of $k$ depths gives $V\gtrsim k\beta_0 t/N$, whence $t\lesssim t_*$.

Let $z$ solve (20). As in Section 11, $z\sim t$ and $\max_i a_i\le R^{-1/5+o(1)}$, giving $u_i\ge1/3$ eventually. Write $\beta=\sqrt{2\log R/z}$, so
$$
t_*/b\lesssim z\lesssim t_*,\qquad k\beta=O(\sqrt b/R).
\tag{42}
$$
At this stage $\beta$ may exceed the final scale. The estimates (23)–(24) still hold. Indeed $z\gtrsim N^{1/6}$, $z\beta^2=2\log R$ and $\beta\to0$ suffice for (24) and the bound on the shortest arms. The number of arms of length at least $z/2$ is now $O(R b)=O(R^{5/2})$, which the exponent $(4-1/8)^2$ in (23) still handles.

### A uniform lower bound for two incoming arms

Put
$$
w=10(\Delta+1)+20\log R.
$$
With probability $1-o(V)$ every simple path in the core has sum of waiting times at most $w$. There are at most $b^2$ paths, and the exponential moment at $1/2$ gives the bound $b^2 2^{\Delta+1}e^{-w/2}=o(R^{-2})$. By (39) and (42), $\beta w=O(1)$. We can thus use the following two lower bounds with constants independent of labels and vertices.

* For $i\in H$ the survivor probability at each positive depth $j\le1/\beta$ on arm $i$ is at least $c\beta a_i$.
* For $i,j\in H$ in distinct directions at $v$, the contribution to the survival probability at $v$ with these ordered maximizing labels is at least $c\beta a_i a_j$.

For the first bound, the event $z\le M_i\le z+1/\beta$ has probability bounded below as in Section 11. Restrict the independent core clocks excluding $E_{v_i}$ to have all path sums at most $w$. Then $M_i'$ is in a bounded rescaled window. Equation (24) gives a lower bound $c'\beta a_i$ for each residual length from 1 through $\lfloor 4/\beta\rfloor$. Binomial thinning preserves a constant fraction of this bound uniformly for $1\le j\le1/\beta$, using the mean and variance after (28).

For the second bound use (38) on $z\le s\le z+1/\beta$, $0<d\le1$, with the same path restriction excluding $E_v$. By (24) the density factors are bounded below by constant multiples of $\beta a_i$ and $\beta a_j$. The product is bounded below by a positive constant, since at $z-w$ the sum of unfinished probabilities is bounded and their maximum tends to zero by (23)–(24). Here $z-w\ge s_-$ eventually since $\beta w=O(1)$. Integrate over this rectangle to obtain the bound.

Use these estimates to count pairs other than pairs on the same open arm. Sample four independent arm labels with probabilities $a_i$ and restrict to four distinct labels in $H$, an event of probability $1-o(1)$. For each sampled pair the corresponding path visits a core vertex exactly when the two labels are in different directions there. The two outside rays stand for the two actual open arms. At a positive depth on a given arm $i$ the weight in this path count is at most $2a_i$, and at a core vertex each ordered label pair contributes $a_i a_j$. Thus the two lower bounds dominate a fixed multiple of $\beta^2$ times the expected close-pair count of Section 16 restricted to these samples. Only ray depths less than $k$ occur, since the four labels are distinct. The restriction is invariant under permutations, so averaging over the three pairings gives at least $(1-o(1))B$. This proves
$$
D_k(T)\gtrsim B\beta^2,\qquad z\asymp t_*.
\tag{43}
$$
The first lower bound on its own gives $D_k(T)\gtrsim k\beta\sum_{i\in H}a_i^2$ by counting same-arm pairs through depth $1/\beta$, since $k\beta=o(1)$. As $k\beta\asymp1/R$ now, (23) gives $R\sum_i a_i^2=O(1)$. We have proved $D_k(T^0)=O(V)$ by (21).

## 18. Sharp comparison without summing errors over vertices

Assume $D_k(T^0)=O(V)$. Then $\beta\asymp1/(kR)$ by (21), so now $\beta w=o(1)$. Indeed $\Delta^{3/2}\le\Delta\sqrt b=O(kR)$, so $\Delta=o(kR)$. We will prove, for constants $0<c<C$,
$$
\begin{aligned}
D_k(T)&\ge D_k(T^0)+c\beta^2\mathbb E\Psi_k(J_4)-o(V),\\
D_k(T)&\le D_k(T^0)+C\beta^2\mathbb E\Psi_k(J_4)+o(V).
\end{aligned}
\tag{44}
$$
Unlike (37), we need estimates for individual ordered pairs of labels before summing at the core vertices.

In Section 15 replace the bound on the sum of all core clocks by the bound $w$ on each path sum. The exceptional events still have total probability $o(V)$ by the path estimate above and $\beta w=o(1)$. When conditioning for a specific vertex, use the corresponding restriction with that vertex's waiting time omitted from each sum. This restriction is independent of its waiting time and removes only outcomes in the common exceptional set. The retained subprobabilities come from disjoint survivor outcomes, so no factor $b$ multiplies the error. The same-arm positive-depth contribution is still the second term in (29) up to $o(V)$, using (28) as in Section 15.

Take a subset $H_0\subset H$ on which $u_i=1+o(1)$ uniformly and $\sum_{i\in H_0}a_i=1-o(1)$, possible by (25). For the other pairs of survivors use the following bounds on the retained masses.

* For $i\in H$ and $1\le j<k$ the mass at depth $j$ is $2\beta a_i$ times a factor bounded above and below by positive constants. The factor is $1+o(1)$ uniformly on $H_0$, by (28).
* For a core vertex and ordered labels $i,j\in H$ in distinct directions there, the contribution is $\beta a_i a_j$ times a factor bounded above and below by positive constants. It is $1+o(1)$ uniformly for $i,j\in H_0$.

For the second statement integrate (38) for each ordered pair separately. The integrable majorant of Section 15 is uniform and the product has the same limit. Before replacing $u_i,u_j$ by one, the integral divided by $\beta a_i a_j$ is
$$
u_i u_j\int_{\mathbb R} e^{-(u_i+u_j)y}\exp(-e^{-y})\,dy+o(1)
=u_i u_j\Gamma(u_i+u_j)+o(1).
$$
This proves the assertion since $1/3\le u_i,u_j\le4$. Uniformity also follows by taking subsequences of the two parameters on this compact interval.

To apply these bounds, write $G$ for the event that four independent labels of probabilities $a_i$ are distinct and in $H_0$, and $G'$ for distinct labels in $H$. Both have probability $1-o(1)$. For each ordered pair of sampled labels draw the path used in Section 16. A positive-depth mass is represented by an endpoint label and a free partner label of total weight one. Either endpoint of the path can give that depth, accounting for the factor two. A core mass is represented by an ordered pair in distinct directions. For distinct labels this is exactly the core part of their connecting path. More explicitly let $p_{ij}$ denote the retained mass at positive depth $j$ on arm $i$ and $q_{v,rs}$ the retained mass at $v$ with ordered maximizing labels $r,s$, set to zero for invalid labels. Given independent labels $r,s$ drawn with probabilities $a_i$, assign the weights
$$
(\mathbf1_{\{r=i\}}+\mathbf1_{\{s=i\}})\frac{p_{ij}}{2\beta a_i}
\quad\text{at }(i,j),\qquad
\frac{q_{v,rs}}{\beta a_ra_s}\quad\text{at }v.
$$
Their expectations are exactly the retained masses divided by $\beta$. Take two independent copies and omit pairs of positive depths on the same arm. This gives the following count in units of $\beta^2$.

* On $G$ the expected count is weighted by $1+o(1)$ uniformly, and on $G'\setminus G$ the weights lie between fixed positive constants. All four arms are distinct, so distances in this count are exact.
* For the upper bound on all remaining samples, use the unrestricted four-ray count times a fixed constant. Distinct copies of the same label in the virtual count can add ray pairs that have already been excluded in the actual count. They cannot remove an admissible pair. Likewise a repeated label within a sampled pair can add a virtual core vertex, whereas the actual two maximizing labels must be distinct. If an endpoint is a free partner its label imposes no restriction.

On each permutation-invariant set the unweighted expected count is the integral of $B+\Psi_k(J_4)$ over that set. Moreover
$$
\Pr((G')^c)=O(1/R),\qquad
0\le\Psi_k(J_4)\le 2A\Delta/3,\qquad
\mathbb E[\mathbf1_{(G')^c}\Psi_k(J_4)]=o(B).
$$
The first bound uses (23) and the square bound. The last follows from $\Delta=o(kR)$. The contribution of $B$ outside $G$ is $o(B)$. We may therefore use the lower bound on $G'$ to retain a constant fraction of the entire expected penalty and the upper bound everywhere to pay at most a constant multiple of it. The leading $B$ on $G$ has relative error $o(1)$. As $B\beta^2\asymp V$, adding back the same-arm term and using (29) proves (44).

Now (43) and (44) prove both equivalences in (40), since $D_k(T^0)\ge(1-o(1))V$. For $k=1$ we have $h/3\le\Psi_1(h)\le2h/3$ for integer $h\ge0$. To attain the bound on a prescribed core, give each core leaf one unit arm and put $r_0\sim R$ balanced long arms at one fixed vertex, using all remaining edges. Only $O(b)=o(N)$ edges go to the short arms. The contracted spider is optimal to relative error $o(1)$ by the coupling in Section 10. Its short arms have total tail mass at most $b e^{-z}$ with $z\sim t_*$. Thus $\mathbb E\Psi_k(J_4)\le (2A\Delta/3)4b e^{-z}=o(B)$, as required. This proves Theorem 4.

The restriction (39) is sufficient. The [subsequent all-tree argument](all-trees.md) gives the sharp leading minimum without this restriction.
