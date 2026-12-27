# Long common paths in asymptotically optimal trees

This section continues [the distance profile](all-tree-profile.md). Assume (46) and set $L_0=|X\wedge Y|$ for independent survivors, where $X\wedge Y$ is their last common ancestor in the tree rooted at $o$. A prime indicates use of the pruned tree $T'$. Theorem 4 gives
$$
 \mathbb E L_0=\sigma+\frac C{2A}+o(k).
$$
The next result separates the contribution of the rare pairs that share a long path.

**Proposition.** For every fixed $t>0$,
$$
 r_*\,\Pr(\beta L_0\ge t)\longrightarrow e^{-4t},
 \tag{S1}
$$
locally uniformly in $t\in(0,\infty)$. Conditional on this event, the pair law has total variation distance $o(1)$ from the following experiment. Choose a single path uniformly from the family in Theorem 4. Draw two independent depths on that path, with weights $e^{-2\beta j}$ restricted to $j\ge\lceil t/\beta\rceil$. Return their two vertices.

In particular, writing $E_1,E_2$ for independent exponentials of rate two, the conditional convergence given $\beta L_0\ge t$ is
$$
 \beta\bigl(|X|,|Y|, L_0,d(X,Y)\bigr)
 \ \Longrightarrow\
 (t+E_1,t+E_2,t+\min(E_1,E_2),|E_1-E_2|).
 \tag{S2}
$$

For every fixed real $p>1$ one has
$$
 \mathbb E L_0^p\ \sim\
 \frac{\Gamma(1+p)}{(4\beta)^p r_*}.
 \tag{S3}
$$
The first moment has the additional central contribution $\sigma$ in (47).

### Tail probabilities and conditioning

Write $F_j=\sum_{|v|=j}s_v^2=\Pr(L'_0\ge j)$ for the pruned tree and put
$$
 g_n(t)=r_* F_{\lceil t/\beta\rceil}
 \mathbf1_{\{D+k\le\lceil t/\beta\rceil\le \lfloor10H\rfloor\}} .
$$
For each $t>0$ the lower limit of $g_n(t)$ is at least $e^{-4t}$ by (52), Cauchy–Schwarz and (9). Equation (63) gives $\int_0^\infty g_n(t)\,dt\to1/4$. Hence $g_n\to e^{-4t}$ in $L^1(0,\infty)$, by dominated convergence of $\min(g_n,e^{-4t})$. The functions are eventually nonincreasing on every compact interval inside $(0,\infty)$. Bounding each value by the averages over adjacent intervals and using continuity of the limit proves local uniform convergence. The pruning error $O(r_*R^{-20})$ tends to zero. This proves (S1).

Fix $j=\lceil t/\beta\rceil$, and let $P$ be the pruned survivor distribution and $Q$ the one-sample model from Theorem 4. Let $P_v,Q_v$ be their restrictions to the subtree entering $v$ at level $j$, with masses $s_v,u_v$. The equality in (S1), (51) and (52) gives
$$
 \sum_{|v|=j}(s_v-e^{-2t}/r_*)^2=o(1/r_*).
$$
By the geometric sum, $u_v=(1+o(1))e^{-2t}/r_*$ at each of the $(1+o(1))r_*$ vertices of the selected paths at that level, and $u_v=0$ elsewhere. Thus $\max u_v=O(1/r_*)$ and $\sum(s_v-u_v)^2=o(1/r_*)$. Writing $a_v=\|P_v-Q_v\|_1$, we have $\sum a_v=o(1)$ by Theorem 4 and $\sum a_v^2\le\sum(s_v+u_v)^2=O(1/r_*)$. Therefore
$$
 \begin{aligned}
 \left\|\sum_{|v|=j}(P_v\otimes P_v-Q_v\otimes Q_v)\right\|_1
 &\le\sum a_v(s_v+u_v)\\
 &\le2\max u_v\sum a_v+\sqrt{\sum a_v^2\sum(s_v-u_v)^2}\\
 &=o(1/r_*).
 \end{aligned}
$$
The sums of product measures are the two pair laws restricted to common length at least $j$. In the model, all the available paths are equally likely after conditioning, and the two depths are independent given the path. Normalizing and using the pruning coupling at cost $O(R^{-20})=o(1/r_*)$ proves the asserted conditional total variation approximation. Formula (S2) follows by geometric summation.

### Moment control

Equation (53) implies for $j\ge1$
$$
 F_{j+1}\le\sum_{|v|=j}(s_v-p_v)^2
 \le \sum_{|v|=j}s_v(s_v-p_v)
 \le (1-c\beta)F_j+c\beta R^{-10}.
$$
Starting at $\lceil1/\beta\rceil$ and using (S1), this gives
$$
 r_* F_{\lceil t/\beta\rceil}\ \le\
 C_1 e^{-c t}+O(R^{-9})\qquad (t\ge1).
$$
The error multiplied by any fixed power of $\beta H=O(\log R)$ is negligible. On the original tree the same bound holds, with the extra pruning error $O(R^{-19})$. Beyond $10H$ the argument at the end of Section 18, with (H6) summed against $(1+j)^p e^{-j}$, gives
$$
 r_*\,\mathbb E[(\beta |X|)^p\mathbf1_{\{|X|>10H\}}]
 =O\left(R^{-19}(\log R)^p\right)=o(1).
$$
At the other endpoint, for fixed $\epsilon>0$,
$$
 \int_0^\epsilon p t^{p-1}r_*\Pr(\beta L_0\ge t)\,dt
 \le p\epsilon^{p-1}\beta r_*\,\mathbb E L_0
 =O_p(\epsilon^{p-1})
$$
by (47)–(48). We may now integrate (S1) against $p t^{p-1}\,dt$. The integral of the limiting function is $\Gamma(1+p)/4^p$, yielding (S3).

### A length-weighted observation

Give each outcome probability proportional to its common length $L_0$. Put
$$
 w_n=\frac{C/(2A)}{\sigma+C/(2A)}.
$$
Under this law the distribution of $\beta L_0$ approaches the mixture
$$
 (1-w_n)\delta_0+w_n\,\mathrm{Gamma}(2,\text{rate }4)
 \tag{S4}
$$
in the sense that the differences of the integrals of every fixed bounded continuous function tend to zero. In particular the mixture converges to its gamma part when $k\to\infty$ or when there is no degree bound.

Indeed, (S1) and the large-$t$ estimates above give, for each $t>0$,
$$
 r_*\mathbb E[\beta L_0\,\mathbf1_{\{\beta L_0\ge t\}}]
 \longrightarrow (t+1/4)e^{-4t}.
$$
Divide by $\beta r_*\mathbb E L_0=(1+o(1))/(4w_n)$ from (47)–(48). The resulting tail $w_n(1+4t)e^{-4t}+o(1)$ proves (S4) by subsequences. This describes the nonvanishing contribution to the expected common length from pairs with probability of order $1/r_*$.
