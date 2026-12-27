# A short proof of simultaneous optimality for every near minimizer

This argument needs only Theorem 4 and its proof. It gives the range $1\le j\le k$ without the additional local law developed for larger thresholds in the companion note.

Let $A_j=2j-1$, and let $C_j$ be $B_j=2j^2-2j+1$ or $C_{d,j}$ as appropriate. Use the notation of Theorem 4 at $k$. Under (46), uniformly for $1\le j\le k$,
$$
 D_j(T)\sim A_j\beta/r_*+C_j\beta^2 .
 \tag{A1}
$$
Consequently
$$
 \frac{D_j(T)/D_j(P_{n+1})}{D_k(T)/D_k(P_{n+1})}
 =\frac23+\frac{A_k C_j}{3A_j C_k}+o(1).
 \tag{A2}
$$
Thus every sequence optimal to first order at the largest threshold attains the simultaneous optimum. For $k\to\infty$ the right side of (A2) is $2/3+j/(3k)+o(1)$.

### A level bound

For either the original or the pruned tree we have
$$
 p_v\le K\beta(s_v+R^{-10}),\qquad
 \sup_l\sum_{|v|=l}p_v=O(\beta).
 \tag{A3}
$$
Here the point and subtree masses refer to the tree in question. For a downward maximum $U$ on any collection of child directions, the proof of (H8) gives
$$
 f_U(t)\le K'\beta(Q_U(t)+R^{-10})\qquad(t\ge h/2).
$$
Indeed the bound before invoking (H7) there is $O(h^{-1/2}Q_U+h^{-1}\mathbb E[\mathcal Z\mathbf1_{\{U>t\}}])$. Split the expectation at $K''\sqrt{h\log R}$, then use (H6) at $u=10\log R+i$ for $i\ge0$.

At a nonleaf $v\ne o$ take $U$ over all child directions, and condition on the parent time $W=t\ge2h/3$ and $E_v=a\le h/6$. The omitted events cost $O(e^{-c h})$ since another root direction has height at least $h-5H$. Integration of the preceding density bound gives
$$
 \Pr(|U-t|\le a)\le 2K'\beta a e^{K'\beta a}(Q_U(t)+R^{-10}).
$$
The remaining possibility for survival has two downward times above $t$ and their top gap at most $a$. Randomly color each child direction in one of two colors independently with equal probabilities. The largest two times get different colors with probability $1/2$. For any fixed coloring with both groups present, the two maxima are independent. Integrating one density on an interval of length $2a$ about the other time and requiring both to exceed $t$ gives an upper bound $O(a\beta Q_U(t))$. Averaging and using $\Pr(U>W)\le s_v$ proves the first assertion of (A3). A leaf has exponentially small probability by the bound on $W$. At the root the random coloring argument applies directly since the top two times exceed $h/2$ except with exponentially small probability. At any positive level at most $4n/h$ vertices have descendant height at least $h/4$. Every other vertex has exponentially small probability by gamma concentration for $W$, the downward paths, and the tail of $E_v$. Summing over that level proves (A3).

### Contribution on the selected paths

Use the trimmed weights
$$
 w_v=(p_v-K\beta R^{-10})_+\mathbf1_{\{|v|\le10H\}}
$$
on $T'$, so $w_v\le K\beta s_v$. Their $\ell^1$ distance from the original law is $O(R^{-20}+\beta R^{-10}H r_*)=o(1/r_*)$ by (9) and the pruning argument. Every radius $j-1$ ball has mass $O(j\beta)$ under either law by (A3), so this substitution costs $o(j\beta/r_*)$ in pair probability by expanding the difference of the product measures.

Let $\mathcal P$ consist of the selected path interiors from depth $a+1$ to $\lfloor10H\rfloor$, where $a\ge2D+1$ is as in Section 15. Put $q_v=(2\beta/r_*)e^{-2\beta|v|}$ there and take $\mathcal W$ from (49). We have
$$
 \sum_{\mathcal P}(w_v-q_v)^2=o(\beta/r_*),\qquad
 \sum_{\substack{D/2<|v|\le10H\\v\notin\mathcal P}}s_v^2=o(k).
 \tag{A4}
$$
Indeed at every fixed scaled depth $t>0$ all the selected path vertices belong to $\mathcal P\cap\mathcal W$ eventually, since their distances from both ends of the open chains in the window exceed $k$. Their total descendant mass tends to $e^{-2t}$ by Theorem 4. Thus (62) by Cauchy–Schwarz and Fatou holds on $\mathcal P\cap\mathcal W$ itself, and (61)–(63) leave a sum of squares $o(k)$ on the rest of the depth range in (A4). This bounds the squared weights $w_v^2$ on $\mathcal P\setminus\mathcal W$ by $o(k\beta^2)=o(\beta/r_*)$ in total. The same bound for $q_v^2$ follows by geometric summation, first retaining a compact scaled depth interval. On $\mathcal P\cap\mathcal W$ use (50), since $\sum_v|w_v-\widetilde p_v|=o(1/r_*)$ and all weights are $O(\beta)$ by (A3).

For every displacement $|u|<k$, the sum of $w_v w_z$ for vertices on the same selected path in $\mathcal P$ with $|z|-|v|=u$ is $(1+o(1))\beta/r_*$. Replacing both weights by $q$ costs $o(\beta/r_*)$ by (A4) and Cauchy–Schwarz, uniformly because the displacement is an injective partial map. The model sum follows from $\beta k,\beta a\to0$ and $\beta H\to\infty$ by geometric summation. Thus at threshold $j$ these pairs supply $(1+o(1)) A_j\beta/r_*$.

### The remaining pairs

First let $j$ be bounded below by a fixed positive fraction of $k$. In the inner region of Section 6, the separate events $d<j$ and $j\le d<k$ have probabilities at least
$$
 C_j\beta^2-o(V),\qquad (C_k-C_j)\beta^2-o(V),
$$
respectively. Without a degree restriction or when $k\to\infty$ use the three pairings and (23) on the distinct-ancestor event. Their average counts are $B_j+\Psi_j(J_4)$ and $B_k-B_j+\Psi_k(J_4)-\Psi_j(J_4)$. For fixed integer $h$, $\Psi_j(h)$ is nondecreasing in $j$ by (34). The successive differences of $3\Psi_j(h)$ are $4(h-j)$ for $j<h$, one for $j=h$, and zero for $j>h$. The bounded difference $C_i-B_i=O(1)$ is negligible when $k\to\infty$. For fixed $d,k$ use (23) on fixed balls about the root and the regular reference limit in Section 17. Exhaustion gives the two asserted lower bounds by nonnegative summation. The trimming errors are $o(V)$. Adding the two separate same-path counts for the displacements $|u|<j$ and $j\le|u|<k$ exhausts the total probability at $k$ to within $o(V)$ by (48). This proves (A1) in the first case.

If $j=o(k)$, then $k\to\infty$. By (61) and (A4), $\sum_{|v|\le10H,\ v\notin\mathcal P}s_v^2=o(k)$, including the root. A comparable pair outside the same-path count must have the shallower endpoint $v$ outside $\mathcal P$, since its descendants through $10H$ otherwise stay on that path. Summing over its first $j$ descendant levels and using $w_z\le K\beta s_z$ gives total $o(jk\beta^2)$. For pairs descending into two different child branches of $v$, summing first over the at most $j^2$ depth choices gives an upper bound
$$
 K^2 j^2\beta^2\sum_v\sum_{x\ne y\text{ children of }v}s_x s_y
 \le K^2j^2\beta^2=o(jk\beta^2).
$$
Indeed the inner sum is at most $s_v^2-\sum_{x\text{ child of }v}s_x^2$, which telescopes. Now $C_j\beta^2=o(jk\beta^2)$ and $A_j\beta/r_*\asymp jk\beta^2$, proving (A1). Subsequence extraction gives uniformity. Finally divide by the path probabilities from Section 8 and use (48) and the monotonicity from Section 13 to obtain (A2) and the simultaneous conclusion.
