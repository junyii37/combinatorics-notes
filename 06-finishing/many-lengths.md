# A growing number of final discoveries

Let $H$ have the law of the labelled random graph $G(n,p)$ conditioned on connectivity. Assume
$$
 \Lambda=\log n,\qquad d=np\longrightarrow\infty,\qquad d=o(\Lambda).
 \tag{1}
$$
All logarithms are natural. Run ordinary simple random walk from $x$, counting $x$ as seen at step zero. In reverse order of discovery let $I_l$ be the $l$-th new label from the end and $N_l$ its discovery step. In particular $N_1$ is the cover time in jumps. Our results concern the conditional law given $H$, uniformly in the start.

We ask how long the end of the discovery order resembles independent sampling from a common distribution on labels, independently of a common process of times. We give asymptotically exact total variation distances up to the first scales of disagreement. The dependence of the answer on the information retained can be substantial. There are examples where the complete list of labels has the proposed product law up to vanishing error, yet recording the discovery steps as well gives a positive limiting distance.

We use [the decorated path argument](decorated.md), denoted **D**, and [the independent clock comparison](late-clocks.md), denoted **C**. A reference such as D(7) denotes an equation of that paper. The geometric clocks of C have separate parameters for each vertex. This distinction will let us measure the error made by replacing their late discoveries by a common product law.

Related earlier results include the pendant-length optimization of [Cooper and Frieze](https://doi.org/10.1002/rsa.20201) on the giant component and the unvisited-set process of [Prata de Paula, Theorem 3](https://impa.br/wp-content/uploads/2017/08/tese_dout_.alan_prata_paula.pdf#page=22). We study the loss caused by sampling every label from one common law while keeping a separate list of rounded times.

## 1. The laws and the comparison

Use the following parameters of D.
$$
\begin{gathered}
 \rho=\frac{d}{e^d-1},\qquad a=-\log\rho,\qquad
 K=\lceil 2\Lambda/d\rceil,\qquad m=\Lambda/(2a),\qquad A=a/m,\\
 v=\operatorname{dist}(m,\mathbb Z),\qquad
 T=a(m^2-v^2),\qquad z_j=A((j-m)^2-v^2),\\
 Z_n=\sum_{j=1}^K e^{-z_j},\quad
 \gamma_j=e^{-z_j}/Z_n,\quad
 c_n=\log Z_n+a/d,\quad b_n=T+mc_n,\\
 \mu_j=n\rho^j,\qquad \lambda_j=1/j-1/(j^2d).
\end{gathered}
 \tag{2}
$$
Thus $m\to\infty$, $K\sim4m$ and $T$ is the maximum of $j(\Lambda-aj)$ over the integer lengths $1\le j\le K$. Write $J$ for a random length with distribution $\gamma$, and let
$$
 J_n=\{1\le j\le K:|j/m-1|\le(\log\Lambda/\Lambda)^{1/4}+2/m\}.
$$

### The selected labels

Repeatedly delete vertices with fewer than $10^{-10}d$ remaining neighbors. Call the deleted vertices low and the survivors high. This gives the unique largest induced graph of minimum degree at least $10^{-10}d$, since such a graph survives every deletion. Use degrees $d_i$ in the original graph.

A selected label of length $j$ is a leaf $i$ satisfying the following conditions.

* A component of the induced low graph is a tree of size at most $K$ with just one edge to the high graph. Its outside endpoint $b(i)$ has no other low neighbor and has degree within $2d^{3/4}$ of $d$.
* The vertex $i$ is the unique vertex in that tree farthest from $b(i)$, at distance $j$.

Use $D_j$ for these labels and $D=\bigcup_{j\in J_n}D_j$. For $i\in D_j$ write $j(i)=j$ and let $C(i)$ count the edges from the $j$ low vertices on the path to its root to vertices off the path. For labels outside the selected classes use length and count zero. As in D give $i\in D_j$, $j\in J_n$, weight
$$
 w_j=e^{-\lambda_j b_n}.
$$
Normalize these weights on $D$ to obtain the distribution $\sigma_H$, defined with high probability. We may choose any default distribution otherwise.

### A reference list

Sample $Y_1,\ldots,Y_r$ independently with law $\sigma_H$. Independently choose mutually independent mean-one exponentials $E_1,\ldots,E_r$. Use either of the two scales
$$
 \mathcal V=V=\sum_i d_i\qquad\text{or}\qquad
 \mathcal V=v_n=n(d+2\rho).
$$
For a deterministic real shift $\zeta=\zeta_n$ define
$$
 X_l=-\log(E_1+\cdots+E_l),\qquad
 M_l=\max\{1,\lceil\mathcal V(b_n+m(X_l+\zeta))\rceil\}.
 \tag{3}
$$
Keep the order shown even for ties. The probability of any tie tends to zero in our range.

Write $\Phi$ for the standard normal distribution function and
$$
 \Psi(h)=2\Phi(h/2)-1\qquad(h\ge0).
$$
We use $d_{\rm TV}$ for the supremum of the absolute difference in probabilities over all events.

**Theorem 1.** Let $1\le r=r_n$ be integers satisfying
$$
 r=O(R_n),\qquad R_n=\min\{d,m^2/(\log m)^2\}.
 \tag{4}
$$
Take $\zeta=o(1)$ with $\sqrt r\,|\zeta|=O(1)$, in particular $\zeta=0$. Define
$$
 U_r=\frac rd,\qquad
 B_r=\frac{r(\log r)^2}{m^2}\operatorname{Var}(J),\qquad
 H_r=r\left(\zeta+\frac{\log r}{m}\mathbb E(J-m)\right)^2 .
 \tag{5}
$$
For each row below the total variation distance between the indicated laws of lists of length $r$ is $\Psi(h)+o(1)$. The errors converge to zero in probability over the connected graph, uniformly in $x$.
$$
 \begin{array}{l l l}
 \text{Walk data} & \text{Reference data} & h^2\\
 \hline
 I_l & Y_l & U_r+B_r\\
 j(I_l) & J_l & B_r\\
 (j(I_l),C(I_l)) & (J_l,C_l) & B_r\\
 N_l & M_l & H_r\\
 (I_l,N_l) & (Y_l,M_l) & U_r+B_r+H_r\\
 (j(I_l),C(I_l),N_l) & (J_l,C_l,M_l) & B_r+H_r
 \end{array}
 \tag{6}
$$
Here $J_l$ and $C_l$ are independent samples with respective laws $\gamma$ and $\operatorname{Pois}(m\rho)$, all mutually independent and independent of the times. The last row also holds after omitting the side counts. In the label comparisons one may equivalently sample a length with law $\gamma$ and then a uniform label of that length in $D$, with any default on an unavailable length.

For $\zeta=0$ the joint label and step comparison uses
$$
 h^2=\frac rd+\frac{r(\log r)^2}{m^2}\mathbb E[(J-m)^2].
 \tag{7}
$$
The difference between this second moment and the variance in the first row is observable through the discovery steps alone. Choosing
$$
 \zeta=-\frac{\log r}{m}\mathbb E(J-m)
 \tag{8}
$$
removes that contribution. With $\zeta=0$ all distances vanish if $r=o(R_n)$. Section 6 gives examples showing why each scale in (4) arises.

We prove the theorem by first approximating the list with another product law. Its labels favor leaves whose roots have smaller degree. Its length weights also account for the earlier time of the $r$-th last discovery.

## 2. Shape counts and the degrees at the roots

For any deterministic function $\phi$ on the integers with $|\phi|\le 3$, possibly varying with $n$, put
$$
 B=1+\operatorname{Bin}(n-1,p),\qquad \bar\phi=\mathbb E\phi(B),\qquad
 X_{jc}^\phi=\sum_{\substack{i\in D_j\\ C(i)=c}}\phi(d_{b(i)}).
$$
Here $B$ denotes an auxiliary random variable. Write $p_{jc}=\Pr(\operatorname{Pois}(j\rho)=c)$. We need the following quantitative form of D(15) for some absolute $c_0>0$.
$$
 \sup_{j\in J_n}\mathbb E\sum_{c\ge0}
 \left|X_{jc}^\phi/\mu_j-\bar\phi p_{jc}\right|
 =O(e^{-c_0\sqrt d}).
 \tag{9}
$$
The outer expectation is over the conditioned graph. It precedes the supremum over lengths. We give the extra details because $d$ can grow arbitrarily slowly.

### The precision in the path counts

The relative errors in D(6) and D(7) are $O(e^{-c_1d})$ for some $c_1>0$. Indeed the initial and final failures of the exploration there are bounded by sums of $e^{-\Omega(dt)}$ over $t\ge1$ and $(2ed e^{-d/3})^j$ over $j\ge1$. The intermediate range costs $n e^{-\Omega(n)}$. The Taylor errors and label and edge errors in D(7) and D(12) are $O(\Lambda^{O(1)}/n)$. Consequently the count before testing the outside root, for a prescribed shape restriction at length $j$, has expectation
$$
 (1+O(e^{-c_1d}))\mu_j
 \Pr(\text{the marked path with its side trees meets the restriction}).
 \tag{10}
$$
Take the $j$ vertices of a directed path after the root, with independent Poisson offspring trees of mean $\rho$ attached at them, counting each path vertex as the root of its side tree. Include the size cap $K$ in the restriction. This is the generating function calculation D(11)–D(12) with the factor in D(7) retained. Two disjoint prescriptions with distinct roots outside their union have the corresponding product estimate after summing over labels, by D(11) at the combined size.

Uniformly on $J_n$, the cap removes probability $O(e^{-c_1d})$. Indeed the moment of $\rho^{-1/2}$ raised to the number of extra vertices in one side tree is at most two by iteration of $u\mapsto\exp(\rho(\rho^{-1/2}u-1))$ from one. Thus the cap costs at most $2^j\rho^{(K-j)/2}=e^{-\Omega(\Lambda)}$. Failure of the unique deepest condition costs $O(\rho)$ by D, Section 4. The mark can have a child, or an ancestor at distance $l\ge1$ back from the mark can have a rival side descendant at distance $l$, with expected count $\rho^l$.

### One or two specified roots

After prescribing one tree or two disjoint trees of total size $s\le2K$, the remaining graph has the connected law on $n-s$ labels at the same $p$. Use the original deletion threshold. Each specified root there has probability $O(e^{-c_1d})$ of being low or having a low neighbor, allowing a decrease of $c_1$. Indeed the expected proportion of lows is $O(e^{-c_1d})$ by D(10) summed for whole low components of size at most $K$. The first crossing of $K$ and degree failures in D, Section 3 cost $e^{-\Omega(\Lambda)}$ by the witness sum and the star bound. Every low vertex has at most $10^{-10}d$ surviving high neighbors, so exchangeability suffices. The prescribed trees can be peeled inward without affecting the final high graph.

The joint laws of the edges incident to one or two fixed roots in the remaining graph differ in total variation from their ordinary unconditioned laws by $O(e^{-c_1d})$. To see this truncate the degrees at $2d$. The tails under both laws are $e^{-\Omega(d)}$ by the moment bound in D, Section 4, using a fixed small positive argument. For each atom at these degrees, prescribe all present edges and use the absent edges as a decreasing event in D(9). The ratio to the ordinary mass is at most
$$
 (1-2(1-p)^{n-s-1})^{-4d-2}=1+O(d e^{-d}).
$$
Summing over any event and its complement proves the assertion. Under the ordinary law, after adding the one attachment edge per root, the degrees can be coupled to independent copies of $B$ at cost $O((s+1)p)$. Resample the possible common edge and supply the missing trials. Failure of the required tolerance $2d^{3/4}$ then costs $O(e^{-c_2\sqrt d})$ by the binomial tail bound.

### Concentration with weights

It suffices to prove (9) for nonnegative $\phi$ by splitting into signs. Fix $j\in J_n$ and abbreviate $p_c=p_{jc}$, $x_c=X_{jc}^\phi/\mu_j$. The preceding inputs give, for $\epsilon_d=O(e^{-c_2\sqrt d})$ with a suitable $c_2>0$,
$$
\begin{gathered}
 \mathbb E x_c\le(\bar\phi+\epsilon_d)p_c,\qquad
 \sum_c\mathbb E x_c\ge\bar\phi-\epsilon_d,\\
 \mathbb E x_c^2\le(\bar\phi^2+\epsilon_d)p_c^2+O(p_c/\mu_j).
\end{gathered}
$$
For the upper estimates drop the cap and deepest condition in the shape sums. Before the restrictions the number of side edges is a sum of $j$ independent Poisson variables of mean $\rho$. The off-diagonal second moment uses the two-root estimate because distinct selected trees are disjoint with distinct outside roots. The diagonal term uses boundedness of $\phi$.

Expand the square and sum to obtain
$$
 \sum_{c=0}^K\frac{\mathbb E(x_c-\bar\phi p_c)^2}{p_c}
 \le O(\epsilon_d+(K+1)/\mu_j).
$$
Since $\mu_j\ge e^{\Lambda/3}$ eventually and the tail of $p_c$ beyond $K$ is bounded by the cap error, Cauchy–Schwarz proves (9).

For later use define
$$
 \theta(s)=(1-d/s)\mathbf1_{\{|s-d|\le2d^{3/4}\}}\quad(s\ge1),
 \qquad \theta_i=\theta(d_{b(i)})\quad(i\in D).
$$
Then
$$
 \mathbb E\theta(B)=O(1/d),\qquad
 \mathbb E\theta(B)^2=(1+o(1))/d,\qquad
 \mathbb E e^{-\theta(B)}=1+O(1/d).
 \tag{11}
$$
Indeed $Y=B-d$ has mean $O(1)$, second moment $(1+o(1))d$ and fourth moment $O(d^2)$ by expanding the centered sum of independent Bernoulli variables. On $|Y|\le2d^{3/4}$ the function is $Y/d+O(Y^2/d^2)$, while the binomial tail and Cauchy–Schwarz bound the discarded contributions. The final assertion follows by Taylor expansion.

## 3. Uniform length estimates

For two finite measures on a countable space write
$$
 \mathcal D(\nu,\nu')=\sum_i(\sqrt{\nu_i}-\sqrt{\nu_i'})^2.
$$
We also use the same notation for densities, replacing the sum by the appropriate integral. For probabilities $d_{\rm TV}\le\sqrt{\mathcal D}$ by Cauchy–Schwarz. The identity $1-\mathcal D/2=\sum_i\sqrt{\nu_i\nu_i'}$ for probability measures shows that the squared distance $\mathcal D$ of $r$-fold products is at most $r$ times the one-coordinate distance. We will use $\mathcal D$ also before normalization. Normalizing masses bounded below away from zero, or first multiplying by a common bounded positive weight with bounded reciprocal, costs at most a constant factor. For normalization use the triangle inequality for the square roots and the reverse triangle inequality for their norms.

Set
$$
 B_*=4r+\log R_n,\qquad L_*=\log B_*,\qquad
 t_*=b_n-mL_*,\qquad \delta_j=(j-m)/m .
$$
Here $B_*\to\infty$, $B_*=O(R_n)=O(\Lambda^{2/3})$, $L_*=O(\log m)$ and $t_*\sim T$, by $md\sim\Lambda/2$. Define $p^0_j=\mu_j w_j$. We will use
$$
\begin{gathered}
 B_*\mathcal D(p^0,\gamma)=o(1),\qquad
 \sum_j\mu_j e^{-\lambda_j t_*}\sim B_*,\qquad
 \sum_{j\notin J_n}\mu_j e^{-\lambda_j t_*}=o(1),\\
 \sum_j(p_j^0+\gamma_j)|\delta_j|^k
 =O_k(m^{-k}+\Lambda^{-k/2})\qquad(k=1,2,3,4).
\end{gathered}
 \tag{12}
$$

### The two nearest integers

The basic identity, valid for all $j$ in (2), is
$$
 \log(\mu_j e^{-\lambda_j(b_n+mu)})
 =-\frac mj(z_j+c_n+u)+\frac{b_n+mu}{j^2d}.
 \tag{13}
$$
It follows from $T-j(\Lambda-ja)=a((j-m)^2-v^2)$. For any fixed $k>0$,
$$
 Z_n\asymp1+A^{-1/2},\qquad
 \sum_j\gamma_j z_j^k=O_k(1).
 \tag{14}
$$
Indeed take the pair $\lfloor m\rfloor,\lfloor m\rfloor+1$. At distance $l\ge1$ beyond either end of the pair one has $z_j\ge A l^2$. This bounds the sum of $e^{-z_j/2}$ by $O(1+A^{-1/2})$. For the lower bound use a nearest length and the interval $|j-m|\le A^{-1/2}$, which stays inside the range since $\sqrt A\,m=\sqrt{\Lambda/2}$ and $K\sim4m$. Now use $z^k e^{-z}\le C_k e^{-z/2}$. In particular $c_n=O(\log m)$ and $c_n=O(1)$ if $A\ge1$.

Call a length central if
$$
 z_j\le
 \begin{cases}
 50\log\Lambda,&m\ge(\log\Lambda)^2,\\
 \sqrt m,&m<(\log\Lambda)^2 .
 \end{cases}
$$
All such lengths are in $J_n$ eventually by $|\delta_j|\le1/(2m)+\sqrt{2z_j/\Lambda}$. In the second case only the indicated nearest pair can be central, since $A>\Lambda/(2(\log\Lambda)^4)$.

For $j<K/32$ one has $\lambda_j t_*\ge3\Lambda$ eventually by $T\sim K\Lambda/8$. For $j\ge K/32$ we have $1/5\le m/j\le9$ eventually, giving from (13)
$$
 \mu_j e^{-\lambda_j t_*}\le C B_*^9 e^{-z_j/5}.
$$
When $m\ge(\log\Lambda)^2$, the sum of this bound over the noncentral lengths is $O(K\Lambda^6\Lambda^{-10})=o(1)$. In the other case $B_*^9=O(m^{18})$, so even a discarded member of the pair costs $o(1)$. The other lengths have $z_j\ge A$. With $u=0$ in (13) the same bounds hold for $p^0$ without the factor $B_*^9$. These estimates and (14) show that the noncentral contributions to $B_*\sum_j(p_j^0+\gamma_j)$ tend to zero and their contributions to the moments in (12) are $O(m^{-k}+\Lambda^{-k/2})$.

### Accuracy on central lengths

At $u=0$ the log ratio in (13) to $\gamma_j$ is
$$
 (1-m/j)(z_j+c_n)+\frac{b_n}{j^2d}-\frac ad.
$$
Its absolute value on central lengths is at most
$$
 C\big((1+z_j+c_n)|\delta_j|+m^{-2}+(\log m)/\Lambda\big)=o(1)
$$
uniformly. Use the two cutoffs above for the last equality. Hence the moments in (12) follow from (14). For the squared distance bound, square this estimate and average against $\gamma$. Using $m^{-2}\le 2/\Lambda$ if $A<1$ and $c_n=O(1)$ otherwise, the cost after multiplication by $B_*$ is at most
$$
 C B_*\big(m^{-2}+(\log m)^2/\Lambda\big)=o(1)
$$
by (4). For $u=-L_*$ the log ratio to $B_*\gamma_j$ has the additional term $(m\lambda_j-1)L_*=(m/j-1-m/(j^2d))L_*$. Here $(m/j-1)L_*=o(1)$ and the other term is $O(L_*/\Lambda)=o(1)$ uniformly on the central lengths. This proves (12).

### Returning to the random graph

Define
$$
 W_*=\sum_{j\in J_n}w_j|D_j|,\qquad
 \pi_j^*=\sigma_H\{i:j(i)=j\}.
$$
Use $o_{\mathbb P}(1)$ and $O_{\mathbb P}(1)$ for randomness over $H$. Applying (9) for any fixed finite list of functions and summing with weights $p^0_j$ gives
$$
 \sum_{j\in J_n}\sum_c
 \left|w_j X_{jc}^\phi-\bar\phi p_j^0 p_{jc}\right|
 \le e^{-c_3\sqrt d}
 \tag{15}
$$
with high probability for a constant $c_3>0$. Indeed $\sum p_j^0=O(1)$ by (12), so Markov's inequality after the sum suffices. Use first $\phi=1$. Since $\mathcal D$ is at most the sum of absolute differences, (12) and (15) imply
$$
 \sqrt{B_*}\,|W_*-1|=o_{\mathbb P}(1),\qquad
 B_*\mathcal D\big(\mathcal L_{\sigma_H}(j(i),C(i)),
                  (\gamma_j p_{jc})_{j,c}\big)=o_{\mathbb P}(1).
 \tag{16}
$$
For the first assertion compare the norms of the unnormalized square roots. In particular all the probability laws are defined with high probability. Also the moments of $|\delta_j|^k$ under $\pi^*$ are $O_{\mathbb P}(m^{-k}+\Lambda^{-k/2}+e^{-c_3\sqrt d})$ for $1\le k\le4$.

We may replace $p_{jc}$ in (16) by the probabilities of $\operatorname{Pois}(m\rho)$. Indeed the squared distance for two Poisson laws of means $x,y$ is $2-2\exp(-(\sqrt x-\sqrt y)^2/2)$ by the exponential series. Averaging gives the bound
$$
 \frac{\rho}{m}\mathbb E[(J-m)^2]=O(\rho/m+\rho/a),
$$
which remains $o(1)$ after multiplication by $B_*\le O(d)$. Similarly, comparing the length marginal $\pi^*$ with $\gamma$ in (16), length sampling followed by a uniform choice within the length agrees with $\sigma_H^{\otimes r}$ up to vanishing variation distance. One may use the same rule on an unavailable length for both distributions, since such lengths have mass zero under $\pi^*$.


## 4. A product law with adjusted weights

For $i\in D_j$, $j\in J_n$, put
$$
 \beta_i=-\theta_i-\delta_j\log r,\qquad
 Z_*=\sum_{i\in D}\sigma_H(i)e^{\beta_i},\qquad
 \sigma_H^\beta(i)=\sigma_H(i)e^{\beta_i}/Z_* .
 \tag{17}
$$
Here $\max_{i\in D}|\beta_i|=o(1)$ uniformly by the root tolerance and the definition of $J_n$, since $\log r=O(\log m)$. In particular $Z_*=1+o(1)$.

**Proposition 2.** Throughout (1) and (4), the law of $(I_l,N_l)_{l\le r}$ has total variation distance $o_{\mathbb P}(1)$ from the list in (3) with labels independently sampled from $\sigma_H^\beta$ and shift $\log Z_*$. The error is uniform in $x$.

### The geometric clocks and the retained labels

Use $W$ for the one-step transition matrix and $r_i$ for the least eigenvalue of $V(I-W)$ with vertex $i$ grounded. Write $L=\lceil\Lambda^{10}\rceil$ and use the parameters of C(2),
$$
 s_i=d_i\Pr_i(\tau_i^+>L),
$$
with $\tau_i^+$ the first strictly positive return step. These satisfy $s_i=r_i+O(n^{-1+o(1)})$ uniformly by C(8). By Theorem 1 of C we can replace the walk list by the last $r$ independent geometric clocks of parameters $s_i/V$ with variation cost $o_{\mathbb P}(1)$, since $r\rho=O(d\rho)=o(1)$.

Realize the geometric clocks by rounding $\mathcal V$ times independent exponential times **up** to the next integer. The correct exponential rates are
$$
 \widehat r_i=-\mathcal V\log(1-s_i/V)=r_i+O(n^{-1/5}).
 \tag{18}
$$
Indeed $\max_i d_i\le10\Lambda$ and $|V-v_n|\le n^{3/4}$ with high probability by D, Section 3 and D(8). Using these adjusted rates permits the deterministic scale $v_n$ even for exact integer steps.

Write $q_i=\exp(-\widehat r_i t_*)$. We claim
$$
 \max_i q_i\le n^{-1/13},\qquad
 \sum_{i\notin D}q_i=o_{\mathbb P}(1).
 \tag{19}
$$
Apply C, Sections 1–3 at the deterministic time $t_*$, taking $R=\sum_j\mu_j e^{-\lambda_j t_*}\sim B_*$ in C(4). Here $R\to\infty$ and $R\rho=o(1)$. The survival probabilities there agree with $q_i$ to relative error $O(n^{-1/5}\Lambda^2+n^{-1+o(1)})$ by C(8) and (18), since $t_*=O(\Lambda^2)$. This gives the maximum bound from C(10).

For the sum in (19), the parents and siblings in C(12) have total mass $o_{\mathbb P}(1)$. The second type of leaf in C, Section 3, with several exits from the low component, has total mass $O(R e^{-c_4 d})$ in expectation on the typical graph event for some $c_4>0$. Indeed in C(15) the two arms of length one cost at most $2e^{0.001d}$ relative to $\mu_j$, and the effective distance improvement saves at least $d/5$ in the exponent there. All other multi-exit cases outside that type were already discarded in C(12). For a single-exit tree at central depth in the sense of C, (9) there gives a survival upper bound of $C'e^{-\lambda_j t_*}$. Depths outside $J_n$ therefore cost $o(1)$ in expectation by (10) and (12). Among the remaining unique deepest vertices, failure of the root test costs $O(R e^{-c_2\sqrt d})$ in expectation by Section 2. These bounds and Markov's inequality prove (19).

### A more accurate rate at a selected leaf

We need, uniformly over $i\in D_j$, $j\in J_n$,
$$
 \widehat r_i=\frac1j-\frac1{j^2d_{b(i)}}+
                  O\left(\frac1{j^2d^2}\right).
 \tag{20}
$$
Here is a refinement of the energy comparison D(22)–D(24) for one leaf. Write $b=b(i)$, $k=d_b-1\sim d$ for the number of high neighbors of $b$. The upper trial function in D(23) gives $r_i\le1/(j+1/k)+O(n^{-1/3})$. It uses the optimum value at $b$, value one off the tree and $b$, linear interpolation to zero at $i$, and constant values along all side branches.

For the lower bound remove $b$ from the high graph. The remaining graph has unnormalized Laplacian gap at least $c_5d$ for a fixed $c_5>0$. Indeed the full high graph has gap at least $2c_5d$ eventually by its minimum degree and normalized gap, minimizing the squared deviations about a constant. Extend a mean-zero vector on the remainder by zero at $b$. Removing the incident edges loses at most its squared norm, proving the assertion after decreasing $c_5$ if needed.

Let $g$ be the principal eigenfunction at the mark $i$, with stationary mean one, extended by zero at $i$. By C(7), its squared stationary norm is $1+O(n^{-1+o(1)})$, and its ordinary mean $u_0$ on the remaining high graph is $1+O(n^{-1/3})$. The latter follows by Cauchy–Schwarz since the graph has order $(1-o(1))n$ and stationary weights there are bounded below by a constant times $1/n$. Writing $w=g(b)$, the high graph energy is at least
$$
 \sum_{\substack{z\sim b\\z\text{ high}}}
       \big((w-g(z))^2+c_5d(g(z)-u_0)^2\big)
 \ \ge\ k\,\frac{c_5d}{1+c_5d}(w-u_0)^2.
$$
Add $w^2/j$ from the marked path and minimize over $w$. Since the energy equals $r_i\|g\|_\pi^2$, this gives
$$
 r_i\ge\frac{1-O(n^{-1/3})}{j+(1+1/(c_5d))/k}.
$$
The two bounds, $k=d_b-1$, and (18) prove (20).

### Comparison of two intensity measures

In coordinates $u=(t-b_n)/m$ the exponential clock at $i\in D_j$ has density on $u\ge-L_*$ given by
$$
 f_i(u)=q_i a_i e^{-a_i(u+L_*)},\qquad a_i=m\widehat r_i .
$$
Compare it to
$$
 g_i(u)=\sigma_H(i)e^{\beta_i}e^{-u},\qquad
 Q_i=\int_{-L_*}^\infty g_i(u)\,du=B_*\sigma_H(i)e^{\beta_i}.
$$
The claim is
$$
 \sum_{i\in D}\int_{-L_*}^\infty(\sqrt{f_i(u)}-\sqrt{g_i(u)})^2du
   =o_{\mathbb P}(1).
 \tag{21}
$$
In fact
$$
 \begin{aligned}
 a_i-1&=-\delta_j+O(\delta_j^2+1/\Lambda),\\
 (\widehat r_i-\lambda_j)b_n
    &=\frac{b_n}{j^2d}\theta_i+O(1/d),\\
 \log(q_i/Q_i)
    &=\log W_*-(\widehat r_i-\lambda_j)b_n
        +(a_i-1)L_*+\theta_i+\delta_j\log r.
 \end{aligned}
 \tag{22}
$$
Use (20) and $j\sim m$ for the first two relations and substitute the definitions for the third. In particular the sign of the leading length correction is negative for $j>m$. Since
$$
 \left|\frac{b_n}{j^2d}-1\right|
  \le C\big(|\delta_j|+m^{-2}+(\log m)/\Lambda+(\log d)/d\big),
$$
the log ratio is bounded in absolute value by a constant times
$$
 |\log W_*|+(1+|L_*-\log r|)|\delta_j|+
 L_*(\delta_j^2+1/\Lambda)+m^{-2}+(\log m)/\Lambda+(\log d)/d.
 \tag{23}
$$
All terms are uniformly $o_{\mathbb P}(1)$ since $L_*=O(\log m)$. In particular $\sum_{i\in D}q_i\sim B_*$ in probability.

The integral at $i$ on the left of (21) equals
$$
 (\sqrt{q_i}-\sqrt{Q_i})^2+
 2\sqrt{q_i Q_i}\,\frac{(\sqrt{a_i}-1)^2}{1+a_i}
 \ \le\ C Q_i\big(\log^2(q_i/Q_i)+(a_i-1)^2\big).
$$
Use (16), (22)–(23) and the moment bounds following (16). For clarity, $L_*=O(\log d)$ as well and $|L_*-\log r|=O(1+\log\log R_n)$. The errors involving $e^{-c_3\sqrt d}$ are therefore negligible even after multiplication by $B_*L_*^2$. The remaining deterministic bounds, besides the first term in (16), are at most constant multiples of
$$
 B_*\left[
 (1+\log^2\log R_n)(m^{-2}+\Lambda^{-1})
 +(\log m)^2(m^{-4}+\Lambda^{-2})+
 \frac{(\log d)^2}{d^2}\right]=o(1).
$$
Here use both bounds in (4) and $d/\Lambda\sim1/(2m)$. This proves (21).


### Coupling the point processes

By (19) only the selected labels need to be kept on $u\ge-L_*$. For each such label, the independent clock gives one point with probability $q_i$, with conditional density $f_i/q_i$. Replace its count by an independent Poisson variable of mean $q_i$ and use the same conditional density for each point. The counts can agree except with probability $O(q_i^2)$ by comparing the masses at zero, one and at least two, and one point can be shared when both counts are one. The total error is $O(\sum q_i^2)=o_{\mathbb P}(1)$ by (19) and (22).

For finite intensity densities $f,g$ the laws of the Poisson samples have affinity
$$
 \int\sqrt{dP_f\,dP_g}
 =\sum_{k\ge0} e^{-(\int f+\int g)/2}
      \frac{(\int\sqrt{fg})^k}{k!}
 =\exp(-\mathcal D(f,g)/2).
$$
This follows by randomly ordering the points conditional on their count. Apply (21) with counting measure on labels and Lebesgue measure on times. It follows that the two Poisson samples agree under a coupling except with probability $o_{\mathbb P}(1)$.

For the intensities $g_i$ the labels are independent with law $\sigma_H^\beta$, independently of the times. The substitution $w=Z_*e^{-u}$ gives a unit-rate Poisson process on $(0,B_*Z_*]$. Its count is at least $r$ with probability tending to one by the variance bound and the definition of $B_*$. Extend the process independently beyond that interval. The first $r$ positions are the partial sums of independent mean-one exponentials. Transforming back gives the shift $\log Z_*$ in (3).

Finally, on $u\ge-L_*$ the total intensity is bounded by $O(B_*)$ and has integral $O(B_*)$. The expected number of pairs of positions within $1/(\mathcal V m)$ is $O(B_*^2/(\mathcal V m))=o(1)$ by integrating the pair density. This rules out ties between retained points on rounding. The expected count in the first interval of width $1/(\mathcal V m)$ is also $o(1)$, excluding interference from points below the cutoff. The same tie bound applies to the reference law with shift $\zeta=o(1)$. This proves Proposition 2. $\square$

## 5. Computing the distances

We give a comparison for arbitrary finite label distributions. They may vary with $n$. Let $\sigma$ be a probability measure on labels and $\beta$ a real function there with $\|\beta\|_\infty=o(1)$, and write $Z=\mathbb E_\sigma e^\beta$. Compare the following two lists.

* The first list has independent labels of law $\sigma$ and ordered times $X_l+\zeta$ as in (3), before rounding and rescaling. The labels are independent of the whole time process.
* The second list has independent labels of law $\sigma^\beta=e^\beta\sigma/Z$ and an independent time process $X_l+\log Z$.

Put $b=\beta-\zeta$ with $\zeta=o(1)$. Suppose $r\mathbb E_\sigma b^2=O(1)$. Then the variation distances for the joint list and for the labels alone are respectively
$$
 \Psi\big(\sqrt{r\mathbb E_\sigma b^2}\big)+o(1),\qquad
 \Psi\big(\sqrt{r\operatorname{Var}_\sigma\beta}\big)+o(1).
 \tag{24}
$$
The first assertion persists after the rounding in (3) in our range.

### A likelihood on the ordered times

Write $D_b=\mathbb E_\sigma e^b$. Under the first law the log likelihood ratio of the second law to the first is
$$
 \mathcal L=\sum_{l=1}^r b(Y_l)-(D_b-1)\sum_{l=1}^r E_l .
 \tag{25}
$$
Indeed the joint density at descending times $u_1>\cdots>u_r$ and their labels has a factor for each marked intensity and the probability of no further points above $u_r$. The two intensities at label $i$ have respective densities $\sigma(i)e^{\zeta-u}$ and $\sigma(i)e^{\beta(i)-u}$. The difference of their total tail masses at $u_r=X_r+\zeta$ is $(D_b-1)e^{-X_r}$.

Let $h^2=r\mathbb E_\sigma b^2$. The mean in (25) is $-h^2/2+o(1)$ by Taylor expansion, since $r\mathbb E_\sigma|b|^3=o(1)$. The variance is
$$
 r(\operatorname{Var}_\sigma b+(D_b-1)^2)=h^2+o(1).
$$
The sum of the third absolute centered moments of the independent summands is $o(1)$ by boundedness of $\|\beta\|_\infty+|\zeta|=o(1)$ and the finite third moment of the exponentials. On any subsequence with $h\to h_0>0$ the central limit theorem thus gives the normal law of mean $-h_0^2/2$ and variance $h_0^2$. If $h\to0$, the log likelihood tends to zero in probability by the same moment bounds.

Variation distance equals the expectation of $(1-e^{\mathcal L})_+$ under the first law. This is a bounded continuous test. Integrating it for the displayed normal law gives $2\Phi(h_0/2)-1$, also zero when $h_0=0$. Subsequence selection proves the joint assertion. For labels alone set $\zeta=\log Z$ to make the times identical and independent of the labels in the two laws. Then $r\mathbb E_\sigma(\beta-\log Z)^2=r\operatorname{Var}_\sigma\beta+o(1)$ since $\log Z=\mathbb E_\sigma\beta+O(\operatorname{Var}_\sigma\beta)$. This proves the other assertion.

The rounding in (3) cannot increase the distance. For a matching lower bound replace $u_r$ in (25) by $(M_r/\mathcal V-b_n)/m$, which is observable. Except for the cutoff at one the change in $\mathcal L$ has expected absolute value at most
$$
 |D_b-1|\,r/(\mathcal V m)
$$
under the first law, since rounding shifts $u_r$ upward by at most $1/(\mathcal V m)$ and $\mathbb E e^{-X_r}=r$. The cutoff at one has probability $o(1)$ by $b_n/m\sim\Lambda/2$ and Markov's inequality for $e^{-X_r}$. Use the event that the rounded log likelihood is negative as a test on the rounded data. When $h\to h_0>0$ its sign agrees with the original sign with probability $1-o(1)$ under the first law. The same holds under the second law by Cauchy–Schwarz, since
$$
 \mathbb E e^{2\mathcal L}
 =\left(\frac{\mathbb E_\sigma e^{2b}}{2D_b-1}\right)^r=O(1)
$$
by $r\mathbb E_\sigma b^2=O(1)$. Thus the test loses $o(1)$ in the difference of probabilities. At $h_0=0$ the upper bound already suffices. This proves the rounding assertion.


### The two sources of variance

Apply (24) conditionally with $\beta_i$ in (17). Write $\mathbb E_*$ for expectation under $\sigma_H$ and $b_j^0=-\delta_j\log r$. From (12),
$$
 r\mathbb E(b_J^0)^2=O(1),\qquad
 \max_{j\in J_n}|b_j^0|=o(1).
$$
The contribution to the second moment from outside $J_n$, even after multiplication by $r$, is $o(1)$ by the noncentral estimates in Section 3. Equation (16) then gives
$$
 \begin{aligned}
 \sqrt r\,|\mathbb E_* b_{j(i)}^0-\mathbb E b_J^0|&=o_{\mathbb P}(1),\\
 r\,|\mathbb E_* (b_{j(i)}^0)^2-\mathbb E (b_J^0)^2|&=o_{\mathbb P}(1).
 \end{aligned}
 \tag{26}
$$
For the first estimate use the variation bound on $J_n$ and Cauchy–Schwarz on its complement. For the second compare the norms of the square roots multiplied by $\sqrt r\,|b_j^0|$ using (16).

Use (15) for $\theta$ and $\theta^2$ together with (11). We obtain
$$
 \sqrt r\,\mathbb E_*\theta_i=o_{\mathbb P}(1),\qquad
 r\mathbb E_*\theta_i^2=r/d+o_{\mathbb P}(1),\qquad
 r\mathbb E_*[\theta_i b^0_{j(i)}]=o_{\mathbb P}(1).
 \tag{27}
$$
For the last assertion the absolute expectation, before multiplying by $r$, is at most $O(d^{-1}\sup_{J_n}|b^0_j|)+O(e^{-c_3\sqrt d})$ with high probability. Consequently
$$
 \begin{aligned}
 r\operatorname{Var}_*(\beta_i)&=U_r+B_r+o_{\mathbb P}(1),\\
 r\mathbb E_*(\beta_i-\zeta)^2&=U_r+B_r+H_r+o_{\mathbb P}(1).
 \end{aligned}
$$
Proposition 2 and (24) give the two label comparisons. For times alone use (24) with a single label and constant tilt $\log Z_*$. The expansion $\log Z_*=\mathbb E_*\beta_i+O_{\mathbb P}(1/r)$ has error $o_{\mathbb P}(1/\sqrt r)$, since for bounded $r$ the sup norm of $\beta$ tends to zero. Thus the expression for the times alone is $H_r+o_{\mathbb P}(1)$. All applications with random graph inputs follow by restricting to graph events of probability tending to one where the errors above are bounded by deterministic sequences tending to zero. The comparison (24) then applies to any sequence from those events.

### Forgetting the root degree

We justify replacing the labels by lengths and side counts in the adjusted law. Let $\bar\phi=\mathbb E e^{-\theta(B)}$ as in (11). Equation (15) for $e^{-\theta}$ and $1$ implies
$$
 \sum_{j,c}\left|
 \sum_{\substack{i\in D_j\cap D\\ C(i)=c}}
  \sigma_H(i)(e^{-\theta_i}-\bar\phi)
 \right|=O_{\mathbb P}(e^{-c_3\sqrt d}).
$$
Hence the joint law of length and count under $\sigma_H^\beta$ can first be replaced by that under $\sigma_H$ tilted only by $b_j^0$, at variation cost $o_{\mathbb P}(1/r)$ per sample. The extra multiplier $e^{b_j^0}$ is uniformly bounded above and below on $J_n$. Use (16), its Poisson replacement, and the bounded-weight rule preceding (12). The resulting product can be replaced at vanishing cost by the law of $r$ independent pairs with single-pair law
$$
 \frac{\gamma_j e^{b_j^0}}{\sum_k\gamma_k e^{b_k^0}}
      \Pr(\operatorname{Pois}(m\rho)=c).
$$
To apply the bounded-weight rule, first set $b_j^0=0$ off $J_n$. Restoring the values there costs $o(1)$ over all $r$ samples since $e^{b_j^0}\le r$ and $r^2\gamma(J_n^c)=o(1)$ by Section 3. In (24) one can keep the truncation, whose effect on the first two scaled moments is negligible by (26). This also treats the countable range of $c$ since the extra Poisson variables are independent with identical law in both lists.

The shift of the adjusted times remains $\log Z_*$. It differs from $\log\mathbb E e^{b_J^0}$ by $o_{\mathbb P}(1/\sqrt r)$ by (26)–(27) and the variance expansion used above, with the same tail convention. By (24) for a single label, replacing one shift by the other changes the times by $o_{\mathbb P}(1)$ in variation. Apply (24) to the lengths using $b_j^0$ as the tilt. This gives $B_r$ for lengths alone and $B_r+H_r$ with steps included. Thus all rows of (6) are proved. Finally (12) gives $r\mathbb E (b_J^0)^2=o(1)$ when $r=o(R_n)$, and the shift in (8) is admissible by the same bounds together with $m\to\infty$. This completes Theorem 1. $\square$

## 6. Boundary cases and sharpness

We give three applications with $\zeta=0$ and a fixed $\kappa>0$. The first two isolate the scales in (4).

1. Let $d=\Lambda^{1/3}$ and $r=\lfloor\kappa d\rfloor$. Then $m\sim\Lambda^{2/3}/2$. By (12), $B_r+H_r=o(1)$ and $U_r\to\kappa$. The distance for labels tends to $\Psi(\sqrt\kappa)>0$, even though the distance for lengths and times together tends to zero.
2. Take $q=\lfloor\Lambda^{1/4}\rfloor$ and choose $d$ so that $m=q+1/2$. Put $r=\lfloor\kappa m^2/(\log m)^2\rfloor$. There is a unique such $d$ because $-\log(d/(e^d-1))$ is strictly increasing from zero to infinity. We have $d\sim\Lambda^{3/4}/2$, $A\sim\sqrt\Lambda/2$, and $\gamma$ is concentrated on two equally weighted lengths $q,q+1$ up to exponentially small tails. Thus $U_r,H_r\to0$ and $B_r\to\kappa$, using $\log r\sim2\log m$. Even the length list has distance tending to $\Psi(\sqrt\kappa)$.
3. In the second example take $m=q+\eta$ with fixed $0\le\eta<1/2$. The length concentrates at $q$ up to exponentially small tails. Then $U_r,B_r\to0$ while $H_r\to4\kappa\eta^2$. This gives a vanishing label distance and a joint distance tending to $\Psi(2\sqrt\kappa\,\eta)$. At the integer center $\eta=0$ even the joint distance vanishes. For positive $\eta$ the centering adjustment in (8) is asymptotic to $\eta(\log r)/m$ and restores agreement.

### Rounding the center

The center $b_n$ in (2) uses the exact integer maximum. In this comparison we shift only the time center in (3), keeping the label law in (2) fixed. Changing $b_n$ by any bounded amount, including rounding it to an integer before converting to steps, changes $\zeta$ by $O(1/m)$. This costs $o(1)$ in total variation even with growing $r$, by $\sqrt r/m=O(1/\log m)$ and the times-only comparison in (24).

Replacing $T$ by the continuous maximum $\Lambda^2/(4a)$ changes $\zeta$ by $A v^2$. If $\sqrt r\, A v^2$ stays bounded and $A v^2\to0$, (5) accounts for this shift, including its sign. If $\sqrt r\, A v^2\to\infty$, the distance of the times alone tends to one. Indeed $X_r+\log r=O_{\mathbb P}(1/\sqrt r)$ by the gamma mean and variance when $r\to\infty$, and by tightness when $r$ is bounded. The adjusted shift $\log Z_*$ is $O_{\mathbb P}(1/\sqrt r)$ and rounding in normalized time costs at most $1/(\mathcal V m)$ with high probability. Thus the times of the $r$th discoveries from the end in the two lists can be separated by a threshold halfway between the unshifted and shifted centers. In particular ignoring the integer maximum would change the conclusion in the half-integer example.


For completeness, with fixed $r$ and $A v^2\to c\in(0,\infty)$, the limiting times-only distance is
$$
 F_r(e^c u_0)-F_r(u_0),\qquad
 u_0=\frac{rc}{e^c-1},
$$
where $F_r$ is the distribution function of a sum of $r$ independent mean-one exponentials. In (25) use the unshifted first law, a single label and constant tilt $c$. The positive log likelihood event is $e^{-X_r}<u_0$. This gives the displayed difference. The boundary has probability zero in the limit, so rounding and shifts tending to zero leave the result unchanged.

## 7. Numerical checks

The [check script](check_many.py) compares the squared distances and Poisson affinities of Section 4 with numerical integrals and count sums in five examples, with errors below $10^{-8}$. It also tests the integer maximum and identity (13) on 1,569 combinations including integer centers and half-integer ties.

A two-label calculation checks the distinction between the two distances in (24). Take equal baseline probabilities with tilts $-1/(2\sqrt r)$ and $3/(2\sqrt r)$, and $\zeta=0$. The scaled variance is one and the scaled second moment is $5/4$. Conditional on the number of labels of the second kind, the event of positive log likelihood in (25) is a threshold event on a gamma variable. Under the second law that variable has rate $\mathbb E_\sigma e^\beta$. The script evaluates the resulting binomial sums and gamma probabilities, with the latter computed by finite Poisson sums.
$$
 \begin{array}{r r r}
 r & \text{Labels} & \text{Labels and times}\\
 \hline
 16 & 0.3746701 & 0.4425078\\
 64 & 0.3808047 & 0.4333362\\
 256 & 0.3823877 & 0.4286129\\
 1024 & 0.3827897 & 0.4262337\\
 4096 & 0.3828910 & 0.4250421\\
 \text{Limit} & 0.3829249 & 0.4238499
 \end{array}
$$
Run `python3 -ESB check_many.py` to reproduce the [output](check_many.txt), including the tests at zero tilt and fixed shifts of either sign. These checks concern the deterministic comparisons and do not require a random graph sample.
