# A recovery rule for unequal degrees

The [simple inverse rule](recovery.md) uses nearly uniform last-vertex probabilities. The following rule also works when the probability of a specific label being last varies by a polynomial factor across labels. The only additional calculation is fitting independent exponential rates by strictly convex minimization.

**Theorem 9.** Let $P$ be the finishing matrix of a sequence of connected simple graphs under (1) of [the unequal-degree note](precise.md). Thus for some reference degree $d$ we have $d/(\log n)^3\to\infty$, all degrees $d_i$ comparable to $d$ uniformly, and $\lambda_2(L)\ge\kappa d$ for a fixed $\kappa>0$. The following rule recovers all edges for sufficiently large $n$. It does not require $d$ or any of the constants in the hypotheses as input.

1. Take column averages $p_i=n^{-1}\sum_x P_{xi}$, **including** the zero diagonal.
2. For independent rate-one exponential random variables $Y_1,\ldots,Y_n$, minimize
   $$
   \Phi_p(u)=\mathbb E\max_i(\log Y_i-u_i)+\sum_i p_i u_i
   \qquad\text{on }\sum_i u_i=0 .
   $$
   Let $\widehat r_i=e^{u_i}$ at the unique minimizer.
3. Set $\widehat R_{ii}=0$ and for $i\ne j$ use the one-dimensional integral
   $$
   \widehat R_{ij}=\frac{\widehat r_j}{p_i}
   \int_0^\infty e^{-(\widehat r_i+\widehat r_j)t}
        \prod_{k\notin\{i,j\}}(1-e^{-\widehat r_k t})\,dt.
   $$
4. Calculate $S=(I-\widehat R)P^{-1}$. For $j\ne i$, declare $ij$ an edge if and only if
   $$
   S_{ij}>\tfrac12\max_{k\ne i} S_{ik}.
   $$

The expectation in Step 2 is just a definition of the objective. Its gradient can be calculated by one-dimensional integrals as well. The statement concerns exact input and does not assert a bound on bit complexity or on the accuracy needed for numerical integration.

## 1. Independent exponential rates

For positive rates $r_i=e^{u_i}$ let $w_i(r)$ denote the probability that $Y_i/r_i$ is the largest among the independent variables. The maximum is almost surely attained at a unique label. The derivative of the maximum with respect to $u_i$ is minus the indicator that $i$ wins, up to a null set. Difference quotients are bounded in absolute value by one. Thus
$$
\nabla\Phi_p(u)=p-w(r),\qquad
w_i(r)=r_i\int_0^\infty e^{-r_i t}\prod_{j\ne i}(1-e^{-r_j t})\,dt .
\tag{1}
$$
This gradient can be used for Step 2 without sampling.

For any strictly positive probability vector $p$ the minimizer exists and is unique. By (15) of [the unequal-degree note](precise.md) the Hessian is a weighted Laplacian with strictly positive weights on every undirected pair. Its restriction to the sum-zero subspace is positive definite. For coercivity, take an index minimizing $u_i$ in the expectation and let $p_{\min}=\min p_i>0$. Then
$$
\Phi_p(u)\ge\mathbb E\log Y_1+p_{\min}(\max_i u_i-\min_i u_i).
$$
The right hand side tends to infinity with the norm on the sum-zero subspace. Since the gradient has sum zero, the minimizer satisfies $w(\widehat r)=p$. The minimizer varies continuously with $p$ in the interior of the probability simplex, by the invertible Hessian on this subspace and uniqueness.

## 2. Accuracy of the fitted rates

By Lemma 1 of [the unequal-degree note](precise.md), uniformly
$$
p_i=(1+O(\zeta))w_i(r),\qquad \zeta=(\log n)/d,\qquad r_i=d_i/d .
\tag{2}
$$
Including the diagonal changes the mean there by a factor $(n-1)/n$, within this error. In particular the $p_i$ are positive. We may normalize the true rates by a common factor to have $\sum_i\log r_i=0$. This preserves $w(r)$ and the ratios $b_{ij}(r)/r_i$ in that note. The true rates still lie in some fixed compact subinterval of $(0,\infty)$.

Consider the straight segment of probability vectors from $w(r)$ to $p$. Their log-coordinate deviations from $w(r)$ are uniformly $O(\zeta)$. Along the segment the normalized minimizing vector $u$ of Step 2 starts at $(\log r_i)_i$. As long as its sup norm distance from this starting vector is at most one, the rate lists lie in a common fixed compact subinterval. Lemma 2 of [the unequal-degree note](precise.md) therefore bounds this distance by $O(\zeta/\log n)=O(1/d)$, since both vectors have sum zero. By continuity the distance cannot reach one for large $n$. The same lemma now gives, uniformly for $i\ne j$,
$$
\log\frac{b_{ij}(\widehat r)/\widehat r_i}{b_{ij}(r)/r_i}=O(\zeta).
\tag{3}
$$

## 3. Recovering the edges

The row sums of $\widehat R$ are one. In the notation of (2) of [the unequal-degree note](precise.md), integration by parts gives $\sum_{j\ne i}b_{ij}(\widehat r)=\widehat r_i w_i(\widehat r)$ by differentiating the product over $k\ne i$ in (1). Step 3 therefore gives a stochastic matrix.

Write $c_i=-(LP)_{ii}$, $T=\operatorname{diag}(c_i)^{-1}L$ and $R=I+TP$. By (16) of [the unequal-degree note](precise.md), together with (2) and (3) here,
$$
|\widehat R_{ij}-R_{ij}|=O(\zeta p_j).
\tag{4}
$$
Each row of the difference has sum zero. The contraction and column bound in (17)–(18) of that note consequently give
$$
\max_{ij}|S_{ij}+T_{ij}|=O(\zeta).
$$
Indeed $P$ is invertible there, and for any row $b$ of $\widehat R-R$ the unique zero-sum $z$ satisfying $z(I-R)=b$ obeys $|z_j|=O(\zeta p_j)$. Then $-bP^{-1}=zT$ has entries $O(\zeta)$ by the degree bounds.

In row $i$ the off-diagonal entries of $-T$ are either zero or $1/c_i$. The latter occur precisely on the neighbors of $i$. By (5) and (16) of [the unequal-degree note](precise.md), $1/c_i\ge c n^\gamma/d$ for some constants $c,\gamma>0$, which is asymptotically larger than $\zeta$. Each row has at least one neighbor. Thus the rowwise threshold in Step 4 separates the two values uniformly, as required. $\square$

## 4. Numerical illustration

Run `python3 -B verify_estimator.py` alongside [verify_cuts.py](verify_cuts.py). The [example implementation](verify_estimator.py) computes exact finishing matrices for small complete bipartite graphs, then fits the rates by damped Newton iteration with floating-point arithmetic. For convenience it evaluates the integrals by expanding the products, which is exponential in the order and can suffer from severe cancellation. The [output](estimator.txt) illustrates the distinction between estimating the rate ratios and getting the edges right. For $K_{2,4}$ the fitted ratio is approximately $3.13$ while the true ratio is $2$, yet every threshold decision is correct. For $K_{2,2}$ the rule returns the complete graph, consistent with the known coincidence for cycles.
