# Joint concavity for separated subset-sum relations

**Research draft.** This extends the [one-relation theorem](heterogeneous.md) on independent Bernoulli variables with different parameters. The supports of the relations can overlap, and their number is unbounded.

Represent each reduced relation by a vector $\sigma\in\{-1,0,1\}^n$ with $\sum_i w_i\sigma_i=0$, excluding zero. The two orientations $\sigma,-\sigma$ describe one relation. On the support, a sign $+1$ prescribes bit one and a sign $-1$ prescribes bit zero.

**Theorem.** Suppose that for any two different reduced relations, on the intersection of their supports their signs agree in at least three places and disagree in at least three places. Then the entropy of $\sum_i w_i X_i$ is jointly concave in the independent Bernoulli parameters. With at least two relations, the Hessian is negative definite throughout the open cube.

The separation condition is unchanged when either orientation is reversed. A single relation of support size two just identifies a pair of equal weights whose sum is recoverable separately. That case follows from the [Shepp–Olkin theorem of Hillion and Johnson](https://arxiv.org/abs/1503.01570). All larger single relations are covered by [the one-relation proof](heterogeneous.md).

## 1. Allocating the diagonal terms

Take at least two relations, so each has at least six positions. Write $R$ for a relation and $I$ for its support. The two orientations specify two patterns on $I$. The event that either pattern occurs is disjoint from the corresponding event of every other relation, by separation. Since every collision becomes a reduced relation on removing common coordinates, each nonsingleton fibre is a pair. The entropy is the sum of the individual binary entropies minus one loss $L(a,b)$ per relation, as in [the one-relation proof](heterogeneous.md). Indeed the probabilities of the two patterns are $a,b$, and the probabilities of all common outside configurations sum to one. The loss $L$ is homogeneous of degree one.

For $i\in I$ let $E_i(R)$ be the event that the bits on $I\setminus\{i\}$ match one of the two patterns exactly. Write $E_{ij}(R)$ for a match there except at $j\in I\setminus\{i\}$. For each fixed $i$ one has pointwise
$$
\sum_{R:\,i\in I}
\left(\mathbf 1_{E_i(R)}+\frac12\sum_{j\in I\setminus\{i\}}\mathbf 1_{E_{ij}(R)}\right)
\le 1. \tag{1}
$$
Within one relation these events are disjoint. If an exact match coexists with any match for another relation, orient both by the matched patterns. They differ only possibly at $i$ and one error position, which is impossible. If three one-error matches occur, two of their matched patterns prescribe the same bit at $i$. Those two differ at most at their error positions, again impossible.

Set $\lambda_i=p_i(1-p_i)$ and consider the negative Hessian scaled on both sides by $\operatorname{diag}(\lambda_i)$. Each binary entropy supplies diagonal term $\lambda_i$. For each relation assign a share of this term according to the expectation of its summand in (1). It remains to see that the assigned diagonal plus the scaled Hessian of $L(a,b)$ is positive definite on $I$.

## 2. Pairwise estimates

Within this one relation complement bits to make its two patterns all ones and all zeros. This only conjugates the scaled matrix by a diagonal sign matrix. Write $p_i$ for these local parameters, $q_i=1-p_i$, $a=\prod_{i\in I}p_i$, $b=\prod_{i\in I}q_i$, $c=ab/(a+b)$. By (1) of [the one-relation proof](heterogeneous.md) the assigned diagonal entry minus the loss in curvature is
$$
a q_i+b p_i-c+\frac12\sum_{j\in I\setminus\{i\}} A_{ij},
\qquad A_{ij}=\lambda_i\Pr(E_{ij}(R))
 =a q_i q_j/p_j+b p_i p_j/q_j.
$$
The first three terms sum to a strictly positive number since $c<\min(a,b)$. It therefore suffices to prove
$$
\left|a\log(1+b/a)q_i q_j+b\log(1+a/b)p_i p_j-c\right|
 \le\frac12\sqrt{A_{ij}A_{ji}}. \tag{2}
$$
Indeed this makes the two-by-two matrix with the expression inside the absolute value as off-diagonal entry and $A_{ij}/2,A_{ji}/2$ on the diagonal positive semidefinite. Sum these matrices over pairs.

**Lower bound.** Write $D$ for the expression inside the absolute value. The logarithmic coefficients are both at least $c$ by $\log(1+z)\ge z/(1+z)$. Thus $D\ge-c(p_i q_j+q_i p_j)$. On the other hand $A_{ij}\ge\lambda_i(a q_j/p_j+b p_j/q_j)$, so
$$
A_{ij} A_{ji}\ge(a q_i^2+b p_i^2)(a q_j^2+b p_j^2)
 \ge ab(p_i q_j+q_i p_j)^2.
$$
The last difference is $(a q_i q_j-b p_i p_j)^2$. Use $c\le\sqrt{ab}/2$.

**Upper bound.** Put $x=\sqrt{q_i q_j}$, $y=\sqrt{p_i p_j}$, $U=ax^2/y$, $V=by^2/x$. Cauchy-Schwarz gives both $x+y\le1$ and $U+V\le\sqrt{A_{ij}A_{ji}}$. We use the elementary bound
$$
F(z)=\log(1+z)-z/(1+z)\le\frac{729}{784}z^{1/3}\quad(z>0). \tag{3}
$$
Since $x^2+y^2\le1$,
$$
\begin{aligned}
D&\le a F(b/a)x^2+b F(a/b)y^2\\
 &\le \frac{729}{784}
       (x U^{2/3}V^{1/3}+y U^{1/3}V^{2/3})
 \le\frac12(U+V).
\end{aligned}
$$
For the last step, either mixed power is at most $2^{2/3}(U+V)/3$ by maximizing at a fixed sum, and $(729/784)\,2^{2/3}/3<1/2$. This proves (2). Summing proves the Hessian assertion for every variable in a relation. A variable in none retains its full positive diagonal. Continuity gives the assertion on the closed cube.

To check (3), the sign of the derivative of $F(z)/z^{1/3}$ is the sign of $g(z)=3z^2/(1+z)^2-F(z)$. Here $g(0)=0$, $g'(z)=z(5-z)/(1+z)^3$, and $g(27)>0$ since $\log 28<7/2$ by the exponential series through degree six. Thus the ratio increases through $27$. At $27$ it is smaller than $3\cdot27^{5/3}/28^2=729/784$. Beyond $27$, the derivative of $F(z)$ divided by that of $z^{1/3}$ is $3z^{5/3}/(1+z)^2$, decreasing from $729/784$. Integration proves (3).

## 3. Examples with many overlapping relations

Let $d\ge3$ and $m=2^d$. Index $m$ base weights by the binary vectors $v$ of length $d$. In any fixed order give these indices the weights $1,B,\ldots,B^{m-1}$ with $B=m+2$. For each binary vector $u$ append one auxiliary weight, the absolute value of the signed sum of the base weights with signs $(-1)^{u\cdot v}$, taking the dot product modulo two. The largest base weight exceeds the sum of the preceding ones, so these auxiliary weights are positive.

The $m$ sign rows are orthogonal because for nonzero $u$ exactly half of the dot products are odd. Distinct rows therefore agree on $m/2$ base indices and disagree on $m/2$. The $m$ defining relations are all the reduced relations. Indeed, in any relation expand the auxiliary weights. Each base coefficient has absolute value at most $m+1<B$, so reduction modulo $B$ and successive division force each coefficient to vanish. If $k$ auxiliary weights occur, their signed rows sum to a vector of squared Euclidean norm $km$. The base coefficients of the original relation can cancel only a vector of squared norm at most $m$. Thus $k\le1$, and $k=0$ gives no nonzero relation. The theorem applies to all these lists.
