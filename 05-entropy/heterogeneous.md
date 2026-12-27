# Joint entropy concavity when there is one collision

**Research draft.** The September 15 update to [Amir's answer](https://mathoverflow.net/a/515134) on [Neunhäuserer's question](https://mathoverflow.net/questions/514729) asked about Case 2 of the heterogeneous three-variable problem. This case has weights $(u,v,u+v)$ for distinct positive $u,v$. We show that the entropy has **negative definite Hessian throughout the open cube** in that case, and prove the same result for a single subset-sum relation of any size at least three.

Here the Bernoulli variables are independent with possibly different success probabilities. The equal-parameter conjecture on arbitrary positive weights remains separate. The example by ssssnnnn in the same MathOverflow thread disproves unrestricted joint concavity for the weights $(1,1,2)$.

[Amir's September 15 update](https://mathoverflow.net/a/515134) asked about $(u,v,u+v)$ with distinct positive $u,v$. This case and the single-collision Hessian result have several public proofs, including [rochefall](https://github.com/rochefall/open-math-research/blob/038d65972d729dc16c17e1cc89f80cadf5b6ada2/results/bernoulli-complementary-collision.md), [the FlareZ123 discussion](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/single-collision-joint-concavity-agent51.md) and [salogelTorres](https://github.com/salogelTorres/bernoulli-single-collision-entropy). We retain the proof here for comparison and use in the extensions.

## The single relation

For a list of positive weights $w_i$, call two disjoint, nonempty sets $U,W$ with equal weight sums a reduced relation. Count a relation only once, up to interchanging its sides.

**Theorem.** Suppose there is exactly one reduced relation $U,W$, with $m=|U\cup W|\ge3$. Let $X_i$ be independent Bernoulli variables with parameters $p_i$, and write $H$ for the Shannon entropy in nats of $\sum_i w_i X_i$. Then $H$ is jointly concave on the closed cube and its Hessian is negative definite on the open cube.

For instance, take the weights $1,2,4,\ldots,2^{m-2}$ and their total $2^{m-1}-1$, for any $m\ge3$. Binary uniqueness gives just one relation. The three-variable case allows any distinct $u,v>0$ in place of the first two weights.

**Proof.** Every collision reduces to $U,W$ upon removing the common subset. Thus the output identifies all the bits outside $U\cup W$. On this support it merges precisely the two configurations $U,W$ and makes no other identifications. The entropy is the sum of the outside binary entropies and the entropy of this merged law.

Complement the bits on $W$, an affine change of parameters which preserves definiteness of the Hessian. Relabel the remaining $m$ coordinates and write $p_i$ for the new parameters. The merged atoms are now the all-ones and all-zeros configurations. Put
$$
q_i=1-p_i,\quad \lambda_i=p_iq_i,\quad
a=\prod_i p_i,\quad b=\prod_i q_i,\quad c=\frac{ab}{a+b}.
$$
The entropy of the merged law is
$$
H_0=\sum_i h(p_i)-L(a,b),\qquad
L(a,b)=(a+b)\log(a+b)-a\log a-b\log b ,
$$
with $h$ binary entropy. Set $D=-\operatorname{diag}(\lambda_i)\nabla^2 H_0\operatorname{diag}(\lambda_i)$. In the open cube differentiation gives
$$
\begin{aligned}
D_{ii}&=\lambda_i-c,\\
D_{ij}&=a\log(1+b/a)q_iq_j+b\log(1+a/b)p_ip_j-c
\qquad(i\ne j).
\end{aligned} \tag{1}
$$
Indeed the Hessian of $L$ contributes the quadratic form $-c(da/a-db/b)^2$, while the second derivatives of $a,b$ vanish on the diagonal and give the two logarithmic terms off the diagonal.

Fix $i\ne j$ and put $r=p_iq_j+q_ip_j$. The inequalities $0<\log(1+x)\le\sqrt{x}$ for $x>0$ and $c\le\sqrt{ab}/2$ give
$$
|D_{ij}|\le\max(1-r,1/2)\sqrt{ab}. \tag{2}
$$
For the logarithm integrate $1/(1+x)\le 1/(2\sqrt x)$ from zero.

Write $P=\prod_{k\ne i,j}p_k$ and $Q=\prod_{k\ne i,j}q_k$. A weighted harmonic mean is at most the corresponding arithmetic mean, so
$$
\frac c{\lambda_i}=
\left(\frac{q_i}{p_jP}+\frac{p_i}{q_jQ}\right)^{-1}
\le q_i p_j P+p_i q_j Q<1.
$$
In particular the diagonal is positive. Interchanging $i,j$ and multiplying the two resulting lower bounds for $D_{ii}/\lambda_i,D_{jj}/\lambda_j$ gives
$$
\frac{D_{ii}D_{jj}}{\lambda_i\lambda_j}
\ge (1-rP)(1-rQ).
$$
The difference between the product of the bounds and the right side is $q_i p_j p_i q_j(P-Q)^2$. Since $ab=\lambda_i\lambda_j P Q$,
$$
D_{ii}D_{jj}\ge ab(1/P-r)(1/Q-r)\ge ab(2^{m-2}-r)^2. \tag{3}
$$
To check the last step, expand $1/P=\prod_{k\ne i,j}(1+q_k/p_k)$ and $1/Q=\prod_{k\ne i,j}(1+p_k/q_k)$. Corresponding nonconstant terms are reciprocal. After subtracting $r$ from the two constant terms, Cauchy-Schwarz gives (3).

By (2) and (3),
$$
\frac{|D_{ij}|}{\sqrt{D_{ii}D_{jj}}}
\le\frac{\max(1-r,1/2)}{2^{m-2}-r}
<\frac1{2^{m-2}}\le\frac1{m-1}.
$$
For the strict step use $0<r<1$ and $2^{m-2}\ge2$. Scaling $D$ to unit diagonal therefore gives a symmetric strictly diagonally dominant matrix with positive diagonal, hence a positive definite matrix. This proves the interior claim. Continuity yields joint concavity on the closed cube.

## Independent blocks

The same conclusion holds if the indices partition into blocks, each with one such reduced relation or none, and equality of the total sums implies equality of each block sum. The total sum then identifies the tuple of independent block sums, so their entropies add. For integer blocks this condition can be arranged by rescaling each new block by an integer greater than the total weight of all preceding blocks.
