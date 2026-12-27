# Failure of joint concavity with five distinct weights

[Amir's September 15 update](https://mathoverflow.net/a/515134) reports a counterexample by ssssnnnn to joint entropy concavity for the weights $(1,1,2)$. Here is an example where **every weight is different**. The [common-parameter question](https://mathoverflow.net/questions/514729) remains separate.

Other five-distinct-weight obstructions include [a family starting with $(1,2,3,4,8)$](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/review-a-distinct-monotone-agent13.md). The example below keeps the total of the biases fixed.

Take independent Bernoulli variables with weights and success probabilities
$$
w=(1,2,3,4,7),\qquad
p=\left(\frac12,\frac12,\frac1{10}+t,\frac1{10}-t,\frac14\right),
\qquad |t|<1/10.
$$
Let $H(t)$ be the Shannon entropy in nats of their weighted sum. Then
$$
8 H''(0)=\log\frac{6\,354\,349\,903\,867}{5\,038\,848}-\frac{38\,740}{3\,441}>0.
$$
Hence joint concavity fails even along a line on which the sum of all success probabilities is fixed.

## Direct computation

The first two variables supply a uniform shift on $\{0,1,2,3\}$. Put $Q_k(t)=\Pr(\sum_i w_i X_i=k)$. Expanding the other three factors and averaging over this shift gives the following table, with every derivative evaluated at zero. Each row applies to each indicated index individually.

| $k$ | $1600 Q_k$ | $16 Q_k'$ | $8 Q_k''$ |
|---|---:|---:|---:|
| 0–2 | 243 | 0 | −3 |
| 3 | 270 | 3 | 0 |
| 4–6 | 54 | 0 | 6 |
| 7 | 111 | −3 | −1 |
| 8–9 | 84 | 0 | −4 |
| 10 | 93 | 1 | −3 |
| 11–13 | 18 | 0 | 2 |
| 14 | 10 | −1 | 0 |
| 15–17 | 1 | 0 | −1 |

Write the last three columns as $u_k,v_k,z_k$. Since $\sum z_k=0$,
$$
8H''(0)=-\sum_k z_k\log u_k -50\sum_k\frac{v_k^2}{u_k}.
$$
The product $\prod_k u_k^{-z_k}=243^9\,111\,84^8\,93^3/(54^{18}18^6)$ exceeds $3^{12}$. The rational term is $38\,740/3\,441<12$. Using $e<3$ proves the sign without approximating any logarithms.

[The exact checker](verify_distinct.py) enumerates all 32 Bernoulli configurations, verifies the table and checks both rational inequalities. To obtain an example in any larger dimension, adjoin distinct weights successively greater than the total of all earlier weights and fix their parameters. Their contributions are independently recoverable and add only a constant to the entropy.
