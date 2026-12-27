# A common curvature bound with a sharp intercept

The estimates in [the first proof](fibonacci.md) and [the initial-weight extension](fibonacci-initial.md) imply the following for **both** families treated in the extension. For every $N\ge2$,

$$
-\lambda H_N''\ge 2-\log 2+\frac{N-2}{200}.
$$

Equality occurs exactly at $N=2$, $p=1/2$ with the first two weights equal. In the embedding family this means $a_2=3$.

Write $K(U)=-\lambda U''$, $v_k=(K(I_{2k+3}))_+$ for increasing Fibonacci starts and take $p\le1/2$. We have $\sum v_k\le0.995$ and $v_0\le0.6$. For any $N\ge2$ the first-difference formula gives $K(F_{N+1}-F_N)\ge1/200$. Also

$$
K(F_3)\ge2.4,\quad K(F_4)\ge2.8,\quad K(F_5)\ge5-3v_0-v_1\ge3.008.
$$

For the last inequality use $v_1\le0.192$ when $p\ge1/10$. When $p<1/10$, $v_0\le0.216$ and $3v_0+v_1\le 2v_0+0.995$.

The extension gives $K(A_{s,j}(M))\le1.653$ for every correction, by the explicit sums in Section 2. For $M\le4$ the bound improves to $1.126$. Indeed for $p\le1/200$ this follows from $0.014+1.112$ for the entire sum. Otherwise at most the first two levels occur and $0.700+0.250$ suffices.

For real Fibonacci weights and $N\ge5$ use (3) of the extension to get

$$
K(H_N)\ge3.008+(N-5)/200-1.653>4/3+(N-3)/200 .
$$

At length four use $2.8-1.126$, and at length three use $2.4-0.7$. Both exceed $4/3+(N-3)/200$. In (4) of the extension the lower bound for $N\ge3$ is $1+2+(N-3)/200-1.653$, also sufficient. The increasing case already has the stronger estimate of the first proof.

Finally $4/3-1/200>2-\log 2$, for instance by the first two positive terms of $\log 2=2\operatorname{arctanh}(1/3)$. At length two $K(H_2)=2$ unless the weights coincide, in which case $K(H_2)=2-4\lambda\log2$. This proves the bound and its equality statement.
