# An alternative polynomial check for the cone bound

This is a second way to check [inequality (6) of the covariance argument](covariance.md). It replaces the exponential calculations and the truncation of the $z$ domain with an exact calculation on polynomials. It uses the same probabilistic reduction to (6).

Set $\gamma=1/b\ge1$, $c=1-\sigma\in[1/4,1]$ and $z>0$. Put

$$
T=1-e^{-\gamma z},\qquad
Q=\int_0^z e^{-u}\frac{e^{cu}-1}{e^{cz}-1}
            (1-e^{-(\gamma-1+c)u})\,du .
$$

We want $aT+2(1-a)Q\le29/50$ where $a=1/(2\gamma)$. Since $2Q\le T$ by the estimate preceding (6), we may first increase $a$ alone. We may then increase $\gamma$ in $T$ and in the last factor of $Q$. In the exponential ratio we may decrease $c$, since the ratio decreases with $c$ for $0\le u\le z$.

## The polynomials

Take $n=20$, $v=e^{-z/n}$ and
$J_k(v)=n(1-v^k)/k=\int_0^z e^{-ku/n}\,du$.
On each of the $140\cdot15$ rectangles

$$
i\le n\gamma\le i+1,\quad d\le nc\le d+1,
\qquad n\le i<8n,\quad n/4\le d<n,
$$

increase $a$ to $A=n/(2i)$. In the ratio use $c=d/n$, and elsewhere use $c=(d+1)/n$, $\gamma=(i+1)/n$. Then
$T\le 1-v^{i+1}$ and

$$
Q\le \frac{v^d}{1-v^d}
   \left(J_{n-d}-J_n-J_{i+2}+J_{i+2+d}\right).
$$

Thus it suffices to check nonnegativity on $[0,1]$ of

$$
(1-v^d)\left(\frac{29}{50}-A(1-v^{i+1})\right)
-2(1-A)v^d\left(J_{n-d}-J_n-J_{i+2}+J_{i+2+d}\right).
$$

For $\gamma\ge8$ take $i=8n$, $d=n/4$ and replace $T$ and the final factor of $Q$ by one. This gives one more polynomial, with $v^{i+1}$ and the last two $J$ terms removed.

## Checking the signs

After clearing rational denominators with a positive multiplier, let $P(v)=\sum_k p_kv^k$ be one such polynomial of degree $m$. Its coefficients in the Bernstein basis $\binom mj v^j(1-v)^{m-j}$, multiplied by $m!$, are

$$
b_j=\sum_{k=0}^j p_k \binom jk k!(m-k)! .
$$

The identity follows from the binomial theorem. If all $b_j\ge0$, then $P\ge0$ on the full interval. Otherwise split at the midpoint by repeated adjacent averaging. More explicitly, let $b^{(0)}=b$, $b_j^{(r+1)}=b_j^{(r)}+b_{j+1}^{(r)}$. For $r=0,\ldots,m$, the left row uses $2^{m-r}b_0^{(r)}$ in order, and the right row uses $2^{m-r}b_{m-r}^{(r)}$ in reverse order. These are the two rows for the half intervals, with an additional common multiplier $2^m$. Indeed the left row before this multiplier replaces $b_r$ by the average of $b_j$ for $j$ binomial with parameters $r,1/2$. Sampling $r$ itself as a binomial with parameters $m,v$ then gives a binomial with parameters $m,v/2$. Reversing the indices gives the right row.

[The verifier](verify_covariance_poly.py) uses integer coefficients throughout the sign checks. It fails if a subdivision beyond depth three is needed. The [recorded run](covariance_poly.txt) checks 2,101 polynomials through degree 199.

~~~sh
python3 -B verify_covariance_poly.py > covariance_poly.run
diff -u covariance_poly.txt covariance_poly.run
~~~
