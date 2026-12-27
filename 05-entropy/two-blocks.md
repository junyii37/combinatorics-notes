# A common-parameter family with two arbitrary block sizes

**Research draft.** In [Neunhäuserer's entropy question](https://mathoverflow.net/questions/514729) take $n$ weights equal to one and $m$ weights equal to $n$. The first block can represent the second weight by using all its bits. The resulting collisions involve different subset sizes and can have arbitrarily large multiplicities.

**Theorem.** For any integers $n\ge2$, $m\ge1$, let $X\sim\operatorname{Bin}(n,p)$ and $Y\sim\operatorname{Bin}(m,p)$ be independent. The entropy in nats of $X+nY$ has strictly negative second derivative for $0<p<1$. In particular it is strictly concave on $[0,1]$.

The [weighted-sum formulation](https://mathoverflow.net/a/515134) shows that this covers every ordering of the two blocks' weights in the original shift construction. The proof uses only elementary inequalities and binomial differentiation.

## 1. Binomial curvature

Write $q=1-p$, $\lambda=pq$, $b_{s,j}=\binom{s}{j}p^j q^{s-j}$ with zero values off the support, and $H_s=H(\operatorname{Bin}(s,p))$. We use
$$
-\lambda H_s''\ge 1+(s-1)2^{-s}\quad(s\ge1),
\qquad
-\lambda H_2''=2-4\lambda\log2. \tag{1}
$$
For $s=1$ this is immediate. Write $\mathbb E_s$ for expectation with $J\sim\operatorname{Bin}(s,p)$. For fixed $f$, differentiating $\mathbb E_s f(J)$ gives $s\mathbb E_{s-1}\Delta f(J)$, with $\Delta f(j)=f(j+1)-f(j)$. Apply this twice to $H_s=sh(p)-\mathbb E_s\log\binom{s}{J}$ where $h$ is binary entropy. This yields
$$
-\lambda H_s''=s-s(s-1)\lambda\,
\mathbb E_{s-2}\left[\log\left(1+\frac1{J+1}\right)
 +\log\left(1+\frac1{s-1-J}\right)\right].
$$
Use $\log(1+1/k)\le(1/k+1/(k+1))/2$ by convexity of the reciprocal. The binomial theorem gives
$$
\mathbb E_{s-2}\frac1{J+1}=\frac{1-q^{s-1}}{(s-1)p},\qquad
\mathbb E_{s-2}\frac1{J+2}=\frac{sp-1+q^s}{s(s-1)p^2}.
$$
Adding the symmetric terms gives the lower bound
$$
\frac12\left(\sum_{j=1}^s(p^j+q^j)+s(p^s+q^s)\right).
$$
Substitution of $p^j+q^j\ge2^{1-j}$ proves (1).

## 2. Merging the endpoints

In passing from $(X,Y)$ to $X+nY$ only $(n,j)$ and $(0,j+1)$ merge for each $0\le j<m$. Put
$$
A_j=p^n b_{m,j},\qquad B_j=q^n b_{m,j+1},
\qquad L_A=\sum_{j=0}^{m-1} A_j\log(1+B_j/A_j).
$$
Define $L_B$ by interchanging the symbols and let $L=L_A+L_B$. Thus
$$
H(X+nY)=H_n+H_m-L.
$$
We will upper-bound $-\lambda L''$. Denote
$$
C=\sum_{j=0}^{m-1}\frac{A_jB_j}{A_j+B_j},\qquad
D=\sum_{j=0}^{m-1}\sqrt{A_j B_j}\le\lambda^{n/2}
$$
by Cauchy-Schwarz on the binomial masses. We need
$$
C\le D/2,\qquad
L_A-C\ge0,\qquad L_B-C\ge0,\qquad
L_A+L_B-2C\le D/2. \tag{2}
$$
The first three follow by the arithmetic-geometric mean inequality and $\log(1+x)\ge x/(1+x)$. The last follows upon applying
$$
h(u)\le 2u(1-u)+\frac12\sqrt{u(1-u)}
$$
at $u=A_j/(A_j+B_j)$ and multiplying by $A_j+B_j$.

For a proof of this binary entropy bound put $t=\sqrt{u(1-u)}$ and $F(u)=2t^2+t/2-h(u)$ on $[0,1/2]$. Then
$$
F''(u)=\frac{8t-32t^3-1}{8t^3}.
$$
As $t$ increases from zero to $1/2$ the numerator first increases then decreases, is negative at both endpoints and is positive at $u=1/12$. Thus there is a central interval of convexity flanked by two intervals of concavity. On the central interval use the tangent at $u=1/12$. Its slope and intercept are both positive,
$$
\frac53+\frac{5}{2\sqrt{11}}-\log11>0,\qquad
\frac1{72}+\frac1{4\sqrt{11}}-\log(12/11)>0.
$$
For example use $\sqrt{11}<10/3$, $\log11<12/5$ from the exponential series through degree eight, and $\log(1+x)\le x-x^2/2+x^3/3$ at $x=1/11$. The two outer intervals now follow by concavity since $F(0)=0$ and $F(1/2)=3/4-\log2>0$. Symmetry proves the bound.

## 3. Differentiating the loss

Take $p\le q$ by complementing the variables and write $r=p/q\le1$. Put $c=(q/p)^{n-1}$,
$$
z_j=c\frac{m-j}{j+1},\qquad g_j=\log(1+z_j),\qquad
\rho_j=\frac{z_j}{1+z_j}\quad(0\le j\le m).
$$
Then $z_j=B_j/A_j$ for $j<m$, while $g_m=\rho_m=0$.
Since the derivative of $\log(A_j/B_j)$ is $(n-1)/\lambda$, two differentiations of the merged entropy loss give
$$
-\lambda L''=T(p,q)+T(q,p)+\frac{(n-1)^2}{\lambda}C,\qquad
T(p,q)=-\lambda\sum_{j=0}^{m-1} A_j''g_j. \tag{3}
$$
Here $T(q,p)$ uses the interchanged probabilities and the reversed binomial index. In particular it replaces $L_A$ by $L_B$ and $c$ by $1/c$.

Expand $A_j''$ by the product rule. Differentiation of the binomial masses transfers to differences of $g$ with its current values held fixed, giving
$$
T(p,q)=-n(n-1)\frac qp L_A
 +2n\lambda p^{n-1} m\,\mathbb E_{m-1}[-\Delta g_J]
 +\lambda p^n m(m-1)\,\mathbb E_{m-2}[-\Delta^2 g_J].
\tag{4}
$$
The last term is omitted if $m=1$.

**First differences.** For $l=m-j\ge1$, insert the intermediate value $\log(1+c(l-1)/(j+1))$ between $g_j$ and $g_{j+1}$. Concavity of $\log(1+x)$ gives a first drop at most $g_j/l$. The second drop equals $\log(1+\rho_{j+1}/(j+1))$. Therefore
$$
m\,\mathbb E_{m-1}[-\Delta g_J]
 \le \frac1q\mathbb E_m g_J+\frac1p\mathbb E_m\rho_J
 =\frac{L_A/q+C/p}{p^n}.
$$
Indeed $m b_{m-1,j}/l=b_{m,j}/q$ and $m b_{m-1,j}/(j+1)=b_{m,j+1}/p$.

**Second differences.** Let $P_j=j+1+cl$. For $l\ge2$,
$$
-\Delta^2g_j=
\log\left(1+\frac{(c-1)^2}{P_j P_{j+2}}\right)
-\log\left(1+\frac1{(j+1)(j+3)}\right).
$$
This is nonpositive when $c\le2$, in particular for the reversed term $T(q,p)$.

For $c\ge1$ we claim $l(l-1)(-\Delta^2g_j)\le\sqrt{z_j}$. When $l=2$, use $\log(1+x)\le\sqrt x$ with $P_j\ge2c$ and $P_{j+2}\ge j+1$. When $l\ge3$, use $\log(1+x)\le x$ to obtain
$$
-\Delta^2 g_j\le\frac{c}{P_j(l-2)}
 =\frac{\rho_j}{l(l-2)}
 \le\frac{\sqrt{z_j}}{2l(l-2)}\le\frac{\sqrt{z_j}}{l(l-1)} .
$$
Since $m(m-1)b_{m-2,j}=l(l-1)b_{m,j}/q^2$, the last term of (4) is at most $rD$.

When $n=2$ we can use the sharper bound
$$
l(l-1)(-\Delta^2 g_j)\le (c-1)^2/c
$$
from $P_j\ge cl$, $P_{j+2}\ge l$. Thus the last term in (4) is at most $rp^2(c-1)^2/c=\lambda r(1-r)^2$, and at most zero when $r\ge1/2$.

## 4. Closing the bounds

Define $d_A=2n-n(n-1)/r$ and $d_B=2n-n(n-1)r$. Combining (3) and (4) gives
$$
-\lambda L''\le
\left(2n(n-1)+\frac{n+1}{\lambda}\right)C
+d_A(L_A-C)+d_B(L_B-C)+R,
$$
where $R=rD$ suffices, and for $n=2$ one can take $R=\lambda r(1-r)^2\mathbf 1_{\{r<1/2\}}$. We used $r+1/r=1/\lambda-2$. By (2) and $d_A\le d_B$,
$$
-\lambda L''\le
\left(n(n-1)+\frac{n+1}{2\lambda}+\frac{\max(0,d_B)}2\right)
\lambda^{n/2}+R. \tag{5}
$$

* For $n\ge4$ this is at most $(n^2+2n+3)/2^n<2$, by $\lambda\le1/4$. The bound decreases from $27/16$.
* For $n=3$ it is at most $\sqrt\lambda\{2+(9-2r)\lambda\}$. When $r\le1/2$ use $\lambda\le2/9$. When $r\ge1/2$ use $9-2r\le8$ and $\lambda\le1/4$. In both cases the result is at most two.
* For $n=2$ the bound is $3/2+(4-r)\lambda+R$. If $r\ge1/2$, $(4-r)r/(1+r)^2\le4/5$ by maximizing at $r=2/3$. Otherwise $(4-2r^2+r^3)r/(1+r)^2$ increases up to $r=1/2$, where its value is $29/36$. Indeed its derivative has numerator $4-4r-6r^2+2r^3+2r^4>0$ over denominator $(1+r)^3$. Hence (5) is at most $83/36$, strictly less than $3-\log2$ by the exponential series through degree five at $25/36$.

In every case (1) now gives $-\lambda H_n''-\lambda H_m''>-\lambda L''$. This proves the theorem by continuity at the endpoints.

## Independent examples

[The checker](verify_blocks.py) differentiates the probability polynomials directly and bounds the logarithms by rational intervals. Its [recorded run](blocks.txt) tests 245 pairs of block sizes and parameters, including the final loss bounds. It also checks six convolutions from the [large-weight extension](large-block.md). These examples are separate from the proof, which uses no enumeration.
