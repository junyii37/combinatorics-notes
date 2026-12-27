# An overlap inequality for two coverage times

The following calculus lemma compares the probability of winning a race with the overlap of the two densities. It does not require a graph. It is useful because the [clock identities](clocks.md) prescribe both these quantities in the star case.

**Lemma.** Let $F,G$ be distribution functions on $[0,\infty)$, starting at zero with positive continuous densities $f,g$ on $(0,\infty)$. Suppose, for some $K>0$, that

$$
F(1-F)\le K f,\qquad G(1-G)\le K g.
$$

Write $p=\int_0^\infty Fg\,dt$ and $q=1-p=\int_0^\infty Gf\,dt$. Then

$$
K\int_0^\infty f g\,dt\ \ge\ \frac58 pq. \tag{1}
$$

We prove the stronger geometric bound

$$
P:=\int_0^\infty\max\{F(1-F)g,G(1-G)f\}\,dt\ \ge\ \frac58 pq.
\tag{2}
$$

It matters that the maximum is taken **inside** the integral.

## 1. Reduction to a mean difference

Interchange the distributions if necessary so $p\le1/2$. Set $s=G(t)$, $u(s)=F(G^{-1}(s))$, $w=s(1-s)$. The function $u$ increases from zero to one, with $\int_0^1 u=p$. Write

$$
h(s)=ps-\int_0^s u(v)\,dv,\qquad k(s)=\frac{h(s)}{w(s)}
=\frac1{1-s}\int_s^1u(v)\,dv-\frac1s\int_0^s u(v)\,dv .
$$

Thus $0\le k\le1$. In the variable $s$, take the convex combination with weights $1-k,k$ under the maximum. Integration by parts gives

$$
\begin{aligned}
P&=\int_0^1 \max\{u(1-u),wu'\}\,ds\\
 &\ge\int_0^1\{u(1-u)+hu'\}\,ds-J=pq-J,\\
J&=\int_0^1 k u(1-u)\,ds .
\end{aligned}
$$

Indeed $h$ vanishes at both endpoints and $h'=p-u$. All integrations by parts below can first be made on compact subintervals and then extended to the endpoints. Both $k$ and $wk'=h'-w'k$ are bounded. It remains to prove $J\le3pq/8$.

## 2. The range $1/7\le p\le1/2$

Substitution of $u=p-h'$ and $h=wk$ yields

$$
J=\int_0^1\left(pq\,k+\frac{2p-1}{2}w'k^2-\frac{k^3}3
                      -w^2 k(k')^2\right)ds . \tag{3}
$$

For the linear term in $h'$, $\int kh'=\int w'k^2/2$. For the quadratic term use

$$
\int k(h')^2
=\int\left((w')^2k^3+\tfrac23 ww'(k^3)'+w^2 k(k')^2\right)
=\int\left(k^3/3+w^2 k(k')^2\right),
$$

since $(w')^2+4w=1$ and $w''=-2$.

Put $d=(2p-1)w'$. Dropping the last term of (3) and maximizing the cubic over $k\ge0$ gives

$$
\max_{r\ge0}\left(pq\,r+\frac d2 r^2-\frac{r^3}3\right)
=\frac{(4pq+d^2)^{3/2}}{12}+\frac{pq\,d}{2}+\frac{d^3}{12}.
$$

This follows by shifting $r$ by $d/2$ or differentiating. The odd terms integrate to zero. With $x=(1-2p)^2\le25/49$ and $y=|1-2s|$, we obtain

$$
12J\le\int_0^1(1-x(1-y^2))^{3/2}\,dy
\le 1-x+\frac8{35}x^2\le\frac98(1-x).
$$

For the middle bound use $(1-z)^{3/2}\le1-3z/2+3z^2/7$ for $0\le z\le25/49$. Indeed the quadratic remainder divided by $z^2$ equals $(v+1/2)/(1+v)^2$ for $v=\sqrt{1-z}\ge2/3$, and this is at most $21/50<3/7$. The final inequality follows by checking $x=25/49$. As $1-x=4pq$, this proves the claim.

## 3. The range $0<p\le1/7$

Reverse the coordinate by putting $z=1-s$ and write $r(z)=u(1-z)$ and $a(z)=z^{-1}\int_0^z r(v)\,dv$. Thus $k(s)\le a(z)$ and $za'=r-a$. Use the nonnegative polynomial

$$
\Psi(a)=a^2(1-6a+12a^2)/24 .
$$

We claim for $0\le a,r\le1$ that

$$
a r(1-r)+\Psi(a)+(r-a)\Psi'(a)\le \frac{23}{72}r. \tag{4}
$$

Indeed $a\Psi'-\Psi=a^2(1-6a)^2/24$. Using
$ar^2+(a\Psi'-\Psi)\ge2r\sqrt{a(a\Psi'-\Psi)}$ reduces (4) to

$$
a+\Psi'(a)-2\sqrt{a(a\Psi'(a)-\Psi(a))}\le23/72.
$$

With $v=\sqrt{6a}\in[0,\sqrt6]$, multiplying the left side by 432 gives

$$
4v^6-9v^4+78v^2-12v^3|v^2-1|.
$$

For $v\le1$ this is at most 82. For $1\le v\le5/2$ put
$D(v)=138-4v^6+12v^5+9v^4-12v^3-78v^2$. Both following polynomials have positive coefficients, listed in ascending order.

| Polynomial | Coefficients |
|---|---|
| $(1+7t)^6D((1+13t)/(1+7t))$ | 65, 2010, 22575, 106924, 173343, 13242, 19505 |
| $(7+2t)^6D((13+5t)/(7+2t))$ | 19505, 38652, 413508, 418280, 151473, 20832, 632 |

For $t\ge0$ the substitutions cover the two intervals separated by $13/7$, including the upper endpoints by continuity. This proves (4) since $138/432=23/72$.

Apply (4) pointwise. Its two terms involving $\Psi$ sum to $(z\Psi(a(z)))'$. The boundary term at zero vanishes, so

$$
J\le\int_0^1 a r(1-r)\,dz\le \frac{23}{72}p-\Psi(p)
\le\frac{23}{72}p\le\frac38pq
$$

because $q\ge6/7$. This finishes (2) and hence (1).
