# A short proof of the overlap inequality

Keep the notation of [the overlap lemma](geometry.md). Make the symmetric change of variable $x=(F+G)/2$, write $y(x)=(F-G)/2$, and put $w=x(1-x)$, $W=w-y^2$. Then $y(0)=y(1)=0$, $|y'|\le1$, $|y|\le m=\min(x,1-x)$ and $W>0$ inside the interval. Swap $F,G$ if necessary so that $\mu=\int_0^1 y\,dx\ge0$. Then $\mu\le1/4$ and $p=1/2+2\mu$.

Expanding the two terms of the maximum as their mean plus the absolute half-difference gives

$$
P=\int_0^1 \big(W-w'yy'+|Wy'-w'y|\big)\,dx
=\frac16-2\int_0^1 y^2\,dx+\int_0^1 |Wy'-w'y|\,dx.
$$

Put $H(x)=\int_0^x(y-\mu)\,dt$. We claim $4|H|\le W$. Indeed $H=(1-x)\int_0^x y-x\int_x^1 y$. On the left $y(t)\le\min(t,x-t+y(x))$, and on the right $y(t)\ge\max(t-1,x-t+y(x))$. Integrating these two linear envelopes gives

$$
4H\le (1-x)(x^2+2xy-y^2)
+x\big((1-x)^2-2(1-x)y-y^2\big)=W.
$$

Replacing $y$ by $-y$ gives the other side.

Consequently use the multiplier $-2H/W$ under the absolute value. Integrating $-2Hy'$ by parts yields

$$
P\ge\frac16-2\mu^2+\int_0^1\frac{2H w'y}{W}\,dx.
$$

Write $y=H'+\mu$ in this last integral and integrate $(H^2)' w'/W$ by parts. With $z=H/W$ its value is

$$
\int_0^1\big((2W+w'W')z^2+2\mu w'z\big)\,dx.
$$

There is no boundary term since $H^2/W\le W/16$. Moreover $W\ge w-m^2=m|w'|\ge w'yy'$ and hence $2W+w'W'\ge(w')^2$. Since $|z|\le1/4$, completing the square gives

$$
P\ge\frac16-3\mu^2+\int_0^1(\mu-|w'|/4)_+^2\,dx
=\frac16-3\mu^2+\frac43\mu^3 .
$$

Here $|w'|$ is uniform on $[0,1]$ under uniform $x$. Finally,

$$
P-\frac58pq\ge\frac{(1-4\mu)^2(1+8\mu)}{96}\ge0.
$$

This proves the geometric bound, with all integrations justified first away from the endpoints and then by the displayed estimates.

## Consequence for the star case

Put $t=\min(p,q)=1/2-2\mu$. The strengthened inequality above gives

$$
\frac{P}{pq}\ge\frac58+\frac{t(3-4t)}{24(1-t)}\ge\frac58+\frac{t}{12}.
$$

The sibling argument implies each nontrivial component has at least four vertices. Thus $N\ge8$ and $t\ge4/N$ in the star case, with no enumeration needed. Since

$$
\left(1-\frac1N\right)\frac{P}{pq}
\ge \frac58-\frac7{24N}-\frac1{3N^2}
\ge \frac7{12}>\frac{29}{50},
$$

the original covariance constant already suffices for every such star.
