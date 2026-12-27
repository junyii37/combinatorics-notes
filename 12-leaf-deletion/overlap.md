# A sharp comparison for two competing maxima

This elementary lemma is used for incoming branches at vertices of a tree. It is also a statement about two independent real random variables. The interval version matters because only a central range of distribution levels will be under control.

## A weighted variance inequality

Let $0<l<1<r<\infty$ and give $[l,r]$ probability measure proportional to $y e^{-y}\,dy$. For $a\in C^1([l,r])$ we have
$$
\operatorname{Var}(a)\le\mathbb E[y^2a'(y)^2].
\tag{C1}
$$
To see this put $p=y e^{-y}$, $b=a-a(1)$ and $g=1/y-1$. Then $-(p y^2g')'=p g$. On either side of one, completing the square gives
$$
p y^2 b'^2-p b^2=p y^2(b'-bg'/g)^2+(p y^2 b^2g'/g)' .
$$
The boundary expression tends to zero at one because $b(1)=0$. At $l$ it is nonpositive and at $r$ nonnegative. Integrating proves (C1) since the variance is at most the mean square deviation from $a(1)$.

## Two groups

Let $U,V$ be continuously differentiable distribution functions with positive densities $u,v$ on a time interval. Write
$$
s=-\log U,\quad t=-\log V,\quad
\lambda=-s'=u/U,\quad \eta=-t'=v/V,\quad y=s+t.
$$
Primes here denote derivatives with respect to clock time $z$. Suppose $y$ traverses $[l,r]$ in decreasing order. Denote its inverse by $z(y)$. On this window assume
$$
\lambda\ge\gamma s,\qquad \eta\ge\gamma t
\quad\text{for some }\gamma>0 .
\tag{C2}
$$
Define $Z=\int_l^r y e^{-y}\,dy$ and
$$
m_U=\int_l^r s(z(y)) e^{-y}\,dy,\qquad
m_V=\int_l^r t(z(y)) e^{-y}\,dy .
$$

**Lemma.** The overlap of the two densities on the window satisfies
$$
\int_{z(r)}^{z(l)} u(z)v(z)\,dz
\ \ge\ \frac{\gamma}{Z}m_Um_V.
\tag{C3}
$$
Equality holds for $U(z)=\exp(-c_1 e^{-\gamma z})$ and $V(z)=\exp(-c_2 e^{-\gamma z})$, with arbitrary positive $c_1,c_2$.

**Proof.** Set $a(y)=s(z(y))/y$, $b(y)=\lambda/(\lambda+\eta)$ evaluated at $z(y)$. Differentiating $ya(y)$ gives $b=a+ya'$. Since $0\le b\le1$,
$$
\begin{aligned}
\frac{\lambda\eta}{\lambda+\eta}
&\ge \gamma y\max\{a(1-b),(1-a)b\}\\
&=\gamma y\left(a(1-a)+
\max\{-a(b-a),(1-a)(b-a)\}\right)\\
&\ge\gamma y\left(a(1-a)+(b-a)^2\right).
\end{aligned}
$$
Indeed for $b\ge a$ use $1-a\ge b-a$ and for $b<a$ use $a\ge a-b$. Change variables in the integral in (C3) to obtain
$$
\begin{aligned}
\int_l^r e^{-y}\frac{\lambda\eta}{\lambda+\eta}\,dy
&\ge\gamma Z\mathbb E[a(1-a)+y^2a'^2]\\
&\ge\gamma Z \mathbb E[a](1-\mathbb E[a])
 =\frac{\gamma}{Z}m_Um_V
\end{aligned}
$$
by (C1). For the stated equality examples $a$ is constant and both bounds in (C2) are equalities.

## Interpretation

For the full interval $0<y<\infty$, $Z=1$ and, provided both laws are absolutely continuous and $UV$ traverses $(0,1)$, $m_U$ is the probability that the variable with distribution function $U$ is larger. Indeed $m_U=\int s\,d(UV)=\int V\,dU$ by parts. The endpoint terms vanish since $0\le s\le-\log(UV)$. Thus under (C2) everywhere, writing $p=\int V\,dU$, the density at zero of the difference of two independent observations is at least $\gamma p(1-p)$. For absolutely continuous laws satisfying (C2) almost everywhere, each compact window has $\lambda+\eta\ge\gamma l$ almost everywhere. Hence the inverse time change is Lipschitz. The function $s(z(y))$ is nondecreasing and $1$-Lipschitz since $s+t=y$ and both summands are nondecreasing in $y$. Thus $a(y)$ is absolutely continuous with $|a'(y)|\le1/l$ almost everywhere, so the same square completion proves (C1). The conclusion follows from (C3) by exhaustion, with the density understood through its convolution integral.
