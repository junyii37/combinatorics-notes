# Excluding balanced spiders with at least thirty arms

**Proposition.** Every balanced spider with $r\ge 30$ arms and
$N\le 277807$ edges has $`C(T)>C(P_{N+1})`$ under uniform leaf deletion.
Thus a smaller counterexample within the balanced-spider family would
need between 3 and 29 arms. The proof relies on the arm
lengths differing by at most one.

This computational lower bound complements the [counterexample](note.md).
It uses the Poisson construction in
[Xiao, Sections 2 and 5](https://aixiv.online/abs/2612.10207).
The finite check groups the entire range by minimum arm length. It
never enumerates the possible numbers of longer arms.

## 1. From two statistics to a collision bound

Write $D$ for the remaining length when just one arm is left. Put
$`h=\mathbb E[2^{-D}]`$, the probability that the hub survives, and
$d=\mathbb E[D]$. The final survivor's expected distance from the hub
is $d/2$ by the binomial law. Let $m=1-h$ and let $`p_{ij}`$ denote
the mass at depth $j\ge 1$ on arm $i$, with zeros past its end.

For $b>0$ use $`w_j=(1-b(j-1/2))_+`$. Then

```math
\sum_{i,j}p_{ij}w_j\ge m-b(d-m)/2,\qquad
\sum_{j\ge 1}w_j^2\le \int_0^\infty (1-bx)_+^2\,dx=1/(3b).
```

The latter follows by the midpoint bound for a convex function on
each unit interval. Taking $b=2m/(3(d-m))$ and using Cauchy–Schwarz
gives

```math
C(T)\ge h^2+\frac{8m^3}{9r(d-m)}. \tag{1}
```

Here $d\ge 1>m>0$. The second term matters in the range where the
hub alone does not give a contradiction.

## 2. Uniform bounds for both statistics

Fix $R=30$ and write $c$ for the shortest arm length. All lengths
are $c$ or $c+1$. Let $`S_*`$ be the second largest of the independent
unit-rate gamma completion times with the corresponding shapes.
Condition on the label of the last arm and the clock histories on
the other arms. If their maximum completion time is $t$ and the last
arm has length $l$, its conditional remaining length has law

```math
D=l-X,\qquad X\sim\mathrm{Poisson}(t)\ \text{conditioned on }X<l.
```

On this event $`t=S_*`$. This conditional law is stochastically increasing
in $l$ and decreasing in $t$. Indeed the mass at $j=1,\ldots,l$ is
proportional to $`t^{l-j}/(l-j)!`$. Raising $l$ by one multiplies the
unnormalized mass by $t/(l+1-j)$, increasing in $j$, and introduces
a new largest value. Raising $t$ tilts the masses towards smaller $j$.
These likelihood-ratio comparisons follow by summing the signed
mass differences on either side of their single crossing.

Use the worst length $l=c+1$. Write $`H_c(t)`$ for the resulting
conditional expectation of $`2^{-D}`$, increasing in $t$, and $`D_c(t)`$
for that of $D$, decreasing in $t$. In terms of $`p_k=\Pr(X=k)`$ for
an **unconditioned** Poisson variable of mean $t$ and
$`B_c=\sum_{k=0}^c p_k`$, they are

```math
H_c(t)=\frac{\sum_{k=0}^c 2^{-(c+1-k)}p_k}{B_c},
\qquad D_c(t)=c+1-t+t\frac{p_c}{B_c}.
```

The latter follows from $`kp_k=tp_{k-1}`$. By keeping just $R$ arms
and shortening all of them to length $c$, the second largest
completion time can only decrease under the same clocks. Hence

```math
\Pr(S_*\ge t)\ge L_c(t)
=1-(1-p)^{R-1}(1+(R-1)p),\qquad p=\sum_{k=0}^{c-1}p_k .
```

The right side counts at least two of $R$ independent completion times
exceeding $t$ and is increasing in $p$.

For each $c$ the verifier takes thresholds $`t_j=c+2j`$ with
$0\le2j\le 5\lfloor\sqrt c\rfloor$. It computes nondecreasing
lower bounds $`u_j`$ on $`H_c(t_j)`$, nonincreasing upper bounds $`v_j`$
on $`D_c(t_j)`$, and lower bounds $`l_j`$ on $`L_c(t_j)`$. Start from
$`u_{-1}=0`$, $`v_{-1}=c+1`$. Applying step-function bounds to the
conditional expectations gives

```math
h\ge h_0=\sum_j(u_j-u_{j-1})l_j,\qquad
d\le d_0=c+1-\sum_j(v_{j-1}-v_j)l_j .
```

No interpolation or approximation assumption is made between or
beyond thresholds.

## 3. Certifying all larger arm counts at once

The Wallis bound $`C(P_{N+1})=\binom{2N}{N}/4^N<1/\sqrt{\pi N}`$
also follows by integrating $`\cos^{2N}x\le e^{-Nx^2}`$ over
$[0,\pi/2]$ and extending the Gaussian integral to infinity.
Put $`a=314/100<\pi`$. If $`h\ge (aRc)^{-1/4}`$ the hub contribution
already wins since $N\ge rc\ge Rc$. Otherwise we have
$`m>1-(aRc)^{-1/4}`$. Take a rational lower bound $`m_0`$ on the
latter number. In this second case (1) gives

```math
C(T)\ge A+B/r,\quad A=h_0^2,\quad B=\frac{8m_0^3}{9(d_0-m_0)}.
```

It suffices that $ac r(A+B/r)^2>1$ throughout
$R\le r\le277807/c$. The minimum over this real interval occurs
at $B/A$ clipped to the interval, by differentiation.

## 4. Reproduction

Run `python3 verify_hubs.py`. The standard-library script checks
$c=1,\ldots,9260$ and obtains a lower bound $1.00370696$ for the
minimum of the second-case test statistic. The [recorded output](checks_hubs.txt) gives the minimum. The check uses only integers.

At each integer threshold $t$ start relative Poisson masses at
$`w_t=10^{27}`$ and extend by the outward Poisson ratios with downward
rounding to distance $K=1250$ or until index zero. As in the
[quadrature certificate](note.md), each side loses at most
$K(K+1)/2$ through rounding. A geometric upper bound for any missing
tail uses the last retained weight plus $K$ and the first omitted
ratio, namely $(t-K)/t$ on the left if $t>K$, or $t/(t+K+1)$ on the
right. A partial sum of retained weights is a lower numerator for
$p$ in the survival test. Divide by the full upper normalizer.
For $`H_c`$ use the same lower weights, halving and rounding down
successively as the index increases. Its denominator needs only the
left-side correction. In the upper bound on $`D_c`$, increase the
relative mass at $c$ by $K$ and use a lower denominator.

The scale for threshold estimates is $`10^{10}`$ and that for $`h_0,d_0`$
is $`U=10^{20}`$. The lower bound $`m_0`$ is
$`1-(1+\lfloor(U^4/(aRc))^{1/4}\rfloor)/U`$, using nested integer
square roots. In the script the numerator variables for $A,B$ share
a positive denominator $Z$. The three minimum tests clear this
denominator before rounding the test statistic down.
