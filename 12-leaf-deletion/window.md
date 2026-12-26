# A small balanced spider and a nonmonotone collision comparison

[Evan Drake's question](https://mathoverflow.net/questions/519876)
concerns the last surviving vertex of a finite tree after successively
deleting a uniformly chosen current leaf. Write $`C(T)=\sum_v\pi_T(v)^2`$
for the probability of a collision in two independent runs, where $`\pi_T`$
is the survivor distribution. [Xiao, Theorem 1 and Section 6](https://aixiv.online/abs/2612.10207)
gives a counterexample with 729,000,000 edges, based on an
[earlier public construction](https://github.com/Ranbaixin/lean-m519876-383c1d94),
and records the integral used below. The contribution here is a much
smaller certified example and a finite window in which the inequality
reverses repeatedly.

**Result.** Let $`T_N`$ be the balanced sixteen-arm spider with $N$ edges.
In other words, for $N=16c+b$, $`0\le b<16`$, it has $b$ arms of length
$c+1$ and $16-b$ of length $c$, attached at one common hub. Set
$`\Delta_N=C(T_N)-C(P_{N+1})`$. In the entire range
$277792\le N\le277823$ the only negative values are at **277808 and
277823**. All other values are strictly positive.

| Edges $N$ | Arms | Certified interval for $`10^{15}\Delta_N`$ |
|---:|---|---:|
| 277807 | one short, fifteen long | [3547319, 3547320] |
| 277808 | sixteen of length 17363 | [−3419182, −3419181] |
| 277809 | fifteen short, one long | [3171806, 3171808] |
| 277823 | one of length 17363, fifteen of length 17364 | [−462640, −462639] |

The equal-arm example has **277809 vertices**. Extending one of these
arms by a single edge changes the sign back. The sign is therefore not
a monotone test for binary search in $N$, even at fixed arm count.
Neither global minimality nor minimality among all balanced spiders is
claimed. The proof below is a finite computation with integer bounds.

![Collision probability relative to the path. The spider wins only at 277,808 and 277,823 edges.](window.svg)

The [chart generator](plot_window.py) reads the certified intervals from [window.txt](window.txt). The dots mark their midpoints. The interval widths are below the resolution of the plot.

## 1. Positive integrals for the survivor masses

An active arm loses its tip at rate one until only one arm is left.
Independent rate-one Poisson clocks implement this process by the
memoryless property. For $k\ge0$ and $j\ge1$ write

```math
p_k(t)=e^{-t}t^k/k!,\qquad
F_j(t)=\sum_{k\ge j}p_k(t)=1-\sum_{0\le k<j}p_k(t).
```

For arm $i$ of length $`c_i`$, let $`a_{i,d}`$ be the probability it is
the last active arm and has $d$ edges left at that instant. The time
at which all other arms finish has distribution function
$`\prod_{j\ne i}F_{c_j}(t)`$ and is independent of the clock on $i$.
As $`F'_j=p_{j-1}`$, for $`1\le d\le c_i`$ we obtain

```math
a_{i,d}=\int_0^\infty p_{c_i-d}(t)
 \sum_{j\ne i}p_{c_j-1}(t)
 \prod_{k\notin\{i,j\}} F_{c_k}(t)\,dt.
```

For each $d$ the remaining path has $d$ fair decisions between its two
ends, so the survivor depth from the hub is binomial with parameters
$d,1/2$. Thus the coefficient of $z^k$ in

```math
B_i(z)=\sum_{d=1}^{c_i} a_{i,d}((1+z)/2)^d
```

is the survivor probability at positive depth $k$ on arm $i$. The
constant terms from all arms must be **added before squaring** to give
the hub's contribution.

## 2. Rational quadrature with a uniform error bound

All integrands are nonnegative on the real half-line. For
$1\le d\le1100$ integrate only on $[16823,18323]$, split into 125
panels of width 12. On a panel with midpoint $u$, the nodes are
$u+6j/128$ for

```math
j\in\{0,\pm20,\pm40,\pm58,\pm75,\pm91,\pm104,\pm114,\pm122,\pm126,\pm128\}.
```

Integrate their Lagrange cardinal polynomials over the panel. The
program checks by rational arithmetic that all 21 weights are positive
and that the rule is exact through degree 20.

Both $`p_k`$ and $`F_j`$ are entire. On $|z-u|\le96$, each has modulus
at most $\exp(|z|-\Re z)$ by the absolute exponential series. As
$\Re z\ge16823-96>0$,

```math
|z|-\Re z=\frac{(\Im z)^2}{|z|+\Re z}
\le\frac{96^2}{2(16823-96)}.
```

The integrand is a sum of fifteen products of sixteen factors. Its
modulus on this disk is at most $`15e^5<15\cdot3^5`$. Cauchy's estimate
bounds the uniform Taylor remainder after degree 20 at distance at most
6 by $`15\cdot3^5\cdot16^{-21}(16/15)`$. Both the integral and the
positive quadrature functional on a panel have norm 12. Therefore the
total absolute error on the retained interval for any one $`a_{i,d}`$
is bounded by

```math
E=2\cdot1500\cdot15\cdot3^5\cdot16^{-21}\cdot16/15.
```

Subtract $E$ from the lower quadrature sum and take the maximum with
zero. Outside the interval, and for omitted $d$, use zero as a lower
bound.

## 3. Integer implementation and collision bounds

All lower bounds use scale $`S=10^{22}`$. At a rational node $t$, set
$m=\lfloor t\rfloor$, $K=2100$, and start relative Poisson masses at
$`w_m=10^{34}`$. Extend $K$ indices in each direction using
$`w_{k+1}=\lfloor tw_k/(k+1)\rfloor`$ to the right and
$`w_{k-1}=\lfloor kw_k/t\rfloor`$ to the left. These recurrences
remain valid when a rounded weight is zero. Both outward multipliers
are at most one, so the absolute rounding loss at distance $j$ is
at most $j$. The sum in the retained window has loss at most $K(K+1)$.
For each omitted tail take the rounded endpoint plus $K$ and divide by
$1-q$, with $q=(m-K)/t$ on the left and $q=t/(m+K+1)$ on the right.
These bounds even include the endpoints. Round them up and add them
to the corrected window sum for an upper bound on the normalizer.
Dividing the retained lower masses or their partial sums by this
upper bound yields valid lower estimates of $`p_k`$ and $`F_j`$.

Round weights, nonnegative products and sums down whenever reducing
to scale $S$. To compute many quadrature sums simultaneously, the
program packs successive Poisson masses as base-$`2^{192}`$ digits,
multiplying by one scalar per node and per arm type. No carry occurs
since an accumulated digit is at most $`1500\cdot16 S^2<2^{192}`$.
After subtracting the rounded-up error, Horner evaluation at
$(1+z)/2$ with downward rounding gives lower masses $`l_v`$ for every
vertex, using zero for omitted entries. Put $`\epsilon=1-\sum_v l_v`$.
This single residual accounts for all omissions and roundoff. Since
$`\pi_T(v)-l_v\ge0`$ sums to $\epsilon$,

```math
\sum_v l_v^2\le C(T)\le
\sum_v l_v^2+2\epsilon\max_v l_v+\epsilon^2.
```

The path has collision probability $\binom{2N}{N}/4^N$ by the same
binomial law and Vandermonde's identity. The script encloses this
quantity initially by integer division, then uses the exact ratio
$(2N+1)/(2N+2)$ with outward rounding for subsequent orders.

Run `python3 verify_window.py` with the standard library to reproduce all
32 comparisons in [window.txt](window.txt). The [independent Fourier certificate](note.md) gives tighter bounds for the equal-arm example and checks the first 17 signs by a different quadrature rule.
