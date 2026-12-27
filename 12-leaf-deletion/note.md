# A certified 16-arm counterexample to path optimality under leaf deletion

At each step of [Evan Drake's question](https://mathoverflow.net/questions/519876/does-the-path-minimize-the-collision-probability-of-the-survivor-under-random-le), delete a uniformly random leaf until one vertex survives. Let $`\pi_T(v)`$ be the probability that $v$ survives. Write $`C(T)=\sum_v\pi_T(v)^2`$ for the probability that two independent survivors coincide. [Xiao Yichen, Theorem 1](https://aixiv.online/pdf/2612.10207) gives a spider with $729{,}000{,}000$ edges for which this probability is strictly smaller than on the path of the same order.

**Finite result.** Let $T$ be a spider with 16 arms of 17,363 edges each, sharing just their common endpoint. Then $N=277{,}808$ edges, or $277{,}809$ vertices, suffice. The following are outward-rounded intervals in units of $`10^{-21}`$.

| Tree | Lower bound | Upper bound |
|---|---:|---:|
| $T$ | 1070412339815481462 | 1070412339815481463 |
| Path $`P_{N+1}`$ | 1070415758997161585 | 1070415758997161586 |

In particular $`C(P_{N+1})-C(T)>3.419\times 10^{-9}`$. Shortening any nonempty set of arms by one edge each reverses this comparison with the corresponding path. The [integer certificate](verify.py) checks all 16 such cases up to symmetry, as well as $T$. A [separate certificate](balanced.md) proves minimality within the balanced-spider family. The minimum over arbitrary trees remains open here.

The [independent polynomial quadrature check](window.md) covers 32 consecutive sizes. Extending just one arm by one edge **also** reverses the sign, so testing successive balanced spiders by binary search would be unsafe.

A [lower bound using the hub and the mean depth](hubs.md) excludes every balanced spider with at least 30 arms and at most 277,808 edges. A spider is balanced when its arm lengths differ by at most one.

![Collision differences from the path at 32 consecutive edge counts. Only 277,808 and 277,823 have a negative difference.](window.svg)

## 1. A positive integral

We use the clock representation and final-path decomposition in [Xiao, Sections 2, 3, 5 and 6](https://aixiv.online/pdf/2612.10207). Give each of the $r$ arms an independent rate-one Poisson process. Until just one arm remains positive, ignore rings on exhausted arms. The next active arm is uniform by the exponential race and memorylessness. The completion time of an arm of length $c$ has distribution function and density

```math
F_c(t)=\sum_{j\ge c}P_j(t),\qquad F'_c(t)=P_{c-1}(t),
\qquad P_j(t)=e^{-t}t^j/j!.
```

Group arms by length $`c_i`$ with multiplicity $`m_i`$. For a distinguished arm in group $i$, let $`G_i(t)=\prod_j F_{c_j}(t)^{m_j-\mathbf 1_{i=j}}`$ be the distribution function of the maximum completion time of all the other arms. The probability that the last remaining arm belongs to group $i$ and still has $d$ edges is

```math
b_{i,d}=m_i\int_0^\infty P_{c_i-d}(t)G'_i(t)\,dt,
\qquad 1\le d\le c_i.
```

Indeed at that maximum time the distinguished process must have registered exactly $`c_i-d`$ rings. The integrand is nonnegative. Each product-rule term of $`G'_i`$ contains one density $`P_{c_j-1}`$ and $r-2$ distribution functions.

## 2. Rigorous quadrature by periodizing a gamma density

We only use $1\le d\le D=1800$. Expand each $`F_c`$ by its positive series. The resulting terms in the integrand are nonnegative multiples of gamma densities with **rate** $r$ and integer **shape** $a\ge N-d$. In fact the lowest exponent of $t$ is $`(c_i-d)+(c_j-1)+\sum_{\text{other arms}}c=N-d-1`$. Here $i,j$ designate two individual arms in the product-rule term.

Let $f$ be such a density, zero on the negative half-line. For mesh $h=8$,

```math
\left|h\sum_{k\in\mathbb Z}f(kh)-1\right|
\le 2\sum_{\ell\ge1}\left(1+\left(\frac{2\pi\ell}{rh}\right)^2\right)^{-a/2}.
```

To see this, periodize $`h\sum_k f(x+kh)`$. The sum converges uniformly on $[0,h]$ by the exponential tail and is continuous since $a>1$. Integration gives its Fourier coefficient of order $\ell$ as $`(1+2\pi\mathrm i\ell/(rh))^{-a}`$. These coefficients are absolutely summable, so the Fourier series equals the continuous function. Evaluate at zero and bound the nonconstant terms.

Put $b=\lfloor(N-D)/2\rfloor$. In the denominator use the degree-20 term of $(1+x)^b$ with $x=(2\pi\ell/(rh))^2$. Since $2\pi>6$ and $`\sum_{\ell\ge1}\ell^{-40}<2`$, the right side is at most

```math
\frac{4(rh)^{40}}{\binom b{20} 6^{40}}\le 10^{-24}.
```

The last comparison is checked by integer multiplication on each run. By summing with nonnegative weights, the same relative bound applies to each integral defining $`b_{i,d}`$. In particular **any finite subset of the positive mesh points**, using lower estimates of the integrand and dividing the resulting weighted sum by $`1+10^{-24}`$, gives a lower bound on $`b_{i,d}`$. The program uses the mesh inside $`[\min_i c_i-2000,\max_i c_i+2000]`$. We recover every omitted contribution through a single missing-mass bound below.

## 3. Rational evaluation without exponential functions

At each mesh point $t$, a positive integer, center the Poisson weights at $t$. Define $`R_j=M P_j(t)/P_t(t)`$ with $`M=10^{50}`$. Starting from $`w_t=M`$, calculate outward on $[L,U]=[t-A,t+A]$ with $A=2000$ using

```math
w_{j-1}=\lfloor jw_j/t\rfloor\quad(j\le t),
\qquad
w_{j+1}=\lfloor tw_j/(j+1)\rfloor\quad(j\ge t).
```

Each ratio is at most one, so $`0\le R_j-w_j\le |j-t|`$. Summing these errors and extending both tails by geometric series gives

```math
\sum_{j\ge0} R_j\le
Z=\sum_{j=L}^U w_j + A(A+1)
+\left\lceil\frac{(w_L+A)L}{t-L}\right\rceil
+\left\lceil\frac{(w_U+A)t}{U+1-t}\right\rceil .
```

The lower estimates for $`P_j(t)`$ are $`w_j/Z`$ inside the window and zero outside. Their sums bound $`F_c`$ from below. All products in the density formula use nonnegative factors. The code rounds down at fixed-point scale $M$, including after the final quadrature correction.

## 4. From lower bounds to a two-sided comparison

Once the last arm has $d$ edges the process is a path. The final depth from the hub has the binomial law with parameters $d,1/2$. Thus the depth generating polynomial for outcomes assigned to group $i$ is

```math
\sum_{d=1}^{c_i} b_{i,d}\left(\frac{1+z}{2}\right)^d .
```

Truncate at $D$ and use the lower coefficients from Section 3. Horner evaluation with downward rounding gives lower bounds for every depth mass. Sum the constant terms over groups for the hub. At positive depths divide each group mass by its multiplicity, by symmetry. Write the resulting vertex lower bounds as $`u_v`$, including zeros for omitted depths, and set $`\delta=1-\sum_v u_v`$. Then the true excesses are nonnegative and sum to $\delta$, so

```math
\sum_v u_v^2 \le C(T)\le \sum_v u_v^2+2\delta\max_v u_v+\delta^2.
```

For the equal-arm example $`\delta<1.001\times10^{-24}`$. For the path the binomial collision formula gives $`v_N=4^{-N}\binom{2N}{N}`$. Starting with $`v_0=1`$, the recurrence $`v_j=v_{j-1}(2j-1)/(2j)`$ with downward and upward rounding encloses the path probability.

## Reproduction

Run `python3 verify.py` with Python 3.10 or later. The code uses only integers and the standard library's rational arithmetic. The [transcript](verification.txt) records both endpoints for each comparison. In Drake’s notation, $k$ is a distance threshold for two independent survivors $X,Y$. At $k=1$ the tail probability $`\Pr[d_T(X,Y)\ge1]`$ is $1-C(T)$.
