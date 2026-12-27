# The first balanced spider to beat the path

A balanced spider has $r\ge3$ arms of positive lengths differing by at most one. Let $N$ count **edges**. Write $\Delta=C(T)-C(P_{N+1})$ for the excess of the collision probability of two independent survivors of uniform leaf deletion over that on the path.

**Theorem (computer-assisted).** Among balanced spiders with at most $277\,808$ edges there is exactly one isomorphism type with $\Delta\le0$. It has 16 arms of length $17\,363$. The closest positive excess in the same range occurs uniquely with 16 arms of length $17\,362$.

| Arm lengths | $N$ | Interval containing $10^{15}\Delta$ |
|---|---:|---:|
| 16 copies of 17,363 | 277,808 | $[-3419182,-3419181]$ |
| 16 copies of 17,362 | 277,792 | $[590754,590755]$ |
| All others in the stated range | | $(1000000,\infty)$ |

The first two rows are given by the [high-precision certificate](note.md) and also by an [independent quadrature](window.md). The result concerns $k=1$ in [Drake's question](https://mathoverflow.net/questions/519876). Minimality for unrestricted spiders or arbitrary trees remains open here.

## Coverage

The [hub and mean-depth argument](hubs.md) covers $r\ge30$. Both branches there give $C(T)\ge1/\sqrt{3.14N}$. The path has $C(P_{N+1})<1/\sqrt{\pi N}$. Using $\pi>3.141$ and $N\le277808$ gives $\Delta>10^{-7}$.

For $3\le r\le29$ write $N=rc+b$ with $c\ge1$ and $0\le b<r$. There are $s=r-b$ arms of length $c$ and $b$ of length $c+1$. This parametrizes each type once. The [C++ check](verify_balanced.cpp) tests all
$$
\sum_{r=3}^{29}(277808-r+1)-1=7500410
$$
types other than the known counterexample. It treats $(r,N)=(16,277792)$ separately and proves $\Delta>10^{-9}$ for every other tested type. No interpolation in $N$ or monotonicity is used.

## Sharing a test vector

Choose nonnegative numbers $v_0,v_1,\ldots,v_D$ as scores at the hub and successive depths, identical on every arm and extended by zero. Completing the square against the survivor distribution gives
$$
C(T)\ \ge\ 2\mathbb E[v_{\mathrm{depth}}]-v_0^2-r\sum_{j=1}^D v_j^2 .
\tag{1}
$$
The penalty includes nonexistent vertices with probability zero. A single score vector can serve a block of $c$ values and all the choices of $b$. We choose it from lower bounds on the individual vertex probabilities of an equal-arm reference spider at the middle length of the block. Any nonnegative scores would be valid.

Use the independent Poisson clocks and notation $P_j,F_l$ of [the positive integral](note.md#1-a-positive-integral). When the last active arm has $d$ edges the conditional mean score is
$$
W_d=2^{-d}\sum_{j=0}^d\binom dj v_j.
$$
Repeated adjacent averages give these values. We may drop all contributions with $d>D$. Set
$$
T_l(t)=\sum_{d=1}^{\min(l,D)} P_{l-d}(t)W_d .
$$
At any mesh point use $A=F_c(t), B=F_{c+1}(t)$ and $M_j=A^{r-2-j}B^j$. The integrand for the truncated expectation is
$$
s(s-1)M_bT_cP_{c-1}
+sbM_{b-1}(T_cP_c+T_{c+1}P_{c-1})
+b(b-1)M_{b-2}T_{c+1}P_c .
\tag{2}
$$
Terms with zero prefactor are omitted. Indeed the first arm of the selected ordered pair is the last active arm, the second is the one just exhausted. All remaining arms have completed. Grouping by the number $j$ of long arms outside the ordered pair evaluates (2) for all $b$ using just two dot products per mesh point.

If (1) is too weak, `direct` computes separate per-arm probabilities as in [the original calculation](note.md#4-from-lower-bounds-to-a-two-sided-comparison), with the same mesh and truncations. The contributions from all arms to depth zero are combined **before** squaring. There are 67 such refinements.

## Integer bounds

* **Mesh.** Over a block starting at $c_0$, the shape of every gamma term is at least $N-d\ge(r-1)c_0$. This uses $d\le c+1$ and the existence of a long arm if $d=c+1$. Let $K=\lfloor (r-1)c_0/2\rfloor$. By [periodization](note.md#2-rigorous-quadrature-by-periodizing-a-gamma-density), the relative error on the full mesh of spacing $h$ is at most
$$
4\left[\binom Kj\left(\frac6{rh}\right)^{2j}\right]^{-1}
\qquad (1\le j\le K).
$$
  Here $\sum_{l\ge1}l^{-2j}<2$. With $h=\mathrm{step}/256$, `Mesh` bounds the bracket from below at scale $2^{28}$ by successive multiplications, rounding down after each step. It accepts any $j$ for which the bracket reaches $4Q$. Therefore integrating any subset of mesh points with weight $hQ/(Q+1)$ gives a lower bound.
* **Poisson probabilities.** At $t=x/256$ use the mode $m=\lfloor t\rfloor$ and scale $S=2^{60}$. Relative weights start at $w_m=S$. Apply the ratios $j/t$ to the left and $t/(j+1)$ to the right, rounding down. Both are at most one. With half-width $a$, $L=\max(0,m-a)$, $U=m+a$, the upper normalizer is
$$
\sum_{j=L}^U w_j + a(a+1)
+\left\lceil\frac{(w_L+a)L}{t-L}\right\rceil
+\left\lceil\frac{(w_U+a)t}{U+1-t}\right\rceil.
$$
  The correction counts the accumulated unit rounding errors and the two geometric tails. Dividing each weight by this upper bound and rounding down at scale $S$ gives lower bounds on $P_j$ and by suffix summation on $F_l$.
* **Direction of rounding.** Scores are exact multiples of $1/S$. Products, averages and integrals used as lower bounds are rounded down, while the penalty in (1) and the path recurrence $u_j=u_{j-1}(2j-1)/(2j)$ from $u_0=1$ are rounded up. The integer test for $\Delta>10^{-9}$ compares the scaled difference to $\lfloor S/10^9\rfloor$ with strict inequality.
* **Ranges.** Poisson indices are below $10^5$ before multiplying by 256, and $a<3500$. Mesh selection multiplies a value below $2^{60}$ by at most $277808(6\cdot256)^2$. Scores are at most one. Each dot product in (2) is bounded by $S^2$ before rescaling since the Poisson estimates sum to at most $S$. Each of fewer than $2^{21}$ mesh points contributes at most $2r^2 S$ to a sum. Before integral rescaling the code checks a stronger bound $2^{81}$, so multiplying by `step` and $Q$ stays below $2^{127}$. A single-arm density is at most one since it is the probability that exactly one of the other Poisson counts is one short while all others have reached their targets. Directly computed vertex masses are lower bounds on a probability vector, and their squared sum before rescaling is at most $S^2$. The code uses unsigned 128-bit intermediates.

## Reproduction

Run the following in this directory with Python 3.10+ and a C++17 compiler supporting unsigned 128-bit integers. The C++ check is deterministic. GCC's optional `-fopenmp` flag parallelizes the 27 independent scans.

~~~sh
set -e
python3 -B verify.py > counter.run
diff -u verification.txt counter.run
python3 -B verify_hubs.py > hubs.run
diff -u checks_hubs.txt hubs.run
c++ -std=c++17 -O3 verify_balanced.cpp -o /tmp/check-balanced
/tmp/check-balanced > balanced.run
diff -u balanced.txt balanced.run
~~~

The `min_scaled_bound` in the [transcript](balanced.txt) is the smallest **certified lower bound** at scale $S$ for a given $r$, excluding the two special cases. Its location need not minimize the true difference.
