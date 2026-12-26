# A component added among siblings cannot be a cycle

This note uses the excursion notation of [the degree bound](sparse.md).
For a nontrivial component S of the added graph, minimum degree one
is impossible there. We now exclude all cycles, so S must also have
a vertex of degree at least three. The proof has a finite part with
a standard-library Python verifier.

## 1. The necessary integral

Suppose S is a cycle. Choose adjacent vertices x,y. The other
$l=|S|-2$ vertices form an interval between x and y. In the cone
with apex c, a walk on this interval steps left, steps right or returns
to c with probability $1/3$ each. Let

$$
\rho=(3-\sqrt5)/2,\qquad
g=1-\rho,\qquad
h_j=\frac{(1-\rho)(1-\rho^j)}{1+\rho^{j+1}}.
$$

For an interval of length j with its two endpoints forbidden,
$h_j$ is the chance of hitting c before either forbidden endpoint
from the first interior site. Here $h_0=0$. Indeed the chance
of reaching a forbidden endpoint first from site i is

$$
\frac{\rho^i+\rho^{j+1-i}}{1+\rho^{j+1}}.
$$

It has boundary values one and satisfies the first-step recurrence.
The sequence $h_j$ increases to g. It is rational, with
$h_j=1-(F_{2j}+1)/F_{2j+2}$ for the Fibonacci numbers
$F_0=0,F_1=1$, as follows from the same recurrence.

Write $a_j=1+h_j$. In the notation of the degree bound,

$$
h_x=h_y=a_l,\quad \lambda=2a_l,\quad
\lambda_y=1+2h_{l+1},\quad
\eta=\lambda-\lambda_y,\quad D=a_l^2/\eta .
$$

Let $H_l(t)$ be the coverage probability H(t) there. It includes
two independently conditioned endpoint pieces, plus all excursions
avoiding x,y up to time t. We will prove for $l\ge10$ that

$$
I_l=\int_0^\infty
   (e^{-\lambda_y t}-D e^{-\lambda t})H_l(t)\,dt>0. \tag{1}
$$

The kernel changes sign once, from negative to positive. Inserting
the nondecreasing outside coverage probability $F_O(t)$ preserves
strict positivity. Indeed it is positive at the crossing, and on
each side of the crossing the product with the kernel is at least
the kernel times that crossing value. Equations (2) and (3) of
the degree bound then imply $P_{xy}>Z_{xy}$, contrary to the
tree matrix. This argument removes every dependence on the size
and shape of the rest of the graph.

## 2. Early coverage for long intervals

We first show that for $0\le t\le 1$,

$$
H_l(t)\le 1.3(0.94)^l. \tag{2}
$$

It suffices to use t=1. Dominate the excursions avoiding x,y by
the following process on the integer line. Each integer has an
independent Poisson(1) number of starts, each of which performs the
walk with left, right and killing probabilities $1/3$ each. Retain
all visited sites. The original excursions are a subcollection by
restricting starts to the interval and discarding paths that leave it.
The chance of reaching a site at distance j before killing is
$\rho^j$, by the bounded solution of the recurrence. Thus only
finitely many walks hit any fixed finite set almost surely.

Let $\phi_n$ be the probability that n specified consecutive
sites are covered in this process. For distinct integers
$i_1<\cdots<i_k$, the probability all k remain unvisited equals

$$
p\prod_{j=1}^{k-1}f_{i_{j+1}-i_j},\qquad
p=e^{-\sqrt5},\qquad f_m=e^{-(1+2h_{m-1})}.
$$

To check the rate of paths hitting this set, starts on the k sites
contribute k. The two exterior rays contribute $2\sum_{j\ge1}\rho^j=2g$.
An interior gap of length j contributes $2h_j$, by reversing
the paths first entering a forbidden endpoint, or by summing the
displayed two-boundary formula. Now use $1+2g=\sqrt5$.

Let $\nu_n$ be the chance of covering sites 1 through n conditional
on site zero being unvisited. Inclusion-exclusion, grouped by the first
chosen site, gives

$$
\nu_n=1-\sum_{j=1}^n f_j\nu_{n-j},
\qquad
\phi_n=1-p\sum_{j=1}^n\nu_{n-j}.
$$

Set $b_1=1-f_1$, $b_j=f_{j-1}-f_j$ for $j\ge2$.
These numbers are nonnegative. Eliminating $\nu$, or multiplying
the two generating-function identities, gives for $n\ge1$

$$
\phi_n=f_n-p+\sum_{j=1}^n b_j\phi_{n-j}.
$$

Take $r=0.94$. We have $p>0.10$, $f_1-p<0.27$.
For $j\ge2$ the mean value theorem gives

$$
f_j-p\le 2e^{-5/3}(g-h_{j-1})<0.4(0.39)^{j-1}.
$$

Here $h_1=1/3$ and $g-h_{j-1}\le\rho^{j-1}$.
Consequently $R=\sum_{j\ge1}(f_j-p)r^{-j}<0.6$, and

$$
1-\sum_{j\ge1} b_j r^{-j}
=1-r^{-1}\{1-p+(1-r)R\}>0.
$$

Since $f_n-p=\sum_{j>n}b_j$, induction gives
$\phi_n\le r^n$, starting from $\phi_0=1$.
In the tail terms use $1\le r^{n-j}$ for j>n.

The two extra endpoint pieces in $H_l$ cover a prefix and a
suffix, of independent lengths L and R'. To cover a prefix of
length k the first piece has to reach distance k before being
killed. Its conditioning has probability $a_l/3\ge1/3$. Hence
$\Pr(L\ge k)\le3\rho^k$, and likewise for R'. We obtain

$$
\mathbb E[r^{-L}]\le 1+3(1-r)\rho/(r-\rho)<1.13.
$$

The remaining interval has length $\max(0,l-L-R')$. Its chance
of being covered is at most $r^{l-L-R'}$, even if the pieces
overlap. Taking expectations proves (2).

## 3. The positive part dominates for $l\ge200$

For $l\ge10$ we have $\lambda_y<9/4$, $\eta>0.99$
and $D<2.65$, from $h_{10}=55/89$ and $g<0.619$.
The kernel of (1) is positive from t=1 onward.
The magnitude of its negative contribution is at most
$1.3r^l D/\lambda<1.3r^l$ by (2).

Put $u=\frac12\log(16l)$. The excursions avoiding x,y hit
site j at rate

$$
1+2h_{j-1}+2h_{l-j}-2h_l,
$$

by subtracting the rates for the two and three forbidden sites.
For $l\ge200$ this exceeds 0.9 at every site and exceeds 2
except possibly at the three sites closest to each end, using
$h_3=4/7$, $h_4=3/5$. A union bound gives

$$
H_l(u)\ge1-6e^{-0.9u}-l e^{-2u}>1/2 .
$$

For $t\ge u$ we also have $D e^{-\eta t}<1/2$.
The integral over that tail is at least

$$
e^{-\lambda_y u}/(4\lambda_y)
> (16l)^{-9/8}/9>1.3r^l .
$$

For the last inequality check l=200 by raising both sides to the
eighth power. The right side then decreases faster since
$(200/201)^{9/8}>r$. This proves (1) in the stated range.

## 4. A short finite check

Run `python3 verify_cycles.py` alongside `verify_siblings.py`.
Orders four through eleven use the original separation test. Order
three has a universal vertex. For the remaining finite range the
script checks (1) for $10\le l\le200$, including the overlap
with Section 3.

Here is the recurrence used at any fixed time t. Set
$w_j=e^{-2h_jt}$, $x_0=e^{-t}$, and

$$
v_j=a_j w_j-x_0\sum_{i=0}^{j-1}w_i v_{j-1-i},\qquad
a_j^2w_j H_j(t)=a_j^2w_j-x_0\sum_{i=0}^{j-1}a_i w_i v_{j-1-i}.
$$

To see this, exclude the subsets of interior sites unvisited by all
pieces. Each forbidden site contributes $-x_0$, and each intervening
gap of length i contributes $w_i$. For the two endpoint pieces
one also multiplies by $a_i$ on the two end gaps, divided by
$a_j^2$ for conditioning. Indeed the rate to hit the first endpoint
from that gap, including its direct clock, is $a_i$. The two
forbidden endpoints contribute a common factor that cancels on
conditioning excursions to avoid them. Grouping by the first excluded
site gives the second equation. The first equation is the same
calculation with only the right endpoint piece. In particular
$v_j\ge0$, which is used in the interval bounds.

The program bounds all quantities by intervals with endpoints in
$2^{-256}\mathbb Z$, rounding outwards. For $0\le z\le1$
each inner tail of the nested expansion

$$
e^{-z}=1-\frac z1\left(1-\frac z2\left(1-\frac z3(1-\cdots)\right)\right)
$$

lies in [0,1] by alternating series. The code starts with that interval
at depth 72, propagates bounds outwards and uses five squarings after
reducing the argument by 32. This accounts for all omitted terms.

It uses the grid $j/32$ from 0 to 4 and one final infinite interval.
On each cell a lower bound for the integral of the kernel alone is
computed from its elementary antiderivative. If this bound is
nonnegative multiply by the lower bound for H at the left endpoint.
If negative multiply by the upper bound at the right endpoint.
These rules remain valid on a cell containing the crossing. Indeed H
is nondecreasing while the kernel is first negative and then positive,
so the integral of their product is bounded below by the value of H
at the crossing times the integral of the kernel. On the final interval
the kernel is positive. The program sums the resulting rigorous lower
bounds and requires strict positivity for every length.
