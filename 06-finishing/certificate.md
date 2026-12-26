# Extending the sibling-component certificate

We use the local expansion in the sibling note, the minimum degree
argument and the exclusion of universal vertices. For each remaining
connected graph the C++ program tries triples x,z,y with x nonadjacent
to y and z adjacent to y. For an individual triple, let

$$
c_A=(-1)^{|A|-1}\frac{h_A(y)}{\lambda_A}
   (r_A(x)-r_A(z)),\qquad
\beta_A=\mu_A/\mu_{\{y\}},\quad y\in A.
$$

Each $\beta_A$ lies in [0,1], since avoiding A until c implies
avoiding y until c. For the singleton its value is 1 and the coefficient
is $r_{\{y\}}(x)-r_{\{y\}}(z)$. We omit zero coefficients.

## Integer check of all powers

The test proves that $\sum_A c_A\beta_A^k\ge0$ at every integer
$k\ge0$ and is strictly positive for all sufficiently large k.
This suffices by the exponential-series argument in the sibling note.
It never rounds a floating-point number. Set $Q=2^{31}$ and start with

$$
m_A=\lfloor Q c_A\rfloor,\qquad
u_A=\begin{cases}
\lfloor Q\beta_A\rfloor & c_A\ge0,\\
\lceil Q\beta_A\rceil & c_A<0.
\end{cases}
$$

For each increment of k replace $m_A$ by
$\lfloor m_Au_A/Q\rfloor$. Inductively $m_A/Q$ is a lower
bound on $c_A\beta_A^k$, since multiplying a negative bound
requires an upper bound on the nonnegative base. Thus checking
$\sum_A m_A\ge0$ suffices for each tested coefficient. We stop at K
when the positive singleton lower bound plus all negative lower bounds
is strictly positive. That singleton contribution is constant in k,
and the true negative terms cannot become more negative. All later
coefficients are then positive. The search limit is relevant only
to finding a certificate. If it is exhausted for every triple the
program reports an uncertified graph and fails.

## Rational data and integer sizes

The code enumerates the complement R of A inside the component.
For the principal block $B=(I+L_F)[R,R]$, it keeps
$D=\det B$, $J=\operatorname{adj} B$, and
$\rho=J\mathbf1=D r_A[R]$. The empty block has determinant one.
Extending by a vertex v adds a column with entries $-b$, where
b indicates its neighbours in R, and diagonal $m=1+d_F(v)$.
With $t=Jb$, the block inverse formula gives

$$
D'=mD-b^Tt,\qquad
J'=\begin{pmatrix}(D'J+tt^T)/D&t\\ t^T&D\end{pmatrix},
\qquad
\rho'_v=D+b^T\rho,\quad
\rho'_R=(D'\rho+t\rho'_v)/D .
$$

All displayed divisions are exact. The block size is at most nine
and each diagonal is at most nine because universal vertices have
already been excluded. Hadamard's inequality gives
$D\le 9^9=387420489$. Nonnegativity of the inverse and
$0\le r_A\le1$ give $0\le J_{ij},t_i,\rho_i\le D$.
The block updates thus fit signed 64-bit arithmetic, as do the
products of two integers of magnitude at most $2^{31}$ in the
power recurrence. The initial ratios use 128-bit intermediates.
Each unscaled numerator and denominator is bounded by
$(10\cdot 9^9)^2$, even before cancellations.

## Exhaustion of isomorphism types

We grow *all* simple graphs, retaining disconnected graphs for
subsequent steps. Any graph is obtained from a graph of one smaller
order by adding a vertex of minimum degree. If the old minimum is r,
the new degree is at most r+1. In the equality case all old vertices
of degree r must be joined to the new vertex. These are the only
restrictions in the augmentation step.

To deduplicate we start with ordered classes given by degree and
the histogram of neighbour degrees. Try each member of the first
class as the next vertex and split each remaining class by adjacency
to it, keeping non-neighbours first. Vertices interchangeable by a
single transposition need only one trial. This search commutes with
relabeling. The least adjacency bit string reached determines a
canonical representative. The bit string itself encodes the whole
graph, so unequal isomorphism types cannot be merged. Pruning a
prefix larger than the current best prefix cannot change the minimum.

To reproduce the extended check with GCC, run

```sh
g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
OMP_NUM_THREADS=3 ./verify_components 10
```

OpenMP is optional. Omitting the compiler option runs a single worker.
The smaller run with argument 9 gives a faster check.
