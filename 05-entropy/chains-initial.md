# Entropy increments for every Fibonacci starting pair

**Research draft.** Combine the [variable-order result](chains.md) with the [classification of starting tables](fibonacci-initial.md). For each of the two families in that classification, namely arbitrary positive real Fibonacci starts and all embeddings in the question with $a_{j+1}=a_j+a_{j-1}+1$, one has
$$
-\lambda (H_N-H_{N-1})''>1/20,\qquad
-\lambda H_N''\ge 2-\log 2+(N-2)/8\quad(N\ge2).
$$
In the second bound equality occurs precisely at length two with equal first weights and $p=1/2$. Here $0<p<1$, $\lambda=p(1-p)$, entropy uses nats and $H_0=0$.

Write $K(U)=-\lambda U''$, and let $F_N$ denote entropy for strictly increasing Fibonacci starts. By [the variable-order proof](chains.md), $K(F_j-F_{j-1})\ge1/8$ for every $j$. The same proof gives stronger estimates for short prefixes. Since each ancestor distance uses exactly two positions, we have
$$
K(F_j-F_{j-1})\ \ge\
\begin{cases}
1 & j\le2,\\
0.402 & 3\le j\le4,\\
0.222 & 5\le j\le6,\\
0.177 & 7\le j\le8,\\
0.165 & 9\le j\le10 .
\end{cases}
\tag{1}
$$
For example $0.222=1-0.598-0.180$.

## Additional terms

Equations (3) and (4) in [the starting-table classification](fibonacci-initial.md) express each entropy as $F_N$ or $h+F_{N-1}$ minus at most one correction $A_{s,j}(M)$, with $M=N$ or $N-1$. Each nonzero change in the correction is one term $J_{s,j,k}$ at $M=s+2k$, with $2\le s\le5$.

We first bound these terms uniformly. The [integral bound and contraction](chains.md) apply to each starting table $E_{s,j}$, since its absolute determinant is $(pq)^s$. The initial value of $Z/\lambda$ is $\lambda^{s/2-1}$. At each subsequent step the factor is at most $\sqrt{\lambda(1-2\lambda)}$. Thus
$$
K(J_{s,j,k})\le(0.35(s+2k)+1.75W^2)\,
\lambda^{s/2-1}\{\lambda(1-2\lambda)\}^{k/2},
\tag{2}
$$
where $W=k$ for even $s$ and $W=k+1$ for odd $s$, by the initial count differences and the two child matrices. Column exchanges do not affect the estimate.

* For $k\ge9$ use $s+2k\le5+2k$, $W\le k+1$, $\lambda^{s/2-1}\le1$ and $\lambda(1-2\lambda)\le1/8$. The resulting majorant starts below $0.016$ and has successive ratios below $0.43$, so the tail is below $0.029$.
* When $p\le1/200$ or $1-p\le1/200$, substitute $\lambda\le1/200$ and $1-2\lambda\le1$ into (2). At $k=1$ this yields at most $3.15/\sqrt{200}<0.25$ if $s=2$ and at most $9.45/200<0.15$ otherwise. At $k=2$ even the bound $18.9/200$ is below $0.10$. At $k=3$ the bound is below $32/200^{3/2}<0.012$ and it decreases thereafter.

For $1/200\le p\le1/2$ and its reflected interval use the [certified bounds in the classification](fibonacci-initial.md) and two small refinements. For the three starting tables with $s=4,5$, the [additional checker](verify_chain_initial.py) proves bounds $0.15$ and $0.10$ at $k=1$ and $k=2$ by the same interval method. Run `python verify_chain_initial.py` with `python-flint==0.9.0` to reproduce the [record](chain-initial.txt). Alternatively, run `python3 -ESB verify_chain_initial_integer.py` for an [integer check](verify_chain_initial_integer.py) with [622 accepted intervals](chain-initial-integer.txt). The complete argument is also in [the paper](entropy.pdf).

## Increments

At the initial term $k=0$, use the explicit formulas in the classification. For $s=2,3$ the bound is $0.7$ and the uncorrected increment has curvature $1$. For $s=4,5$ the bound is $0.35$ and the uncorrected increment has curvature at least $0.402$. In both cases the difference exceeds $1/20$.

At $k\ge1$ the uncorrected increment is that of $F_l$ for some $l\le2k+2$ if $s=2,3$, or $l\le2k+4$ if $s=4,5$. These bounds follow directly from the table in the classification. Subtract the correction from (1) using the following estimates.

| Level | Starting length | Lower bound before correction | Upper bound for correction |
| --- | --- | --- | --- |
| $1$ | $2,3$ | $0.402$ | $0.250$ |
| $1$ | $4,5$ | $0.222$ | $0.150$ |
| $2$ | $2,3$ | $0.222$ | $0.130$ |
| $2$ | $4,5$ | $0.177$ | $0.100$ |
| $3$ | all | $0.165$ | $0.080$ |
| $\ge4$ | all | $0.125$ | $0.050$ |

Every difference exceeds $1/20$. An increment without a correction already has curvature at least $1/8$.

## The sharp intercept

For $1/200\le p\le1-1/200$, the entire correction has curvature at most $0.700+0.595+0.029<4/3$, using the eight certified bounds in the classification and the new tail. Elsewhere its curvature is below $1.126$ by the analytic estimate in the classification. Hence for the baseline $h+F_{N-1}$ at $N\ge3$ we get at least
$$
1+2+(N-3)/8-4/3>2-\log2+(N-2)/8.
$$
For the baseline $F_N$, (1) gives $K(F_5)\ge 5-3(0.598)-0.180=3.026$. Thus for $N\ge5$ we get at least
$$
3.026+(N-5)/8-4/3>2-\log2+(N-2)/8,
$$
where $\log2>2/3+2/81$ suffices. At $N=3,4$ the correction costs at most $0.700,0.950$ respectively since at most one or two terms occur. Subtracting these from $2.402,2.804$ also suffices. Finally at $N=2$ the curvature is $2$ for unequal weights and $2-4\lambda\log2$ for equal weights, giving exactly the stated equality case.
