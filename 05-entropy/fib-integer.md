# A standard-library certificate for the Fibonacci estimates

This is a second implementation of the finite inequalities for [increasing Fibonacci weights](fibonacci.md) and [all exceptional starts](fibonacci-initial.md). It uses 384 fractional bits and Python integers. The proofs require the stated upper bounds for all $p$ in a closed interval. The particular subdivisions used to establish them can differ.

~~~sh
set -e
python3 -ESB verify_fib_integer.py > fib_integer.run
diff -u fib_integer.txt fib_integer.run
~~~

[Source](verify_fib_integer.py) · [Transcript](fib_integer.txt)

## Tables and interval coverage

Each cell is a dictionary from a count of ones $j$ to the number of words with that count. At length $n$ the monomials are $p^j q^{n-j}$. The two children implement the matrices $L,R$ of the [first proof](fibonacci.md). The exponent $e$ in the determinant magnitude $p^e q^{2n-e}$ increases by one or three. At the root $E_{s,j}$ we have $e=s$.

For each table the code evaluates the marginal masses, first moments and scaled second derivatives directly by summing these monomials and their multiples. The quantity named `z` in `bound` consists of the four values $x\alpha_x$ from (6) of the first proof. The signed diagonal and off-diagonal cell logarithms are respectively
$$
-\log(1+\delta/x),\qquad \log(1+d/(r_i c_j)).
$$
Their arguments are enclosed before taking logs. The checker retains the last nonpositive term of (6) through level two and discards it thereafter. Summing over tables and dividing by $\lambda$ gives an upper bound on the required curvature.

Each root and level starts with the full rational interval. The lower endpoint is $1/10$ for the main root and $1/200$ for the others, and the upper endpoint is $1/2$. A cell is accepted only if its upper bound is strictly below the target. Otherwise it is bisected at an exact rational midpoint. The run checks both coverage by total length and the final sums of all eight bounds. It certifies 6,335 accepted intervals over the 48 root-level combinations.

## Rounding logarithms

All interval endpoints are integers in units of $1/S$, where $S=2^{384}$. Products and quotients use floors for lower bounds and ceilings for upper bounds. Division requires a strictly positive denominator. For $a,b$ positive integers with $a\ge b$, split $\log(a/b)$ into an integer multiple of $\log 2$ and the log of a ratio in $[1,2]$. For this last ratio put $u=(a-b)/(a+b)$, $t=\lfloor Su\rfloor$. Then
$$
\log(a/b)=2\sum_{j\ge1,\ j\ {\rm odd}}u^j/j,\qquad 0\le u\le1/3 .
$$
The program uses the terms through 51, starting at $t$ and multiplying by $(t/S)^2$ with downward rounding. Substitution of $t/S$ for $u$ costs at most three units by the derivative bound $2/(1-u^2)\le9/4$. At each multiplication the error against the exact power of $t/S$ is at most $1+1/9+\cdots=9/8$ units. Rounding each summand loses at most one more unit. These errors total less than 199 units. The tail in scaled units is at most $3(t+1)/3^{52}$. Thus adding $200+\lfloor3(t+1)/3^{52}\rfloor$ to the lower endpoint suffices for the upper endpoint.

## Additional tests

The [direct table comparison](fib_check_tables.py) constructs each weight distribution independently by dynamic programming through length 16. It packs counts of words by number of ones in base $2^{33}$. This base exceeds $4^{16}$, so there are no carries in any of the products used to test singularity. The program checks 9,018 nonsingular tables across 1,185 weight and length combinations. It also checks the four infinite tail sums using rational arithmetic.

The [direct differentiation test](fib_derivative_check.py) evaluates entropy derivatives from the separate laws of the cells, rows, columns and total. It compares these evaluations with the curvature estimates at 270 selected points. The decimal calculations in this last test are diagnostic. Neither test is a substitute for the interval bounds.
