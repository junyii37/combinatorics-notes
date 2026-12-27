# Optional full scan of the three-run lower certificate

[Standalone C++17 source](check_powers_direct.cpp) · [Expected output](check_powers_direct.txt)

This checks the lower endpoint in (P22) of *Several survivors and power sums under uniform leaf deletion*. It uses the same inequalities (P23)–(P25) as the Python certificate. The two implementations obtain the same three root bounds and the same minimum
$$
J_{3,\infty}\ \ge\ \frac{740507510181257}{10^{15}} .
$$

The Python program uses a lower convex hull to evaluate each supporting line. This program reads no files and builds the four mesh tables independently. Its searches only **choose a tangent**. Even an inaccurate choice gives a valid lower bound by (P23)–(P24). For each chosen tangent the program finds the actual support value by checking **every** eligible mesh point. It therefore needs no convexity assumption on the rounded table. The upper construction and the conversion to the three-run multiplier remain in the Python certificate.

## Run

A C++17 compiler and its standard library suffice. On a Unix-like system run

~~~sh
c++ -O3 -std=c++17 check_powers_direct.cpp -o check_powers_direct
./check_powers_direct > direct.out
diff -u check_powers_direct.txt direct.out
~~~

A successful run exits with status zero and the comparison prints nothing. The program also checks its result internally, including when compiled with NDEBUG.

## What is checked

Let $N=100000$, $H=N/2$ and store $A_i=N^3 L_i$ as integers. Each of the four updates and the root pass scans all prefixes $0\le q\le i$ for $1\le i\le H$. The count is
$$
5\sum_{i=1}^H(i+1)=6\,250\,375\,000.
$$
Only $i>N/4$ enters the (P24) bound. The other root prefixes contribute to the printed diagnostic sum. The count excludes tangent selection and the separate (P25) tests.

For a tangent $j/N$ put $b=3j^2$, $c=2j^3$. The exact scaled support value is
$$
M=N^3 M_i=\min_{0\le q\le i}(A_q-bq)-18N .
$$
The update (P23) rounded down is $\max(0,b(2N-i)+M-\lceil cN/i\rceil)$. At either endpoint $z=i-1,i$, the scaled and rounded (P24) bound is
$$
bN-c+M-27N+\left\lfloor z(A_z-bz-M)/N\right\rfloor.
$$
For (P25) the program scans the two mesh intervals directly, verifies $u\ge0$ and the required sign of $v$, and compares the three root bounds in units of $N^{-4}$.

All arithmetic is integral. The invariant $0\le A_i\le8Ni^2\le2N^3$ is checked after each update. Since $j\le N$, $-1.5N^3-18N\le M\le0$. In (P23) we choose $j\le2i$, so $(c\mathbin{\mathrm{div}}i)N\le16i^2N$ and the remainder times $N$ is below $N^2$. For larger products the code represents an integer as $aN+b'$ with $0\le b'<N$, splitting off the quotient before multiplying. The arguments of the product routine have absolute values at most $4N^3$ and $N$ respectively. Even after multiplying the (P25) margin by five the stored components fit signed 64-bit integers. The final comparison is exact.
