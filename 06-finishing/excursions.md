# Independent checks with fixed excursion counts

[The regression test](verify_excursions.py) checks the probabilistic comparisons behind the [endpoint proof](nonstar.md) and [covariance lemma](covariance.md) without evaluating their continuous integrals. The proof certificates for those integrals are separate. To reproduce the [recorded output](excursions.txt), run

~~~sh
python3 -B verify_excursions.py > excursions.run
diff -u excursions.txt excursions.run
~~~

The test covers all connected simple graphs of orders two through five up to isomorphism, two disjoint triangles, two disjoint squares, an eight-cycle, and three eight-cycles with extra chords from one vertex giving maximum degrees three, four and six. Some fixtures violate the minimum degree hypothesis. The local tests use only the comparisons valid without it.

## Discovery orders

The program computes the rate of each possible first-discovery list of one complete excursion. From a visited set $S$, the exit probabilities to each new vertex or to the apex solve a linear system with matrix $(I+L)[S,S]$, where $L$ is the base graph Laplacian. This accounts for all revisits. Each first vertex has rate one. Recursing on exits yields 39,635 lists across the 36 graphs.

For each nonempty set $U$, record the rate $R_i(U)$ of excursions covering $U$ with $i$ its last new member. The list through the first $i$ must contain the rest of $U$. The program checks that summing over $i$ gives the rate of covering $U$ computed directly from whole-excursion visit sets.

## Endpoint tests

For each oriented edge $xy$, the list stopping at the first hit of the pair gives the endpoint laws $X,Y$ and their rates $h_x,h_y$. The tests check (4) and (5) in the endpoint proof, the latter for each possible set $U$ still needed outside the pair. Here $H_x,H_y,H$ are coverage probabilities for $U$ by the respective endpoint pieces. The derivative in (5) is tested as the sum of marginal gains from each extra excursion avoiding $x,y$, weighted by its rate.

For $0\le k\le3$ take $M$ to be the union of the visit sets of $k$ independent complete excursions conditioned to hit $x$ but avoid $y$. With $p=p_{xy}$, $r=r(p)$, the finite-count comparison underlying (6) is

$$
\mathbb E R_y((U\cup\{x,y\})\setminus M)
\ \ge\ h_xpH_x+
\mathbf1_{\{k>0\}}h_y\left(H_y+
\frac{1-(1-r)^{2k}}{r}(H-H_y)\right).
$$

The left side uses whole excursions, whereas the right side uses independent endpoint pieces. There are 34,040 tests of this inequality.

## Two-copy tests

Fix $a$ shared excursions and $b$ independent private excursions per copy. Each excursion starts on a uniform edge. Let $C$ be the union of the shared visit sets, $M$ the visit set of one extra excursion of rate measure $\mu$, and $c_b(U)$ the probability of covering $U$ with $b$ private excursions. The rate at which the extra excursion completes both previously incomplete copies equals

$$
\int \mathbb E_C \left(c_b(V\setminus(C\cup M))-c_b(V\setminus C)\right)^2\,d\mu(M)
$$

by conditional independence, with $V$ the full base vertex set.

The test compares this directly with the bound from Section 2 of the covariance lemma, before Poisson averaging. Write $u_i,u_j,u_{ij}$ for the probabilities one excursion avoids $i$, avoids $j$, or avoids both, and $r_{ij}=u_{ij}/u_i$. If $C'$ is the union of $a+b$ ordinary excursion visit sets, the upper bound is

$$
\sum_i \mathbb E R_i(V\setminus C')\left[
u_i^b+
2\sum_{j\ne i}p_{ij}(u_j^b-u_{ij}^b)
\frac{r_{ij}^a(1-r_{ij}^b)}{1-r_{ij}^{a+b}}\right],
$$

with $R_i(\varnothing)=0$. The quotient is the conditional chance that no shared excursion hits $j$, given that all $a+b$ avoid $i$ and at least one hits $j$. Conditioning further on coverage outside the extra prefix can only reduce it, by the same increasing-count argument as for Poisson samples. Here the count before conditioning on a hit is binomial, and the chance that all hits are private decreases with their number. The 180 comparisons use $(a,b)=(0,2),(1,1),(2,1),(1,2),(2,2)$.
