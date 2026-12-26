# Counting minimal tables for the two-part word

> **Earlier argument.** The [standalone paper](subtraction.pdf) now covers all triples, including positive preperiods, and proves the exact counts. See the [current guide and checks](README.md).

**Working derivation for review · 26 December 2026.** This extends [Section 2 of the five-move proof](note.md). The bounds there are independent of these counts. See [verify_counts.py](verify_counts.py) and its [output](counts.txt).

Let $h=2ma$, $q=h-a+r>a$, $0\le r\le a$, $p=h+q$ and $A(x)=\lfloor x/a\rfloor\bmod 2$. The word has $A(x)$ for $`0\le x<h`$ and $2+A(t)$ at $h+t$ for $`0\le t<q`$. The period $p$ is least, since the cyclic word crosses from the first alphabet to the second exactly once.

## Three tests

Among moves smaller than $p$, the safe moves are exactly

$$
L_i=(2i-1)a,\quad R_j=p-(2j-1)a\quad(1\le i,j\le m),\qquad
C_u=h-a+u\quad(1\le u<a+r).
$$

Indeed, the initial zeros and reflection exclude everything else by the alternating-prefix argument. An odd multiple of $a$ flips the symbol within each part, and distances of at least $h-a$ cannot join equal symbols within either part. These facts also prove sufficiency, since the complements of the left moves have length at least $h-a$ and both directions of a central move have this length. Thus excluding differences of zeros already gives this same list.

The move $L_1=a$ is necessary. At $p-1$ only right moves reach zero, so some $R_j$ is necessary. Let $i,j$ be the largest available indices on the respective sides, and $U$ the set of available central indices. Smaller left and right indices have no additional effect on the requirements in the second part. Retain $L_1$ in any case.

The following three conditions together are necessary and sufficient.

1. $U$ meets $(s,s+a]$ for every integer $`0\le s<r`$.
2. If $`i<m`$, some $u\in U$ satisfies $u\le r$. If $`j<m`$, some $u\in U$ satisfies $u\ge a$.
3. Either $i+j>m$ or $U$ contains two elements at distance at least $a$.

To see this, only zero and one are still needed at $h+t$. Write $t=ka+s$ with $`0\le s<a`$, and flip the names of zero and one when $k$ is odd. The left move supplies normalized one for $k\le2i-2$. The right move is available for $`k\ge2(m-j)+\mathbf1_{s<r}`$ and supplies normalized one if $`s<r`$, zero otherwise. A center supplies normalized zero exactly for $`s<u\le s+a`$, by evaluating $A(t+a-u)$. Extrapolating this formula past the ends of the first part does no harm. Negative arguments give a one already supplied by $a$, and arguments at least $h$ give a zero already supplied by the right move.

For $`s<r`$, we have $0\le k\le2m-1$. Both ends offer only normalized one, giving test 1. A gap between their ranges occurs exactly when $i+j\le m$. Then $U$ must also meet the complement of each $(s,s+a]$. Given test 1, this is equivalent to spread at least $a$. Indeed, if the spread is smaller, take $s=\max(0,\max U-a)$ to enclose all of $U$.

For $s\ge r$, we have $0\le k\le2m-2$. Where the left move is missing we need $u\le s$, and where the right move is missing we need $u>s$. The extreme phases give test 2. If $r=a$, test 1 already implies test 2. If $r=0$, test 2 forces $i=j=m$ and test 3 is automatic.

Even requiring only an actual zero at each winning heap forces all these tests. Test 1 uses $k=0$, the two clauses in test 2 use $k=2i-1$ and $k=0$ respectively, and the gap in test 3 contains $k=2i-1$. This observation concerns the two-part family only.

## Enumeration

Write $N_d$ for the number of inclusion-minimal tables with $d$ moves. For $r=0$ the counts $(N_3,N_4,N_5)$ are $(1,0,0)$. For $m=1$ the counts are $(a-r+1,\binom r2,0)$. Indeed, test 1 is then the only constraint on $U$. Its minimal solutions are singletons in $[r,a]$ and pairs $\{u,a+v\}$ with $`1\le v\le u<r`$.

For $m\ge2$ and $r>0$, put $T=\binom{m-1}2$ and let $F=\binom{r+1}2$ if $`r<a`$, or $F=\binom{a-1}2$ if $r=a$. Then

$$
\begin{aligned}
N_3 &= 1,\\
N_4 &= r(a+m-1)-\binom{r+1}2+\mathbf1_{r=a}T,\\
N_5 &= (m-1)\left((a-1)\binom r2-\binom{r+1}3\right)+TF .
\end{aligned}
$$

Here are the cases. End moves contribute $2+\mathbf1_{i>1}$ to the size. Deleting the extra left move, when present, resets $i$ to 1. Deleting the sole right move always fails.

* **$i=1,j=m$.** Either $U=\{r\}$ or $U=\{u,v\}$ with $`1\le u<r<v\le a+u`$. This gives one triple and $(r-1)(a-r)+\binom r2$ quadruples.
* **$i=j=m$.** Deleting $L_m$ must break test 2. The only solutions are singletons in $[r+1,a]$, giving $a-r$ quadruples.
* **$`i=1,j<m`$.** Test 3 requires spread at least $a$. With spread exactly $a$ take $\{u,a+u\}$ for $`1\le u<r`$. With larger spread take endpoints $u,a+v$ for $`1\le u<v<r`$. Test 1 requires an intermediate point in $[v,a+u]$, since neither endpoint covers phases $u,\ldots,v-1$. One such point suffices. Minimality excludes both ends of that interval, which would give a pair of spread $a$ on deletion. Thus for each $j$ there are $r-1$ quadruples and $`\sum_{1\le u<v<r}(a-1+u-v)`$ quintuples.
* **$`i>1,j<m`$.** The spread must be less than $a$, or $L_i$ could be deleted, so $i+j>m$. If $i=m$, the singleton $\{a\}$ works, as do pairs $\{u,a+v\}$ for $`1\le v<r`$ and $`v<u<a`$. Each $j$ gives one quadruple and $\sum_{v=1}^{r-1}(a-1-v)$ quintuples. If $`i<m`$, there are $T$ index pairs $(i,j)$. For $`r<a`$, the minimal choices are $\{u,a+v\}$ with $1\le u\le r$ and $`0\le v<u`$. For $r=a$, one may take $\{a\}$ or a pair with $`1\le v<u<a`$. This gives $\mathbf1_{r=a}$ quadruples and $F$ quintuples per index pair.

Summing gives the displayed counts. In particular, size five occurs exactly when $m\ge2$, $a\ge3$, $2\le r\le a$, or when $m\ge3$, $a\ge2$, $r=1$. The smallest possible period is 23, attained at $(a,m,r)=(3,2,2)$ and $(2,3,1)$.

## Reproduction and remaining work

Run `python3 -B verify_counts.py` in this directory. For each admissible $1\le a\le7$, $1\le m\le5$, the checker computes the least period by the mex recurrence, enumerates minimal hitting sets for both the full word and its losing positions, and checks the counts, tests and single deletions. The finite comparison cannot establish the formulas in general.

For a standalone paper, first review the endpoint cases $r=0,a$ and the spread argument independently. Then combine this enumeration with [the rigidity cases](note.md) and [the large-move proof](large-c.md), checking each use of [Manabe, Tables 1 and 2](https://arxiv.org/pdf/2609.05358v3#page=4). The target is [Liu's question, p. 4](https://arxiv.org/pdf/2612.40476v1#page=4). Positive preperiods remain outside the result.
