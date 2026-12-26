# A sharp bound for the conditional rotation advantage

**The game.** Pick a permutation $A=\alpha_1\ldots\alpha_k$ of length $k\ge3$. The second player moves the last entry to the front, choosing $B=\alpha_k\alpha_1\ldots\alpha_{k-1}$. Observe independent draws from the same continuous distribution. Replace each window of $k$ consecutive observations by its ranks. The first match to either permutation ends the game at time $T$.

[H. Roy Choudhury, Question 7.1](https://arxiv.org/pdf/2611.28063#page=11) asks if the rotation's advantage persists when we know **exactly when** the game ended. The unconditional advantage is already proved in that paper. Here we give an affirmative answer with a sharp constant.

**Theorem.** Let $a_n,b_n$ count the orderings in $S_n$ whose first hit is at the last window, with pattern $A,B$ respectively. For every $n>k$,

```math
(k+1)\left(\Pr(B\text{ wins}\mid T=n)-\frac12\right)
=\frac{(k+1)(b_n-a_n)}{2(a_n+b_n)}
\ge\frac{1174}{11127}.
\qquad (1)
```

Equality occurs only for $k=3$, $n=9$ and $A=132$ or $312$. For $132$ against $213$, [Roy Choudhury’s data](https://github.com/bvrtoverfitprimes/penney-rotation/blob/ec1bc1ab45be08ddd6130aa330d1a3af2f1d6fac/data/finite_horizon.json#L152-L161) already give the counts 5,270 and 5,857. Our [direct enumeration](audit_rotation.py) reproduces these values. The result above gives the sharp bound for all ending times and classifies equality. At $n=k$ there is exactly one ordering on each side. The probability interpretation follows because all $n!$ relative orders are equally likely.

## The overlap at shift one

For $1\le d<k$, let $N_d(U,V)$ count permutations of length $k+d$ with first window $U$ and last window $V$. There is no condition on intermediate windows. Put

```math
X_d(V)=N_d(A,V)+N_d(B,V),\qquad D=X_1(A)-X_1(B).
```

We use the overlap argument of Lemmas 4.1–4.3 of the cited paper. The common entries must have the same relative order in both patterns. If they do, they determine $k-d+1$ gaps on the value axis. Write $u_i,v_i$ for the numbers of entries belonging exclusively to the left and right windows in gap $i$. Interleaving the two prescribed orders gives

```math
N_d(U,V)=\prod_i\binom{u_i+v_i}{u_i}\le\binom{2d}{d}.
\qquad (2)
```

If the sets of ranks of the exclusive entries differ, then $u\ne v$. In the count of all $d$-subsets of the $2d$ exclusive entries, choosing $u_i$ in each gap and choosing $v_i$ in each gap give two disjoint classes of equal size. Thus the upper bound halves. This holds for $(B,B)$ at every shift. For $(A,B)$ the exclusive ranks come from the positions $1,\ldots,d$ and $k-d,\ldots,k-1$ in $A$, so it holds for $d<k-1$.

We have $N_1(B,A)=2$ since the two exclusive ranks are both $\alpha_k$. A pattern overlaps itself at shift one precisely when it is monotone, giving one ordering. Indeed all adjacent comparisons must agree. Also $N_1(A,B)\le1$. If $B$ is monotone, $N_1(A,B)=0$ by the last comparison of the shared block. Hence $D\ge1$.

For $k\ge5$, at most one of $N_2(A,B),N_2(B,B)$ is positive. Otherwise $\alpha_3\ldots\alpha_k$ and $\alpha_2\ldots\alpha_{k-1}$ have the same order, forcing $\alpha_2\ldots\alpha_k$ to be monotone. But the matching prefix $\alpha_k\alpha_1\ldots\alpha_{k-3}$ puts $\alpha_k$ before $\alpha_2$, a contradiction. We conclude

```math
X_2(B)\le3,\quad X_3(B)\le20,\quad
 X_d(B)\le\tfrac32\binom{2d}{d}\quad(4\le d\lt k).
\qquad (3)
```

## Controlling all earlier hits

Suppose $k\ge5$. Let $F_j$ be the probability of avoiding both patterns through time $j$, with $F_j=1$ for $0\le j<k$. A first hit at $j$ requires avoidance through $j-k$ and a hit in the last $k$ positions. These disjoint segments are independent. Thus

```math
F_j\ge F_{j-1}-2F_{j-k}/k!\qquad (j\ge k).
```

Put $r=1-9/(4k!)$ and $\eta=37/40$. Bernoulli's inequality gives $r^{k-1}\ge1-9(k-1)/(4k!)\ge\eta$. Inductively $F_j\ge rF_{j-1}$, since the previous inequalities give $F_{j-1}\ge\eta F_{j-k}$ and $2/\eta\le9/4$. In particular,

```math
F_i\le F_j/\eta\quad\text{if }0\le i\le j,\quad j-i\le k-1.
\qquad (4)
```

Write $m=n-k\ge1$. The probability of a first hit at $n$ with pattern $V$ is $G_V=F_m/k!-L_V$. Here $L_V$ is the probability of avoiding through $m$, ending with $V$, but hitting at some intervening time. A union bound over intervening times $n-d$ gives

```math
L_B\le\sum_{d=1}^{\min(k-1,m)}F_{m-d}\frac{X_d(B)}{(k+d)!}.
\qquad (5)
```

In each summand we require avoidance only through $m-d$, leaving an independent suffix of length $k+d$.

For $L_A$, keep only a hit at $n-1$. Requiring avoidance through $m-1$ leaves an independent suffix of length $k+1$. We must still subtract any hit at time $m$. If $m\ge k$, the windows ending at $m$ and $n$ are disjoint and independent of the first $m-k$ draws. For the next bound only, set $F_j=0$ when $j<0$. This makes the correction term vanish when $m<k$, since the first possible hit is at time $k$. Thus

```math
L_A\ge F_{m-1}\frac{X_1(A)}{(k+1)!}-
 \frac{2F_{m-k}}{(k!)^2}.
\qquad (6)
```

Combining (4)–(6), set

```math
E=\frac{2(k+1)}{k!}+\sum_{d=2}^{k-1}\frac{(k+1)!}{(k+d)!}X_d(B),\qquad J=D-E/\eta.
```

Then $G_B-G_A=L_A-L_B\ge F_{m-1}J/(k+1)!$. Also $G_A+G_B\le 2F_{m-1}/k!$. Thus a positive $J$ gives a lower bound $J/4$ for the left side of (1).

## A uniform estimate for every length at least five

Write $t_d=\binom{2d}d(k+1)!/(k+d)!$. Its successive ratio is $(4-2/(d+1))/(k+d+1)$. For $D\ge2$, the ratios from $d=3$ onward are at most $4/9$. Using (3),

```math
E\le\frac1{10}+\frac37+\frac{20}{7\cdot8}
       \left(1+\frac32\cdot\frac{4/9}{1-4/9}\right)=\frac{46}{35}.
```

Hence $J\ge150/259>43/100$.

**Only two families can have $D=1$.** Either $B$ is monotone or $N_1(A,B)=1$. Complementing all ranks preserves the counts. In the first case take $A=23\ldots k1$, $B=12\ldots k$. Then $X_2(B)=X_3(B)=1$, since only the monotone self-overlap contributes.

In the second case, $(\alpha_k,\alpha_1,\ldots,\alpha_{k-2})$ and $(\alpha_2,\ldots,\alpha_k)$ have the same order. Define $\pi(\alpha_i)=\alpha_{i+2}$ with cyclic indices. This permutation has no fixed point. Removing the arrow $\alpha_{k-1}\mapsto\alpha_1$ leaves an increasing bijection. Unless one of the removed ranks is 1, the minimum is fixed. The same argument applies to the maximum. After complementation if needed, $\alpha_1=1$, $\alpha_{k-1}=k$. Thus $\pi$ is the cycle $1\mapsto2\mapsto\cdots\mapsto k\mapsto1$. Stepping two positions at a time must visit every position, so $k=2s+1$ and

```math
\alpha_{2j-1}=j\ (1\le j\le s+1),\qquad
 \alpha_{2j}=s+1+j\ (1\le j\le s).
```

Here $X_2(B)=X_3(B)=2$. Indeed, alternating comparisons exclude $(A,B)$ at shift two and $(B,B)$ at shift three. In the two remaining overlaps the shared blocks alternate, starting high, with the high and low subsequences separately increasing and all highs above all lows. Numbering gaps by the count of common values below them gives

| Pair and shift | Left gap indices | Right gap indices |
|---|---|---|
| $(B,B)$, 2 | $0,s-1$ | $s-1,2s-1$ |
| $(A,B)$, 3 | $0,0,s-1$ | $s-1,2s-2,2s-2$ |

Only the gap $s-1$ has values from both sides, one from each, so (2) gives 2 in both cases.

**Remainder in the two families.** When $k\ge6$, the ratios from $d=4$ onward are bounded by $4/11$. Hence

```math
E\le\frac{14}{6!}+\frac28+\frac2{8\cdot9}
 +\frac32\cdot\frac{70}{8\cdot9\cdot10}\cdot\frac1{1-4/11}
 =\frac{379}{720}.
```

This gives $J\ge287/666>43/100$. For $k=5$, the two representatives $23451,14253$ give $X_4(B)=70+1$ and $6^2+15$, respectively, by interleaving below and above the one shared value. Inserting $(1,1,71)$ or $(2,2,51)$ gives $E\le439/840$ and $J\ge338/777>43/100$. Thus (1) is strict for all $k\ge5$, since $43/400>1174/11127$.

## A finite certificate for lengths three and four

Keep the **actual ranks** of the first $k-1$ entries. For a tuple $w$ of $k-1$ distinct ranks from $[n]$, let $C_n(w)$ be the pair of terminal counts restricted to orderings with that prefix. At $n=k$ only one entry is missing, so the pair is determined. For $n>k$, let $U_n(w)$ consist of the ranks $x$ in $[n]$ absent from $w$ for which the window $(w,x)$ has neither target order. Choose $x$ from $U_n(w)$ as the next rank. Delete $w_1$ and reduce every remaining rank by $`\rho_u(y)=y-\mathbf1_{\{y>u\}}`$ with $u=w_1$. This is a bijection for each fixed first window, so

```math
C_n(w)=
 \sum_{x\in U_n(w)}
 C_{n-1}\big(\rho_{w_1}(w_2,\ldots,w_{k-1},x)\big).
\qquad (7)
```

Here $\rho$ acts entrywise.

For a pair $(a,b)$ of positive total mass put $R=(k+1)(b-a)/(2(a+b))$. Adding pairs takes a weighted average of their $R$ values, with weights $a+b$. Once every nonzero state exceeds a bound, (7) propagates it forever. Some nonzero state always exists. Prepending one entry to a valid ordering gives $k$ possible rank gaps relative to its first $k-1$ entries. At most two gaps create a forbidden first window. Insert into any remaining gap and standardize.

The minima below range over all $A$. For the aggregate column we sum counts over prefixes before evaluating $R$. The last column considers all nonzero individual states at level $L$.

| $k$ | $L$ | Least aggregate $R$, $k<n\le L$ | Least state $R$ at $L$ |
|---:|---:|---:|---:|
| 3 | 14 | $1174/11127$ | $33338/314809$ |
| 4 | 11 | $10/33$ | $55/254$ |

Both final state minima exceed $1174/11127$. In the finite range only the two cases stated in the theorem attain equality. This finishes the proof.

## Uniform asymptotics

Interchanging the letters in (5) and (6) gives the reverse estimate. Since $X_d(V)\le 2\binom{2d}d$ for either target, the normalized error from shifts $d\ge2$ is $O(1/k)$ by the same ratio bound. Also $F_m/F_{m-1}=1+O(1/k!)$. Hence

```math
G_B-G_A=\frac{F_{m-1}}{(k+1)!}\big(D+O(k^{-1})\big),\qquad
 G_A+G_B=\frac{F_{m-1}}{k!}\big(2+O(k^{-1})\big).
```

Consequently $\Pr(B\text{ wins}\mid T=n)=1/2+D/(4(k+1))+O(k^{-2})$ uniformly over $A$ and $n>k$. The minimum conditional advantage is $1/(4k)+O(k^{-2})$ at every such time, since $D=1$ is attainable. The related unconditional estimate appears in [the answer to Question 7.2](https://isitsolved.com/journal/2611.00128/the-minimum-rotation-advantage-in-permutation-penney-games).

**Reproduction.** `verify_rotation.py` implements (2) and (7). Its extra sweep over lengths 5 to 7 is a check on the analytical bound. `audit_rotation.py` inserts ranks in the opposite direction, counts linear extensions of two chains for overlaps, and directly inspects all $9!$ orderings for the equality example.
