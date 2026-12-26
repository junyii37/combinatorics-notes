# Four teams of bishops and five teams of knights

For the problems posed by Erich Friedman in [Math Magic, March 2005](https://erich-friedman.github.io/mathmagic/0305.html), the following are proposed proofs of

```math
\boxed{B(4,n)=\left\lfloor n^2/6\right\rfloor\quad(n\ge1)},
\qquad
\boxed{K(5,5)=3}.
```

Here $B(C,n)$ and $K(C,n)$ count pieces **per team** on an $n\times n$ board. There are $C$ equally large teams, at most one piece per square, and no attacks between distinct teams. Attacks within a team are allowed. Each occupied bishop diagonal must be monochromatic, since two consecutive bishops at a change of team would attack each other. The page credits the four-team bishop conjecture to Corey Plover and lists the lower bound of three knights. These notes make no priority claim. The proofs, particularly the two-team inequality below, merit independent review.

![Four teams of 24 bishops and five teams of three knights. A letter identifies the team of each piece.](teams.svg)

## 1. Diagonal coordinates and a construction

Number rows and columns from $0$ to $n-1$. Work separately on each checkerboard shade $p=(x+y)\bmod 2$. The two families of diagonals have labels

```math
d=|x-y|,\qquad t=n-|x+y-(n-1)|.
```

Diagonals with the same label and different signs remain distinct. The row labels $d$ have parity $p$, the column labels $t$ have parity $1-p$. A row and column intersect exactly when $`d<t`$. Indeed, the inverse coordinate formulas give integral coordinates by parity, and the board condition is $|x-y|+|x+y-(n-1)|\le n-1$.

Index each family by $1,\ldots,n$. For index $i$, let $`d_i`$ be the member of $`\{i-1,i\}`$ of parity $p$ and $`t_i`$ the other member. This gives two copies of each interior label, one for each sign, and one copy of each applicable endpoint. A row $d=n$ or column $t=0$ is a dummy with no intersections. In these indices the squares are precisely

```math
(i,j)\quad\text{with}\quad i<j,\qquad
\text{together with }(i,i)\text{ whenever }d_i=i-1.
```

Write $`\epsilon_i=+1`$ when $(i,i)$ is present and $-1$ otherwise. The signs alternate. Consecutive indices with signs $(-,+)$ have identical rows, and those with signs $(+,-)$ have identical columns.

Choose $k$ nearest to $n/3$. On each shade give one team the squares with $i\le k,\ j\le n-k$ and a second team the squares with $i>k,\ j>n-k$. The two teams never share a diagonal. The first region consists of a $k\times(n-2k)$ rectangle and an alternating triangular block of size $k$. The second region has the same description at the other end. Each team gets at least

```math
k(n-2k)+\binom{k}{2}+\lfloor k/2\rfloor
=\left\lfloor nk-\tfrac32 k^2\right\rfloor
=\left\lfloor n^2/6\right\rfloor.
```

For the last equality the unrounded expression is $n^2/6-(n-3k)^2/6$, and $n^2\bmod 6$ is nonzero when $3\nmid n$. Trim any excess. Use two new teams on the second shade.

Plover's conjectured value at side $2N$ is $\lfloor(N+1)^2/2\rfloor-2$. The difference before flooring is $(N-3)^2/6$, so **every even side at least 12** gives a counterexample. At side 12 each team gets 24 instead of the predicted 22. For the diagram below, construct teams A and B on the even shade, ordering equal $d$ labels with negative $x-y$ first. Reflect these two teams horizontally to get C and D on the odd shade.

~~~text
ADADA..CBCBC
DADADACBCBCB
ADADA..CBCBC
DADA....CBCB
.DA......CB.
............
.CB......DA.
CBCB....DADA
BCBCB..DADAD
CBCBCBDADADA
BCBCB..DADAD
CBCB....DADA
~~~

## 2. A two-team inequality on one shade

We first prove the following bound for two teams occupying $A,B$ squares on just one shade, where $n\ge4$. Write $T=n^2/6$. Then

```math
\sqrt{AB}\ \begin{cases}
< T+1/3 & n\text{ even},\\
\le T+1/2 & n\text{ odd, larger shade},\\
\le T & n\text{ odd, smaller shade}.
\end{cases} \tag{1}
```

The sizes of the two teams need not be equal. Give each unused row and column an arbitrary team and fill all squares where the two labels agree. This can only increase the product. Let $`f_i`$ be 1 on rows of team A and 0 on rows of team B. Let $`g_j`$ denote the analogous column indicators. For the rest of the proof of (1), $A,B$ count these filled squares.

### 2.1. A walk and its endpoint corrections

Set $`H_0=0`$ and $`H_i=\sum_{j=1}^i(g_j-f_j)`$. Among the orderings of identical rows and identical columns, choose one maximizing the range $`W=\max H_i-\min H_i`$. Such permutations preserve both counts. If $W=0$, all pairs $`(f_i,g_i)`$ agree at each index. A change from $(1,1)$ to $(0,0)$ or vice versa would permit swapping the two identical rows or the two identical columns there to produce positive range. Thus one team is empty.

Suppose $W>0$. Interchange team names if necessary so that $`H_n\ge0`$. Let $`h_i=H_i-\min H`$, $`a=h_0`$ and $`b=W-h_n`$. Write $U$ for the number of upward steps, $X$ for the number of $(1,1)$ steps and $Y$ for the number of $(0,0)$ steps. Put

```math
r=X+U+a-W,\qquad s=Y+U+b-W.
```

The path has an upcrossing of every level interval $[j,j+1]$ for $`0\le j<W`$. Indeed $`h_0\le h_n`$, so any level missed on the way from the start to a maximum is crossed upwards on the way from a minimum to the end. Consequently $U\ge W$ and $r,s\ge0$. Since there are $U-(W-a-b)$ downward steps, $r+s+W=n$.

Define $F=r^2/2+rW$, $G=s^2/2+sW$. Write $`\delta_i=1`$ if $`\epsilon_i=+1`$ and 0 otherwise and $[P]$ for the indicator of a statement. We claim

```math
2(A-F)\le [a=0]\delta_1+[h_n=0]\delta_n-\max(0,a^2-1). \tag{2}
```

For each $j$ with $`g_j=1`$, the number of eligible A rows is $`\sum_{i<j}f_i+\delta_j f_j`$. Substituting $`\sum_{i<j}f_i=\sum_{i<j}g_i+a-h_{j-1}`$ and summing gives

```math
2A=(X+U+a)^2-a^2
-\sum_{\rm up}(2h_{j-1}+1)
+\sum_{(1,1)}(\epsilon_j-2h_{j-1}). \tag{3}
```

One upcrossing at each height accounts for $1+3+\cdots+(2W-1)=W^2$ in the first sum. If $L$ is the number of upward steps leaving height zero, at least $L-1$ more units occur there. In the last sum only runs of consecutive $(1,1)$ steps at height zero can contribute positively. Each positive run starts and ends with sign $+$ and contributes 1. Denote their number by $R$.

Every positive run ends either at index $n$ or just before an upward step. To see this, a downward step is impossible at zero. A following $(0,0)$ would give adjacent signs $(+,-)$, so their columns could be swapped to lower the intervening height to $-1$, increasing the range. Similarly, every positive run either starts at index 1 or is immediately preceded by a downward step. In the latter argument a preceding $(0,0)$ would give signs $(-,+)$, allowing a row swap that lowers the intervening height. In both swaps the previous maximum is preserved since $W>0$.

Hence $`L\ge R-[h_n=0]\delta_n`$. If $a=0$ and $`\delta_1=0`$, there is one more departure from zero before the first positive run, because the run must then follow a downward step. If there are no positive runs, $L\ge1$ suffices. Thus

```math
L\ge R-[h_n=0]\delta_n+[a=0](1-\delta_1).
```

Using this in (3) and $2F=(X+U+a)^2-W^2$ proves (2).

Reverse the indices, exchange rows with columns and interchange teams. The new indicators are $`1-g_{n+1-i}`$ and $`1-f_{n+1-i}`$, and the new heights are $`W-h_{n-i}`$. This preserves the maximal-range property and yields

```math
2(B-G)\le [b=0]\delta_n+[h_0=W]\delta_1-\max(0,b^2-1). \tag{4}
```

### 2.2. Bounding the product

Set $N=n+W$, $z=(r-s)/2$ and $D=N^2/8-W^2/2=T-3(W-n/3)^2/8$. Substitution gives

```math
F=D+Nz/2+z^2/2,\qquad G=D-Nz/2+z^2/2,
```

```math
FG=D^2-(N^2/4-D-z^2/4)z^2\le D^2-\tfrac{N^2}{16}z^2.
```

The inequality uses $D\le N^2/8$ and $|z|\le N/2$. Also $0\le D\le T$. Each positive endpoint in (2) and (4) can contribute to at most one team since $W>0$.

* For even $n$ only one endpoint is positive. Up to exchanging $F,G$,

```math
AB\le (F+1/2)G\le T^2+T/2+
\frac{N^2}{4(N^2-4)}<(T+1/3)^2.
```

The middle inequality maximizes $-Nz/4-(N^2/16-1/4)z^2$. The fraction is at most $1/3$ for $N\ge4$, whereas $T/6+1/9\ge5/9$.

* On the smaller odd shade both endpoints are negative, so $AB\le FG\le T^2$.
* On the larger odd shade both endpoints are positive. If neither team receives both corrections, then

```math
AB\le (F+1/2)(G+1/2)
\le (D+1/2)^2-(N^2/16-1/2)z^2\le(T+1/2)^2.
```

* If one team receives both corrections, take it to be A by symmetry. Now $`h_0=h_n=0`$, $b=W$, $A\le F+1$, and $B\le G-(W^2-1)/2$. For $W\ge2$,

```math
AB\le(F+1)(G-1)\le T^2-1-Nz-(N^2/16)z^2\le T^2+3<(T+1/2)^2.
```

For $W=1$ we have $n\ge5$, $N\ge6$, $D\ge4$ and $T-D=(n-3)^2/24\ge1/6$. Thus

```math
AB\le(F+1)G\le D^2+D+\frac{N^2}{N^2-8}
\le D^2+D+9/7 <(T+1/2)^2,
```

where the final inequality uses $(T-D)(T+D+1)\ge9/6$. This finishes (1).

## 3. Four teams, allowing teams to split across shades

For $n\le3$ the upper bound follows immediately. On side 1 there is insufficient space. On side 2 four singleton teams would use eight distinct diagonals counting both directions, but only six exist. On side 3 four teams of two would need at least twelve diagonals, but only ten exist.

Suppose $n\ge4$ and each team can place $q=\lfloor n^2/6\rfloor+1$ bishops, deleting extras if necessary. Normalize all counts by $q$. For any split of the four teams into two groups, their normalized counts on either shade have product at most 1 by (1), strictly less on at least one shade. Indeed $q-T\ge1/3$ for even $n$ and $q-T\ge1/2$ for odd $n$.

Let $a\ge b\ge c\ge d$ be the normalized counts on one shade. On the other they are $1-a,1-b,1-c,1-d$. The partition pairing the extremes gives

```math
(a+d)(b+c)\le1,\qquad (2-a-d)(2-b-c)\le1.
```

At least one inequality is strict, so the pair sums lie strictly on opposite sides of 1. Swapping shades and reversing the order if necessary, write $a+d=1+x$, $b+c=1-y$, where $x,y>0$. These inequalities imply $x-y\le xy$ and $y-x\le xy$.

We first show $`x<1/13`$. A team using $u$ rows and $v$ columns on the first shade has at most $uv$ squares. Since distinct teams use disjoint rows and disjoint columns, the arithmetic-geometric mean inequality gives

```math
\sqrt a+\sqrt b+\sqrt c+\sqrt d\le n/\sqrt q<\sqrt6.
```

As $a\le1$, we have $b,c,d\ge x$. At fixed sum, the sum of two square roots is minimized at an endpoint of the allowed interval. Thus $\sqrt a+\sqrt d\ge1+\sqrt x$. If $x\ge1/4$ this already gives a total of at least $1+3\sqrt x\ge5/2$. Otherwise $y\le x/(1-x)$ and

```math
\sqrt a+\sqrt b+\sqrt c+\sqrt d
\ge 1+2\sqrt x+\sqrt{1-x-x/(1-x)}.
```

On $[1/13,1/4]$ this last function is concave, since the expression inside the final square root is nonnegative and concave there. Its two endpoint values $1+2/\sqrt{13}+\sqrt{131/156}$ and $2+\sqrt{5/12}$ both exceed $2.45>\sqrt6$. This proves $`x<1/13`$.

Now merge the teams of sizes $q(1-b)$ and $q(1-c)$ on the second shade. For each pair of bishops, one from each team, at least one of the two cross intersections is a square, by the nested row neighborhoods in Section 1. Such a square was empty and can be filled after the merger. All these additions are compatible because their rows and columns are reserved to the merged team. Each added square accounts for at most $n^2$ pairs, since it fixes a row of one team and a column of the other. The normalized gain is at least

```math
\frac{q(1-b)(1-c)}{n^2}\ge \frac{y}{6},
```

using $(1-b)(1-c)=y+bc$. The other group on this shade has normalized size $1-x$. Applying (1) after the additions gives

```math
(1-x)(1+y+y/6)\le1
\quad\Longrightarrow\quad
(1-x)y/6\le x-y+xy\le2xy.
```

Since $y>0$, this forces $x\ge1/13$, a contradiction. Together with Section 1 this proves the proposed formula.

## 4. Five teams of knights

Here is a placement of three knights per team, with dots for empty squares.

~~~text
EA.BE
CB.AD
.....
BC.DA
ED.C.
~~~

For the upper bound retain exactly four knights per team from a hypothetical larger placement. Only five squares are empty. Every connected component of the occupied knight graph must be monochromatic and therefore has at most four vertices.

The center must be empty. Otherwise at least five of its eight neighbors are empty, accounting for all five holes. Those holes are on the shade opposite the center. The four squares one orthogonal step from the center, called the arms, are occupied because none is a knight neighbor of the center. Each arm has six knight neighbors, all on the center's shade and hence occupied. This is impossible.

Use zero-based coordinates as above, writing $xy$ for $(x,y)$. The squares other than the center, arms and corners form the following knight cycle, with the last square adjacent to the first.

~~~text
01 13 34 42 30 11 03 24 43 31 10 02 14 33 41 20
~~~

At least four holes are needed in the cycle. With $h$ holes, the occupied runs contain at most $4h$ vertices in total, since a run lies within one component. The intact cycle is itself too large. Hence $16-h\le4h$.

All five holes have now been spent, leaving the four arms and all four corners occupied. They form another knight cycle

~~~text
00 12 04 23 44 32 40 21
~~~

of length eight, again impossible. Thus $K(5,5)=3$.

## 5. Reproducible checks

Run `python3 verify.py` in this directory with Python 3.10 or newer. No external packages are needed. The program checks both placements, verifies that [the illustration](teams.svg) matches the text using [boards.py](boards.py), and checks the knight cycles and all $\binom{25}{5}=53{,}130$ possible hole sets. The smallest possible largest occupied knight component has size 10. For bishops the script constructs placements through side 60. For each side from 4 through 9 it tests all binary row and column labelings and checks the endpoint corrections on maximal-range representatives under permutations of identical diagonals. It independently optimizes the four-team problem on the actual diagonal incidences through side 6.

A separate dynamic program verifies (1) on both shades through side 80. After labeling $i$ rows and columns, keep the number of A rows and the two team counts. A new column adds the number of previous rows of its team, plus one if the new row matches and the diagonal is present. For the same number of A rows, discard any pair of counts dominated coordinatewise by another, since every continuation adds identical increments to both states. The two binary checks agree on the exact maximum products throughout their common range.

The four-team version stores all four row counts with their corresponding piece counts and sorts these pairs to discard permutations of team labels. Dominance is tested only at a fixed row-count vector when extending a state. To combine the two shades, sort the four capacities on each shade and pair in opposite orders. For ascending lists $u,v$ any common target larger than $`u_i+v_{5-i}`$ would leave only $i-1$ suitable partners for the $i$ smallest entries of $u$. Opposite pairing attains the minimum of these four sums. This yields the exact optima through side 12 as $0,0,1,2,4,6,8,10,13,16,20,24$. The finite checks supplement the unrestricted arguments above.
