# Ten chessboard configurations with prescribed attacks

[Erich Friedman's Math Magic, February 2007](https://erich-friedman.github.io/mathmagic/0207.html) lists open configurations for pieces with prescribed attacks. The version dated December 12, 2026 marks the ten cases below with question marks. Seven admit explicit boards. Three are impossible on every finite board.

Each rook, bishop or queen attacks only the nearest piece on each allowed ray. A king attacks all eight neighboring squares. A knight jumps by one square in one direction and two in the other. We count directed attacks. Check and ordinary chess-set quotas play no role. Every group must be nonempty.

## A boundary obstruction rules out three cases

In a two-color queen position $(p,q)$, each $a$ attacks exactly $p$ queens of type $b$ and each $b$ attacks exactly $q$ of type $a$. Same-color attacks are forbidden.

**The cases $(4,6),(4,7),(4,8)$ are impossible.** In the highest occupied row a queen can attack at most five pieces, two horizontally and three below. If $q\ge6$, this row contains only queens of type $a$. If there were two or more, consecutive ones would attack each other. The lone queen therefore has at most three targets below it. This contradicts $p=4$.

## Sixteen queens are necessary and sufficient for (3,5)

Here is a solution on nine rows and eight columns. Empty rows count toward distance.

```text
..ab.a..
........
.ab...a.
....ab..
ab.....a
......b.
......a.
........
...aba..
```

The board has ten queens $a$ and six queens $b$. Each ray stops at the first piece. For example, the $b$ at row 5, column 2 sees exactly $(1,6),(3,2),(5,1),(5,8),(9,6)$.

By symmetry of visibility, $3|a|=5|b|$. The counts must be $5m,3m$ for a positive integer $m$. It remains to rule out eight queens. With five $a$ and three $b$, every queen must see every queen of the other color. A queen line is horizontal, vertical or has slope $\pm1$.

### Case 1. Two queens of type b lie on a queen line

After a translation, a rotation by a multiple of $45^\circ$ and scaling, let these two queens be $P=(0,0)$ and $Q=(1,0)$. These operations preserve incidence and blocking. Real coordinates are allowed in the lower-bound proof.

An $a$ must separate $P$ and $Q$. No other $a$ on their line could see both. Above this line the only common attack positions are $(0,1),(1/2,1/2),(1,1)$. The middle one blocks each of the others from one of $P,Q$, so taking two forces the two outer positions. The same holds below the line. We need four positions off the line, forcing $(0,\pm1),(1,\pm1)$. To prevent horizontal attacks between queens of type $a$, the third $b$ must lie on both $y=1$ and $y=-1$. This is impossible.

### Case 2. No two queens of type b share a queen line

Choose two of them. By symmetry and scaling let $P=(0,0)$ and $Q=(1,t)$ with $0<t<1$. No $a$ lies on $y=tx$, since this is not a queen line. At least three lie on the same side. A half-turn about the midpoint of $PQ$ and exchange of names lets us take that side to be $y<tx$.

Here are all common attack positions on that side, classified by rays out of $P$ and $Q$. North points up.

| From P / from Q | Southwest | South | Southeast |
|---|---|---|---|
| East | $(1-t,0)$ | $(1,0)$ | $(1+t,0)$ |
| Southeast | $((1-t)/2,(t-1)/2)$ | $(1,-1)$ | none |
| South | $(0,t-1)$ | none | none |

The two remaining rays below $y=tx$ point southwest from $P$ and east from $Q$. Neither meets a queen line through the other point. Each row and column of the table allows at most one visible $a$. Selecting three positions therefore forces

```math
X=(1+t,0),\qquad Y=(0,t-1),\qquad Z=(1,-1).
```

The opposite-side candidates are the half-turn images of the six listed points. They have $x\le1$ and $y\ge t$. Thus $X$ is the unique rightmost $a$, and $Z$ the unique lowest.

Let $R$ be the third $b$. At $X$, the horizontal line and the line of slope $-1$ already pass through $P$ and $Q$. The case assumption excludes $R$ from both. If $R$ were on the vertical through $X$, it could see just one $a$ on that line and at most three to the left, too few. So $R$ lies on $y=x-1-t$.

At $Z$, the line of slope $-1$ passes through $P$ and the vertical line through $Q$. An $R$ on the bottom row could see at most four queens of type $a$. This forces $R$ onto $y=x-2$. The two forced lines are parallel and distinct for $0<t<1$. This rules out eight queens and proves the minimum of sixteen. The board dimensions are not claimed minimal.

## Seven positive certificates

The files in `found/` use a dot for an empty square. For the first three rows the two numbers are the opposite-color targets of $a$ and $b$ respectively. In the last four rows every piece attacks the indicated number in **each** group, including its own. For the last row the rooks form two groups $a,b$ with the same moves.

| File prefix | Rule | Rows by columns | Pieces | Directed attacks |
|---|---|---:|---:|---:|
| Q35 | Queens $(3,5)$ | $9\times8$ | 10 + 6 | 60 |
| Q36 | Queens $(3,6)$ | $12\times12$ | 16 + 8 | 96 |
| Q45 | Queens $(4,5)$ | $16\times16$ | 20 + 16 | 160 |
| xBN | 2 bishops, 2 knights | $21\times21$ | 72 + 112 | 736 |
| xKN | 2 kings, 2 knights | $25\times25$ | 120 + 104 | 896 |
| xRN | 2 rooks, 2 knights | $12\times12$ | 28 + 48 | 304 |
| zRRN | 1 rook a, 1 rook b, 1 knight | $14\times14$ | 16 + 16 + 16 | 144 |

We searched with Boolean constraints on square contents and the first visible target in each direction, sometimes imposing symmetry. The independent checker `verify.py` tests every ordered pair directly, including all intervening squares. It verifies 608 pieces and 2,396 directed attacks. Run `python3 verify.py -v found/Q35_09x08_I.txt` to see each target on the displayed $9\times8$ board. The other six boards are existence certificates.
