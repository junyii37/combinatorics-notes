# A sharp five-move bound for purely periodic three-move subtraction games

> **Earlier argument.** The [standalone paper](subtraction.pdf) now covers all triples, including positive preperiods, and proves the exact counts. See the [current guide and checks](README.md).

**Research draft.** The proposed bound concerns equality of complete Sprague–Grundy sequences. It relies on [Hikaru Manabe's classification, version 3](https://arxiv.org/abs/2609.05358v3). The argument below has computational checks and awaits independent mathematical review.

[Companion derivation](counts.md) · [Independent enumeration](verify_counts.py) · [Recorded counts](counts.txt)

## Question and result

For a table $D$ of positive integers, the value of a heap is

```math
g_D(x)=\operatorname{mex}\{g_D(x-d):d\in D,\ d\le x\}.
```

The mex is the least missing nonnegative integer. A table realizes a word $g$ if $`g_D=g`$ on all nonnegative heaps. A **minimal** table has no proper realizing subset. A **shortest** one has the smallest possible cardinality.

[Yuxi Liu's paper, last question on p. 4](https://arxiv.org/pdf/2612.40476v1#page=4) asks if arbitrarily large minimal tables can coexist with a shortest table of size three when $g$ is periodic from heap zero. Liu gives such examples with shortest size four.

**Theorem.** Suppose $g$ is purely periodic and has a shortest table $`S=\{a,b,c\}`$ with $`a<b<c`$. Every minimal table for $g$ has at most **five** moves. Five is attainable.

The proof separates cases where every move in the shortest table is forced from a family with two alternating parts. In the latter family, most alternative moves either dominate one another or satisfy requirements on a circle of $2a$ residues.

### Sharpness

Take $`S=\{2,11,13\}`$ and $`T=\{2,6,11,12,17\}`$. Both give the repeating word

```math
001100110011\,22332233223.
```

The word contains a 3, which requires at least three moves. Each move in $T$ is the sole move from a particular nonzero heap to a zero, as shown here.

| Move | 2 | 6 | 11 | 12 | 17 |
|---|---:|---:|---:|---:|---:|
| Heap | 2 | 14 | 19 | 13 | 18 |

The displayed word gives a short finite certificate by the next criterion. The example is also checked by [verify.py](verify.py).

## 1. First-period requirements

Let $p$ be any period from zero. A move $d$ is **safe** if $g(x)\ne g(x-d)$ for all $x$ modulo $p$. This is a symmetric condition on the residues $d$ and $p-d$. Any actual equality modulo $p$ could be shifted forward to a legal move, so all moves in a realizing table must be safe.

A table of safe moves realizes $g$ if and only if for each $`0\le x<p`$ and each $`0\le j<g(x)`$, some move $d\le x$ gives $g(x-d)=j$. These first-period witnesses translate by $p$, so induction proves the criterion. As a result every minimal table, even if initially allowed to be infinite, is contained in $[1,p-1]$. The least move $a$ is forced by the first nonzero heap. Throughout, all intervals and variables for positions and moves are integral.

In particular, given any realizing table, we may prove an upper bound for the size of a minimal one by selecting a small realizing subset. If we show that every realizing table contains $S$, then $S$ is the unique minimal table.

### Two observations about the initial blocks

Put $H=a+b$. Below $b$ the sequence is the alternating pattern with blocks of length $a$,

```math
A(x)=\lfloor x/a\rfloor\bmod 2.
```

Whenever this pattern holds throughout $[0,N)$, any safe $d\le N-a$ must be an odd multiple of $a$. In fact, if $`d\bmod 2a<a`$, then $0,d$ are both zeros. If $d=(2i+1)a+r$ with $`0<r<a`$, then $a-r$ and $d+a-r$ are both zeros below $N$.

The second move $b$ is forced in the following situations.

* If $b=2ja+e$ with $`0<e<a`$, take heap $b$. Every safe $`d<b`$ must be an odd multiple of $a$. Indeed, $`d\bmod 2a<a`$ makes $d$ itself a zero. For $d=(2i+1)a+r$ with $`0<r<a`$, we have $`(2i+2)a\le 2ja<b`$, so $d$ is the difference between this zero and $a-r$. Now $b$ has residue $e$ modulo $2a$, so subtracting any smaller safe move lands on a one. Only $b$ reaches zero.
* Suppose $c>H$ and $b=(2j-1)a+e$ with $1\le e\le a$. This convention includes even multiples of $a$. Heap $H$ is a zero by the period $H$ of $`\{a,b\}`$, which agrees with our game below $c$ ([Manabe, Proposition 7](https://arxiv.org/pdf/2609.05358v3#page=7), also by the two-move recurrence). Thus $`b<d\le H`$ is unsafe, since $H-d\in[0,a)$. At heap $H-1$ the move $b$ reaches $a-1$. Any smaller move reaching zero would land in $[a,b)$, hence at least $2a$, forcing $d\le b-a-1$ to be an odd multiple of $a$. This contradicts $`(H-1)\bmod 2a=e-1<a`$.

## 2. The two-part word

Let $h=2ma$ for $m\ge1$, and $0\le r\le a$. Write $q=h-a+r$ and assume $q>a$. Consider the word with period $p=h+q$ given by

```math
g(x)=A(x)\quad(0\le x<h),\qquad
g(h+t)=2+A(t)\quad(0\le t<q).
```

The triple $`\{a,q,h+r\}`$ realizes this word. To verify this, all three moves are safe. A shift by $a$ flips the symbol within either part, and the greatest distance between equal symbols within a part is at most $h-a-1$, measured from the first occurrence in the first block of that symbol to the last occurrence in its final block. The two large moves and their complements are at least $h-a$, and the complement of $a$ is at least $h-a$. The two parts use disjoint symbols.

In the first part, $a$ supplies zero wherever needed. At $h+t$ the two large moves land at $t+a-r$ and $t-r$, both in the first part if $t\ge r$, with opposite symbols. If $`t<r`$, the first of these is a zero and subtracting $a$ gives a one. At every three, subtracting $a$ also supplies a two. This proves all mex requirements.

**Lemma.** Every minimal table for the two-part word has size at most five.

**Proof.** In any realizing table truncated to the first period, the initial-block observation and its reflected version confine moves to three regions.

| Region | Possible move |
|---|---|
| Left | $`\ell<h-a`$, a positive odd multiple of $a$ |
| Center | $h+u$, with $-a\le u\le r$ |
| Right | $p-\ell$, where $\ell$ is as on the left |

Retain $a$ in all cases. It settles every requirement except the zeros and ones needed in the second part.

A left move $\ell$ lands in the first part from $h+t$ exactly for $`t<\ell`$. All such moves at this heap reach the same symbol, since their differences are multiples of $2a$. Retaining the **largest** available left move therefore suffices for the left region. On the right, the landing point is $t-q+\ell$, in the first part exactly for $t\ge q-\ell$. Again we need only the largest available $\ell$ on that side.

The last $r$ heaps of the second part, with $`h-a\le t<q`$, need a zero. A retained right move supplies it because $t-q+\ell\in[\ell-r,\ell-1]$. If no right move occurs, even when $r=0$ and the tail is empty, the heap $p-1$ forces the center move $h+r$. No left move reaches the first part there, and the center destinations $q-1-u$ are at least $h-a-1$, with zero only at equality. That forced center move supplies zero on the entire tail. In either case, reserve one move for the right region or its substitute.

For the remaining requirements, the center move $h+u$ supplies symbol $`j\in\{0,1\}`$ exactly when

```math
(t-u)\bmod 2a \in [ja,(j+1)a).
```

Indeed, if $`t-u<0`$, then $`-a\le t-u<0`$ and only a spurious one is possible. It is already supplied by $a$ since $`t<r\le a`$. If $t-u\ge h$, only a spurious zero is possible, already supplied on the tail. Thus after discarding these covered requirements, each center constraint is a cyclic interval of $a$ residues on the circle of length $2a$.

Let $U$ be the residues of all available center offsets $u$. There are two cases.

* **$U$ meets every cyclic interval of length $a$.** Select an inclusion-minimal subset still meeting every such interval. It has at most three points. Indeed, with $s\ge3$ points, removing a point must merge its two neighboring gaps into a gap strictly larger than $a$. Summing over the points gives $`sa<4a`$, since every gap is counted twice. Keep one move for each selected point. All center requirements on the circle are now met, so the optional left move is superfluous. The total is at most $1+1+3$.
* **$U$ misses one such interval.** Then $U$ lies in the complementary interval of $a$ residues. Keep its first and last points in that interval, if nonempty. Any cyclic interval of $a$ residues meeting $U$ contains at least one of those two extremes. To see this, rotate the containing interval to $[0,a)$, where any other interval of length $a$ meets it in a prefix, a suffix, the whole interval or the empty set. These two moves preserve every contribution of the center to the remaining requirements. Including the optional left move, the total is at most $1+1+2+1$.

In both cases we have a realizing subset of size at most five. This proves the lemma.

## 3. The additive case $c=H$

If $b=(2m-1)a+r$ with $0\le r\le a$, the word in Section 2 applies with $q=b$. This includes odd and even multiples of $a$.

Otherwise $b=2ja+e$ with $`0<e<a`$. Here $b$ is forced by Section 1. By [Manabe, Theorem 31 and Lemma 4](https://arxiv.org/pdf/2609.05358v3), the increasing zeros are

```math
w(n)=n+a\left\lfloor n/a\right\rfloor
       +b\left\lfloor n/(ja+e)\right\rfloor,\quad n\ge0.
```

For clarity, if $f=\gcd(a,b)>1$, substitute $n=fN+i$ with $`0\le i<f`$ in this formula. It gives $f$ times the reduced formula at $N$, plus $i$, exactly as required by dilation.

Take $n=\operatorname{lcm}(a,ja+e)$. For $`1\le t<a`$, the two floors each drop by one from $n$ to $n-t$, giving $w(n)-w(n-t)=c+t$. Thus moves strictly between $c$ and $c+a$ are unsafe. At heap $x=c+a-1$ the move $c$ reaches zero. A smaller move reaching a zero must land in $[a,c)$, which has no zeros from $b$ onward since subtracting $b$ there reaches zero. Hence it lands at or beyond $2a$, forcing $d\le b-1$. Section 1 shows that every such safe $d$ is an odd multiple of $a$. But $x\bmod 2a=e-1$, so an odd multiple cannot work. This forces $c$.

## 4. Odd multiples $b=(2j+1)a$ with $c\ne H$

Here $j\ge1$. All positions below $c$ follow $A$, since the move $b$ flips that pattern just as $a$ does. If $c$ is also an odd multiple, $a$ alone suffices, contrary to shortest size three. In every other case $p=b+c$ is a period by [Manabe, Tables 1 and 2 and Lemma 4](https://arxiv.org/pdf/2609.05358v3#page=4). This covers the case $a\mid c$ by reducing to smallest move 1.

Every safe $`d<b`$ is an odd multiple of $a$. Indeed, the alternating prefix has length at least $b$, so Section 1 excludes non-odd-multiple distances up to $b-a$. All distances in $(b-a,b)$ are themselves zeros. By symmetry, the safe moves $d>c$ below $p$ are of the form $p-\ell$ for such odd multiples $`\ell<b`$.

When $c>H$, there is no safe move strictly between $b$ and $c$. The interval $(b,H]$ is unsafe by the zeros at $H$ and $[0,a)$, and reflection excludes $[c-a,c)$. In the remaining gap $`H<d<c-a`$, both $d$ and $p-d$ are less than $c-a$. They would both have to be odd multiples of $a$ by Section 1, implying that $c$ is an odd multiple too.

**Forcing $c$.** When $c>H$, take the first $x\ge c$ with $A(x)=0$. Then $`0\le x-c<a`$, so $c$ reaches zero. All smaller safe moves are odd multiples of $a$ and land below $c$ on ones. Any larger safe move is at least $c+2a$. When $`c<H`$, write $c=b+\delta$, $`1\le\delta<a`$. Use $x=c+a-1$ instead. It has residue $\delta-1$ modulo $2a$, so the odd multiples at most $b$ again reach ones. Moves strictly between $b$ and $c$ land in $[a,a+\delta)$, also ones. Larger moves are excluded as before.

**Forcing $b$.** Choose $r\in[1,a]$ so that $u=c-a-r$ is a zero in the initial pattern. If $`c\bmod 2a=z<a`$, take $r=z+1$. If $c\bmod 2a=a+z$ with $`1\le z<a`$, take $r=z$. The respective residues of $u$ are $a-1$ and $0$, and $u\ge0$. At $x=b+u$, the move $b$ reaches that zero.

* A safe $`d<b`$ has $b-d$ a positive multiple of $2a$. Thus $x-d-c=b-d-a-r$ lies in $[0,c)$ and has residue $a-r$ modulo $2a$. It is a zero, so $x-d$ is nonzero.
* A safe $d\ge c$ below $p$ equals $p-\ell$ for an odd multiple $\ell\le b$. If legal, its destination $\ell-a-r$ is below $c$ and has residue $2a-r$, hence is a one.
* Moves $`b<d<c`$ need consideration only for $`c<H`$. Then $u=b-a$, and they land in the one-block immediately before $u$.

This forces $b$ and completes this case.

## 5. The remaining cases with $`c<H`$

If $b\le2a$, first consider $c\le2a$. The word $`0^a1^a2^{c-a}`$ repeats for both $S$ and $`\{a,c\}`$, contradicting shortest size three. Indeed all moves are safe since each symbol has just one block of length at most $a$ and each move and its complement modulo $c+a$ are at least $a$. From a two, $a$ and $c$ reach one and zero.

For $`b\le2a<c<H`$, the word $`0^a1^a2^a3^{c-2a}`$ repeats. Safety follows by the same block argument. A heap in $[2a,3a)$ reaches one by $a$ and zero by $b$ if below $H$, by $c$ otherwise. A heap in $[3a,c+a)$ reaches two, one and zero by $a,b,c$ respectively. The lemma in Section 2 applies with $m=1$ and $r=c-2a$.

Now suppose $b>2a$ and $b$ is not an odd multiple of $a$. In this paragraph and Section 6, write $b=ka+e$, $`0\le e<a`$. Since $`b<c<H`$, the reduced smallest move after dividing by the common gcd is at least two. [Manabe, Table 1](https://arxiv.org/pdf/2609.05358v3#page=4) leaves only $k$ even, $`0<e<a`$, and period $p=c+b$. Indeed, the angle $\rho=c$ exceeds $b$, so it cannot be $a,b$ or $b-2a$. For odd $k$ and positive $e$, with $\delta=c-b\in[1,a-1]$, its residue modulo $2a$ is either greater than $a$ or less than $e$, excluding the odd row. The nonadditive even-multiple case $b>2a$ has no admissible row.

Write $B=ka$ and $\delta=c-b$. As in Section 1 every safe $`d<b`$ is an odd multiple of $a$, and $b$ is forced. At $x=c+B-a-1$, subtracting $c$ reaches the zero $B-a-1$.

* If $`d<b`$ is safe, $d\le B-a$ is an odd multiple. The position $x-d-b=B-a-1+\delta-d$ lies in $[0,B)$ and has residue $\delta-1$ modulo $2a$. It is a zero, making $x-d$ nonzero.
* If $`b\le d<c`$, then $x-d\in[B-a,B)$, a one-block.
* If $`c<d\le x`$ is safe, $`\ell=p-d<b`$ is an odd multiple of $a$. The destination $x-d=\ell-a-e-1$ is below $b$ and has residue $2a-e-1\ge a$, a one.

Thus $c$ is forced as well.

## 6. The remaining cases with $c>H$

When $b$ is not an odd multiple of $a$, Section 1 forces $b$. The [large third move argument](large-c.md) proves that $c$ is forced as well, or that a shorter table already suffices. Together the cases cover every triple and prove the bound.

## Verification and scope

The [finite check](verify.py) uses integer operations, the mex recurrence, and direct enumeration of minimal sets of first-period witnesses. Run `python3 verify.py` with Python 3.10 or newer. Among all 7,140 triples with $c\le36$, the check finds 5,153 purely periodic triples. Of the 2,668 whose shortest table has size three, the maximum minimal size is three for 2,041 triples, four for 576, and five for 51. This counts input triples rather than distinct words. The computation is separate from the proof. The claim is restricted to pure periodicity and full nim equivalence. No bound for arbitrary positive preperiods or for outcome equivalence alone is asserted.

The [extended check](verification-60.txt) runs with `python3 verify.py 60`. Of the 34,220 input triples, 11,823 give purely periodic words with shortest size three. In 180 of those cases the largest minimal table has size five.
