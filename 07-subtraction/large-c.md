# Why the large move is forced above the two-move period

> **Earlier argument.** The [standalone paper](subtraction.pdf) now covers all triples, including positive preperiods, and proves the exact counts. See the [current guide and checks](README.md).

[Back to the three-move theorem](note.md)

Let $`a<b<c`$, $H=a+b$, $c>H$, and suppose that $b$ is not an odd multiple of $a$.
We prove that if the three-move nim word is purely periodic, either it already
comes from $`\{a,b\}`$ or **every** equivalent table must contain $c$.
The competing table may have arbitrary positive moves and need not respect
any common divisor of $a,b,c$.

## The period input

Write $b=ka+e$, $`0\le e<a`$, and $\rho=c\bmod H$. By [Manabe, Proposition 7](https://arxiv.org/pdf/2609.05358v3#page=7)
the two-move game has period $H$ and its losing residues are

```math
Z=\{0\le z<b:z\bmod 2a<a\}.
```

Call a position with residue in $Z$ a *base zero*. Up to but excluding $c$,
the actual zeros are exactly the base zeros. If $H$ is a period of the
three-move word then the first $H$ values already give the entire word of
the two-move game, as claimed.

Otherwise the following are the inputs used from [Manabe, Tables 1 and 2,
Lemma 4 and Theorem 54](https://arxiv.org/pdf/2609.05358v3#page=4).
The period $p$ is either $c+a$ or $c+b$. The relevant necessary conditions
and our choice of $t$ are as follows.

| Range | $p$ | Condition | $t$ |
|---|---|---|---|
| $b\le 2a$ | $c+a$ | $\rho=0$ or $`b<\rho<H`$ | $a-1$ |
| $b\le 2a$ | $c+b$ | $`b-a\le\rho<a`$ | $0$ |
| $b>2a$, $k$ odd | $c+a$ | $\rho=b-2a$ | $a-1$ |
| $b>2a$, $k$ even | $c+a$ | $\rho=b-2a$ | $0$ |
| $b>2a$, $k$ odd | $c+b$ | $e\le\rho\bmod 2a\le a$, $\rho\ne a$ | $(k-1)a$ |
| $b>2a$, $k$ even | $c+b$ | $a\le\rho\bmod 2a\le a+e$, $\rho\ne a$, $\rho\le b+e$ | $(k-1)a-1$ |

**One more input.** All actual zeros below $p$ are base zeros. For $p=c+a$
the last $a$ heaps of the period win by subtracting $c$. For $p=c+b$ this
is immediate from the list of zeros in Table 1. In its large-$b$ rows,
every additional zero $c+u$ is required to satisfy $(\rho+u)\bmod H\in Z$.
In its small-$b$ row the list stops below $c$.

To check the scope, first divide out the common gcd. If the reduced minimum
is one, the reduced second move is even. For second move two the only
non-base row with $c>H$ has $\rho=0$ and $p=c+1$. For larger even second
moves the extra $c+b$ rows have odd $\rho$ between $3$ and $b-1$, and
the $c+1$ row has $\rho=b-2$ in reduced notation. The displayed words
in Table 2 have only base zeros in the first period in each case. Restoring
the gcd stretches every symbol into a constant block, preserves the table
conditions and preserves inclusion of the actual zeros in the base zeros
up to the stretched period. The witness $t$ in the last column is chosen
**after** this stretching.

## The witness

Take $n=c+t$. In each row $t\in Z$ and $`0\le t<p-c`$. Thus $n$ is winning
by the move $c$. The key is that $n$ is itself a base zero.

* In the first row the residue is $a-1$ if $\rho=0$ and $\rho-b-1$
  otherwise. In the second row it is $\rho$.
* In the next two rows the residues are $(k-1)a+e-1$ and $(k-2)a+e$,
  respectively. In the odd case $e>0$.
* For the fifth row write $\rho=2ja+f$ with $e\le f\le a$. If $j=0$
  then $`f<a`$ and the residue is $(k-1)a+f$. Otherwise subtract $H$
  to get $2(j-1)a+f-e$.
* For the last row write $\rho=(2j+1)a+f$ with $0\le f\le e$. If
  $j=0$, then $f>0$ and the residue is $ka+f-1$. Otherwise subtract
  $H$ to get $2(j-1)a+a+f-e-1$.

All these residues belong to $Z$. Any realizing table must carry $n$ to
some actual zero $`y<n`$ by a move $d=n-y$. If $y\ge H$, both $y-H$ and
$n-H$ are base zeros below $c$ and hence actual zeros. Their difference
$d$ is forbidden. It remains to consider $y\in Z$.

Put $s=p-d=p-c-t+y$. If $s$ is a positive difference of two actual zeros
$`u<v`$ below $c$, then $d=(u+p)-v$ is also a difference of zeros.
It therefore suffices to show this for every $y\in Z$ except $t$.

## The short list of differences

Within $Z$, differences from a block starting at $2ia$ to the initial
block cover the entire interval

```math
[(2i-1)a+1,\ \min((2i+1)a-1,b-1)] \qquad (0<2ia<b). \tag{1}
```

We can also use the zero $`H<c`$ and any $`H+u<c`$ with $`0\le u<a`$.

**Small second move.** Here $Z=[0,a-1]$. For $p=c+a$, the other choices
give $`s=1+y<a`$. For $p=c+b$ they give $s=b+y=H-(a-y)$ with
$`1\le y<a`$. Both are differences as required.

**Large second move, period $c+a$, odd $k=2h+1$.** We have $s=1+y$.
Within the initial block the only exception is $y=t=a-1$. In block $i$
with $1\le i\le h$, use (1) except at its right endpoint
$y=(2i+1)a-1$. There use

```math
s=(2i+1)a=(H+a-e)-2(h-i+1)a.
```

The first term is a zero below $c$ because $e>0$ and
$\rho=(2h-1)a+e>a-e$. The second term lies in $Z$.

**Large second move, period $c+a$, even $k=2h$.** Write
$y=2ia+\delta$ with $`0\le\delta<a`$. Now $s=(2i+1)a+\delta$.

* If $i=h$, then $`\delta<e`$ and $s=H-(e-\delta)$.
* For $`i<h`$ and $\delta=0$, we have $i\ge1$ since $t=0$ was excluded.
  Use $s=H-(2(h-i)a+e)$, with the subtracted term in $Z$.
* For $`i<h`$ and $\delta>0$, use (1) for block $i+1$ if that block exists.
  The only missing block occurs when $i=h-1$ and $e=0$. In that case
  $h\ge2$ and $s=(H+\delta)-2a$ works since $\rho=(2h-2)a$.

**Large second move, period $c+b$, odd $k=2h+1$.** Here $s=a+e+y$.
For $`y<t`$ in block $`i<h`$ this lies in (1) for block $i+1$.
Indeed $1\le e\le a-1$ and all these blocks have length $a$.
For $y>t$ we have $`1\le y-t<a`$, so $s=H-(a-y+t)$.

**Large second move, period $c+b$, even $k=2h$.** Here $s=a+e+1+y$.
For $`y<t`$ in block $i$, use (1) for block $i+1$ whenever it exists.
For $`i<h-1`$ the upper bound is $(2i+3)a-1$. For $i=h-1$ the
strict inequality $`y<t`$ ensures $s\le b-1$. If the next block is absent,
then $e=0$, $i=h-1$, $h\ge2$ and $y=(2h-2)a+\delta$ with
$0\le\delta\le a-2$. Use $s=(H+1+\delta)-2a$, since $\rho>a$.
Finally $y>t$ is possible only for $y=2ha+\delta$ with $`\delta<e`$.
Then $s=H+1+\delta$ is itself a zero below $c$ since $\rho>a>e$.

Only $y=t$ survives. The required move is $n-t=c$.
