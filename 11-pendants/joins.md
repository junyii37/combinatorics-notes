# Uniform pendant extensions can have a valley

[Lale Baylar, *Real-Rootedness via Pendant Extensions and Clique Graphs*, §7, third question](https://arxiv.org/pdf/2612.40931v1#page=17) asks about weaker coefficient properties of the pendant-edge transform beyond the range of real-rootedness preservation.

**Theorem.** For every pair of integers $a\ge1$ and $b\ge3$ there is a connected simple graph $G$ with a **strictly unimodal** independence sequence whose uniform pendant hypergraph $`G^{[a,b]}`$ has a **nonunimodal** strong independence sequence. In particular the sequence is not log-concave.

Here we impose no real-rootedness hypothesis on the input. The examples have cycles and lie outside the hypertree setting. [Section 7 of the paper](pendants.pdf#page=9) proves several preservation results for log-concave inputs and reduces the remaining equal-size question to a one-parameter family. The proof uses the coefficients as they stand, without a change of activity.

**Relation to prior work.** Replacing each new hyperedge by a clique identifies the output with the independence polynomial of the graph corona $`G\circ (bK_a)`$. [My Hanh Pham and Thanh Vu, Theorem 1.1 and Remark 2.6](https://arxiv.org/pdf/2612.26438v2#page=6), already imply failure of universal output unimodality. We use the join from their Lemma 2.4 and proof of Theorem 1.1. [Evidence Press, Sections 4–5](https://github.com/ipitchford/clique-corona-unimodality-thresholds/blob/v0.1.0-candidate/manuscript.tex#L194-L269) also uses two balanced contributions, a clique to adjust the order, and a comparison of three intervals. The additional points here are an explicit sufficient size from a variance estimate, the strict unimodality of suitably chosen inputs, a corresponding restriction on the class of test graphs, and a smaller finite certificate for $a=1,b=3$.

## 1. The Pham–Vu join

View an ordinary graph as a hypergraph with edges of size two. For $n=|V(G)|$, put $U(x)=(1+ax)^b$. Attaching $b$ pendant hyperedges to each vertex, with $a$ private new vertices per edge, gives the strong independence polynomial

```math
P(x)=U(x)^n I(G;x/U(x)).
```

This is [Baylar's Theorem 3.2](https://arxiv.org/pdf/2612.40931v1#page=5). Each excluded old vertex leaves $b$ pendant edges available, with a choice of zero or one new vertex in each.

Use $`rK_d`$ for the disjoint union of $r$ cliques of size $d$. The join $A\vee B$ adds all edges between $A$ and $B$, so a nonempty independent set must stay on one side. Set

```math
u=(1+a)^b,\qquad m\in\{32816u,32928u\},\qquad
G=(2m K_u)\vee(mK_{3u}),\qquad n=5um.
```

Both choices are multiples of $112u$. Choose one for which $u+1$ does not divide $2m+1$. If both failed, $u+1$ would be an odd divisor of $224u$, hence of $224$, impossible since $u+1\ge9$.

Writing $`P_{r,d}=U^n(1+d x/U)^r`$ and $`P_0=U^n`$, we have

```math
P=P_{2m,u}+P_{m,3u}-P_0.
```

The subtraction removes the double count of choices with no old vertices. As $U(1)=u$, the first two terms have the same mass $M=u^n4^m$ at $x=1$, while $`P_0(1)=4^{-m}M`$.

## 2. Two separated concentrations

Read the coefficients of $`P_{r,d}/P_{r,d}(1)`$ as a probability distribution on total size $Z$. At each of the $r$ cliques, the option of taking an old vertex has relative weight $d/u$ against taking none. Thus with $p=a/(1+a)$ the number of selected old vertices $J$ and the conditional law of $Z$ satisfy

```math
J\sim\operatorname{Bin}\left(r,\frac{d}{u+d}\right),
\qquad Z\mid J\ \sim\ J+\operatorname{Bin}\left(b(n-J),p\right).
```

Put $\delta=bp-1\ge b/6>0$. The conditional mean and variance give

```math
\mathbb E Z=bnp-\delta\mathbb E J,
\qquad
\operatorname{Var} Z
=b(n-\mathbb E J)p(1-p)+\delta^2\operatorname{Var}J
\le bn/4+\delta^2 m/2.
```

Indeed the two laws of $J$ have means $m$ and $3m/4$, and variances $m/2$ and $3m/16$. Write $`\mu_1,\mu_2`$ for the corresponding means of $Z$ and $R=m\delta/16$. These three numbers are integers by the choice of $m$ and $u$, and $`\mu_2-\mu_1=4R`$.

For each law, Chebyshev's inequality gives

```math
\Pr(|Z-\mu_i|\ge R)
\le\frac{320bu/\delta^2+128}{m}
\le\frac{3840u+128}{32816u}
\le\frac18.
```

Here $b/\delta^2\le36/b\le12$. Consider the three successive blocks of $2R$ integers centered at $`\mu_1,\mu_1+2R,\mu_2`$, taking each block in the form $[c-R,c+R)$. They lie in $[0,bn]$ since $`\mu_1-R=bnp-17m\delta/16>0`$ and $`\mu_2+R=bnp-11m\delta/16<bn`$.

For the coefficient sequence of $P/M$, each outside block has mass at least $`7/8-4^{-m}>1/2`$. The middle block has mass at most $1/8+1/8=1/4$. Hence some index in each outside block has a larger coefficient than some common index in the middle block, by comparing the three averages. This contradicts unimodality. All coefficients through degree $bn$ are positive from the choices counted by $`P_0`$, so log-concavity would imply unimodality. This proves the claims about the output.

## 3. Strict unimodality of the input and a corona consequence

**Lemma.** For every integer $u\ge2$ and every multiple $m$ of seven with $m\ge700$, the Pham–Vu graph $`(2m K_u)\vee(m K_{3u})`$ has a unimodal independence sequence. It rises strictly to a unique peak and falls strictly thereafter if $u+1$ does not divide $2m+1$.

Indeed its original polynomial is

```math
I(G;x)=(1+ux)^{2m}+(1+3ux)^m-1.
```

Write $`A_k=\binom{2m}k u^k`$ and $`B_k=\binom mk(3u)^k`$. For $0\le k\le m$, $`A_{k+1}/A_k\ge um/(m+1)>3/2`$. Until $j=6m/7$ the second summand is increasing as well, since $3u(m-k)/(k+1)>1$ for $`0\le k<j`$.

For $j\le k\le m$, the ratio $`B_k/A_k`$ decreases because the ratio of consecutive ratios is $`3(m-k)/(2m-k)<1`$. At $k=j$, the binomial theorem gives

```math
\binom mj (6/7)^j(1/7)^{m-j}\le1,
\qquad
\binom{2m}j (3/7)^j(4/7)^{2m-j}\ge\frac1{2m+1}.
```

The second bound holds since $j$ is a mode of the binomial distribution with parameters $2m,3/7$, as is seen from consecutive probability ratios. Thus

```math
\frac{B_k}{A_k}\le\frac{B_j}{A_j}
\le(2m+1)\left(\frac{746496}{823543}\right)^{m/7}<\frac12.
```

The last inequality holds at $m=700$ and the bound decreases under $m\mapsto m+7$ thereafter. It follows that $`A_{k+1}>A_k+B_k`$ throughout this range. Thus the coefficients strictly increase through index $m+1$, including the subtraction at index zero. Beyond $m$ only the binomial sequence $`A_k`$ remains. Its consecutive ratios strictly decrease and can equal one only when $u+1$ divides $2m+1$. This proves the lemma and, with the choice in Section 1, the theorem.

**Corollary.** For a nonempty finite simple graph $H$, the following are equivalent.

1. The corona $G\circ H$ has a unimodal independence sequence for every connected, induced-$`P_4`$-free graph $G$ with a strictly unimodal independence sequence.
2. $H$ is a complete graph of order at least two with one edge removed.

The implication from 2 to 1 is part of [Pham and Vu's Theorem 1.1](https://arxiv.org/abs/2612.26438v2). For the converse put $u=I(H;1)\ge2$. If 2 fails, their proof gives a nonunimodal output for the above join for **all sufficiently large** $m$. Take a sufficiently large multiple of $7(u+1)$ and apply the lemma. The join is connected and induced-$`P_4`$-free. Each side is a union of cliques, and an induced path on four vertices meeting both sides is impossible since its complement would be disconnected. This proves the corollary.

## 4. A smaller example with a unique input peak

Take $a=1$, $b=3$. Let $G$ be the join of $`s K_1`$ and the disjoint union of $`tK_d`$ and $`zK_e`$, with

```math
(s,t,d,z,e)=(14826,930,28,223,30).
```

The base graph has $n=s+td+ze=47556$ vertices. Its independence polynomial is

```math
I(G;x)=(1+x)^s+W(x)-1,\qquad W(x)=(1+dx)^t(1+ex)^z.
```

Its coefficients increase strictly up to index $7413$ and decrease strictly thereafter. The extension has $190224$ vertices. Writing $`c_k`$ for its coefficients, at $k=70694$ one has

```math
\left\lfloor 10^{12}\frac{c_{k-1}-c_k}{c_k}\right\rfloor=26019,
\qquad
\left\lfloor 10^{12}\frac{c_{k+1}-c_k}{c_k}\right\rfloor=2403.
```

Thus the output has a strict valley. A numerical search used near balance of the two sides at $x=1/8$ to select the example. We make no minimality claim.

Run `python3 verify_joins.py` for the [integer certificate](verify_joins.py). For $`B_j=[x^j]W(x)`$, logarithmic differentiation gives

```math
(j+1)B_{j+1}=(td+ze-(d+e)j)B_j+de(t+z-j+1)B_{j-1}
```

with $`B_{-1}=0`$ and $`B_0=1`$. The program checks strict increase through $t+z+1$. Beyond $t+z$ the input coefficients are just $\binom{s}{j}$ with $s$ even. To check the output, sum

```math
c_k=\sum_j [x^j]I(G;x)\binom{3(n-j)}{k-j}.
```

For $h=3(n-j)$ and $v=k-j$ the ratio of successive binomial factors in this sum is $v(h-v)(h-v-1)/(h(h-1)(h-2))$. The corresponding factors at $k-1$ and $k+1$ are obtained by multiplying by $v/(h-v+1)$ and $(h-v)/(v+1)$, respectively.

The [verification log](joins.txt) includes a check of the inequalities in Section 2 for a finite grid of parameters. The proof for the full family is independent of those checks. See also [the real-rooted input theorem](note.md).
