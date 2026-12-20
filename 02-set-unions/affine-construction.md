# Appendix. A finite-field construction for pairwise unions

This alternative construction gives $M(h)\le (3^{2/3}/2+o(1))h^2$ in the [pairwise unions problem](mo487716-en.md). It uses $N=h\binom h2$ distinct complements. Each point belongs to a group whose label forces all complements bearing that label to contain the point. The main proof gives an explicit error bound using disjoint pools of auxiliary points.

Work with complements throughout. Each complement will carry two labels and each pair of labels will occur exactly $h$ times. Choose a prime $t\to\infty$ with $t\le h^{1/10}$, for instance the largest such prime. Assign disjoint groups of $d$ points to $t$ active labels indexed by $\mathbb F_t$. All other labels have no points. A complement carrying an active label must contain its full group.

For $a\ne b$ write

```math
P(a,b)=a+(b-a)\{0,1,4,9,11\}\subseteq\mathbb F_t.
```

For $t>242$ any two distinct ordered pairs give blocks meeting in at most two labels. To see this, the $60$ ratios $(x-z)/(y-z)$ on ordered triples of distinct elements of $`\{0,1,4,9,11\}`$ are all different over the rationals. The ratios of the smaller to the larger consecutive gap of each sorted triple are

```math
1/3,\ 1/8,\ 1/10,\ 4/5,\ 4/7,\ 2/9,\ 3/5,\ 3/7,\ 1/4,\ 2/5 .
```

They distinguish the ten unordered triples up to affine maps, and none is $1$, so no triple admits a nonidentity affine symmetry. Reduction modulo $t$ preserves the $60$ distinct ratios because cross-products differ by at most $2\cdot11^2$. Three common points in two blocks would have preimages with the same ordered ratio, forcing identical affine maps.

Set

```math
L=\binom t3-10t(t-1),\qquad d=\left\lceil(N/L)^{1/3}\right\rceil.
```

For large $h$, $L>0$ and the ground set has $n=td\sim(6N)^{1/3}\sim3^{1/3}h$ points. For pairs of inactive labels use distinct triples, one point from each of three groups whose indices are not together in any block. There are at least $Ld^3\ge N$ such triples.

Classify the other pairs by their nonempty set $I$ of active labels. Assign a different block containing $I$ to each class. For $`I=\{i,j\}`$ order $i,j$ so that $j-i$ has representative in $`\{1,\ldots,(t-1)/2\}`$ and use $P(i,j)$. For $`I=\{i\}`$ use $P(i,i-1)$. In each assigned block fix three distinct groups outside $I$. Each complement of that class contains all groups in $I$ and exactly one extra point from each of the three fixed groups. Use a common pool of $r=\lceil h^{2/3}\rceil\le d$ points in each group. The $r^3\ge h^2$ choices suffice for the $h(h-t)$ complements in a singleton class and the $h$ complements in a doubleton class. Distinct classes are distinguished by their full groups.

An intersection of distinct complements involving a triple from the inactive pairs has size at most two, including when the other set comes from an active class, by the excluded-block rule. These intersections contribute at most $1+n+\binom n2$ possibilities. Within an active class, two distinct complements agree on at most two extra points, contributing at most $1+3r+3r^2$ intersections per class. Between two active classes only two groups can be common. Each contributes the empty set, the whole group, or one of its $r$ chosen points, so a pair of classes contributes at most $(r+2)^2$ intersections. The total additional count over $t+\binom t2$ classes is $O(t^4r^2)=o(h^2)$.

Complement each set back in the full ground set and put it into exactly the two families indicated by its labels. The sets are distinct, and every point is omitted by the family corresponding to its group, as required. Thus $M(h)\le 1+n+\binom n2+o(h^2)$, yielding the asserted asymptotic formula.
