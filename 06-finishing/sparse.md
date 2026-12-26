# A necessary degree bound for a false tree

Suppose that a tree T and a connected simple graph G have the same
finishing matrix P. Use the reconstruction and sibling reductions in
the notes. Let S be a nontrivial connected component of the graph F
added among the leaves, with common parent c, order s and maximum
degree d in F. There is at least one leaf outside S. Write

$$
a=P_{xy}\quad(x,y\in S,\ x\ne y),\qquad b=P_{cy}\quad(y\in S).
$$

By the tree formula, a>b>0. Write Z=L_G P. For every edge xy of F,

$$
Z_{xy}=2a-b>a.
$$

For clarity, $Z_{xy}$ is the total weight of paths from $x$ to $y$ visiting all vertices with neither endpoint in the interior. Each path has weight equal to the product of reciprocal degrees at its interior positions. Indeed, condition on the first step from $x$ in $d_G(x)P_{xy}$ and subtract $P_{zy}$ for each neighbour $z$. This keeps precisely the walks for which crediting the initial visit to $x$ is essential for $y$ to be last. The equality $Z_{xy}=2a-b$ above follows from $P_{yy}=0$ and the equal off-diagonal sibling probabilities.

**Minimum degree.** If x has just one neighbour y in F, the paths
counted in Z_{xy} must begin by stepping from x to c. Their total weight
is the probability from c of seeing all vertices other than x, with y
last among them, before the first hit of x. This is at most P_{cx}=b,
a contradiction. In particular d is at least two.

**Maximum degree.** We show the quantitative obstruction

$$
s \le C (d+1)^4\log^2(d+1)
$$

with an absolute constant C. In fact an explicit necessary inequality
is (8) below.

## 1. The excursion clock and a pair of distinguished endpoints

In the cone J on S with apex c, use rate-one Poisson clocks for the s
outgoing edges from c. Each ring gives the usual excursion back to c.
Excursions into other parts of G use independent clocks. For a
nonempty A contained in S let $\lambda_A$ be the total rate of
excursions into S hitting A. Set $\lambda_v=\lambda_{\{v\}}$.
Reversing the piece from c to the first hit of v gives

$$
\lambda_v=d_J(v)\Pr_v(\tau_c<\tau_v^+) =
1+\sum_{u\sim_F v}\Pr_u(\tau_c<\tau_v).
$$

For u distinct from v the probability of hitting c before v is at
least 1/2. At a minimum over such u there is one edge to c, at most
one to v and all other neighbours have at least that minimum.
Consequently $1+d_F(v)/2\le\lambda_v\le1+d_F(v)$.
Take x attaining $M=\max_v\lambda_v$, and let y be any F-neighbour.
Then $2\le M\le d+1$ and $d+1\le 2M$.

Let $h_x,h_y$ be the rates at which an excursion first hits
$\{x,y\}$ at x and y respectively. Write $\lambda=h_x+h_y$,
$p=\Pr_x(\tau_y<\tau_c)$, $q=\Pr_y(\tau_x<\tau_c)$.
Let $D=d_J(x)\Pr_x(\tau_{\{c,y\}}<\tau_x^+)$.
By reversal the rate from x of reaching c before y or returning to x
is h_x, and the rate from x of reaching y before c or returning to x
equals the analogous rate from y to x. Equivalently, in the trace on
x,y,c write w for the conductance x--y. Then

$$
D=h_x+w,\qquad p=w/(h_x+w),\qquad q=w/(h_y+w).
$$

The rate of reaching c from x before returning to x is
$M=h_x+w(1-q)=D(1-pq)$.
Likewise $\lambda_y=(h_y+w)(1-pq)$. Thus
$p\le q\le 1/2$, and

$$
D\le 4M/3,\qquad
\eta:=\lambda-\lambda_y=h_x(1-p)
=M\frac{(1-p)^2}{1-pq}\ge M/3. \tag{1}
$$

Here the expression for $\eta$ also follows from thinning excursions
whose first hit of the pair is x and which then reach c before y.

## 2. A necessary early-cover event

For the paths in $Z_{xy}$ use the first and last visits to c. These
exist since there are leaves outside S. The first piece from x to c
avoids x and y internally. The last piece from c to y avoids x and y
internally. Between these pieces let t be time in the c clock.
Write $F_O(t)$ for the probability all leaves outside S are covered
by time t. Let $H(t)$ denote the probability that all of
$S\setminus\{x,y\}$ are covered by

* independent initial and final pieces as just described with their
  normalized path weights, and
* the Poisson excursions into S avoiding both endpoints up to time t.

The first piece is an ordinary walk from x conditioned to hit c
before y or a return to x. The last piece has the reverse of the
analogous law from y. All internal vertices of T are cut vertices of
G, so covering the leaves accounts for all vertices. Poisson thinning
and path reversal now give

$$
d\nu(t)=h_xh_y e^{-\lambda t} F_O(t)H(t)\,dt,
\qquad Z_{xy}=\int_0^\infty d\nu(t). \tag{2}
$$

To lower-bound $P_{xy}$, allow visits back to x before the first
visit to c, still avoiding y. The probability of reaching c is
$h_x/D$, with the same normalized law for the final piece from
the last x to c. Allow all excursions into S avoiding y before the
terminal excursion, including the extra independent excursions that
hit x. Keep the same requirement on the terminal piece reaching y
before x. Ignore any extra discoveries for the coverage test. This gives

$$
P_{xy}\ge\frac1D\int_0^\infty e^{\eta t}\,d\nu(t). \tag{3}
$$

Since $P_{xy}<Z_{xy}$, more than half the mass of $\nu$
lies at times $t\le T=3\log(3M)/M$, by (1).

Let $F(t)$ be the probability that excursions from c into S cover S
by t. Since $s b$ is the probability of finishing in S,

$$
F_O(T)(1-F(T))\le sb. \tag{4}
$$

Using $h_x,h_y\le M$, $h_xh_y/\lambda\le M/2$, and monotonicity
of $F_O,H$, (2) yields

$$
b/2 < \nu([0,T])\le (M/2)F_O(T)H(T).
$$

Consequently either $F(T)\ge 1/2$ or
$H(T)>1/(2sM)$. In particular

$$
\max\{F(T),H(T)\}\ge 1/(2sM). \tag{5}
$$

## 3. Bounding early coverage by short paths

For an ordinary excursion from c into S, the number of steps before
its return, counted as visits in S, has tail bounded at integer L
by $\exp(-L/(d+1))$: each step in S has probability at least
$1/(d+1)$ of returning to c. Similarly either of the conditioned
endpoint pieces in (2), counted as visits in S including its endpoint,
has tail at most $(d+1)\exp(-L/(d+1))$, because the conditioning
event has probability at least $1/(d+1)$.

Put

$$
L=\left\lceil 6(d+1)\log(4sM)\right\rceil.
$$

By a union bound, the probability that any of these pieces or any
excursion before T has more than L visits is at most

$$
(sT+2(d+1))e^{-L/(d+1)} < 1/(4sM). \tag{6}
$$

Here $T\le3$, $d+1\le s$. For H(T) first fix any two short endpoint
pieces. There are at least $s-2L$ labels still to cover. For F(T)
there are s. For an upper bound we may use all excursions of length
at most L, including ones hitting the endpoints. Treat each possible
such path as a type. The Poisson counts of the types are independent.

For each required label v let $A_v$ be the event that a path of
a short type visiting v occurs. Each type enters at most L events.
The product-space Hölder inequality gives

$$
\Pr\left(\bigcap_v A_v\right)
\le \prod_v \Pr(A_v)^{1/L}.
$$

For completeness, integrate the independent variables successively.
At each variable apply Hölder with exponent L to the at most L
dependent factors (pad with ones). Each affected factor is replaced
by its L-norm over that variable. Repeating leaves the product of
the full L-norms of the indicator functions.

Since the rate of paths hitting v is at most M,
$\Pr(A_v)\le 1-e^{-MT}=1-(3M)^{-3}$. Thus by (6),

$$
\max\{F(T),H(T)\}
\le \frac1{4sM}+\exp\left(-\frac{s-2L}{L(3M)^3}\right). \tag{7}
$$

The bound is trivial if $s\le2L$. Combining (5) and (7) gives

$$
s\le L\{2+(3M)^3\log(4sM)\}. \tag{8}
$$

Since $M\le d+1\le s$, (8) gives $s=O((d+1)^4\log^2 s)$.
First using $\log^2 s=O(\sqrt{s})$ gives
$s=O((d+1)^8)$, hence $\log s=O(\log(d+1))$.
Substitution proves the stated bound.
