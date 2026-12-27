# Reconstruction with unequal missing degrees

Let $F$ be a simple graph with at least one edge on $n$ labelled vertices with maximum degree $t=o(n/\log n)$. Write $H$ for its complement. The finishing matrix $P_H$ has entries $P_H(i,y)$ equal to the probability that a simple random walk starting at $i$ discovers $y$ last, counting $i$ at time zero.

**Theorem.** For all sufficiently large $n$ under these assumptions $H$ is connected and $P_H$ determines $H$ among all connected simple graphs on the same labels. Neither regularity nor connectivity of the deleted graph $F$ is required.

This is a partial result on [Philip Weiss's question](https://mathoverflow.net/questions/519774). The empty deleted graph is excluded because the complete graph and cycle have identical matrices, as in [Lovász and Winkler](https://doi.org/10.1002/jgt.3190170505). The result extends the [regular missing degree theorem](regular-full-range.md) to arbitrary deleted components and degrees in the same range. In particular one may remove at most $n^{0.99}$ edges per vertex for all sufficiently large orders.

Two issues arise when the maximum degree of $F$ passes the square root of the order. The sum of all codegrees at a vertex can exceed $n$. We control its contribution by a harmonic equation. Also, local errors can be larger than the effect of one neighbor of higher missing degree. We assign a common scalar to each starting point and sum over all points of minimum missing degree, so that internal edges cancel.

## 1. Notation and an exact integral

The complement $H$ is connected since $\lambda_2(L_H)\ge n-2t$, using the combinatorial Laplacian. Write $f_i=d_F(i)$, $F_{iy}$ for adjacency in $F$, and $b_{iy}=|N_F(i)\cap N_F(y)|$. Write $\ell=\log n$. All logarithms are natural.

Let $G$ be a connected graph with $P_G=P_H=P$ and put $Z_X=L_X P$ for $X=G,H$. From the first step, for $i\ne y$,
$$
 Z_X(i,y)=d_X(i)\Pr_i^X(\text{finish at }y\text{ before returning to }i)\ge0 .
 \tag{1}
$$
For the argument see [the small-complement paper](small-complements.md). We will also use
$$
 K=(I-L_F/n)^{-1},\qquad
 n(P-\mathbf1\bar p)=KZ_H,\qquad \bar p=\mathbf1^{\mathsf T}P/n.
 \tag{2}
$$
This follows from $L_H=nI-J-L_F$ with $J$ the all-ones matrix. The symmetric matrix $K$ fixes constants.

### Forcing one or two marks

For a set $S$ of marked labels let $k=|S|$, $T=V\setminus S$, $L=L_F[T,T]$. Put
$$
 B=(nI-L)^{-1},\qquad
 b_w=|N_F(w)\cap S|\quad(w\in T),\qquad
 l_i=|N_F(i)\cap S|,\quad l=e_F(S).
$$
Here $b$ is a vector, distinct from the two-index codegrees. For $i\in S$ let $v_i$ be the indicator of its $F$-neighbors in $T$, and write
$$
 \theta_i=1-f_i/n,\quad
 \delta_i=v_i^{\mathsf T}B b/n,\quad
 c_i=\theta_i+l_i/n-\delta_i.
$$
The total rate and its deviation from $k$ are
$$
 C=\sum_{i\in S}c_i=k+E,\qquad
 E=-\frac1n\sum_{i\in S}f_i+\frac{2l}n-\delta,\qquad
 \delta=b^{\mathsf T}B b/n .
 \tag{3}
$$
Indeed $B\mathbf1=\mathbf1/n+B b/n$ since $L\mathbf1=b$. Thus $c_i=1-v_i^{\mathsf T}B\mathbf1$.

For $u>0$ write $q=e^{-u}$, $p=-q/(1-q)$. For a function of the marks, $\mathbb E_A$ forces the set $A$ to be marked and uses independent signed Bernoulli weights of parameter $p$ on all other labels. Define
$$
 T_A=\mathbb E_A\left[e^{-uE}\prod_{i\in A}c_i\right]
       \quad(|A|\le2).
$$
We denote these functions of $u$ by $T_0,T_i,T_{iy}$ when the forced set is empty, a singleton or a pair. Take
$$
 I=[\log(n/(100\log n)),30\log n],\qquad
 d\mu=n q^2(1-q)^{n-2}\,du\quad(u\in I).
$$
For distinct labels,
$$
 Z_H(i,y)=\int_I T_{iy}\,d\mu+O(n^{-12}).
 \tag{4}
$$
Moreover if $i,y$ are in different components of $F$,
$$
 T_{iy} T_0=T_i T_y .
 \tag{5}
$$
The last identity is exact by additivity of $E$ over the components, locality of $c_i$ and independence of the signed weights.

### Uniform estimates for the signed sums

For precision we recall the justification of (4). The rank-one inverse identity in [Section 1 of the regular paper](regular-full-range.md#1-an-exact-integral) holds without regularity. The alternating sum of the integrated killed kernels with two forced labels gives the integral on $0<u<\infty$ up to $n^{-\omega(1)}$. Indeed its extra term $v_i^{\mathsf T} B v_y$ cancels through power $n-4$ of $L/n$ by its degree in the membership bits. The rest is bounded by $2^n(t/n)\sum_{j\ge n-3}(2t/n)^j$. The weights on the free labels in the integral result from extracting $q^k$ and factoring out $q^2(1-q)^{n-2}$.

Use the square-free expansion of a function of the marks. For a set $S$, write $g^\#(S)$ for the sum of absolute coefficients of monomials supported in $S$. This bound is submultiplicative and still bounds the corresponding expansion after forcing labels into $S$ or forcing other labels absent. A weighted version multiplies each absolute coefficient by two to the power of its degree and is also submultiplicative. On $I$ the absolute signed evaluation is bounded by the expectation of $g^\#$ on an ordinary random set of parameter $|p|$, with the forced labels. Indeed each monomial has signed evaluation $p^j$ for its number $j$ of free labels. Put $r=nq$. Write $\mathcal W(r)$ for a bound $C(1+r)^C\exp(o(1)r)$, where constants may change and the $o(1)$ is uniform on $I$. Such bounds are $n^{o(1)}$ on $I$ and any fixed product is of the same kind. Fixed powers of $1+k$ cost at most $\mathcal W(r)$ in the ordinary expectation, even multiplied by $e^{O(ut(1+k)/n)}$, by the binomial generating function, factorial moments and $ut/n=o(1)$. Each distinct prescribed free mark costs a factor $|p|\le 2r/n$. The remaining moment bound still holds with these extra marks forced, for any bounded number of them.

In a product of restricted matrices each restriction to $T$ costs at most two in the absolute coefficient bound, or three with weights, by expanding $1-\mathbf1_{\{v\in S\}}$. Absolute row and column sums of $L_F$ are at most $2t$. Expanding $B$ in powers of $L/n$ therefore costs a geometric series of ratio at most $6t/n$. For instance
$$
 \delta_i^\#(S)\le O(f_i k/n^2),\qquad
 \delta^\#(S)\le O(t k^2/n^2),\qquad
 E^\#(S)\le O(tk/n).
 \tag{6}
$$
In the last estimate use $\sum_w b_w\le tk$ and $b_w\le t$ before imposing the restrictions. With weights on the full label set the same estimates give $O(1)$ for $c_i$ and $O(t)$ for $E$.

For $q\ge1/2$, a monomial with $j$ free marks, including the factor $(1-q)^{n-2}$, contributes at most $2^j2^{-(n-2)}$. The weighted bound gives an exponentially small integral since $u$ is bounded and $t=o(n)$. For $q\le1/2$ and $u<\inf I$, (6) bounds the ordinary expectation of the majorant by $O(e^{o(1)nq})$ by the binomial generating function. Multiplication by $(1-q)^{n-2}$ makes this $O(e^{-nq/2})$. For $u>\sup I$ use $C\ge(1-O(t/n))k$ directly in the alternating sum, taking absolute values. These tails prove (4). Also
$$
 \int_I d\mu=\frac1{n-1}+O(n^{-12}),\qquad
 \int_I u\,d\mu\sim\frac{\log n}{n}
$$
by substituting $r=nq$. This substitution gives $\int_I\mathcal W(r)\,d\mu=O(1/n)$ as well, since the integrand after multiplying by $n$ is bounded by a fixed polynomial in $1+r$ times $e^{-r/2}$. For $|A|\le2$ we have $T_A=1+O((ut/n)\mathcal W(r))$ by (6) and the exponential series.

### A lower bound for the denominator

We need to divide by $T_0$ later. We show $T_0>0$ and $1/T_0\le\mathcal W(r)$ on the full window. Absorb the individual shifts exactly instead. Put
$$
 q_i'=q e^{u f_i/n},\quad p_i'=-q_i'/(1-q_i'),\qquad
 A_i=(1-q_i')/(1-q),\qquad E'=2l/n-\delta .
$$
By the independent signed weights,
$$
 T_0=\Big(\prod_i A_i\Big)\mathbb E' [e^{-uE'}],
$$
where the new free parameters are $p_i'$, of absolute values at most $3r/n$. We have $\prod A_i\ge e^{-O(rut/n)}$ since $1-A_i=O((r/n)ut/n)$. The new expectation is $1+O((u/n)\mathcal W(r))=1+o(1)$ uniformly on $I$. Indeed $(E')^\#\le C k^2/n$ by (6), and $(E')^\#\le Ctk/n$ as well. Use the former bound for the linear cost and the latter for the exponential majorant. This proves positivity and the reciprocal estimate.

## 2. A row estimate depending on the local degree

For $0\le f\le t$ put
$$
\begin{gathered}
 \chi(f)=e^{u f/n},\quad A(f)=1-p+p\chi(f),\quad
 h=(1-2u)np+u-1,\\
 W(f)=\frac{\chi(f)(1-f/n)}{A(f)}+\frac{hf}{n^2}.
\end{gathered}
$$
On $I$ we have $h=O(u(1+r))$ and $W'(f)=(1+o(1))u/n$ uniformly by differentiation since $ut/n=o(1)$ and $r=O(\ell)$. We claim
$$
 \begin{aligned}
 T_i&=T_0 W(f_i)+O\left(\frac{u^2(1+f_i)t}{n^3}\mathcal W(r)\right),\\
 T_{iy}&=T_y W(f_i)+\frac{(2u-2)b_{iy}}{n^2}\\
 &\qquad+O\left(\left(\frac{u F_{iy}}n+\frac{u^2(1+f_i)t}{n^3}\right)\mathcal W(r)\right)
                       \qquad(i\ne y).
 \end{aligned} \tag{7}
$$
The factor $1+f_i$ in place of a second factor of maximum degree will be useful when $f_i$ is small.

### Adding a mark

Temporarily force $i$ absent, with $y$ present for the second line of (7) and no other forced label in the first. A star means evaluation after adding $i$. Write $\mathcal E$ for the resulting signed expectation before adding $i$. Let $m=l_i$, $a=f_i$. Write
$$
 D=2m/n-(\delta^*-\delta),\qquad E^*=E-a/n+D,\qquad
 U=c_y e^{-uE},\qquad U_1=c_y^* e^{-uE-uD}.
$$
In the single-mark case take $c_y=c_y^*=1$, $\delta_y=\delta_y^*=b_{iy}=F_{iy}=0$, and interpret $T_y$ as $T_0$.

The quantity on the left of either line of (7), denoted here by $T_*$, equals $\chi(a)\mathcal E[c_i^* U_1]$, while
$$
 T_y=(1-p)\mathcal E[U]+p\chi(a)\mathcal E[U_1].
$$
Therefore
$$
 \frac{T_*}{\chi(a)}-\frac{\theta_i T_y}{A(a)}
 =\frac{\theta_i(1-p)}{A(a)}\mathcal E[U_1-U]
                  +\mathcal E[(c_i^*-\theta_i)U_1].
 \tag{8}
$$
To avoid any independence assumption on interacting majorants, write $g\preceq b$ in this calculation if, for every fixed $B>0$,
$$
 \mathbb E_{\rm abs}\!\left[g^\#(S)(1+k)^B e^{But(1+k)/n}\right]
 \le b\,\mathcal W(r).
$$
The expectation uses parameter $|p|$, the same forced labels and $i$ absent. Constants may depend on $B$. In particular multiplying $g$ by a factor whose majorant is bounded **pointwise** by $s(1+k)^{O(1)}e^{O(ut(1+k)/n)}$ costs at most the additional factor $s$. We never infer a product bound merely by multiplying two such expectations.

For $F_{iy}=1$ use $m\le k$, $\delta^\#=O(t k^2/n^2)$, $\delta_y^\#=O(t k/n^2)$ and their analogues after adding the mark. Then $D^\#=O((1+k)^2/n)$, and independently $D^\#=O(t(1+k)/n)$ from $D=E^*-E+a/n$. Use the former for the difference and the latter in the exponential majorant. Thus $U_1-U\preceq u/n$ and $(c_i^*-\theta_i)U_1\preceq 1/n$. All prefactors in (8) are bounded. The extra terms $h a T_y/n^2$ and $(2u-2)b_{iy}/n^2$ allowed in (7) are $O((u/n)\mathcal W(r))$ as well.

Now assume $F_{iy}=0$. For $w\in S$ let $b^{T^*}_{iw}$ count common neighbors restricted to $T^*=T\setminus\{i\}$. Define $B_i=\sum_{w\in S} b^{T^*}_{iw}$. Direct expansion gives
$$
 \begin{aligned}
 n^2\delta_i^*&=a-m+B_i+\mathcal R_1,\\
 n^2(\delta_y^*-\delta_y)&=b^{T^*}_{iy}+\mathcal R_2,\\
 n^2(\delta^*-\delta)&=a-m-m^2+2B_i+\mathcal R_3 .
 \end{aligned}
 \tag{9}
$$
In the single-mark case omit the second line. Each remainder has absolute coefficient bound $O((1+a)t(1+k)^2/n)$ on $S$. To check this, the zero powers of $L$ in the three series are the sum of the new $b$ over the neighbors of $i$ outside $S$, the change in the sum over neighbors of $y$, and the change in $\sum_{w\in T}b_w^2$. The last loses $m^2$ at $i$ and gains $2b_w+1$ at each remaining neighbor of $i$. These give the terms shown.

In a power $j\ge1$, changing a terminal vector $b$ adds the indicator of $N_F(i)$ on retained coordinates, of support at most $a$. There are at most two terminal vectors to change. Deleting the index $i$ removes paths passing through it, with at most $j+1$ choices of its position. For the latter terms sum separately to the left and right of the specified index. Each factor of $L_F$ costs at most $2t$ in absolute row or column sum, and an ordinary endpoint vector is bounded by $1+k$ in the coefficient bound. Equivalently, telescope each of the $j+1$ diagonal restrictions when deleting $i$. Thus a bound for these changes and for the first line before summing over $j\ge1$ is
$$
 O\left((1+a)(j+1)(1+k)^2(6t/n)^j\right).
$$
This proves the asserted error bound in (9).


### Taking the signed expectation

For any fixed positive integer $b$, ordinary binomial factorial moments give
$$
 m^b\preceq a/n,\qquad
 B_i-b_{iy}\preceq(1+a)t/n,\qquad
 b^{T^*}_{iy}-b_{iy}\preceq(1+a)t/n.
$$
Indeed $m^b\le k^{b-1}m$ on positive sets, each summand requires a free neighbor, and the two codegree comparisons use the total codegree at $i$ of at most $at$ and at least one free mark for an additional term or a lost common neighbor. The factor $r$ in $|p|\le2r/n$ is included in $\mathcal W$. Thus with $b=b_{iy}$, $\Delta_y=\delta_y^*-\delta_y$ and $\Delta=\delta^*-\delta$,
$$
 \delta_i^*-\frac{a+b}{n^2}\preceq \frac{(1+a)t}{n^3},\qquad
 \Delta_y-\frac{b}{n^2}\preceq \frac{(1+a)t}{n^3},\qquad
 \Delta-\frac{a+2b}{n^2}\preceq \frac{(1+a)t}{n^3}.
$$
These estimates include the single-mark convention of (8). In particular $D\preceq(1+a)/n^2$, $s=c_i^*-\theta_i=m/n-\delta_i^*\preceq(1+a)/n^2$ and $\Delta_y\preceq(1+a)/n^2$. Also $\Delta^\#\le C(1+a)(1+k)^2/n^2$ pointwise by (9) and $B_i^\#\le 2ak$. Consequently
$$
 D^2\preceq a/n^3+(1+a)^2/n^4,
$$
by bounding $(D^\#)^2\le 8m^2/n^2+2(\Delta^\#)^2$. Throughout, $(c_y-1)^\#,(c_y^*-1)^\#\le Ct(1+k)/n$ and $E^\#,D^\#\le Ct(1+k)/n$ pointwise, so the exponential majorants are bounded by $e^{O(ut(1+k)/n)}$.

Let $\eta=e^{-uD}-1+uD$. Keeping the products explicit,
$$
 \begin{aligned}
 (U_1-U)-(-\Delta_y-uD)
 &= -\Delta_y(e^{-uE}-1)
    -uD(c_y^*e^{-uE}-1)+c_y^*e^{-uE}\eta ,\\
 sU_1-s&=s(c_y^*e^{-uE-uD}-1).
 \end{aligned}
$$
Every multiplier of $\Delta_y,uD,s$ on the right has pointwise majorant at most $C(ut/n)(1+k)e^{Cut(1+k)/n}$. Also $\eta^\#\le (u^2/2)(D^\#)^2 e^{uD^\#}$. Both right sides are bounded in the $\preceq$ sense by $u^2(1+a)t/n^3$.
Take signed expectations and use $\mathcal E m=ap$. With $\mathcal R$ denoting errors of order $O(u^2(1+a)t\mathcal W(r)/n^3)$, we obtain
$$
 \begin{aligned}
 \mathcal E[U_1-U]
   &=-b_{iy}/n^2-2u a p/n+u(a+2b_{iy})/n^2+\mathcal R,\\
 \mathcal E[(c_i^*-\theta_i)U_1]
   &=a p/n-(a+b_{iy})/n^2+\mathcal R.
 \end{aligned}
 \tag{10}
$$
When using (8), replacing $\chi(a)$ and $\theta_i(1-p)/A(a)$ by one costs a relative $O((ut/n)(1+r))$ against the retained terms of size $O(u(1+a)(1+r)/n^2)$. Finally changing $ha/n^2$ to $T_y ha/n^2$ is allowed by $|T_y-1|\le O((ut/n)\mathcal W(r))$. The retained terms sum to $(ha+(2u-2)b_{iy})/n^2$. This proves (7).

### Consequences for the Laplacian

By integration there are functions $V_y(f)$ and a scalar $v$ such that for $i\ne y$,
$$
 \begin{aligned}
 Z_H(i,y)&=V_y(f_i)+v b_{iy}
       +O\left(\ell F_{iy}/n^2+\ell^2(1+f_i)t/n^4\right),\\
 V_y'(f)&\sim(\log n)/n^2,\qquad v=O(\log n/n^3).
 \end{aligned}
 \tag{11}
$$
Indeed take $V_y(f)=\int_I T_y W(f)\,d\mu$ and $v=\int_I(2u-2)\,d\mu/n^2$. The derivative estimate follows from $W^\prime(f)\sim u/n$, $|T_y-1|=O((ut/n)\mathcal W(r))$ and $\int_I\mathcal W(r)\,d\mu=O(1/n)$. Also $Z_H(i,y)\sim1/n$ uniformly off the diagonal, $Z_H(y,y)=-1+o(1)$ by column sums, and
$$
 P(i,y)=(1+o(1))/n\quad(i\ne y).
 \tag{12}
$$
For the last assertion, $\|K-I\|_\infty=O(t/n)$ in absolute row norm and off-diagonal entries of $K$ are $O(1/n)$. In fact
$$
 K_{iy}=-F_{iy}/n+O(t/n^2)\qquad (i\ne y)
 \tag{13}
$$
by telescoping each power of $L_F$ against the same power of $\operatorname{diag}(f)$ in the Neumann series, as in the regular paper. Equation (2) on the diagonal thus gives $n\bar p_y\sim1$ and then the off-diagonal equations give (12).


## 3. A minimum missing degree and an arbitrary competitor

Write $g=\min_i f_i$, $S_0=\{i:f_i=g\}$, $e_i=f_i-g$ and $L_*=(1+g)t$. Here $e_i$ is scalar. Denote a coordinate column by $\mathbf e_i$. Assume $G\ne H$. By (12) and Section 6 of [the regular paper](regular-full-range.md#6-a-criterion-using-a-single-vertex), $G$ cannot have a vertex of degree $n-1-o(n/\log n)$ for infinitely many orders in any counterexample sequence. In fact that would give a linear Laplacian gap and minimum degree, and [Theorem 4](precise.md) would then apply to $G,H$. We argue throughout the rest of the proof along such a hypothetical counterexample sequence.

For each $x\in S_0$ put
$$
 U=N_G(x),\quad D=|U|,\quad M=N_H(x)\setminus U,\qquad
 a=K\big(\mathbf e_x-\mathbf1_U/D\big).
$$
Here $M$ is nonempty. We have $\sum_i a_i=0$, $\sum_i|a_i|=O(1)$ and
$$
 L_Ha=n(\mathbf e_x-\mathbf1_U/D),\qquad
 a_i\le-(1-o(1))/D\quad(i\in U).
 \tag{14}
$$
For the latter use (13), $K_{ix}\le O(t/n^2)=o(1/n)$ and $\sum_{j\in U}K_{ij}=1+O(t/n)$.

**Lemma.** Uniformly for $x\in S_0$,
$$
 \begin{gathered}
 N_F(y)\cap U=\varnothing\qquad(y\in M),\\
 A:=\max(0,\max_{i\ne x} a_i)=O(\ell^2 L_*/n^4),\qquad
 \sum_i |a_i| e_i=O(\ell L_*/n^2).
 \end{gathered}
 \tag{15}
$$

**Proof.** At $i\in N_F(x)\setminus U$, the function $a$ is harmonic in $H$ by (14), and $x$ is not an $H$-neighbor. By the maximum principle and connectivity of $H-x$, a positive $A$ is attained on $M$. Fix $y\in M$. Then
$$
 0\le n Z_G(x,y)/D=\sum_i a_i Z_H(i,y),\qquad
 \sum_{i\sim_F y}a_i=-(n-f_y)a_y.
 \tag{16}
$$
The first relation uses (1)–(2), the second uses (14). Since $x\notin N_F(y)$, the sum of $|a_i|$ over the $F$-neighbors is at most $n|a_y|+2tA$.

Use (11) in the first sum of (16), subtracting $V_y(g)$ from every entry using $\sum a_i=0$. The diagonal entry becomes $-1+o(1)$. Put $E_-=\sum_{i:a_i<0}|a_i|e_i$. Outside the diagonal, the $V_y$ terms give an upper bound
$$
 -\frac{\log n}{2n^2} E_-+
 O\left(\frac{\log n}{n^2}(ntA+t|a_y|)\right)
$$
because $e_x=0$ and the diagonal omission costs at most $t|a_y|$ in the weighted sum. The remainder in (11), summed with weights $|a_i|$, is at most
$$
 O\left(
 \frac{\ell(n|a_y|+2tA)}{n^2}+
 \frac{\ell^2(L_*+t(E_-+ntA))}{n^4}\right).
$$
In particular the coefficient of $E_-$ here is $o(\log n/n^2)$. The codegrees, bounded individually by $t$, contribute at most $O(t\log n/n^3)$. Since $t\ell/n=o(1)$, the $A$ and $|a_y|$ terms in the two preceding bounds total $o(1)(A+|a_y|)$. As $\ell^2 L_*/n^4=o(n^{-2})$, taking $a_y=A>0$ now gives $A=o(n^{-2})$. The same bound is automatic if $A=0$.

If some $F$-neighbor of $y$ lay in $U$, the second sum in (16) would be at most $-(1-o(1))/D+tA\le-(1-o(1))/n$. This would give $a_y\ge(1-o(1))/n^2$, a contradiction. This proves the first assertion of (15).

### Controlling the codegree sum

Every $w\sim_F y$ now lies outside $U\cup\{x\}$. Thus $\sum_{i\sim_F w}a_i=-(n-f_w)a_w$ by (14). Including the diagonal temporarily with $b_{yy}=f_y$ gives
$$
 \sum_i a_i b_{iy}=-\sum_{w\sim_F y}(n-f_w)a_w .
$$
Consequently the absolute value of the signed codegree sum off the diagonal is at most $n(n|a_y|+2tA)+t|a_y|$. Multiplying this by $|v|=O(\log n/n^3)$ costs $o(|a_y|+A)$. This is where the common coefficient in (11) is useful.

Repeating the preceding comparison gives
$$
 a_y+\frac{\log n}{3n^2}E_-
 \le o(1)(|a_y|+A)+O(\ell^2 L_*/n^4).
 \tag{17}
$$
At a positive maximum this proves the estimate on $A$. In all cases $a_y\ge-tA/(n-t)$ by (16), so $|a_y|\le A$ there for large $n$. Equation (17) gives $E_-=O(\ell L_*/n^2)$, and the positive part is at most $ntA=O((t\ell/n)\ell L_*/n^2)$. This proves the lemma. $\square$


## 4. The vertices with minimum missing degree

From now on assume $F$ is nonregular, since otherwise the [regular theorem](regular-full-range.md) applies. Write $L=S_0$ and $X=V\setminus L$. We call these vertices low and high, referring only to their degrees in $F$. Use subscripts $x$ for the row objects $U_x,D_x,M_x$ and a superscript for $a^x$. By (14)–(15), there is a common $\epsilon=O(\ell L_*/n^2)$ such that
$$
 |U_x\cap X|\le\sum_{i\in U_x}e_i\le\epsilon D_x,\qquad x\in L .
 \tag{18}
$$
When $g=0$, we have $\epsilon n=o(1)$, so no edge of $G$ can join $L$ to $X$, contrary to connectivity. Hence $g\ge1$ and $\epsilon n=o(g)$.

### Aggregating a connected component

Let $A$ be any connected component of $G[L]$ and $N=N_G(A)\setminus A\subseteq X$. Then every label $y$ outside $A\cup N$ is adjacent in $F$ to **all** of $A$.

To prove this, observe first that each such label is adjacent in $F$ to all of $A$ or to none. Along a $G$-edge $xz$ in $A$, if $y$ is not adjacent in $F$ to $x$ then $y\in M_x$, hence $y$ is not adjacent in $F$ to $z$ by (15). Propagate along paths. Write $R$ for the exterior labels adjacent in $F$ to all of $A$, and $Y$ for the others outside $A\cup N$. No $F$-edge joins $N$ to $Y$, again by (15).

Let $J=|\partial_G A|\ge1$, where $\partial_G A$ is the edge boundary. Form the signed vector
$$
 a=K L_G\mathbf1_A=\sum_{x\in A}D_x a^x .
$$
It has zero sum and $\|a\|_1\le(2+o(1))J$, by cancellation of internal edges and the column norm of $K$. For $i\in N$ let $j_i=|N_G(i)\cap A|$. By (14)–(15) each neighbor contributes at most $-1+o(1)$ to $a_i$ and all remaining positive terms total at most $n^2O(\ell^2 L_*/n^4)=o(1)$. Thus
$$
 a_i\le -(1-o(1))j_i\qquad(i\in N). \tag{19}
$$
At every $i\notin A\cup N$ one has $(L_H a)_i=0$ and
$$
 (n-f_i)a_i=-\sum_{w\sim_F i}a_w .
$$

Suppose $Y\ne\varnothing$. The maximum of $a$ outside $A$ is attained on $N\cup Y$, since $R$ is harmonic with no $H$-edge to $A$ and each component of $H[R]$ has an edge leaving it. The maximum is nonnegative, since otherwise the displayed equation at any $y\in Y$ with $N_F(y)\cap A=\varnothing$ gives $a_y\ge0$. By (19) a maximizer $y$ therefore lies in $Y$. The sum of $|a_i|$ over $i\sim_F y$ is at most $(n+2t)a_y$.

By (1) and (2),
$$
 0\le n\sum_{x\in A}Z_G(x,y)=a^{\mathsf T}Z_H(\cdot,y).
$$
Use (11) and subtract $V_y(g)$ throughout the column. The diagonal contributes $-(1+o(1))a_y$. The remaining terms from $V_y$ contribute at most
$$
 -\frac{\log n}{3n^2}\sum_{i\in N} j_i e_i+
 O(nt(\log n)a_y/n^2).
$$
Here all indices in $A$ have zero excess, and each positive mass outside $A$ is at most $a_y$. The positive error is $o(a_y)$ when $a_y>0$ and zero otherwise. The $F_{iy}$ correction costs $O((n+2t)\ell a_y/n^2)$, while the codegree correction and remaining error together cost
$$
 O(t(\log n)J/n^3)+O(\ell^2(1+t)tJ/n^4)=o(J/n^2).
$$
Since $\sum_{i\in N}j_i e_i\ge J$, this is impossible. We have proved the assertion. In particular
$$
 |V\setminus(A\cup N)|\le g.
$$

### Comparing neighborhoods along paths

For any $G$-edge $xz$ in $A$, closure (15) at both ends gives
$$
 (N_F(x)\triangle N_F(z))\setminus A\subseteq (U_x\cup U_z)\cap X.
$$
On a shortest path in $G[A]$, the low $G$-neighborhoods of vertices at indices equal modulo three are disjoint. Since all low $G$-neighbors of a vertex of $A$ lie in $A$, (18) bounds the sum of $D_x$ along this path by $3|A|/(1-\epsilon)$. Fix $x_0\in A$ and put $C=N_F(x_0)\setminus A$, a set of size at most $g$. Summing the symmetric differences gives
$$
 |(N_F(x)\setminus A)\triangle C|\le 6\epsilon|A|/(1-\epsilon)
 \qquad(x\in A).
$$

For each $i\in N$ choose one $x\in A$ joined to it in $G$. By (15), $N_F(i)\subseteq U_x\cup N_F(x)\cup\{x\}$. By (18) and the last estimate at most $O(\epsilon n)$ of these $F$-neighbors are outside $A\cup C$. In particular at least $g-O(\epsilon n)$ of them belong to $A\cup C$. Counting these incidences from the other end gives
$$
 |N|(g-O(\epsilon n))\le g|A|+t|C|\le g(|A|+t).
$$
Together with $|V\setminus(A\cup N)|\le g$, this implies $|A|\ge(1/2-o(1))n$. Thus $|A|>t$, so no label can be adjacent in $F$ to all of $A$. We have $A=L$, $G[L]$ connected and $N=X$.

In fact $|X|=O(\ell t)=o(n)$. Average the symmetric difference bound over $x\in L$ for each label in $C$. Since every member of $C$ has at most $t$ low neighbors in $F$, this gives
$$
 |C|(1-t/|L|)\le 6\epsilon |L|/(1-\epsilon).
$$
It follows that $|N_F(x)\cap X|=O(\epsilon n)$ for every low $x$. Each high vertex touches a low vertex in $G$, hence has at least $g-O(\epsilon n)$ low $F$-neighbors by (15) and (18). Counting $F$-edges between $L$ and $X$ gives
$$
 |X|(g-O(\epsilon n))\le O(\epsilon n^2),
 \qquad |X|=O(\epsilon n^2/g)=O(\ell t)=o(n).
$$
Finally, since even a vertex of maximum missing degree touches a low vertex in $G$, (18) implies
$$
 t-g\le\epsilon n=o(g).
$$
In particular $g=(1-o(1))t$, and every vertex of $F[L]$ has degree at least $g-O(\epsilon n)=(1-o(1))t$.

## 5. Finding a missing component for each start

If $F[L]$ is connected, apply the [three-color argument](near_complete.md#2-the-three-colors) to $G[L],H[L],F[L]$. Indeed $H[L]$ is connected since $|L|\sim n$, $G[L]$ is connected and (15) gives the required closure at each low end. There red edges are those of $F[L]$, blue edges are common to $G[L]$ and $H[L]$, and green edges belong to $H[L]$ only. The argument uses only an upper bound $t$ on the red degrees. Thus every low vertex has degree at least $|L|-2t$ in $G[L]$. Also each $i\in X$ has a low $F$-neighbor $z$. For any low $G$-neighbor $x$ of $z$ with $xi\notin E(F)$ we have $xi\in E(G)$ by (15) at $x$. Therefore $i$ has at least $|L|-3t$ low $G$-neighbors. All degrees in $G$ are then $n-o(n)$, so the Laplacian gap is $n-o(n)$ by the complement bound. [Theorem 4](precise.md) gives $G=H$, a contradiction.

Let $C_1,\ldots,C_k$ be the components of $F[L]$, each of size at least $(1-o(1))t$. We have $k\ge2$. By (15) missing links between two components propagate along each $F$-edge at either end, so the $G$-links are complete or empty. Their quotient $Q$ is connected. If $k=2$, a vertex in the smaller component has at least $|L|/2$ neighbors. If $k\ge3$, a quotient vertex of degree at least two supplies at least $2(1-o(1))t$ neighbors to each of its labels. Thus there is a low $x$ with $D_x\ge(2-o(1))t$. For this $x$, equation (13) gives
$$
 a^x_w\le-1/n+t/(nD_x)+O(t/n^2)\le-1/(3n)
 \qquad(w\in N_F(x)\setminus U_x).
$$
By (16) no such $w$ can have any $F$-edge to $M_x$, since $t\max_{i\ne x}(a_i^x)^+$ is $o(1/n)$ and $|a^x_y|=o(n^{-2})$ for $y\in M_x$. Together with (15) this makes $M_x$ a union of components of $F$. Since it is nonempty and excludes $x$, $F$ is disconnected.

In particular the same union assertion holds at every $x\in L$ with $D_x>2t$. We now show that for **every** low start $x$, some whole component of $F$ lies in $M_x$. Each component other than that of $x$ lies wholly in $U_x$ or wholly in $M_x$ by (15). If $D_x\le 2t$ and no exterior component lies in $M_x$, the component of $x$ has order at least $n-2t$. Any exterior component contains a low vertex since every high vertex has a low $F$-neighbor. This low vertex is joined to $x$ in $G$, hence to the entire component of $x$ by the same argument. Its degree is at least $n-2t$, already excluded.

### The boundary in the competing graph

Let $j_i=|N_G(i)\cap L|$ for $i\in X$. In fact $j_i\ge(1-o(1))t$. The quotient $Q$ of $F[L]$ has an edge from some component containing a low $F$-neighbor of $i$ to a component containing none, unless every component contains such a neighbor. In the former case every $z$ in the second component is joined in $G$ to the neighbor in the first, so (15) at $z$ forces $zi\in E(G)$. In the latter case each component has an adjacent component containing a low $F$-neighbor of $i$. The same argument forces every $z\in L\setminus N_F(i)$ to be in $N_G(i)$. Either way $j_i\ge(1-o(1))t$.

## 6. Cancellation on internal edges

Fix any reference label $o\in L$. For each low vertex $x$ take $y=y(x)\in L$ in a component of $F$ contained in $M_x$. Abbreviate $a=a^x$. Then $a_i=0$ on the component of $y$, since $K$ acts separately within each component and $U_x\cup\{x\}$ is disjoint from it. Define the same scalar field $R$ for all rows by
$$
 R_i=\int_I T_i T_o/T_0\,d\mu.
 \tag{20}
$$
This definition is also used at $i=o$. Section 1 gives $1/T_0\le\mathcal W(r)$. By (4)–(5), (16) yields
$$
 0\le \sum_i a_i R_i+
 \int_I \left(\sum_i a_i T_i\right)\frac{T_y-T_o}{T_0}\,d\mu+
 O(n^{-12}).
 \tag{21}
$$
Since $f_y=f_o=g$, by (7) $T_y-T_o=O(\ell^2 L_*\mathcal W(r)/n^3)$. Also
$$
 \sum_i a_i T_i
 =\sum_i a_i\left(T_i-T_0 W(g)\right)=O(\ell^2 L_*\mathcal W(r)/n^3).
$$
Indeed by (7) the term in parentheses is bounded by $\mathcal W(r)(\ell e_i/n+\ell^2 L_*/n^3)$, so (15) and $\sum |a_i|=O(1)$ suffice. The resulting integral error is only $O(\ell^4 L_*^2/n^7)$.

Multiply (21) by $D_x$ and sum over $x\in L$. All internal edges cancel. With $a=KL_G\mathbf1_L$, now denoting the aggregate from Section 4 with $A=L$, we obtain
$$
 0\le a^{\mathsf T}R+O(\ell^4 L_*^2/n^5)+O(n^{-10}).
 \tag{22}
$$

For every label $i$, (7) and $W'(f)\sim u/n$ uniformly give
$$
 R_i-R_*=(1+o(1))\frac{\log n}{n^2}e_i+
            O(\ell^2 L_*/n^4),\qquad R_*=\int_I W(g)T_o\,d\mu .
 \tag{23}
$$
Here use $1/T_0\le\mathcal W(r)$ and the integral bound of Section 1. The part of the error with $\ell^2 t e_i/n^4$ is absorbed in the first term. Write $J=|\partial_G L|\ge1$. By (19), $a_i\le-(1-o(1))j_i$ for every $i\in X$, and $\sum |a_i|\le(2+o(1))J$. Using $\sum a_i=0$, we get
$$
 a^{\mathsf T}R\le
 -(1-o(1))\frac{\log n}{n^2}\sum_{i\in X}j_i e_i+
 O(\ell^2 J L_*/n^4)
 \le -\frac{\log n}{2n^2}J .
$$
Since $J\ge(1-o(1))t$ by Section 5, the error $O(\ell^4 L_*^2/n^5)$ in (22) is absorbed. Indeed $\ell^3L_*^2/(tn^3)=O((t\ell/n)^3)=o(1)$. This contradicts (22), proving the theorem. $\square$

## 7. Exact cross-checks

The [checker](check_missing.py) uses all 1,096 labelled graphs on three through five vertices as $F$. It verifies the leading terms in (9) for 84,064 added marks and 83,504 changes at a second forced endpoint. There is also a separate comparison for (7). Keep the graph fixed, replace the expansion parameter $1/n$ by a formal variable $z$, and take $p=c z$ with $c$ constant. Expand the two sides through degree two in $z$ when $F_{iy}=0$, and likewise in the single-mark case. For fixed $S$, with $e=\sum_{w\in T}b_w$ and $t_i=|N_F(i)\cap T|$, the direct expansion uses
$$
 e^{-uE}=1+uze+z^2\big(u\|b\|^2+u^2e^2/2\big)+O(z^3),
 \qquad
 c_i=1-t_i z-z^2 v_i^{\mathsf T}b+O(z^3).
$$
In the signed sum the constant term is identically one, so the only extra second-order terms come from single free marks in the linear term. The coefficients have degree at most two in $u$ and one in $c$. Comparing at $u=0,1,3$ and $c=0,-2$ verifies the identities by interpolation for these graphs. All 96,288 comparisons use integers.

When $H$ is connected, exact linear solves also give the vector in (14) for all nonempty candidate neighborhoods with $M\ne\varnothing$ satisfying the first condition of (15). The [transcript](check_missing.txt) includes 1,882 signed codegree comparisons and 160 checks on separate blocks.

One further enumeration imposes only the first condition of (15) at the low vertices. Among all pairs with $G,H$ connected and $F$ nonregular at the same orders, 47,978 pass. For their 48,610 components of $G[L]$ the program checks propagation of the exterior adjacencies, the symmetric difference inclusion and the incidence count in Section 4. If $G[L]$ is connected and $F[L]$ is disconnected it checks the quotient rule. The resulting lower bound on $j_i$ is tested in its finite form, the smaller of the least component size of $F[L]$ and $|L\setminus N_F(i)|$, in 18,252 instances with $N_F(i)\cap L\ne\varnothing$. The analytic proof is independent of these tests.
