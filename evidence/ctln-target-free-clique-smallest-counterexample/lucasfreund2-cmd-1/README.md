# An exact order threshold for uniform CTLNs with factors of degree at most six

Write $N_{ij}=1$ for an absent arc $j\to i$ on the support, with $N_{ii}=0$.
Count support vertices. A uniform example has all positive activities equal.
A regular one has both degrees constant on the support. A degree cap here
bounds each irreducible factor degree of $\det(XI-N)$ over the rationals,
with arbitrary multiplicities. Set $t=1+\delta/\varepsilon$. Define

$$
 p(X)=X^4+X^3+4X^2+2X+1,\qquad
 T=-1/\min_{p(z)=0}\Re z,\qquad
 3.709600006105<T\le 3.709600006106.
$$

**Results.** For each cap 4, 5 or 6, at every legal pair with the indicated ratio,

* the minimum uniform order is **29** for $3\le t<T$, including standard weights,
* every uniform example has order **at least 45** for $t\ge T$,
* the minimum regular order is between 30 and 35 for $3\le t<T$.
  For $91/25\le t<T$ it is between 33 and 35, and **exactly 35**
  if an automorphism of order seven is required.

The lower bound 45 need not be attained. These are restricted minima.
The program's interval $[1,1]$ is for existence in part (b), at
$(\varepsilon,\delta)=(1/4,1/2)$ and drive one. No unrestricted minimum
or resolution of part (a) is asserted.

## Attribution and scope

The two attaining graphs are **prior work**, from
[desk #3446, woud420-30](https://github.com/woud420/left-to-solve-biology/tree/e61ae83d35a25f09bb9a921ae0a125dd096e09e5/evidence/ctln-target-free-clique-smallest-counterexample/woud420-30).
That contribution obtained uniform minimum 29 with cap 12 at $t=37/10$
and regular minimum 35 there with cap 12 and missing degree seven.
[Desk #3341, woud420-29](https://github.com/woud420/left-to-solve-biology/tree/37ab14315d05d652a2a90e7310c6a95979751edc/evidence/ctln-target-free-clique-smallest-counterexample/woud420-29)
and [PR #343, woud420-31](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343)
supply the spectral, divisibility and coefficient enumeration framework.
PR #343 finds a smaller uniform example with a degree-ten factor.
See also upstream PRs #54 and #138 for unrestricted standard weights.

The new points are the lower bound down to standard weights for caps 4 to 6,
the transition and its jump, and the regular symmetry result allowing **any**
missing degree. The code reimplements the arithmetic and uses only the
two published mask tables as graph data. Local Codex collaborators nk_review
and tree_review helped with trace estimates and the order-33 obstruction.
eden_review separately checked the two graphs and threshold.
perimeter_review and tangle_review assisted with local proof and arithmetic checks. These local
checks under one account do not supply external desk sign-off.

## Reduction and factor enumeration

Restricting to the support preserves stability and removes all outside
inequalities. A stable clique cannot have an outside target, as seen directly
from the equations. The equal clique activity is
$\theta/(\varepsilon+(1-\varepsilon)n)$ and the target input is
$\varepsilon$ times this activity. Thus a counterexample has missing arcs.

Write $J$ for the all-ones matrix. On the support,
$I-W=\varepsilon(I+tN)+(1-\varepsilon)J$.
Uniformity forces all row sums of $N$ to equal $d\ge1$.
Conversely this gives a positive constant solution. Stability makes the
system invertible, so regularity forces uniformity. On the quotient by
the uniform line, $J$ induces zero. As the uniform eigenvalue of $I-W$ is
positive, stability is precisely $\Re z>-1/t$ for all eigenvalues of $N$.
This also holds for the removed eigenvalue $d$. Every $|z|\le d$ by the
row sum norm.

Use one factor $X-d$ and factor the rest over the rationals. A factor's
trace is the sum of its roots. All factors are monic integral. For $t\ge3$
and cap six, each negative trace must be $-1$ and consumes at least
four dimensions, since each root has real part greater than $-1/3$.
For its roots $z$ define the cost $-\sum z^2=2a-1$ where $a$ is the
second coefficient after the leading one.

The program enumerates the sign-reflected polynomial $f$ with roots
$-z$ and coefficients $c_0=1,c_1=-1,c_2=a,\ldots,c_h$.
At $t=u/v$ the transformed polynomial $u^h f((X+v)/u)$ must be strictly
Hurwitz. Its coefficients are

$$
 q_k=\sum_{i=0}^k {h-i\choose k-i}u^i v^{k-i} c_i.
$$

All are positive by real factorization. The upper bound on $a$ starts
the enumeration, followed by $q_3<q_1q_2$ from the second Hurwitz minor.
For $k\ge4$, with $j=\lfloor k/2\rfloor$ and $m=\lfloor(h-k)/2\rfloor$,
Newton's inequalities on the same-parity coefficients give

$$
 q_k\le\frac{(j-1)(m+1)q_{k-2}^2}{j(m+2)q_{k-4}}.
$$

Indeed the even and odd parts as polynomials in $X^2$ have only negative
real roots. On the positive imaginary axis the continuous argument rises
strictly from zero to $h\pi/2$ because each root contributes a positive
argument derivative. The intervening multiples of $\pi/2$ account for all
zeros of the two parts after removing the odd part's factor $X$.
These bounds give complete finite integer ranges. The final strict
Routh test uses positive row rescalings and rejects every nonpositive
pivot. An irreducible negative-trace factor cannot have zero constant.

For degrees 4 to 6 and $a\le4$ at $t=3$, the only possibilities for the
original factor are $X^4+X^3+4X^2+2X+c$ with $c=1,2,3$.
Thus every cost is at least 7. At $t=91/25$ only $p$ remains among
these, and there is no quartic with $a=5$. The two endpoint tests for
$p$ give the bracket for $T$. Since the inequality on real parts is
strict and monotone, for $t\ge T$ every cost is at least 9 and every
quartic costs at least 11.

## Trace budget and the jump

Write $r$ for the number of negative traces and $S$ for the sum of
positive traces other than the one removed $d$. Trace zero of $N$ gives
$r=d+S$. For $n\le34$ we have $r\le8$, and for $n\le44$ we have
$r\le10$.

For a remaining factor of degree $k\le6$ and trace $s\ge0$, write
$x=\Re z$ for each root and $B=\sum z^2$. The integer $B$ has parity
$s$ by Newton's identities. We have

$$
 B\le \sum x^2\le
 \min\left\{(s+(k-1)/3)^2+(k-1)/9,\ (d-1/3)s+dk/3\right\}.
$$

The first estimate concentrates the nonnegative numbers $x+1/3$ at
one position. The second sums $(d-x)(x+1/3)\ge0$. At $s=0$, excluding
the factor $X$, integrality and AM–GM give $\sum |z|^2\ge k$. Thus
$B=2\sum x^2-\sum |z|^2\le2k(k-1)/9-k<1$, so $B\le0$, strictly
negative for $k\le5$. For $s>0$ the code loops over every $1\le s\le L-d$
using $k=6$ in the displayed bound. It gives $B\le b s$ for
$(L,b)=(8,7)$ or $(10,9)$ respectively, using parity.

For $t\ge3$, $n\le34$ now implies
$0\le\operatorname{tr}(N^2)\le d^2-7r+7S=d(d-7)$.
So $d\ge7$ and $n\ge1+4d\ge29$. Equality at 29 forces seven
of the listed cost-seven quartics and no other factors besides $X-d$.

For $t\ge T$, suppose $n\le44$. The same argument with 9 gives
$d\ge9$. If $d=9$, every negative trace must cost exactly 9, so each
needs at least five dimensions and $n\ge46$. If $d=10$, necessarily
$r=10$. The total cost is at most 100. At most five factors may be
quartic because each costs at least two extra units above 9. Again
$n\ge1+5\cdot4+5\cdot5=46$. Both contradict the assumed bound of 44.

## Regularity and an order-seven symmetry

If the column sums too equal $d$, then $n\mid C(d)$ for
$C(X)=\det(XI-N)/(X-d)$. Indeed the adjugate of $dI-N$ is zero or an
integral multiple of $J$ by the two nullspaces, and its trace is
$C(d)$. At order 29 the possible quartic evaluations at 7 are
2955, 2956, 2957, all coprime to 29. This gives the regular lower bound 30.

Now let $t\ge91/25$ and $n\le34$. If $d=7$, then $r=8$ would leave
at most a single slot for positive trace one, giving
$\operatorname{tr}(N^2)\le49-56+1<0$. Thus $r=7$. Equality in the
trace budget forces seven copies of $p$ and only zero roots in the
remaining at most five slots. The code checks
$n\nmid 7^{n-29}2955^7$ for every $29\le n\le34$.

Only $d=8$ remains, with $r=8$ and $n=33$ or $34$. There are at most
33 slots besides $X-8$. Thus all eight factors are quartics, with
possibly one zero root, or one quartic is replaced by a quintic.
The cost budget of 64 against the baseline 56 forces $a\le8$ for
each. The program enumerates these factors at $91/25$. To get a
multiple of 11 at order 33 or of 17 at order 34, only the following
characteristic polynomials survive the necessary tests. We write
them for $N$, reversing the sign reflection used in the enumeration.

$$
 (X-8)p^7 g,\qquad
 g=\begin{cases}
 X^4+X^3+8X^2+4X+7 & (33),\\
 X^5+X^4+8X^3+5X^2+12X+2\ \text{or}\
 X^5+X^4+8X^3+5X^2+14X+3 & (34).
 \end{cases}
$$

Indeed the factor supplying the indicated prime already uses all
eight units of extra cost. No quartic evaluation supplies 17. Here
$g$ must be irreducible since it is an individual factor in this
analysis. Both quartics at 33 reduce modulo 2 to $X^4+X^3+1$,
which has no linear factor and is not divisible by $X^2+X+1$.

Suppose a commuting permutation $R$ has prime order seven and $c$
long cycles. Over the rationals the image of $R-I$ is invariant under
$N$, has dimension $6c$, and contains no uniform vector other than
zero. Its characteristic polynomial divides the full one and has
no $X-8$ factor since 8 is simple. The quintic, when present, cannot
occur because $6c$ is even. Hence $4\mid6c$ and $c=2$ or $4$.

Over the field of seven elements, put $D=R-I$. The characteristic
polynomial reduces to $\chi_F H^7$, where $F$ is the submatrix on
fixed vertices and $H$ is monic of degree $c$. To see this, $D^7=0$
and each long cycle contributes a single length-seven Jordan block.
The six quotients $D^j V/D^{j+1}V$ for $j=1,\ldots,6$ have dimension
$c$ and multiplication by $D$ identifies successive actions of $N$.
The remaining quotient $V/DV$ maps onto $DV/D^2V$ by $D$. Its kernel
is spanned by the fixed coordinate classes, with induced matrix $F$,
since the sum of the seven vectors of a long cycle vanishes in $V/DV$.
This proves the factorization.

As $(X-8)g$ has degree less than seven, multiplicities give $H\mid p$
modulo seven. But $p=(X+2)(X^3-X^2-X-3)$ there with the cubic
irreducible by the no-root test. Thus $c=2$ is impossible. At $c=4$,
$H=p$ and $\chi_F=(X-8)g$ modulo seven. There are five or six fixed
vertices. Every fixed row has exactly one fixed neighbor since its
total of eight includes full cycles and at most five other fixed
vertices. The same holds for columns. Therefore $F$ is a permutation
matrix with constant characteristic coefficient $\pm1$. The proposed
$(X-8)g$ has constant coefficient $-56,-16$ or $-24$, reducing to
$0,5$ or $4$ modulo seven, never $\pm1$. This excludes the symmetry in both sizes.
No general exclusion of orders 33 and 34 is claimed.

## Attainment and replay

Run `python3 -I run.py` with assertions enabled. Only standard-library
integers and rational arithmetic are used. In the two mask tables
from #3446, vertices are $(i,a)$ with $a$ modulo seven.
Bit $h$ in table entry $(i,j)$ means row $(i,a)$ has missing source
$(j,a+h)$. For the four-type table add a vertex reading all of type
zero and read by all other types. The five-type table needs no extra
vertex. Translation in $a$ fixes any extra vertex and has order seven.

The code checks the symmetry, missing degrees and simplicity, then
computes the full characteristic polynomial by the Faddeev–LeVerrier
recurrence with checked exact divisions. For each graph this gives
$(X-7)X^{n-29}p^7$. All row sums are seven and the 35-vertex graph
also has column sums seven. Thus both attain their stated bounds
throughout $3\le t<T$. The standard full-support solutions have
activity $4/109$ and $4/127$, respectively. For both standard weights
and $(1/4,27/40)$, the program verifies legality, solves on the
uniform line, substitutes in every row, and applies the exact Routh
test to the characteristic polynomial of the full Jacobian after
positive integer scaling. There are no outside inequalities, and
missing arcs certify a nonclique. No floating-point error is involved.
