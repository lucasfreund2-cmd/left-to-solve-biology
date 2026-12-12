# More strict local maxima for 18 and 22 strategies

The two explicit symmetric integer games in `run.py` give the following
lower bounds on the maximum number $U_n$ of evolutionarily stable
strategies in a partnership game.

| Strategies | Catalog | Desk candidate 2593 | Here | Size of every listed support |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 1,164 | 1,267 | **1,273** | 8 |
| 22 | 6,300 | 6,668 | **6,678** | 9 |

The interval in `claim.json` is for $U_{22}$. The upper endpoint
$\binom{22}{11}=705432$ is the support-antichain bound in the problem.
Both matrices may have other maxima. No improvement to the asymptotic
rate in [PR 350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350)
is claimed.

## Sources and discovery

The starting point is [woud420's candidate 2593 at fe3f819](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5).
I used the 18- and 23-dimensional numerical data there and the idea of
changing supports at a simplex section. See also the grid in
[PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53),
the finite-dimensional games in [PR 272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272)
and the [paper by Bomze, Schachinger and Ullrich](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf).

* At 22, compare each strategy's incidence in the 9,500 listed supports
  of the earlier **23**-strategy game. Exactly 2,822 contain zero-based
  index 17. Delete that strategy and renumber subsequent indices. This
  leaves 6,678 supports, already a gain of ten. Strict local maximality
  persists on any subface containing the maximum. To make the checks
  self-contained, a rescaled integer game realizing these supports is
  included and checked anew.
* At 18, the new list retains 1,239 of the old 1,267 supports. It drops
  28 and adds 34. In the search, fix seven indices $H$ and replace a
  family $H\cup\{i\}$ by the family indexed by the complementary
  choices outside $H$. I ranked moves by violations of the face tests
  and tried to fit each new support family simultaneously.

For the numerical search I decomposed each starting matrix into its
negative and positive spectral parts, scaled them separately and wrote
the result in the form $Q-TG^TG$. At 22 I removed the indicated coordinate
from both parts after the decomposition. At 18 I varied $G,Q$ to reduce
squared violations of a positive margin. For each proposed support $S$,
put $C$ equal to $G$ with a row of ones prepended. Solve
$C_S x=e_1$ and $C_S^T p=Q_{SS}x$. The target inequalities are positive
$x$ and $C_j^T p-Q_{jS}x>0$ outside $S$. Restricting some steps to the
worst violations made the search faster. For both final examples I
rounded $10^7(Q-10^6 G^TG)$ to symmetric integers. The search is
heuristic. Only the displayed integers and the argument below are used
to establish the counts.

## Exact replay of all 7,951 supports

Run `python3 -I run.py`. Each game stores the upper triangle of $A$,
including its diagonal. The positive integer gaps are first differences
of the sorted support masks, starting from zero. Bit $i$ denotes
strategy $i$, numbered from zero. Cumulative addition recovers the full
list. The program checks the dimension, mask sizes, uniqueness, and count.
Every support is tested individually, with integer arithmetic throughout.

Let $m=1+\max_{ij} A_{ij}$ and $B=m\mathbf 1\mathbf 1^T-A$.
On the simplex maximizing payoff is equivalent to minimizing $x^TBx$.
For every support $S$, the verifier solves

$$B_{SS}z=\mathbf 1.$$

It applies fraction-free elimination to the augmented system without
pivoting. The elimination update multiplies by the current pivot, subtracts
the cross product and divides by the previous pivot, initially one.
By the bordered-minor identity the successive pivots are the leading
principal determinants. The verifier requires them all positive, so
$B_{SS}$ is positive definite by Sylvester's criterion. With
$D=\det B_{SS}$, back substitution computes $w=Dz$, integral by
Cramer's rule. Every division is tested for zero remainder. The program
then checks directly, in the original matrix,

$$w_i>0,\qquad B_{SS}w=D\mathbf 1,\qquad B_{jS}w>D\quad(j\notin S).$$

Normalize $x_S=w/\sum_i w_i$ and put zero elsewhere. Its common active
payoff is $m-D/\sum_i w_i$ and every inactive payoff is strictly lower.
On the sum-zero tangent space of this face,
$h^TAh=-h^TBh<0$ for every nonzero $h$. In particular the stationary
point on the face is unique. For a feasible small displacement $d$,
write $t$ for the mass entering inactive coordinates. The linear payoff
change is at most $-2gt$ for the minimum inactive gap $g>0$. The active
quadratic contribution to the cost is positive definite, and the
remaining quadratic terms in the cost have absolute value bounded by a
constant times $t\|d\|$. Thus the payoff strictly decreases for all
sufficiently small nonzero feasible displacements, also when $t=0$.
This proves strict local maximality for each listed support.

As a development cross-check, a second rational solver used consecutive
differences of coordinate vectors as the tangent basis and tested the
stationary probabilities and maximizers of the payoff vector. It agreed
on all 7,951 listed supports.
