# Exact caterpillar score capacity for every deficit

This solves the optimization problem for a particular lower-bound method
on ranked trees. It also gives an explicit labelled pair on **1,149,228**
leaves with HSPR distance **2,298,423**. The claimed interval is for
this pair. It gives a diameter lower bound. The exact HSPR diameter at
this size remains open.

For $t\ge2$ an integer, let $K(t)$ be the largest leaf count $n$ admitting
a caterpillar source, any target and a single linear order of the
identifiers for which the score drops by at least $2n-2-t$. The score
counts edges whose child precedes its parent in the order. The
caterpillar condition means that all internal vertices form a chain.

## Result

Use $A(m,w)=\sum_{k=0}^w\binom m k$, with out-of-range coefficients
zero. For $j\ge2$ and $h\ge1$ put

$$
 G_j(h)=A(h-1,j-2)-\binom{h-1}j,\qquad
 p_2=1,\quad p_{j+1}=\min\{h\ge1:G_j(h)\le0\},\quad M_j=G_j(p_j).
$$

Set $p_1=0$. Choose the largest $w\ge1$ with $w+p_w\le t$ and
put $m=t-w$. Then

$$
 \boxed{K(t)=A(m,w)+\sum_{j=2}^w M_j.}
$$

In particular the formula uses a scan through a triangular table of
binomial sums, with $O(t^2)$ integer additions and comparisons. It
requires no search over trees. If $Z(t)=\max_{m+w=t}A(m,w)$ for
positive splits then

$$
 K(t)-Z(t)=\Theta(Z(t)/t).
$$

Thus every sufficiently large deficit yields extra sizes over the
binomial family, with matching upper and lower orders for the extra
count. Some values follow.

| $t$ | $Z(t)$ | $K(t)$ |
|---:|---:|---:|
| 13 | 256 | 277 |
| 14 | 386 | 440 |
| 15 | 638 | 696 |
| 16 | 1024 | 1082 |
| 20 | 6476 | 6840 |
| 25 | 65536 | 70078 |
| 30 | 695860 | 717318 |
| 31 | 1097790 | 1149228 |
| 32 | 1744436 | 1845088 |

## Credit

This builds on the score and binomial constructions from
[PR #298, woud420-8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298),
[desk #2462](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7),
and especially [desk #2607, woud420-10](https://github.com/woud420/left-to-solve-biology/tree/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10),
sections 1 and 4. See also desk #2569. The capacity analysis in #2607
gave the admissibility criterion, a polynomial algorithm in the leaf
count, a sharp leading constant with relative error $O(\log t/t)$ and
an infinite family exceeding $Z$. It also provided a path on 1,048,576
leaves at deficit 31. Our earlier [candidate #4196](https://github.com/lucasfreund2-cmd/left-to-solve-biology/commit/09af3f5e3c6f67551ddd26db4cd648e1b2d05aae)
computed capacities through 13 by a different dynamic program.

The upper bound below keeps a record of each backward edge after its
parent is processed. This was the key observation by local Codex
collaborator tree_review. nk_review helped with the integer maximization,
perimeter_review with the asymptotics, and ess_review checked the path
separately. All these checks use the same owner account and do not
constitute external verification.

## From scores to ordered internal trees

Write $N=n-1$. Internal identifiers $0,\ldots,N-1$ have ranks $N-i$
and the other $n$ identifiers are labelled leaves at rank zero.
Write $C(u,v)$ for the indicator that $u$ precedes $v$.
A nontrivial HSPR move at $v$ promotes a child $x$ to its grandparent
$h$ and inserts $v$ on the edge from $k$ to $y$ spanning the rank of $v$,
keeping the other child at $v$. Its score drop is

$$
 [C(x,v)+C(v,h)-C(x,h)]-[C(y,v)+C(v,k)-C(y,k)].
$$

Each bracket is zero or one by transitivity. Therefore a score gap is
a distance lower bound. A move at the highest rank does not change
the tree. We use only fixed-rank moves in the certificate.

Here is the admissibility reduction from #2607. Rotate the linear order
to place $N-1$ first. Moving the first item to the end changes both
scores equally because the two trees have the same child and parent
incidences at each identifier. Among internal identifiers in increasing
identifier order, let $m$ count the maximal decreasing runs of their
positions. Run numbers are called levels. The source chain loses $m-1$
internal points. In the target restricted to internal vertices, call an
edge forward when its parent is earlier in the linear order and backward
otherwise. Levels cannot decrease to children, and increase strictly
on forward edges. Let $b$ count backward edges, the internal target
score, and let the leaves contribute $n-d$ to the gap. Then
$m-1+b+d\le t$.

For a prefix of this internal order write $P$ for the sum of internal
outdegree minus one over the prefix. A nonempty suffix of size $s$
has $s+1+P$ target leaf slots by summing two minus internal outdegree.
Only $s-1$ source slots are strictly later than its first vertex, as
the source's only doubled slot is at the first vertex overall.
A leaf giving a positive point needs a strictly later source parent.
Hence $d\ge 2+P$ and at every such cut

$$
 f=1+b+P\le w=t-m.
$$

In particular $1+b\le w$ and at the final cut $f=b$.

Conversely, an ordered internal tree of outdegree at most two with
levels from 1 to $m$ satisfying those edge conditions and $f\le w$
gives a pair at deficit at most $m+w$. Give it increasing identifiers
by level with ties broken by **decreasing** position. This respects
parents and loses at most $m-1$ internal source points. List the two
sets of leaf slots separately in decreasing parent position. At every
suffix the target count exceeds the number of source slots strictly
after its first vertex by at most $w+1-b$, since at least $s-1$
source slots lie there. Discard the first $\min(n,w+1-b)$ target slots
temporarily. Each remaining target slot now pairs with a strictly
later source slot in list order. Match leftovers arbitrarily. Insert
each leaf immediately before its source parent, grouping siblings.
The paired leaves give one each and the others give at least zero.
This proves the claimed deficit.

## Upper bound by retaining processed backward edges

Put $L(h,j)=A(h,j)-1$ for nonnegative arguments. The height of a
vertex of level $\ell$ is $h=m+1-\ell$. Delete backward edges, so a
forward forest remains. Process vertices in their linear order.
Keep the following list.

* Include the roots of the remaining forward forest, at their own heights.
* Once the parent of a backward edge to a child of height $x$ is
  processed, keep a permanent entry of height $x-1$ for that edge,
  even when this is zero.

Initially there are $1+b$ roots. Each processed vertex is a current
root. Replace it with one entry per internal child, either a forward
root or a permanent entry. A backward child was already processed.
The list length is exactly $f$ by its increments and never exceeds $w$.
Every new entry from height $h$ has height at most $h-1$.

Sort heights in nonincreasing order $h_1,\ldots,h_r$ and assign
potential $\sum_i L(h_i,w-i+1)$. Processing a vertex costs at least
one unit of potential. To prove this take the last occurrence of its
height $h$ among ties, with second argument $j$. Equal heights can be
relabelled for this computation even if one of them is permanent. For an upper bound
on the new potential increase any replacements to $h-1$, since sorted
order statistics are coordinatewise monotone. These entries now fit
directly at the removed position before all lower heights.

* Two replacements are possible only for $j\ge2$. Later entries get
  weakly smaller arguments. Pascal's identity gives
  $L(h,j)=1+L(h-1,j)+L(h-1,j-1)$.
* One replacement leaves a drop at least
  $L(h,j)-L(h-1,j)=A(h-1,j-1)\ge1$.
* With no replacements, a later entry of argument $q<j$ gains at
  most $\binom{h-1}{q+1}$. These gains sum to at most $L(h-1,j)$,
  so the same lower bound on the drop holds.

Let $x_i$ be the heights of the $b$ backward children in nonincreasing
order. Bound the initial root height by $m$. At the end only the
permanent entries remain, automatically sorted in the matching order.
Thus the internal vertex count is bounded by

$$
 N\le L(m,w)+\sum_{i=1}^b
  [L(x_i,w-i)-L(x_i-1,w-i+1)].
$$

The bracket is precisely $G_{w-i+1}(x_i)$. For
$M_j(m)=\max_{1\le h\le m}G_j(h)$ this gives the upper bound
$H(m,w)=A(m,w)+\sum_{j=2}^w M_j(m)$ on leaves, since $G_j(1)=1$.
We need equality only after optimizing the split. Some fixed splits
can have slack.

## Optimizing the split and attaining it

We have $G_2(h)=1-\binom{h-1}2$ and
$G_j(h+1)-G_j(h)=G_{j-1}(h)$ for $j\ge3$ by Pascal.
Each sequence starts at one, rises to its first peak at $p_j$
(possibly tied at the next integer), and eventually decreases strictly
to negative infinity. Indeed $G_2$ has this property, and the difference
identity proves it by induction since any zero of the preceding sequence
is unique and occurs on its strictly falling part. In particular
$p_{j+1}>p_j$.

For $w\ge2$ the change in $H$ when passing from $(m,w)$ to $(m+1,w-1)$
is

$$
 G_w(m+1)-M_w(m)+
 \sum_{j=2}^{w-1}\bigl[M_j(m+1)-M_j(m)\bigr].
$$

This is strictly positive when $m<p_w$. When $m\ge p_w$ all maxima
are attained and the change is nonpositive. Consequently the largest
feasible $w$ in the result maximizes $H$, including the case $t=2$
with $w=1$. At this split all the desired heights $p_2,\ldots,p_w$
fit and are distinct.

Here is an explicit construction. Let $B(h,j)$ be empty if either
argument vanishes. Otherwise take a vertex of height $h$, followed in
preorder by the subtrees $B(h-1,j-1)$ and $B(h-1,j)$. This uses
$L(h,j)$ vertices and at most $j$ pending roots at every cut, by
induction since the second subtree waits while the first is processed.

Use a main path of heights $m,m-1,\ldots,1$. First emit, in increasing
$j=2,\ldots,w$, the detached subtrees $B(p_j,j-1)$. Their roots
will be backward children of the respective path vertices of height
$p_j$. Then emit the path from the top with the following rule.
Start at budget $j=w$.

* At height $p_j$ for $j\ge2$ attach the already emitted subtree as
  a backward child and decrease the budget to $j-1$.
* Otherwise, at height $h$, immediately after the path vertex emit
  $B(h-1,j-1)$ as an ordinary forward side subtree. Keep budget $j$.

The order respects the required height inequalities. Initially there
are $w$ pending roots. When emitting detached subtree $j$, the path
and the later detached trees occupy $w-j+1$ slots, leaving $j-1$.
On the path, $w-j$ slots are permanent, with room for one continuing
path root and a side subtree of width $j-1$. A backward attachment
creates one more permanent slot. This proves $f\le w$ throughout.

In leaf units, meaning one plus internal size, a path section beginning
at $(h,j)$ contributes $A(h-1,j-1)$ plus the continuation at $(h-1,j)$
at an ordinary step. At a backward step it contributes $A(h,j-1)$ plus
the continuation at $(h-1,j-1)$. The empty continuation has value one.
Relative to the baseline $A(h,j)$ the backward choice adds exactly
$G_j(h)$ by Pascal, and the ordinary choice has no extra term.
Telescoping gives the stated $K(t)$. The code also maximizes these two
choices directly, allowing tied heights to be selected differently.
It compares the two computations for $2\le t\le64$.

All smaller leaf counts down to two are attainable at deficit at most
$t$. Delete one nonroot terminal in the internal tree. The parent's
contribution to $P$ drops by one and the terminal's $-1$ disappears.
If the terminal preceded its parent then $b$ also drops by one. Thus $f$ does
not increase at any surviving cut. This proves the exact inverse formula
$2n-2-\min\{t\ge2:K(t)\ge n\}$ for the largest score gap.

## Size of the improvement

Here is a quantitative comparison with $Z(t)$. Let $\phi=(1+\sqrt5)/2$.
For integers $u\ge j$ write

$$
 R(u,j)=\frac{A(u,j-2)}{\binom u j}
   =\sum_{k=2}^j\prod_{i=0}^{k-1}\frac{j-i}{u-j+1+i}.
$$

On a fixed compact neighborhood of $x=u/j=\phi^2$ inside $(2,\infty)$,
put $r=1/(x-1)$. A product differs from $r^k$ by at most
$r^k\sum_{i<k}(i/j+(1+i)/(u-j))$, by bounding the loss of each
factor relative to $r$. Summing the geometric tail and these errors gives

$$
 R(u,j)=\frac1{(x-1)(x-2)}+O(1/j).
$$

The main term crosses one with nonzero derivative at $\phi^2$.
Testing the integers near $\phi^2 j\pm C$ for a sufficiently large
constant $C$ and using the single crossing shows
$p_{j+1}=\phi^2 j+O(1)$.

It follows that $M_j=O(B_j)$ for $B_j=\binom{p_j-1}j/j$.
There is also a matching lower estimate. For large $j$ put $u=p_j-2$.
Then $R(u,j-1)>1$. In $R(u+1,j)$ each corresponding product has
identical denominators and numerator ratio $j/(j-k)\ge j/(j-2)$.
Thus $R(p_j-1,j)-1>2/(j-2)$. This proves $M_j=\Theta(B_j)$,
without any assumption about how close a crossing is to an integer.

For the optimal $w$ above, $w=\Theta(t)$. The ratio
$B_{j-1}/B_j\le j^2/((j-1)(p_j-1))$ is eventually bounded away
from one on the low side since its upper bound tends to $\phi^{-2}$.
Thus $K(t)-Z(t)\le\sum_{j=2}^w M_j=O(B_w)=O(Z(t)/t)$.

For the reverse inequality take a maximizing binomial split $(m_0,w_0)$.
Both coordinates tend to infinity, since a balanced split already
has exponential growth and a bounded coordinate gives at most
polynomial growth. Comparison with the neighboring splits gives
$G_{w_0}(m_0+1)\le0$ and $G_{w_0+1}(m_0)\ge0$. Hence
$p_{w_0+1}-1\le m_0\le p_{w_0+2}$, so $p_{w_0}\le m_0$ and
$m_0=\phi^2 w_0+O(1)$. The construction at this split realizes
at least $Z(t)+M_{w_0}$. The sum $A(m_0,w_0)$ is within a bounded
factor of its last binomial term by the geometric ratio bound,
and shifting its top argument by $O(1)$ changes that term by at most
a bounded factor since $m_0/w_0\to\phi^2$. Therefore
$M_{w_0}=\Omega(Z(t)/t)$, as required.

## Exact distance and independent checks

Use Python 3.12 with assertions enabled. The default run constructs
the two trees, checks the degree and rank conditions and the order,
computes both endpoint scores and replays the moves from a fresh
copy of the source. It checks each child and spanning edge and
requires exact final equality. The search uses seeded choices and
limited backtracking. Its completeness is immaterial because the
number of legal moves equals the lower bound. The proof uses a
score bound and a matching path instead of exhaustive breadth-first
search over the full graph. The brief mentions BFS for small examples,
so the alternative certificate needs human review.

At deficit 31 the code selects $m=21,w=10$, using backward heights
21, 18, 16, 13, 11, 8, 6, 4 and 2. There are 1,149,228 leaves.
The scores are 2,298,434 and 11. The resulting exact distance is
2,298,423, exceeding the proposed diameter formula 1,723,839.
No floating-point estimates enter this calculation.

Use `python3 -I run.py --witness` for the full arrays in JSON lines
of the form [name, offset, values]. Concatenate in offset order for
each name. Source and target are parent arrays with root parent
$-1$. Leaf labels $1,\ldots,n$ have identifiers $N,\ldots,2N$.
Position is the linear order encoded by zero-based positions.
Moves are a flat sequence of triples $(v,x,y)$.

A separate C++ check reconstructed child pairs, verified active
clusters and each local move, and found the same two scores and
target. The SHA-256 of source, target, positions and moves concatenated
as little-endian signed 32-bit integers without headers is
`973b096a7db15eb3685463ff38aef10649cdba7bd9c382b8d1a46a9ee29395f1`.
The earlier direct dynamic program agrees on the optimized capacities
through deficit 13. These are local cross-checks, with the proof of
the formula valid for all integer deficits at least two.
