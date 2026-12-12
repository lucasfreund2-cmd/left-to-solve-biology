# Exact ranked-tree distances at four caterpillar score thresholds

The primary interval [539,539] is the **distance of one labelled 277-leaf
pair**. It is a lower bound for the diameter. I make no claim of an exact
diameter at any size in this table.

| Deficit t | Leaves n | Source score | Target score | HSPR distance | Proposed diameter formula |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 72 | 137 | 5 | 132 | 105 |
| 11 | 114 | 220 | 5 | 215 | 168 |
| 12 | 178 | 347 | 5 | 342 | 264 |
| 13 | 277 | 545 | 6 | 539 | 412 |

Each row attains the largest possible number of leaves for the
caterpillar ascent-score method at that deficit. The computation extends
the exact capacity table in desk candidate #2607 from t=10 to t=13 and
exhibits explicit paths attaining the score bounds. The table concerns
particular extremal scores. Earlier work already refuted the proposed
diameter formula and gave much larger individual examples.

## Context and credit

This uses the score method and the characterization of admissible orders
in [woud420-10, desk #2607, sections 1 and 4](https://github.com/woud420/left-to-solve-biology/tree/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10).
The earlier binomial construction in [PR #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298)
and desk #2462 gives maxima 64, 99, 163 and 256 at these budgets.
The new examples exceed those thresholds by 8, 15, 15 and 21 leaves.
The capacity 72 itself was already computed in #2607. Here we provide
matching paths for all four pairs, and compute the three further capacities
using a dynamic program that merges possible final backward-edge budgets
and prunes dominated level choices. See also desk #2569 and PRs
[#57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57)
and [#296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296)
for earlier finite results. Code and witness search by @lucasfreund2-cmd
using Codex (gpt-6). No earlier programs are needed for replay.

## Witness format and exact distances

Use Python 3.12 with assertions enabled. The default run checks the paths,
scores and upper bounds on the capacities. To obtain the complete trees,
orders and paths use `python3 -I run.py --witness`. Each row gives
`[t,n,[source,target,position,path]]`. Put $N=n-1$. Internal identifiers
are $0,\ldots,N-1$ with ranks $N-i$ for identifier $i$. Leaves are
$N,\ldots,2N$, all at rank zero. Each tree is a parent array with
entry $-1$ at the root and two children per internal vertex. Every
parent has higher rank than its child.

The position array defines a linear order. Write $C(a,b)$ for the
indicator that $a$ precedes $b$, and score a tree by the sum of
$C(\text{child},\text{parent})$ over its edges. For a move $(v,x,y)$
we have a child $x$ of $v$, parent $h$ of $v$ and parent $k$ of $y$
with $k<v<y$ in identifier order. The other child of $v$ is pruned and
regrafted onto the edge above $y$. This is an edge spanning the rank
of $v$ and hence outside its subtree. Suppressing and reinserting $v$
changes the parents of $x,v,y$ to $h,k,v$. The score drop is

$$
[C(x,v)+C(v,h)-C(x,h)]-[C(y,v)+C(v,k)-C(y,k)].
$$

Each bracket is zero or one by transitivity, so each move drops the score
by at most one. This proves a distance lower bound on every possible path.
The replay verifies the ranks, parents, binary condition and unit score
drop at every step and equality with the target at the end. This supplies
the matching upper bound.

The HSPR conclusion uses only the fixed-rank moves in the problem.
It also gives the same distances in the RSPR convention of
[Collienne, Whidden and Gavryushkin, Theorems 2 and 10](https://doi.org/10.1007/s11538-023-01244-2).
Their shortest-path ordering theorem lets all rank swaps occur first.
Every source here has a chain of internal vertices, so consecutive
internal ranks are adjacent and no initial rank swap is possible.

## Why these are capacity thresholds

Let $K(t)$ be the largest leaf count admitting a source whose internal
vertices form a chain, a target and an order such that the score gap
is at least $2n-2-t$. The witness rows give lower bounds. To check the
opposite direction we need only necessary conditions, which we derive
here for clarity.

Rotate the linear order until the lowest internal rank comes first.
Moving the first item to the end changes both scores by the same amount
since that identifier has the same indegree and outdegree in both trees.
Let $m$ count the maximal decreasing runs of the positions of internal
identifiers read from 0 to $N-1$. These give levels $1,\ldots,m$.
The source loses $m-1$ internal points. Retain the internal vertices of
the target, calling the resulting tree $T$. On a forward edge the parent
occurs earlier in the order. The level must strictly increase since a
parent's identifier is smaller. On a backward edge the level cannot
decrease. Let $b$ count backward edges, exactly the internal target score.

If the leaves contribute $n-d$ to the gap, then $m-1+b+d\le t$.
Before any nonempty suffix of the internal order, let $P$ sum internal
outdegree minus one over the prefix. A suffix of size $s$ has $s+1+P$
target slots for leaves, by summing two minus internal outdegree.
Only $s-1$ source slots occur strictly after the suffix's first vertex,
since the only doubled source slot is at the very first vertex. A leaf
giving a positive point needs its source parent strictly later than
its target parent. Hence $d\ge 2+P$ and

$$ f=1+b+P\le w=t-m. $$

At the empty prefix this implies $w\ge1$ and $0\le b\le w-1$.

### Fast exclusion of small cases

Delete backward edges. The remaining forest is parent-first with at
most $m$ vertices on any root path. At any cut, $f$ counts the roots in
the remaining forest plus the number of backward edges whose parents
are in the prefix. This follows by checking the initial value and the
change at each vertex. A parent-first tree with path bound $m$ and
at most $i$ roots in each suffix has at most
$L(m,i)=\sum_{j=1}^i\binom mj$ vertices. Both zero cases are immediate.
For two children the first completed subtree has budget $i-1$, since
the second is still unfinished. The second has budget $i$. The recurrence
$1+L(m-1,i-1)+L(m-1,i)=L(m,i)$ also bounds the unary case.
Ordering the components by completion applies the same argument to the
forest. Thus $n\le 1+\sum_{i=1}^w L(m,i)$. The program skips a split
only if this alone suffices.

### Dynamic program and dominance

Process vertices in their auxiliary order. The sorted tuples $F,B$ list
levels of emitted parents awaiting forward children (one entry per edge)
and emitted children awaiting backward parents. Let $c$ count backward
edges already announced, and $r$ be one if the root has appeared.
Counting internal edges of the prefix gives $P=|F|-|B|-r$.
Instead of fixing $b$ before the search, maintain the cap

$$ u=\min_{\text{cuts so far}}(w-1-|F|+|B|+r). $$

The search starts with $u=w-1$. A transition is kept only if the new
$c$ is at most the updated cap. Any valid tree passes these tests because
its final $b$ lies between them. The last cut has $f=b$, so including
it is harmless.

The parent decision is to emit the root once, discharge a forward edge,
or announce a new backward edge. Use up to two old eligible $B$ entries
as children and reserve up to the remaining number of slots for forward
children. A vertex at level $m$ has no forward children. Three reductions
preserve every achievable length.

* The root may use level one. For a forward child of a parent at level
  $p$ use $p+1$. Lowering either level only relaxes all child conditions.
  For a backward child search every level because a higher level also
  helps its future parent.
* To take $x$ eligible entries of $B$ use the smallest $x$ levels at
  least the current level. Swapping the future assignment of a smaller
  entry with a larger entry preserves eligibility. Entries at the same
  level are interchangeable.
* The past cap carries all constraints on the final count. At acceptance
  the tuples are empty, the root exists, and the final $c$ itself
  satisfies every cut. No earlier choice of that number is needed.

Both counters are nondecreasing. With them fixed, $|B|$ cannot increase.
If it stays fixed, a forward entry is consumed and replaced by at most
two entries at higher levels, decreasing $\sum_{p\in F}3^{m-p}$.
Hence memoized recursion terminates. Every partial construction is
a forest after deleting announced backward edges, with at most $w$
components and depth at most $m$. In particular no path has a million
vertices for the tested budgets, so the negative sentinel cannot beat a
valid acceptance.

The maximum computed internal length plus one bounds the number of
leaves. The full search and the displayed witnesses give equality.
This upper bound is specific to the score method with a chain source.
It puts no ceiling on arbitrary HSPR distances.

## Independent checks during development

A separate C++ dynamic program fixed the final number of backward edges
beforehand, tried all levels and every eligible choice of zero, one or
two previously emitted backward children, and stored multiplicities as
packed integers. For each of the 42 splits with $10\le t\le13$ it matched
a full Python search before the fast exclusions. A second path replay
used child sets and built the active clusters from the leaves upwards
after every step. Finally, an exhaustive small-tree test generated ranked
trees by joining pairs of active clusters. Breadth-first searches from
one representative per internal shape gave diameters 1, 3, 4, 6, 7 for
three through seven leaves, matching the published small-size formula.
These development checks are separate from the certificate.

