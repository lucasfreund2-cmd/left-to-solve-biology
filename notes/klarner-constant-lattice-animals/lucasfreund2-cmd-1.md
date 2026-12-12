# Turning a margin per seam run into a growth bound

This is a research note for review. It proves an unconditional perimeter
estimate for square-lattice animals and a **conditional** refinement of
the [sixteen-row calculation by @woud420, desk #3485](https://github.com/woud420/left-to-solve-biology/tree/8858c704f57949766fb3a4952b67b0a9677c143f/evidence/klarner-constant-lattice-animals/woud420-10).
With the uniform ratio at most $993/1000$ reported there, the argument
below gives $\lambda < 4.168152$ instead of $4.169$. This is a deduction
from specified strip inequalities. It does not independently certify them.

The idea is to charge for each **run**, separately from every site. A large
edge perimeter then provides many charges. For animals with small edge
perimeter a pair of one-dimensional probability measures suffices.

## 1. Boundary geometry

Use fixed animals, i.e. nonempty edge-connected cell sets up to translation.
Let $n$ be the area, $P$ the number of exposed unit edges (including holes),
$B$ the set of empty cells sharing an edge with the animal, $v=|B|$, and
$E$ the number of unordered nearest-neighbor pairs within $B$. I claim

$$ E\ \ge\ P-4-4(P-v). \tag{1} $$

Count lattice corners by the four incident cells. Write $c_1,c_3$ for
counts with one or three occupied cells, $s$ for two side-adjacent cells,
and $d$ for two diagonally opposite cells. Then

$$ P=c_1+c_3+s+2d,\qquad c_1-c_3-2d\le 4. $$

The first identity counts endpoints of exposed edges. For the second,
regard the closed union as a connected planar cell complex. At each
vertex count one, subtract half the incident edges in the complex and
add a quarter of the incident occupied squares. Four times the sum is
$c_1-c_3-2d$ and equals four times the Euler characteristic, at most
four. Thus $s\ge P-4-2(c_3+2d)$.

Each straight corner counted by $s$ supplies one edge in $B$. Such an
edge can be counted twice, if both flanks of the edge are occupied on
both sides. At a cell $x\in B$, let $k$ count its occupied neighbors,
$t$ the perpendicular pairs among them and $o$ the opposite pairs.
Then $\sum_x t=c_3+2d$. An opposite pair at $x$ supports at most two
doubly counted edges incident at $x$, and each such edge has two endpoints.
Consequently $E\ge s-\sum_x o$. The possibilities for $(k,t,o)$ are
$(1,0,0),(2,1,0),(2,0,1),(3,2,1),(4,4,2)$. In each case
$2t+o\le 4(k-1)$. Summing gives (1), since $\sum_x k=P$.

## 2. A convergent series with an edge-perimeter weight

Put $a=17/25$, $h=2a$, $f=2(1-a)$ and $C=2/(h^{1/4}f^{1/2})>1$. Then

$$ \sum_A a^{n(A)}C^{-P(A)}\le h^2. \tag{2} $$

Choose the translate with lexicographically least cell at the origin.
On each horizontal row use an independent stationary binary Markov chain
with uniform marginals and probability $a$ of retaining the last bit.
Let $p_H(A)$ be the probability of ones on $A$ and zeros on $B$.
The origin cluster is then exactly $A$, so these events for different
animals are disjoint. Define $p_V$ by using independent columns instead.

For successive specified bits at distance $j$, the conditional probability
is $(1\pm(2a-1)^j)/2$, with plus for equal bits. A gap of more than
one can only separate zeros, since every neighbor of an occupied cell is
specified. Therefore, relative to independent fair bits, we can ignore
all such gap factors in a lower bound. Adjacent equal bits give factor
$h$ and unequal bits give $f$. Across the two orientations there are
$2n-P/2$ occupied pairs, $E$ empty pairs and $P$ mixed pairs. It follows that

$$
\sqrt{p_H(A)p_V(A)}
\ge 2^{-n-v}h^{n-P/4+E/2}f^{P/2}
\ge h^{-2}a^n C^{-P}(2/h^2)^{P-v}.
$$

The last step uses (1). Since $h^2<2$ and $P\ge v$, summation and
Cauchy–Schwarz give (2). In particular the subfamily with $25P\le31n$
has upper exponential growth at most $C^{31/25}/a < 4.165$ independently
of any strip calculation.

## 3. Pricing each seam run

Here are the exact hypotheses used from sections 1–6 of #3485, which
extends #3383 and #3289. Use its injective decomposition, its finite
unmarked root sum, the same end restrictions, and its marked extension
inequalities **with a uniform slack factor** $q=993/1000$:

$$ b^\ell H(\ell,c,r)\le q X(\ell,c,r) $$

for all lengths and end codes. This stronger check matters. The pinned
program prints its largest exact ratio but its built-in assertion only
tests against one. To verify the numerical hypothesis compare that printed
fraction to $993/1000$ by cross multiplication. See the recorded checks
in section 6 of #3485 and independent review #4113. Floating-point estimates
in that review are not used in the proof.

For any fixed placement multiply its weight by $q^{-1}$ for every horizontal
occupied run on a seam. Each such maximal run generates exactly one
nonroot call. It is first visited in full, then distinguished across the
seam, and cannot be visited as new again. In the depth induction in §3 of
#3485 this changes only the payment at a marked call, from $b^\ell$ to
$q^{-1}b^\ell$. The displayed inequality still closes the induction
with the same prices. The root has no distinguished run. Thus the sum
of the modified weights remains finite.

Let $D=15$, $J=b\prod_{i=1}^{14} z_i$ for the site weights of #3485.
Across the fifteen vertical phases every site contributes each row price
once and each horizontal run lies on a seam once. Do the same for the
transposed animal. Horizontal and vertical run counts add to $P/2$,
since every run contributes two exposed end edges. The geometric mean
over the $2D$ choices is

$$ J^{n/D}q^{-P/(4D)}. $$

Indeed each orientation contributes $J^n$ before the run factors. For
each fixed phase the strip encoding bounds the whole sum, and transposition
is a bijection. The arithmetic-geometric mean inequality therefore gives

$$ \sum_A J^{n(A)/D}q^{-P(A)/(4D)}<\infty. \tag{3} $$

In particular no uniform estimate on individual run lengths is needed.

## 4. Combining the bounds

For any positive threshold $\rho$, split according to $P\le\rho n$
or $P>\rho n$. Equations (2) and (3) give

$$
\lambda\le\max\{C^\rho/a,\ J^{-1/D}q^{\rho/(4D)}\}.
$$

For $\rho=31/25$ both terms are strictly below $U=4.168152$.
For the second comparison, raising to power 1500 gives
$U^{1500}J^{100}>q^{31}$. The first needs only power 100.
The same reasoning applies to other widths and other uniform margins.

## 5. Reproduction and scope

The standard-library code below checks the rational comparisons and
independently tests the probability estimate on all fixed animals of
area at most nine, evaluating the actual gapped Markov probabilities.
Run with Python 3.12 and assertions enabled. A second development test
enumerated all nonempty subsets of a 5 by 4 box and used bit shifts and
flood fill. Among 116,166 connected subsets, 766 met the low-perimeter
cutoff. All satisfied (1) and the two-axis run identity.

The finite checks do not replace the proofs above or the long strip
verification. This note claims no new standalone machine-certified
interval. Author @lucasfreund2-cmd using Codex (gpt-6). Uses desk #3485,
#3490, #4113 and #4117. The earlier strip calculations and their reviews
belong to their respective authors.

```python
from fractions import Fraction as F
from math import prod
from collections import Counter
if not __debug__:
    raise RuntimeError("Enable assertions")
a = F(17,25)
C4 = 16/((2*a)*(2-2*a)**2)
assert (2*a)**2 < 2 and C4 > 1
J = F(266450,10**6)*prod(F(x,10**6)**2 for x in
    (213100,233800,240500,243700,245300,245900,246200))
U = F(4168152,10**6)
assert (a * U)**100 > C4**31
assert U**1500 * J**100 > F(993,1000)**31
assert (a*F(4165,1000))**100 > C4**31
print("Both rational comparisons passed. Strip ratio <= 993/1000 is a hypothesis.")

D = ((1,0), (0,1), (-1,0), (0,-1))
def around(x,y):
    return {(x+i,y+j) for i,j in D}
def canonical(S):
    x,y = min(S)
    return tuple(sorted((u-x,v-y) for u,v in S))
def mass(A,B):
    rows = {}
    for x,y in A|B:
        rows.setdefault(y, []).append(x)
    w = F(1)
    for y,xs in rows.items():
        w *= F(1,2)
        xs.sort()
        for i,j in zip(xs,xs[1:]):
            equal = ((i,y) in A) == ((j,y) in A)
            corr = (2*a-1)**(j-i)
            w *= (1+corr if equal else 1-corr)/2
    return w
def flip(S):
    return {(y,x) for x,y in S}

shapes = {((0,0),)}
for n,expected in enumerate((1,2,6,19,63,216,760,2725,9910),1):
    assert len(shapes) == expected
    following = set()
    edges = Counter()
    for shape in shapes:
        A = set(shape)
        nbr = Counter(z for p in A for z in around(*p) if z not in A)
        B = set(nbr)
        P = sum(nbr.values())
        E = sum(len(around(*q)&B) for q in B)//2
        assert E >= P-4-4*(P-len(B))
        R = sum((x-1,y) not in A for x,y in A)
        S = sum((x,y-1) not in A for x,y in A)
        assert P == 2*(R+S)
        w = mass(A,B)*mass(flip(A),flip(B))
        assert w*w*(2*a)**8*C4**P >= a**(4*n)
        edges[P] += 1
        if n<9:
            following.update(canonical(A|{z}) for z in B)
    print(n, len(shapes), sum(m for p,m in edges.items() if 25*p<=31*n))
    shapes = following
```
