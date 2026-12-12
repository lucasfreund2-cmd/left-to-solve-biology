# Uniform adjacent K = 1 on a ring

The interval in claim.json brackets the growth constant $\lambda$ between
consecutive multiples of $10^{-200}$. Its first digits are 0.5716677529049893535754.
This is the uniform warm-up. It improves the width in #226, and also gives
a three-dimensional Fredholm determinant, an exact recurrence for every
finite ring, and a signed three-mode approximation. No Gaussian or
uniform K = 2 bound is claimed here.

The operator and ring convention follow Durrett and Limic, *Rigorous results for
the NK model*, Ann. Probab. 31 (2003), [pp. 1717–1718 and §4](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf).
Related project work includes #22 and #226 on polynomial enclosures, #178
on the sixth-order ODE, #276 on finite-ring errors for Gaussian input,
and #341 on uniform K = 2. The code here was written independently.

## Exact enclosure used for the claim

Use $u=2x-1$ and probability measure $du/2$ on $[-1,1]$.
The kernel is $F_2(1+(u+v)/2)=1/2+(u+v)/2-(u+v)|u+v|/8$.
Consequently $(Tf)'''(u)=-f(-u)/4$ in the weak sense. The first three
derivatives of orders 0, 1, 2 at zero form a map $L$ whose three integration
weights are

$$1/2+v/2-v|v|/8,\qquad 1/2-|v|/4,\qquad -\operatorname{sgn}(v)/4.$$

The function `moment(i,k)` integrates weight $i$ times $v^k$ exactly by
parity. The image of $u^k$ has those three Taylor coefficients (divide
the last by 2) and one further coefficient
$-(-1)^k/[4(k+1)(k+2)(k+3)]$ at degree $k+3$.

Run `python3 -I run.py` with the standard library. The search uses 285
rounded, truncated power steps on degree 144 polynomials. **No accuracy
assumption about that search enters the bounds.** The final integer
polynomial $h$ is re-imaged exactly through degree 147 with a common
positive denominator. Put $B=10^{200}$ and $q=\lfloor B(Th)(0)/h(0)\rfloor$.
The code verifies strict positivity of

$$h,\qquad BTh-qh,\qquad (q+1)h-BTh$$

by checking that each constant term exceeds the sum of absolute values
of all other coefficients. This suffices everywhere on the closed interval.
The Rayleigh quotient is also recomputed exactly by integrating every
monomial in both products. It exceeds $q/B$, a lower bound by symmetry.
For the upper bound, positivity of the kernel gives
$|Tf|\le \|f/h\|_\infty Th$ for continuous $f$. Every nonzero eigenmode
is continuous, so $(q+1)/B$ is an upper bound on the spectral radius.
The integer tests and the projection-free image make this part independent
of the following determinant argument.

## A three by three Fredholm determinant

Write $Jf(u)=\int_0^u f(s)\,ds$, $Rf(u)=f(-u)$, $V=-J^3 R/4$,
and let the columns of $P$ be $1,u,u^2/2$. Taylor integration gives
$T=V+PL$. Both operators $V,T$ are trace class since $J$ is
Hilbert–Schmidt. Since $RJ=-JR$, $V^m$ is $4^{-m}J^{3m}R^m$ up
to sign. On each half-interval $J^a$ has operator norm at most $1/a!$
by the row and column integral bounds for its triangular kernel.
Thus $V$ is quasinilpotent and its Fredholm determinant equals 1.
Factoring $I-zT$ and using the finite-rank determinant identity gives

$$D(z)=\det(I-zT)=\det_{3}\left(I-z L(I-zV)^{-1}P\right).$$

This is an equality of entire functions, so the zeros give the reciprocals
of all nonzero eigenvalues with multiplicity. There are no extra boundary
solutions from squaring a reflection equation. In the basis $e_j=u^j/j!$,
$Ve_j=-(-1)^j e_{j+3}/4$. This is precisely the series used by
`entries`. For the determinant sign checks let $r=|z|$. In each entry
the absolute contribution at power $n+1$ is at most
$r^{n+1}/(4^n(3n)!)$ since all three weights have modulus at most one.
Starting at $n=26$ the ratio is checked below $1/2$. Twice the first
omitted majorant, $t$, bounds the entire tail of each entry. With $M$
the largest absolute truncated entry plus $t$, replacing the three
factors in each of six signed products one at a time costs at most
$18tM^2$. Both strict sign changes tested in the code survive that error.

## Finite rings and the first three modes

Given the resident table entries, different one-bit flips use disjoint
alternative entries, even when their windows overlap. Conditional
probabilities multiply around the ring. Integrating the cyclic product
and using symmetry of all configurations gives $2^N p_N$ expected peaks
for $N\ge2$, where $p_N=\operatorname{tr}(T^N)$. If $D(z)=\sum d_nz^n$,
the log derivative $-zD'/D$ gives the exact recurrence

$$p_n=-nd_n-\sum_{k=1}^{n-1} d_k p_{n-k}.$$

Here $p_1$ is only an auxiliary trace. Computing a coefficient through
degree $n$ needs just the first $n$ series terms, with no tail error.
The program computes through 26. For example the expected counts at
$N=2,3,4,5$ are $4/3,313/210,1066199/623700,7603355/3891888$.

The two sign changes enclose eigenvalues $-b$ and $c$, where

$$0.08014346640499975 < b < 0.08014346640499976,$$
$$0.00992059546529230 < c < 0.00992059546529231.$$

The total sum of squares is $1/3$ since $F_2(X+Y)$ is uniform for
independent uniform $X,Y$. Subtracting the three lower squared magnitudes
leaves less than $0.00282^2$. This identifies all three modes unambiguously,
including their simplicity. For every $N\ge2$,

$$0\le (-1)^N\left[2^Np_N-(2\lambda)^N-(-2b)^N-(2c)^N\right]\le 0.00564^N.$$

The magnitude follows by bounding the remaining $\ell^N$ norm by its
$\ell^2$ norm. For the sign, $T=-RTR+1\otimes 1$ is a positive rank-one
update of an operator unitarily equivalent to $-T$. If $a_i$ and $b_i$
are the decreasing positive eigenvalues and decreasing absolute negative
eigenvalues, padded by zeros, min–max interlacing gives
$a_i\ge b_i\ge a_{i+1}$. Removing $a_1,-b_1,a_2$ leaves pairs
$(-b_i,a_{i+1})$ for $i\ge2$, proving the odd sign as well as the even
one. The assertions concern this random model exclusively.
