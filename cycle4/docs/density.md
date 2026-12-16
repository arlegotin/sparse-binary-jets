# R3 · Exact relative density at fixed radius

For odd primes $p$, $M(p)$ is the least degree at eight terms for $+p^2$
with equal parity residue multisets modulo $p$, or $+\infty$ when absent.
We prove that the literal cap limit $F(r)$ for $M(p)\le rp$ exists and
is rational and computable for each nonnegative rational $r$.
[Transfer §1](transfer.md) supplies the word test. The scope includes
arbitrary choices of pairings and nonlinear construction methods.

## 1. Gap equations

Fix any pairing of equal residues. Write $O_i-E_i=p\delta_i$ and put
$M_i$ equal to the midpoint minus the fourth midpoint. These are integers.
The gaps are odd, nonzero and bounded in absolute value by $R=\lfloor r\rfloor$.
At raw sign $s$, expanding around the midpoints gives

$$
 \sum\delta_i=\sum\delta_i M_i=0,\qquad
 \tfrac12\sum\delta_i M_i^2=p(s-pN),\qquad
 N=\tfrac1{24}\sum\delta_i^3,\quad M_4=0 .
$$

Indeed the pair's cubic difference is three times the gap times the
squared midpoint plus one quarter the cubed gap. Subtracting a common
midpoint does not affect the sum. The identity
$\sum\delta_i^3=-3(\delta_1+\delta_2)(\delta_1+\delta_3)(\delta_2+\delta_3)$
makes $N$ integral. If an odd prime $q$ divides two gaps, the other two
are opposite modulo $q$. Either both vanish or their midpoints agree
modulo $q$. Thus the left side vanishes there, and so does $N$ by the
factored formula, including at 3. This forces $p=q$. At fixed radius
the exceptions lie among $p\le R$.

## 2. Nonsquare product

Eliminating $M_3$ leaves the binary form for $\sum\delta_i M_i^2$
with diagonal $\delta_i+\delta_i^2/\delta_3$ for $i=1,2$ and
off-diagonal $\delta_1\delta_2/\delta_3$. Its determinant is
$-\Delta/\delta_3^2$ with $\Delta=\prod\delta_i$. If $\Delta$ is
nonsquare, $N\ne0$, since opposite pairs give square product.
There is a reduced progression of odd primes $q\nmid 2\Delta N$
with $(\Delta/q)=-1$. For example select a nonresidue at one odd
prime of odd valuation, 1 at the others and 1 modulo 8, using
quadratic reciprocity. If the only squarefree sign is $-1$ use
$3\bmod4$. Avoid finitely many primes. In fact $\Delta\equiv1\bmod4$
from the odd gaps summing to zero, which precludes that last case.

At such $q$ the form is anisotropic. A nonzero null vector would
make its negative determinant a square, by completing the square
(or by a basis change beginning with that vector). Hence divisibility
of its value by $q$ forces both variables to vanish modulo $q$,
so the value vanishes modulo $q^2$. Of the reduced classes modulo
$q^2$, precisely $q-1$ give valuation one for $s-pN$, the lifts of
its unique unit root except the exact lift. These forbid the pattern
and sign. With finitely many such $q$ the surviving prime fraction is
at most $\prod_q(1-1/q)$ by CRT and the fixed progression theorem.
Increasing the finite list drives this to zero by reciprocal divergence.
There are only finitely many patterns and signs. This proof includes
input-dependent choices among them.

## 3. Split classification

Away from the finite exceptions, a square product forces two positive
and two negative gaps, individually signed squares by pairwise
coprimality. Up to permutation and simultaneous sign change,

$$
 \delta=(A^2,B^2,-C^2,-D^2),\quad A^2+B^2=C^2+D^2=2n.
$$

Negating gaps swaps the quartets followed by an odd translation,
changing raw cubic sign. A later minimal shift with the correct parity
recovers degree at most the initial degree. Equal roots must be ones,
which by the equal sums and coprimality forces all four ones. Otherwise
$A<C<D<B$. The roots are odd and $B^2\le R$. None is divisible by 3
or 5, since one zero square would require a nonzero square to equal
a sum of two nonzero squares in that field. Write

$$
 F_0=ABCD,\quad H=2F_0,\quad
 N=n(C^2-A^2)(B^2-C^2)/4.
$$

The formula follows by summing the signed sixth powers. We have
$(n,2F_0)=1$ by oddness of $n$ and the two square sums.
The differences of odd squares give $2\mid N$, and both differences
are divisible by 3. Modulo 5 the three unordered pairs of nonzero
squares have distinct sums. Thus $C^2$ agrees with $A^2$ or $B^2$
there. Consequently $90\mid N$.

Parity gives $M_i\equiv p(\delta_i-\delta_4)/2\bmod 2$.
Put $M=(z+2x,z,2y,0)$ with $z$ odd. Then

$$
 nz=C^2y-A^2x,\quad P=ABx-CDy,\quad Q=ABx+CDy,\quad
 PQ/n=p(s-pN).
$$

The last equality follows by substituting $z$ into the half second
moment. Since $x,y$ have opposite parity, $P,Q$ are odd. Use

$$
 2BDnz=(BC-AD)Q-(BC+AD)P,\qquad
 (BC-AD)(BC+AD)=2n(C^2-A^2).
$$

No prime of $n$ divides both factors on the left of the second identity.
Thus $u=(n,BC-AD)$ and $v=(n,BC+AD)$, using parentheses for gcd,
satisfy $uv=n$, including repeated prime powers. The first identity
forces $u\mid P$ and $v\mid Q$. Write $L=P/u$, $K=Q/v$. Then

$$
 LK=p(s-pN),\qquad K\equiv\alpha L\bmod H,\qquad
 v\alpha\equiv-u\bmod AB,\quad v\alpha\equiv u\bmod CD
$$

with the unique odd unit $\alpha$ given by CRT. Indeed $Q+P=2ABx$
and $Q-P=2CDy$.

If all roots are one, $N=0$ and $M=(K,-L,K-L,0)$.
One of $|K|,|L|$ equals $p$. Pair 1 or 2 then has midpoint distance $p$
from pair 4 with opposite gap, forcing equality within the even or
odd positions. This never gives a word.

## 4. A finite list in both directions

For every other tuple $N>0$. Exactly one factor has valuation one at
$p$. Since midpoint differences are at most the span, $|x|,|y|\le rp/2$.
Also $AB,CD\le B(B-2)\le R-1$. Thus
$|L|,|K|\le r(R-1)p<R^2p$. Even at a fractional cap it suffices to
enumerate odd $1\le w\le R^2$. Try both $s=\pm1$ and both $h=\pm1$.

* Assign $L=hpw,\ K=h(s-pN)/w$ and put $\beta=\alpha$.
* Or exchange $L,K$ and put $\beta=\alpha^{-1}\bmod H$.

In either case the necessary and sufficient arithmetic condition is

$$
 p(N+\beta w^2)\equiv s\bmod Hw .
$$

This follows by multiplying the factor congruence by $w$ with the
modulus also multiplied by $w$. The reverse implication first gives
divisibility by $w$. Keep cases with $(w,H)>1$. Only a nonunit
coefficient $N+\beta w^2$ modulo $Hw$ makes the congruence impossible.

Conversely, from any of these reduced classes reconstruct

$$
 x=(uL+vK)/(2AB),\quad y=(vK-uL)/(2CD),\quad z=(C^2y-A^2x)/n.
$$

The first two divisions follow from parity and the congruence.
For the third use the $2BDnz$ identity with $P=uL,Q=vK$.
Both terms there are divisible by $n$ and $(2BD,n)=1$.
Odd $Q$ forces opposite parities for $x,y$, hence $z$ odd.
The even and odd quartets are
$E_i=M_i-p(\delta_i+1)/2,\ O_i=E_i+p\delta_i$.
The midpoint expansion now runs backwards, giving the required
moments. The choice of common midpoint $-p/2$ differs from any
other parity-correct choice by an even integer. Thus one loses
no smaller solution by normalizing the shift.

## 5. Exact offsets and measure

Take the least positive class $a\bmod m$, $m=Hw$, and $p=a+mk$.
Positions are integral affine lines with even steps since the parity
is fixed for all $k$. Identical lines invalidate a row. Other
collisions and changes of order occur at finitely many inputs.
For lexicographic extreme lines $(l,b),(g,c)$ in slope-constant order
the eventual normalized degree for the positive target is

$$
 (g-l)k+c-b+((b+\mathbf1_{s<0})\bmod2).
$$

Use $\mathbf1_{s>0}$ for a negative target. To pass the literal
cap the slope-constant pair must be lexicographically at most
$(rm,ra)$. A safe stabilization index is the maximum of zero and
$1+\lfloor|\Delta b/\Delta l|\rfloor$ over unequal slopes,
also including the degree versus cap comparison with unequal slopes.
This applies to each split row only. Nonsplit exceptional hits
can be infinite. The production prefilter uses the slope span
alone, clearing $2F_0nw$ and dropping the constant terms. Reversing
$h$ negates and exchanges paired endpoints up to translation, hence
preserves this span. The checker solves for each class before computing
slopes from actual positions. It checks reconstructed words again
beyond all crossings.

The union of the accepted classes agrees with the success set up to
relative density zero by `1–4. Deduplicate. Compatible residues must
agree pairwise modulo the gcd of their moduli, sufficient by CRT on
each prime power. Each nonempty intersection then has prime mass
$1/\varphi(\operatorname{lcm} m_i)$. Merged inclusion-exclusion
therefore gives an exact rational answer. Independently, invert all
residues and branch on prime powers, weighting the nested or disjoint
conditions by their unit fractions. Both computations handle overlaps
including several pairings for one word. The number of intersections
can be exponential. The initial loops use at most $O(R^{3/2})$ root
trials and $O(R^2)$ auxiliary trials per tuple. An interrupted or
resource-limited calculation supplies no density.

## 6. The first positive mass

For $B\le13$ the only eligible quadruple is $(1,13,7,11)$, by the
finite equal-sum check. Equivalently test $C=3,5,7,9,11$ and
$C<D<B\le13$ after removing multiples of 3 or 5. Here
$(u,v,N,H,\alpha)=(5,17,122400,2002,1341)$.
A pair of midpoints at distance $d$ with endpoint separations
$ip,jp$ forces span at least $d+(i+j)p/2$. Apply this to pairs
2 and 4, then 2 and 3. The distances are $|z|$ and $|2y-z|$.
Substitute §4, divide by $p$ and pass to the limit. The two lower
bounds in the ordinary orientation are

$$
 145+(3w+979200/w)/143,\qquad
 109+(4w+1836000/w)/91 .
$$

For the swapped orientation they are

$$
 145+(8w+367200/w)/143,\qquad
 109+(15w+489600/w)/91 .
$$

Both ordinary expressions equal 169 at 600. The second decreases
up to 599 and the first increases from 601, by differentiation.
In the swapped pair both equal 169 at 204, the first decreases
through 203 and the second increases from 205. The four respective
endpoint bounds at $599,601,203,205$ are

$$
 9212685/54509,\quad 14524538/85943,\quad
 446007/2639,\quad 630674/3731 .
$$

Only ordinary 601 can attain the least slope $r_*=14524538/85943$.
This analysis covers every smaller radius since $B<14$ there.
The two residues modulo 1203202 are 690057 and 513145.
The four exact offsets from §5 in order $h=+1,-1$ are
$(-8,85935)/85943$ and $(85951,8)/85943$ respectively.
Thus one class qualifies at equality. Its witness for $p=3096461$
has degree 523308070. Its even degree also permits reflection with
no added position, so reversing the target sign need not exchange
the two qualifying classes.

| Positive literal cap | Classes | $F(r)$ |
|---|---:|---:|
| 169 or $r_*-10^{-12}$ | 0 | 0 |
| $r_*$ | 1 | $1/432000$ |
| $r_*+10^{-12}$ or $84501/500$ | 2 | $1/216000$ |
| 170 or 171 | 60 | $31045022604352326424553939/184723550753999087593867104000$ |

At 170, 120 oriented rows give 60 classes. The swapped rows use
$w=161,163,179$. [All oriented records](../results/caps.json)
include the exact offsets and stabilization bounds. This is a
density statement. Small primes such as 3 can have actual matches
below the first positive-density threshold.

## 7. The limiting law

On any bounded interval, use the enumeration for an integer radius
strictly above it. Up to a set of prime density zero all candidates
in that interval are among finitely many affine rows. Partition primes
by the combined modulus. On each reduced class the least limiting
slope of its valid rows governs the limit within the interval, with
no such row interpreted as outside the interval. Any smaller competing
degree in the interval would belong to the same finite analysis or
the density-zero exception. Hence at every continuity point the
proportions converge to the mass of classes with slope at most that
point. Enlarging the auxiliary radius gives consistent values, as a
strictly smaller slope eventually passes the larger cap. At an endpoint
use a slightly larger radius to obtain the right limit. The bound
$w\le\lfloor r\rfloor^2$ also holds for slopes at most $r$ by taking a
sufficiently small positive increment with unchanged floor.

Tightness by [R2](transfer.md) gives total mass one. Thus the weak
limit has discrete locally finite rational support, rational masses
and, by [R4](barrier.md), unbounded support. Its right-continuous
CDF at $r_*$ is $1/216000$, including both classes. The literal
$F(r_*)$ is half as large. Offsets matter to the exact inequality
even when they disappear in the limit of ratios.
