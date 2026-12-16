# Minimum degree without a weight cap

**L1–L4.** For fixed integer r≥1 and $M=|m|\to\infty$ the minimum
degree of a binary word of jet $(0^r,m)$ satisfies
$$D_r(m)=T+O_r(T^{r/(r+1)}),\qquad T=(2\cdot4^r r! M)^{1/(r+1)}.$$
In particular $T=(64M)^{1/3}$ at r=2 and $(768M)^{1/4}$ at r=3.
L5 gives an exact r=1 algorithm and explicit additive bounds.
These arguments depend only on D1. No optimal weight at order three
or higher is needed.

## L1. Short repairs with no sharp constant assumed

For order j≥1, multiply the j factors with steps $(2N+1)3^i$,
$0\le i<j$, by $\sum_{\ell=0}^{N-1} X^{2\ell}$. The distinct
ternary subset sums differ by at least 2N+1 after scaling. Thus the
offset copies cannot collide, and the length is $O_j(N)$. Its top
coefficient is $c_N=N(2N+1)^j3^{j(j-1)/2}$. Repeatedly take the
largest N with $c_N\le|a|$ and subtract the correctly signed contribution.
Since $c_{N+1}/c_N\le2^{j+1}$, the remaining magnitude shrinks by a
factor at most $1-2^{-(j+1)}$. Each block costs $O_j(|a|^{1/(j+1)})$
at the current magnitude, including one possible gap to set parity.
Summing the geometric series and using D1 on the finite remainder
$|a|<c_1$ proves a length $O_j(1+|a|^{1/(j+1)})$. For j=0 use constant
positions, and for zero do nothing.

## L2. The extremal polynomial

Let $U_0=1,U_1=2x,U_{j+1}=2xU_j-U_{j-1}$. Then
$p(t)=4^{-r}U_r(2t-1)$ is monic, since the leading coefficient of
$U_r$ is $2^r$. Its value under $t=(1+\cos\theta)/2$ is
$4^{-r}\sin((r+1)\theta)/\sin\theta$ by the sine addition formula.
Thus $\int_0^1|p|=4^{-r}$ by integrating the absolute sine.
For j<r, $\sin\theta(1+\cos\theta)^j$ is a linear combination of
sines of orders 1 through j+1 by product to sum. The square wave
$\operatorname{sgn}\sin((r+1)\theta)$ is orthogonal to these.
Indeed over a full circle, translation by its period multiplies
each such complex Fourier integral by a nontrivial root of unity.
The sine product is even about zero, so the half-circle integral
also vanishes. Hence
$$\int_0^1 t^j\operatorname{sgn}p(t)\,dt=0\quad(j<r),\qquad
\int_0^1 t^r\operatorname{sgn}p(t)\,dt=4^{-r},$$
the last by subtracting lower terms of p. Equivalently p minimizes
the integral of absolute value among monic degree-r polynomials
by testing each against this sign.

## L3. Binary lower bound

The falling factorial $(k)_j=k(k-1)\cdots(k-j+1)$ is monic of degree j.
In particular $(k)_j=\sum_{i=0}^j s(j,i)k^i$ where
$s(0,0)=1,\ s(j+1,i)=s(j,i-1)-j s(j,i)$ with missing entries zero.
Because $j!J_j=\sum_{S}(-1)^{k-j}(k)_j$, triangular inversion gives
vanishing of every lower alternating power sum. For nonzero m
$$r!m=D^r\sum_{k\in S}(-1)^{k-r}p(k/D).$$
On each interval of constant sign only one parity contributes
positively in the desired direction. On a fixed parity the sum of
smooth bounded f on an interval is $D/2$ times its integral plus
$O_r(1)$ for these fixed polynomials. This follows by bounding each
cell's oscillation by its length times a derivative bound, with two
partial end cells. There are at most r+1 intervals. Consequently
$$r!M\le D^{r+1}/(2\cdot4^r)+O_r(D^r).$$
Increasing D by a constant absorbs the error after taking the power,
giving $D\ge T-O_r(1)$. Counting both parities would lose the constant.

## L4. Attainment up to a smaller order

Use grid size $D=\lfloor T\rfloor$. Select exactly those positions with
$(-1)^{k-r}\operatorname{sgn}p(k/D)=\operatorname{sgn}m$, omitting ties.
The parity sums of L3 for $k^i$ give
$$\sum_S(-1)^{k-r}k^i=
 \operatorname{sgn}(m)\frac{D^{i+1}}2\int_0^1t^i\operatorname{sgn}p(t)\,dt
 +O_r(D^i).$$
For order j multiply by $(-1)^{r-j}$ and insert the coefficients
$s(j,i)/j!$. L2 cancels the leading terms below r. At r the main term
differs from m by $O_r(D^r)$ by rounding D. Hence each initial residual
is $O_r(D^j)$, including a bounded error at zero.

Repair in increasing order beyond the occupied positions, using L1
for the current error. Given these bounds through the current stage,
the next block has length $H=O_r(D^{j/(j+1)})$, including j=0.
Already placed blocks give start $O_r(D)$ since there are only r+1.
An unshifted order-ℓ entry is bounded by the sum of absolute binomials
through H−1, at most $H^{\ell+1}$, and is zero for ℓ<j. An even shift
preserves the intended coordinate. At each k≥j the new contribution is
$$O_r\left(\sum_{\ell=j}^k D^{k-\ell}H^{\ell+1}\right)=O_r(D^k)$$
because $j(\ell+1)\le\ell(j+1)$. This closes the residual induction.
Adding the lengths and parity gaps proves the upper bound.

The program bisects integers for the floor root and uses the recurrence
for $D^i U_i((2k-D)/D)$ so even exact zeros have no rounding ambiguity.
Only the printed ratios use approximate arithmetic. The grid endpoint
can be unoccupied, as at r=1,m=3 (grid 4, positions 0 and 3).
Repairs start beyond the actual end.

## L5. Explicit linear optimum

For m nonzero let b count the positive-contributing positions for
the desired sign (odds for positive m, evens otherwise), a the other
positions, and δ=1 for positive m, −1 otherwise. Equal counts h on
each side give maximum magnitude in the desired direction
$$F(h)=h(2b+\delta-2h),\quad 1\le h\le\min(a,b),\quad h\equiv M\bmod2.$$
Take the highest h of the b positions and lowest h of the others.
With the low positions fixed the achievable differences run in steps
of two from $h\delta$ to F. For $h\delta\le M\le F$, distribute
$(M-h\delta)/2$ high-side index increments as evenly as possible,
putting the larger increments last. This preserves strict ordering
and the upper index bound. If $M<h\delta$, then δ=1 and h>M, so
the first M adjacent even-odd pairs already realize M. Thus the
existence of any eligible h with F(h)≥M decides feasibility.

For clarity, the implementation tries eligible h in increasing order
within two of $\lfloor(2b+\delta)/4\rfloor$. The vertex of this
concave parabola is within one of the allowed interval for any
nonempty case, so this includes a parity maximum. For positive m
the first feasible D is ≤2M−1 and b≤M there. Thus the lower endpoint
issue never occurs during reconstruction. Feasibility is monotone
in D, so bisection gives the true optimum. For either sign
$$\sqrt{8M}-2\le D_1(m)\le\lceil\sqrt{8M}\rceil+2.$$
The first follows from $F\le(2b+\delta)^2/8$ and $2b+\delta\le D+2$.
For the second take D equal to the displayed upper bound. Then
$2b+\delta\ge D$, and an allowed h within one of the vertex exists
for D≥5. The loss is at most 2, enough for M≥2. The units are direct.

## L6. Compact repairs and empirical behavior

For j=2,3 also test steps 2N−1,4N−1 and (if needed) 8N−3.
Each exceeds the preceding sum by at least 2N−1, enough for the
same offsets. Their smallest coefficients are 3 and 15. Use the
nearer of the two consecutive coefficients bracketing the residual
magnitude, allowing its sign to flip. This cannot leave more work
in magnitude than rounding down, and consecutive coefficient ratios
are bounded for fixed j. Thus L1 still applies. Use L5 at j=1.
This improves some finite degrees. No optimality claim is made for
these repairs at j≥2.

The 349 rows in results/lengths.json include zero in each order,
both signs near powers and greedy transitions, and exact optima
from L5, the prefix oracle through degree 14 and L7 where available.
Of 346 nonzero cases compact repairs strictly reduce degree in
46/106, 75/116 and 98/124 cases by order. Some small cases have
large ratios. For the largest positive samples the results are

|r|M|greedy D|original repair D|compact D|compact W|compact D/T|
|---:|---:|---:|---:|---:|---:|---:|
|1|10⁶|2991|2919|2884|1444|1.019648|
|2|10¹⁰|11177|10373|10327|5168|1.198342|
|3|10¹⁴|31486|26153|24060|12080|1.445291|

Even the largest cubic sample remains far from the asymptotic
constant. These measurements do not estimate the error exponent.
For the 106, 27 and 56 nonzero cases with known optima at orders
1, 2 and 3, greedy alone matches the optimum 30, 15 and 0 times
respectively. The original and compact repaired grids each match
14, 0 and 0 times. For small inputs the exact tables are often
much more useful than the asymptotic construction.

## L7. Exact unrestricted cubic degrees

All targets $(0,0,0,m)$ for $|m|\le1068$ have a minimum degree at
most 36. Neither sign of 1069 occurs through 36. This is a finite
theorem independent of the asymptotic argument. D1 forces a multiple
of eight ones. In 37 slots the only nonempty choices are 8,16,24,32.
For each W, enumerate all W/2-element subsets of the 19 evens and
18 odds. Group even subsets by sum and sum of squares. For every
odd subset with the same two sums, use one sixth of the odd-minus-even
cube difference. This is exhaustive by F1's initial moment argument,
which holds at every weight. Include the empty word and minimize by
(degree,weight,sorted support). Any improvement would still fit in
the 37 slots. No translation normalization is needed.

This gives 3,043 distinct signed coefficients, including zero.
The [contiguous table](../results/short.csv) gives a shortest word
for all 2,137 entries from −1068 to 1068. The standalone verifier
replays the enumeration with signed binomial coordinates and
complement subsets for high weights. The two methods agree on
degree and minimum weight at that degree. In this interval every
even nonzero target attains both minima together at weight 16.
The cubic unit with positive sign has shortest support

    0 1 4 5 7 10 11 12 13 14 16 17 18 19 20 21 22 23 24 25 27 28 29 30

The sparse alternative has eight terms and degree 270. Thus the
cost difference is exact for this same fixed target.

## L8. Complete cubic weight–degree frontiers for |m| ≤ 251

A pair (W,D) is undominated if no other support has both costs at
most those values with at least one strict improvement. The
[frontier CSV](frontiers.csv) contains **661 undominated pairs**
for the 503 signed targets in this interval, with a support for each.
One can read off the minimum degree under any weight cap by retaining
feasible rows and taking the smallest degree.

* Zero has just the empty word. For every even nonzero m here, L7
  attains weight 16 at the shortest degree. D1 proves this is minimum
  weight, so one pair suffices.
* For every odd m here weight eight is attainable. F3 covers the unit,
  primes and prime squares. For all other composites split |m|=ab
  with $3\le a<b$. Then $a+b\le3+251/3<87$, since
  $x+|m|/x$ decreases up to the square root. D7 gives degree at
  most 88 including the sign shift. The frontier script runs both
  F2 engines at 88 on the remaining inputs to get exact minima.
* If L7 already attains weight eight, the frontier has just that pair.
  Otherwise L7 attains weight 24 and minimum degree, with a strict
  decrease from the eight-term degree. D1 excludes intermediate weights
  and all heavier choices are dominated. There are exactly 158 such
  targets. The two pairs for the positive unit are (8,270) and (24,30).
