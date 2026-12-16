# A common density-one set for two cubic coefficients

The statements C2.1–C2.3 and the proposed method came from the second
research brief. This is a local derivation and audit. See [sources](sources.md)
for the external inputs. The finite computations are reproducible checks
of particular steps. The limiting argument does not extrapolate them.

**Theorem.** For a set of primes p of relative density one, both $p$
and $p^2$ occur as cubic Taylor coefficients at −1 of polynomials
with eight distinct nonnegative exponents, coefficients one and three
vanishing lower entries. Eight is optimal. The deterministic proof
algorithm below takes polynomial time in the bit length of the target.
For every fixed $\epsilon>0$ the proportion, among primes up to X,
where either call misses or returns degree above $\epsilon p^j$ tends
to zero. This also applies to the two negatives. See [degree](degree.md)
for a separate power saving with a different search cost.

## 1. Algebra and the explicit class (C2.1)

Write $J_i=\sum_{k\in S}(-1)^{k-i}\binom{k}{i}$. For a pure cubic,
the parities form two quartets E,O of equal sums and sums of squares.
Expanding the falling factorial gives
$6J_3=\sum O_i^3-\sum E_i^3$. Conversely these moment conditions
suffice. At $X=1$ the Taylor variable $X+1$ equals 2. Thus D1 of
[cycle 1](../../docs/decision.md) gives $|S|\equiv8m\bmod16$ for a
pure cubic m. For odd m an eight-position solution is minimum weight.
Here $D_8(m)$ always means minimum degree at weight eight.

Take $t\ge7$, $t\equiv3\bmod4$, $(t,15)=1$. Set

$$
b=(t^2+3)/4,\quad d=b-2,\quad n=(1+b^2)/2,\quad
u=((t-1)^2+4)/8,\quad v=((t+1)^2+4)/4.
$$

The residues of t modulo four make u,v integral and odd. The other
three are odd by odd-square residues modulo eight. Expansion gives
$uv=n$ and $t^2+d^2=1+b^2$. The pair b,d differs by two.
Any prime common to t and b or d would divide 3 or 5 respectively.
Since t is a unit at 3 and 5, reducing its square at both primes also
shows $(F,30)=1$ for $F=btd$. Define

$$
H=2F,\qquad N=n(t^2-1)(b^2-t^2)/4.
$$

Then N is even. At primes dividing t,b,d respectively the residues
of N are $-225/2048,-3/2,-5/2$, using $b=3/4$, $t^2=-3$, or
$(b,t^2)=(2,5)$. All are units there. In particular $(N,H)=2$
and $u,v$ are units mod H. There is a unique odd unit $\alpha\bmod H$
with $v\alpha=-u\bmod b$ and $v\alpha=u\bmod td$.
The F6 progression intercept is $N+\alpha$ modulo H.
For example at t=11 the values are H=19778, N=12121200 and α=2173.
The intercept is 19237, which would give the wrong factor test
if used in place of α.

For $\sigma=\pm1$ require $L>0$, L and K odd, $\sigma m=N+LK$,
and $K\equiv\alpha L\bmod H$. With signed K put

$$
x=(uL+vK)/(2b),\qquad y=(vK-uL)/(2td),\qquad z=(t^2y-x)/n.
$$

The first two divisions are exact by the oddness and congruences.
Since $bx+tdy=vK$, x,y have opposite parities. The numerator of z
times $2btd$ is $t[(bt-d)vK-(bt+d)uL]$. The identities
$bt-d=2(t+1)u$ and $bt+d=(t-1)v$ give divisibility by n, coprime
to $2btd$. Hence z is an odd integer.

Use $D=(1,b^2,-t^2,-d^2)$ and $M=(z+2x,z,2y,0)$ and form
$E_i=M_i-(D_i+1)/2,\ O_i=E_i+D_i$. The first two D are 1 mod four,
the last two −1, so the E are even and O odd. The sums of D and of
$D_i M_i$ vanish, the second by $nz=t^2y-x$. The midpoints are
$M_i-1/2$. Expanding about them cancels the first two moments and gives

$$
\frac16\sum_i(O_i^3-E_i^3)
=\frac{\sum D_i^3}{24}+\frac{\sum D_iM_i^2}{2}
=N+\frac{b^2x^2-t^2d^2y^2}{n}=N+LK.
$$

For the middle equality use the zero sum of D to factor the sum of
cubes, and substitute nz to complete the square. For the last,
$bx-tdy=uL$. Test distinctness before taking a set. Shift by the
smallest integer at least minus the minimum position with parity odd
exactly when σ is negative. The moment cancellations preserve the
cubic magnitude and an odd shift exchanges the quartets. The formula
works with arbitrary preliminary signs. In this parameterization
$O_4=-(d^2+1)/2$ actually forces a positive shift.

For $T=L+|K|$, $U=\max(u,v)$, we have $2|x|,2|y|\le UT$ and
$2n|z|\le(t^2+1)UT$. Since $b>t,d$, every raw position has absolute
value at most $(t^2+3)UT/2+(b^2+1)/2$. The degree is at most the span
plus one, hence at most $C_t(1+T)$ with
$C_t=(t^2+3)U+b^2+2$. This need not be tight.

Adding H to K adds $vtd,vb,2t(t+1)$ to x,y,z respectively.
The four slopes in either quartet are
$2t(t+1)+2vtd,2t(t+1),2vb,0$. They are distinct since $td>b$
and $vb>t(t+1)$ (use $v,b>t^2/4$ and $t\ge7$).
Each of the twelve within-parity pairs therefore forbids at most
one K for fixed t,L. More generally the differences are affine in
L,K with nonzero K coefficient, so for fixed t all collisions disappear
uniformly when $|K|/(L+1)\to\infty$.

**Explicit improvement.** At t=7 the parameters are H=2002,
N=122400 and α=1341. The raw coefficient for fixed L runs through
$N+\alpha L^2\bmod LH$. For L=53 the least nonnegative representative
is 69453 modulo 106106. For L=31 it is 45737 modulo 62062.
The bases at these representatives, in E then O order, are

    -1344 -142 -200 60    -1343   27 -249 -61
    -3362 -224 -524 60    -3361  -55 -573 -61

Add an integral multiple of (2730,112,442,0) on each side.
For both rows none of the twelve intercept differences is divisible
by its slope difference. The isolated checker tests all equations and
interpolates the moments using four integer arguments including
negative ones. The prime 599983 (trial division through 774) satisfies
the first class and its **negative square** the second. Its own K
is 9011, the second K is −11612249119. Thus every positive integer
in the class 599983 modulo lcm(106106,62062)=3289286 works for both
exponents, with an odd shift for the square. The parameters are
coprime. The earlier F7 class 42363935 modulo 102272038 is disjoint,
because the gcd of periods is 682 and the new minus old residue is
364 modulo 682. The fixed-modulus prime theorem gives infinitely
many primes in the added class.

**Expansion after the initial audit.** These same two L values
give four disjoint reduced classes of positive inputs modulo 3289286,
with residues $\pm599983,\pm1342725$. To see this, write
$p=69453+106106i$ and solve $-p^2=45737\bmod62062$ for $0\le i<31$.
The only solutions are 5 and 12. Negating these residues exchanges
the first sign and preserves the square. With residues ordered as
599983, 1342725, −599983, −1342725, the differences from the old F7
residue modulo 682 are 364, 408, 36, 674. The sums are 646, 8, 318,
274. Thus even allowing the opposite F7 sign leaves the classes
disjoint. These are all the classes for this choice of factors and
negative raw square sign with either first sign. This is a calculation
of coverage for these progressions alone.

## 2. Fixed-template lemma (C2.2)

Fix t, $j\in\{1,2\}$, a reduced class r modulo H and a unit λ
satisfying $r^j-N=\alpha\lambda^2\bmod H$. For primes p in the
class, an **actual** positive divisor $L\equiv\lambda\bmod H$ of
$p^j-N$ makes $K=(p^j-N)/L$ satisfy $K\equiv\alpha L\bmod H$.
Only the unit hypothesis permits this cancellation. Practical search
also tests the original congruence directly for nonunits. At t=7
the valid word for 5927 has $L=7$, $K=-16639$ and $\gcd(L,H)=7$.
Conversely $L=2055$ gives the same local square as 53 at 599983,
but fails the divisibility test. Even valid divisors alone are
insufficient. At t=7, L=1 and K=−661 the raw coefficient is 121739
and two positions coincide (parameter 60 in the progression).
This rejects that particular word.

Take auxiliary primes $\ell\equiv\lambda\bmod H,\ \ell\equiv1\bmod8N$.
The common gcd of the moduli is 2. Both residues are odd units,
so generalized CRT gives a reduced progression. Its reciprocal prime
sum diverges by fixed-modulus prime equidistribution and partial
summation. For j=1 there is one nonzero root of $p^j=N\bmod\ell$.
For j=2 there are two, because 2 is a square at ℓ and reciprocity
transfers the symbol of each odd prime factor of N to the symbol of
1 at that factor. Exclude any finitely many unsuitable primes.

For a **fixed finite** list Q of these primes, CRT and equidistribution
in the fixed combined modulus give the exact limiting conditional
fraction avoiding every root,

$$
\prod_{\ell\in Q}\left(1-\frac{j}{\ell-1}\right).
$$

Inputs dividing the combined modulus are negligible. Each root hit
provides $L=\ell$, losing at most finitely many p by the slope argument.
To require degree at most $\epsilon p^j$ first discard
$\ell\le4C_t/\epsilon$. For every fixed surviving ℓ,
$D/p^j\le C_t((1+\ell+N/\ell)/p^j+1/\ell)$, sufficient eventually.
Take the upper limit in input size with Q fixed, then expand Q.
The displayed product tends to zero by the reciprocal divergence.
The same reasoning allows conditioning on a reduced class modulo
any fixed multiple of H after omitting the primes of that multiple.
It also gives small divisors in any designated unit class, without a
square-root test on the divisor residue itself, when needed solely
for divisibility. This last distinction is used in the degree proof.

## 3. Exact mass and finite certificate

At an odd prime $q\mid F$ write $A=\alpha\bmod q$ and let χ be the
quadratic character, with χ(0)=0. On nonzero input x, count unit
squares $(x^j-N)/A$. Remove roots of the numerator before using
the indicator $(1+\chi)/2$. Their counts are 1 and $1+\chi(N)$.
The complete character sums before scaling are zero for j=1 and −1
for j=2. Indeed $y^2=x^2-N$ has exactly q−1 solutions by factoring
$(x-y)(x+y)=N$ and using invertibility of 2. Remove x=0 and use
$\chi(A^{-1})=\chi(A)$ to get

$$
c_1=(q-2-\chi(-AN))/2,\qquad
c_2=(q-2-\chi(A)-\chi(N)-\chi(-AN))/2.
$$

A nonzero root λ lifts for every lift of x. At each step the correction
in λ solves a linear equation with coefficient $2A\lambda$ invertible.
A nonsolution mod q cannot lift. Modulo two every odd input works.
Thus $\rho_j(t)=\prod_{q\mid F}c_j(q)/(q-1)$ over **distinct** primes.
Both factors are at least 1/4 for q≥11. At 7 the possibilities
$t=0,2,5\bmod7$ give $(N,A)=(5,4),(2,6),(2,5)$ respectively and
both counts are 2. The 331 example has counts 14,14 modulo 49.
At t=7 direct enumeration modulo 2002 gives 40 and 48 of 720.

Scan t from 7 by fours, respecting admissibility. Accept t,b,d all
prime, distinct and unused by earlier accepted rows. For the first 80,
the independent exact certificate in [templates.json](../results/templates.json)
gives $f_j=\prod_t(1-\rho_j(t))$. Independence follows from CRT for
disjoint odd factors with the same single parity restriction. These
are failure probabilities for **local** tests in the limiting
distribution of input primes. The fixed-template lemma loses density
zero for each of the finitely many successful classes. A union bound
therefore gives joint lower relative density

$$
1-f_1-f_2=0.9999489988052513\ldots>0.99994.
$$

No independence of the two exponents is used. The result gives
an asymptotic lower bound without requiring infinitely many such
prime triples. These checkpoints show the local failure products,
rounded here and stored as reduced fractions in the certificate.

| Kept | Final t | $f_1$ | $f_2$ |
|---:|---:|---:|---:|
| 1 | 7 | .9444444444 | .9333333333 |
| 10 | 419 | .2925623902 | .2893161673 |
| 40 | 10711 | .0053505941 | .0052912472 |
| 80 | 32371 | .00002564280806 | .00002535838669 |

## 4. Arbitrarily large mass without prime triples (C2.3)

Take a large integer Y and Y integers $Y\le w<2Y$. With $t=60w+7$
the product $F(w)=t(t^2+3)(t^2-5)/16$ has integral coefficients
(expand b and d individually). Its leading coefficient is a unit
at every prime $q\ge7$. There are at most five roots $g(q)$ there
and none at 2,3,5. For squarefree d, CRT gives $g(d)=\prod_{q\mid d}g(q)$
and the number with $d\mid F(w)$ is $Yg(d)/d+O(g(d))$ by counting
each residue in the interval, with error at most one per residue.

Put $B=\log\log Y$, $z=Y^{1/(1000B)}$ and k the first odd integer
at least 100B. Apply inclusion–exclusion to factors $7\le q\le z$
through k. This is a lower bound since an index in h>0 events receives
weight $(-1)^k\binom{h-1}{k}\le0$, and one in none receives 1.
The normalized main sum differs from
$V=\prod(1-g(q)/q)$ by at most $\sum_{i>k}S^i/i!$ with
$S=\sum g(q)/q\le5B+O(1)$ by Mertens. Since $g(q)/q\le5/7$,
$\log V=-S+O(1)$ by summability of $25/q^2$, hence
$V\gg(\log z)^{-5}$. For large Y take $S\le6B$.
The first omitted term is at most $(6e/100)^{100B}$ by
$i!\ge(i/e)^i$ and the remaining ratios are ≤0.06.
This is $o((\log Y)^{-6})$. The **unnormalized** endpoint errors
sum to at most $\sum_{i=0}^k(5z)^i\le(k+1)(5z)^k=Y^{0.1+o(1)}$
using $k=100B+O(1)$. Thus at least a constant times
$Y/(\log Y)^5$ indices survive, with absolute implied constants.

Every survivor has $F\ll Y^5$, with at most
$\log F/\log z\le6000B$ distinct prime factors eventually. Select
one and delete it and all sharing a factor, repeating until exhausted.
Each step costs at most $1+6000B\cdot5(Y/z+1)$ survivors.
So the selected set has size $\gg z/(B(\log Y)^5)\ge\sqrt z$
eventually, as $\log z/B\to\infty$. Its F values are pairwise coprime
and each $\rho_j\ge4^{-6000B}=(\log Y)^{-6000\log4}$.
Thus $S_j(Y)=\sum_t\rho_j(t)\to\infty$ for both j. These families
need not be nested.

## 5. Deterministic solver and exceptional fraction

For odd positive m of bit length B, test every admissible t≤B and
odd $1\le L\le B$ at positive sign. Divide $m-N$ exactly or skip.
Check the original congruence, all positions and their jets. Return
the least (degree, sorted support, t, L) among actual hits. For negative
m use the absolute target and normalize to opposite parity. There is
no lookup, primality test, factor oracle or constant cut-off in this
algorithm. A miss means abstention. For $O(B^2)$ pairs the pattern
data have $O(\log(2B))$ bits and all other numbers $O(B)$ bits.
With schoolbook arithmetic and long division costing $O(B^2)$,
including the Euclidean inversions of small moduli, and at most
$O(B)$ fixed-dimension multiplications per candidate for the powering
check, $O(B^5)$ bit operations suffice. Coefficients through order
three of a power have bit length linear in B. Eight binary indices
take $O(B)$ output bits, even schoolbook decimal conversion fits
the bound. The proof concerns the integer algorithm, independently
of available physical memory.

For fixed Y first fix any ε>0 and finite auxiliary lists separately
for each eligible reduced class and exponent. The solver eventually
includes every fixed template and divisor in use. The upper limiting
fraction of inputs missing either degree guarantee is bounded by

$$
\sum_{j=1,2}\left[e^{-S_j(Y)}
 +\sum_{t}\sum_{r\ {\rm eligible}}\frac{1}{\varphi(H_t)}
   \prod_{\ell\in Q_{t,r,j}}\left(1-\frac{j}{\ell-1}\right)\right].
$$

The first term uses CRT at fixed Y and $1-x\le e^{-x}$. The second
overcounts failures in eligible classes. Expand the finite lists
after taking the input limit, then let Y grow. The result is zero.
This proves convergence in relative prime density for the maximum
of the two ratios, counting misses as infinite. The common success
set has density one. If ordinary convergence along one set is desired,
for threshold 1/i choose increasing input cutoffs beyond which the
bad fraction is ≤1/i at every endpoint. On the i-th block discard
bad inputs for threshold 1/i. Earlier discarded inputs also fail this
smaller threshold, so the discarded set has density zero.
No step gives an effective practical onset or eliminates all exceptions.
