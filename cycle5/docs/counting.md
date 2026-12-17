# Ordinary prime targets with freely chosen starts

Use [the affine model](geometry.md). Fix one primitive unmatched
direction $v=(a,b)$. Let $N_v(X,\delta)$ count distinct odd primes
$p\le X$ admitting a collision-free ordinary word from **any** primitive
line of this direction, of degree at most $p^{1-\delta}$. Either raw sign
is allowed. One may choose the line after seeing $p$. Degree includes
the parity adjustment.

**Theorem.** For $0<\delta<1$,
$$
 N_v(X,\delta)\ll_{v,\delta}X^{1-\delta/2}.
$$
For each productive direction with $P(a)\ne0$, and $0<\delta<5/12$,
$$
 N_v(X,\delta)=X^{1-\delta/2+o(1)} .
$$
For the direction $(7,30,36),(9,20,42)$ the exponent persists when the
same prime must also have an unmatched word for its square of degree
below $33p$. The square comes from a different line. A fixed finite union
with at least one such productive direction has the same ordinary exponent.
Zero product alone gives finitely many successes at any sublinear cap.

All estimates below are asymptotic. The fixed-direction upper proof is
elementary. The lower proof uses the [progression and sieve inputs](sources.md).
The [uniform height and slowly changing budget extensions](uniform.md)
have additional dependencies.

## 1. Periods of short lines

For nonzero product write $W=D(r^2,rs,s^2)^t$, $\gcd(r,s)=1$,
$g=\gcd(W_i)\mid\Delta$. Put $h=\max(|r|,|s|)$,
$F=T(W)$ and $E=P(W_{4:6})-P(W_{1:3})$. By the
[quotient and pencil arguments](geometry.md), $F$ is a squarefree
homogeneous quartic and $F,E$ have no common projective zero. All
starts have the form $\pm W/g+lv$ with only $l\bmod2$ relevant up to
shifts. Thus the absolute period is $|T|=|F|/g^2$, with boundedly many
sign and parity choices per projective pair. Exclude period zero.

At degree at most $L$ each centered coordinate of the **current** word
has magnitude at most $L$. Projection to the fixed slice eliminates the
axial shift. A left inverse of $D$ and bounded $g$ give $h^2\ll_v L$.
Evaluating the step on the current vector gives $|T|\ll_v L^2$. A
nonconstant centered coordinate in $[-L,L]$ confines the integer
parameter to $O_v(1+L)$ possibilities. The target condition gives a
second bound $O(1+X/|T|)$ per line.

For $Z\ge1$ there are
$$
 O_v(\sqrt Z+\log(2L))
$$
possible parameter directions through this height with $0<|T|\le Z$.
Up to height $K_v Z^{1/4}$ count the entire box. In each remaining
dyadic shell $H\le h<2H$ divide by the larger coordinate, using either
chart with ratio in $[-1,1]$. The dehomogenized polynomial has only
simple roots. For sufficiently large fixed $K_v$ its sublevel set
$|f|\le\Delta^2 Z/H^4$ lies in finitely many intervals of total length
$O_v(Z/H^4)$ near real roots, by a derivative bound there and compactness
elsewhere. This treats infinity in the other chart. Distinct reduced
fractions differ by at least $1/(4H^2)$. Sum $O_v(1+Z/H^2)$ per shell.

Take $L=X^{1-\delta}$, $Z_0=X/L$. Periods at most $Z_0$ contribute
$O_v(L(\sqrt{Z_0}+\log(2L)))$. Above that, the $X/|T|$ part summed over
dyadic blocks is
$O_v(X/\sqrt{Z_0}+X\log(2L)/Z_0)$. The additive one costs $O_v(L)$
by the entire parameter box, **including** periods larger than $X$.
Since $\delta$ is fixed positive the logarithms are absorbed. This
proves the upper bound. [Geometry §3](geometry.md) covers zero product.

## 2. A whole local class of productive lines

Choose one primitive line. In the corresponding parameter pair fix
the sign and $l\in\{0,1\}$ of its lift, absorbing even axial changes.
Freeze that pair modulo prime powers at all primes dividing $2\Delta PC$.
Depth $v_q(\Delta)+2$ suffices. For coprime pairs in this class the
content is unchanged. Indeed $g\mid\Delta$ and the valuations of the
coordinates determine its exact part there. Dividing by $g$ preserves
the normalized vector modulo four and all listed odd primes. Thus
parity and primitive target tests survive, and
[Geometry §5](geometry.md) excludes every other common prime. Equivalently
one could freeze primes of the nonzero homogeneous resultant of $F,E$
as well. The axial shift contributes a multiple of the step to $2m$.

Exclude finitely many rays. The step quartic cannot vanish identically.
Any permanent collision at equal rates is a quadratic equation on
parameters after removing the axial shift and clearing $g$. It cannot
hold identically because the seed avoids it. Each remaining line has
at most twelve isolated collisions. The distinction matters for rates
repeated within a quartet.

### The specific class with a square on the same prime

For $v=(7,30,36,9,20,42)$ the [seed certificate](../results/seed.json)
uses the two quaternions $(-3,-1,-2,-3),(8,0,-3,-5)$ and
$u=(13,-3,0,0,0,0)$. The corresponding $D$ in the
[direction table](../results/positive.json) has rows
$$
 \begin{pmatrix}
 -7449&-6456&17580\\
 -32279&-27976&76180\\
 -38623&-33186&91984\\
 -9607&-8424&22516\\
 -21411&-18234&51120\\
 -45149&-39016&107020
 \end{pmatrix}.
$$
Here $P=7560$, $C=393120$, $\Delta=43680$. Exact expansion gives
$$
 F=1040(169r^4+491r^3s-1305r^2s^2-4550rs^3-2680s^4).
$$
Two Sylvester determinant computations give
$|\operatorname{Res}(F,E)|=2^{54}3^{18}5^{14}7^{14}13^{12}$.

At $(-42,13)$ the content is 520. The normalized vector is
$(-12777,-55367,-66281,-16427,-36873,-77411)$ with target
$-25316601+27826k$. Adding $1820v$ gives the displayed seed
$U=(-37,-767,-761,-47,-473,-971)$ with target $5059+27826k$.
It suffices here to freeze $(-42,13)$ modulo
$$
 M=520\cdot4\cdot3\cdot5\cdot7\cdot13\cdot2551=7242799200.
$$
This more economical choice fixes $W/520$ modulo each prime of
$\Delta$ and modulo four. At each such prime at least one seed
coordinate after division is a unit. Thus $g=520$ exactly. The
resultant or the local test preserves primitivity. It also fixes
$T\bmod2551$ coprime to 2551. The pair is primitive modulo $M$,
meaning no prime of $M$ divides both entries.

The historical raw arrays for $4003+5102k$ are
$$
 c=(0,88,30,36,89,7,41,17),\qquad d=(0,118,76,42,112,6,90,28).
$$
For $p\equiv3635\bmod5102$ we have $4003p\equiv1$. The reciprocal
word has degree at most $(166714p+118)/5102+1<33p$, from the ranges
of $5102c-4003d$ and $d$. For $p>118$ the residues of the eight
rates remain distinct so no collision or matching occurs. This is
the [Cycle 4 control](../../cycle4/docs/measurements.md). The common
modulus for the ordinary class $p\equiv m\bmod |T|$ and this square
class is $2551|T|$, since their gcd is 2. Their residues are odd units.
Only this example requires that extra CRT condition.

## 3. Multiplicities and exceptional divisors

We prove a lower bound with $Z=X^\delta$. The same argument works for
any $Z\to\infty$ with $Z\le X^{5/12-\epsilon}$ at fixed $\epsilon>0$.
Choose a closed rectangle of positive area strictly inside the positive
quadrant where $|F|$ is bounded below. Dilate it by
$H=C_0 Z^{1/4}$ with $C_0$ a sufficiently large **fixed** constant.
There are $\gg_v H^2$ primitive points in the chosen residue class.
Indeed for its fixed modulus $M$ use Möbius inversion on divisors
coprime to $M$. The area main term is divided by $M^2$ and multiplied
by $\prod_{q\nmid M}(1-q^{-2})>0$ over primes. Summing boundary errors
$O_{v,M}(1+H/d)$ up to $O(H)$ costs $O_{v,M}(H\log H)$, with tail
$O_{v,M}(H)$ in the main term. Remove the finitely many exceptional
rays. We have $|T|\asymp_v H^4$, $|m|\ll_v H^6$ before reducing $m$.

For each $d\ge1$, the number of these pairs with $d\mid T$ is
$$
 \ll_{v,\alpha} d^\alpha(1+H^2/d) \qquad(\alpha>0).
$$
Such pairs must satisfy $F\equiv0\bmod d$. Outside a fixed finite set
of primes the projective quartic has at most four simple roots, each
with one lift at each depth by the invertible derivative. At a bad
prime $q$ use both charts with unit denominator. For the dehomogenized
$f$, choose integral polynomials $A,B$ with $Af+Bf'=K\ne0$ constant,
possible since $f$ is squarefree. Write $j=v_q(K)$. For depth
$n>2j+1$, every root mod $q^n$ has derivative valuation at most $j$.
For roots agreeing mod $q^{j+1}$ the difference quotient has this
same valuation by Taylor expansion, so the roots agree mod $q^{n-j}$.
There are at most $q^{j+1}q^j$ such residues per chart in total, also
an upper bound at smaller depths. This bound depends only on the fixed
form and prime. CRT thus gives $O_{v,\alpha}(d^\alpha)$ projective
classes. We use $K_0^{\omega(d)},\tau(d)\ll_{\alpha,K_0}d^\alpha$
for each fixed $K_0$. For instance bound each large-prime factor
$e+1$ by $2^e\le q^{\alpha e}$ and absorb the finitely many smaller
primes by taking the supremum of $(e+1)q^{-\alpha e}$.

Within one class $d\mid rs'-r's$. Distinct primitive pairs in the
rectangle give distinct positive ratios separated by $\gg d/H^2$.
This proves the claimed multiplicity bound. It handles repeated
periods and composite exceptional divisors alike.

## 4. Lower bound counting distinct primes

Use $q=c|T|$, $c=1$ ordinarily and $c=2551$ in the joint example.
The [Pomerance–Shparlinski lemma](sources.md) applies for every sufficiently
large $X$ with margin $\epsilon/2$, since $q\asymp Z$ and all
multipliers are fixed. It gives a uniform lower bound
$\gg_\epsilon\pi(X)/\varphi(q)$ in each reduced class except multiples
of boundedly many integers $d_i>\log X$. For $d_i\mid q$, the integer
$d=d_i/\gcd(d_i,c)$ divides $T$ and exceeds $(\log X)/c$.
Only $d=O(H^4)$ matters. The fraction lost per divisor is
$O_v(d^{-3/4}+d^{1/4}/H^2)=o(1)$ by §3 with $\alpha=1/4$.
This argument permits the excluded integers to change with $X$.

For each remaining absolute period retain one pair. By §3 with
arbitrarily small fixed $\alpha$ at $d=|T|\asymp H^4$, the multiplicity
is $Z^{o(1)}$. Thus $n\ge Z^{1/2-o(1)}$ **distinct moduli** remain.
For each, remove primes up to $\eta X$ by Brun–Titchmarsh, at cost
$\le 2\eta X/(\varphi(q)\log(\eta X/q))$.
Choose $\eta>0$ small enough using the lower constant and the fixed
exponent margin. This removes at most half the guarantee. Choose
$C_0$ large **after** $\eta$. For a retained prime take $k=(p-m)/T$,
also for negative step. The centered coordinates and hence normalized
degree are bounded by
$$
 O_v(1+H^2+X/H^4).
$$
Indeed $|m|/|T|=O_v(H^2)$ and the coefficients of $W$ are fixed.
The $H^2$ term is $o(X/Z)$ because $Z^{3/2}=o(X)$, and choosing $C_0$
large controls the last term by any fixed fraction of $\eta X/Z$.
This meets $p/Z$ and hence $p^{1-\delta}$ when $Z=X^\delta$.
The twelve possible lost inputs per line are negligible compared to
$X/(q\log X)$.

Let $J(p)$ count retained hits. Then $\sum J\gg nX/(Z\log X)$.
For fixed $q$,
$$
 \sum_{q'}\gcd(q,q')
 \le\sum_{d\mid q}d\,\#\{q':d\mid q'\}
 \ll Z\tau(q)=Z^{1+o(1)}
$$
by distinctness and the size bound on the moduli. For the power case,
a pair of classes supplies at most $1+X\gcd(q,q')/(qq')$ integers.
Hence $\sum J^2\ll n^2+nXZ^{-1+o(1)}$. The first term is absorbed
since $n\ll Z$ and $Z^2=o(X)$. Cauchy–Schwarz gives at least
$XZ^{-1/2-o(1)}$ distinct primes since $\log X=Z^{o(1)}$ for fixed
$\delta>0$. This proves the matching exponent including the joint
example.

For slowly growing $Z$ retain the logarithm in the second moment.
Each compatible intersection, including the diagonal, is a reduced
class modulo the lcm, $\ll Z^2\le X^{5/6-\epsilon}$ eventually.
Brun–Titchmarsh on this class and $q/\varphi(q)\le2^{\omega(q)}$
bound its size by
$O_\epsilon(X Z^{o(1)}\gcd(q,q')/(Z^2\log X))$.
The same gcd sum and Cauchy–Schwarz give at least
$(X/\log X) Z^{-1/2-o(1)}$ primes. This is the lower side of
[the slow-cap theorem](uniform.md). No independence of progressions
or exchange of infinite-union limits is used.
