# R1 and R2 · Reciprocal lines and the multiplier

These proofs audit proposals in the owner's Cycle 4 brief. They use the
[fixed progression, Mertens and reciprocity inputs](sources.md). Throughout,
density is relative to odd **input primes**. All displayed signs refer to
the raw cubic coefficient unless a final sign is specified.

## 1. Words and a matching test

Write $E,O$ for the even and odd quartets of distinct nonnegative exponents.
Expanding the falling factorials in the Taylor coefficients gives the
following equivalent conditions for $(0,0,0,m)$.

$$
\sum O-\sum E=\sum O^2-\sum E^2=0,\qquad
\sum O^3-\sum E^3=6m .
$$

Indeed $J_0$ fixes the counts, $J_1$ is the first difference,
$2J_2$ is the negative second plus the first difference, and $6J_3$
is the third minus three times the second plus twice the first difference.
Evaluation at 1 modulo 16 gives weight $8m\bmod16$. Thus eight positions
are optimal in weight for odd $m$. No minimum-degree conclusion follows.

For $m=\pm p^2$ form the monic quartics with roots $E,O$. Newton's identities
over **integers** give equal first two elementary sums and odd-minus-even
third elementary sum $2m$. Thus modulo $p$ their difference is constant.
Over the field, one shared root makes it zero, and unique factorization gives
the same residue multiset, repetitions included. Equivalently compare the
products modulo $p$. This works at 3. For composite bases the program
reports the three tests separately. Only multiset equality defines matching.

An odd shift swaps sides, reversing the sign. Starting at minus the raw
minimum, add one if needed for the desired parity. This minimizes degree
within the prescribed shift parity, with final minimum 0 or 1. Reflecting
about the even endpoint $R=d+(d\bmod2)$ by $k\mapsto R-k$ reverses the
cubic difference at degree $R-\min S$. Both operations preserve matching.

## 2. Transfer for general lines

Let the ordered raw positions be $c_i+d_i k$, the first four even and the
last four odd with even steps. Allow negative coordinates and multiplicities
when testing identities. For odd $a$, positive even $T$, $j\in\{1,2\}$,
assume the cubic is $\tau(a+Tk)^j$, with lower moments zero. Four distinct
integer parameters suffice by interpolation, since the separate raw
moment differences have degree at most three.

For odd $x,y$ with $x\equiv ay\bmod T$, take $k=(x/y-a)/T$ and multiply
the positions by $y$. This gives integral positions

$$
y c_i+d_i(x-ay)/T
$$

of unchanged raw parity. Each moment of order $b$ scales by $y^b$, so
the cubic is $\tau x^j y^{3-j}$. With $y=p,x=\pm1$ the new class is
$p\equiv x/a\bmod T$ when $a$ is a unit. The raw sign is $\tau x^j$.
When $x=1$ the map on affine functions of the input is $w(q)\mapsto
p\,w(1/p)$, an involution before reparameterizing and translating.
For a collision, multiplication by $T$ implies $p\mid d_i-d_j$.
Identical functions invalidate a row. Equal slopes and unequal starts
never collide. For distinct slopes solve the linear difference exactly
and keep every integral parameter, including negative values. This
accounts for every exceptional input, including primes dividing a
period when checking a proposed cover.

In particular, a finite cover of all units for the prime column by
such lines would transfer to a square cover by inversion, subject to
finitely many exceptions requiring direct repair. Arbitrary density-one
sets supply no common period. Equal slope multisets give matched
transfers, since $T$ is invertible modulo primes in the class. By
[R4](barrier.md) no finite menu of just that kind gives a cover.
Conversely the original two slope quartets have equal power sums
through degree three by the top coefficients of the moment identities.
A shared slope leaves two triples determined by those three sums, so
unequal slope multisets are disjoint over the rationals. For large primes
the transferred residues are then disjoint as well.

## 3. Explicit split construction

For $t\ge7$, $t\equiv3\bmod4$, $(t,15)=1$ use

$$
 b=(t^2+3)/4,\quad d=b-2,\quad n=(1+b^2)/2,\quad
 u=((t-1)^2+4)/8,\quad v=((t+1)^2+4)/4,
$$
$$
 H=2btd,\quad N=n(t^2-1)(b^2-t^2)/4,\quad
 v\alpha\equiv-u\bmod b,\quad v\alpha\equiv u\bmod td
$$

with the unique odd $\alpha\bmod H$. Direct expansion gives $uv=n$,
$1+b^2=t^2+d^2$, $bt-d=2(t+1)u$ and $bt+d=(t-1)v$.
All of $b,d,n,u,v$ are odd integers by $t\bmod4$ and odd squares modulo 8.
The roots $1,b,t,d$ are pairwise coprime. A common prime of $b,d$
would divide 2. On $t$ the other two reduce to $3/4,-5/4$. Checking
unit squares modulo 3 and 5 excludes both primes from $btd$.
On $b$ we have $t^2=-3$, on $d$ we have $(b,t^2)=(2,5)$.
Substitution shows $n$ and $N$ are units at all odd primes of $H$
and $N$ is even. Thus $(N,H)=2$. In particular $\alpha$ is a unit.

Take an odd $\ell>0$, $T=H\ell$ and $a=(N+\alpha\ell^2)\bmod T$.
For $q=a+Tk$, take $L=\ell,K=(q-N)/\ell$. The congruence
$K\equiv\alpha L\bmod H$ gives integral

$$
 x=(uL+vK)/(2b),\qquad y=(vK-uL)/(2td),\qquad z=(t^2y-x)/n .
$$

Indeed $2bdnz=(bt-d)vK-(bt+d)uL$ is divisible by $n$,
which is coprime to $2bd$. The parities of $x,y$ are opposite,
so $z$ is odd. With $U=(z+2x,z,2y,0)$ and
$\delta=(1,b^2,-t^2,-d^2)$ put $E=U-(\delta+1)/2$, $O=E+\delta$.
These have the required parity. Expanding pair differences about
the midpoints $U_i-1/2$ gives first and second differences zero
by $\sum\delta_i=\sum\delta_i U_i=0$. The third divided by six is

$$
\sum\delta_i^3/24+\tfrac12\sum\delta_i U_i^2
=N+(b^2x^2-t^2d^2 y^2)/n=N+LK=q .
$$

Here $\sum\delta_i^3/24=N$ by equal square sums. The steps in
each quartet are $2t(t+1)+2vtd,2t(t+1),2vb,0$ since $K$ increases
by $H$. They are distinct, since $td>b$ and $vb>t(t+1)$ for $t\ge7$.
This also gives only finitely many ordinary collisions.

For the reciprocal square, take $x_{\rm input}=s=\pm1,y_{\rm input}=p$
in §2. Equivalently use

$$
 p(N+\alpha\ell^2)\equiv s\pmod{H\ell},\qquad
 L=p\ell,\quad K=(s-pN)/\ell .
$$

Use the same linear formulas for $x,y,z,U$ with these $L,K$,
then $E=U-p(\delta+1)/2$, $O=E+p\delta$. All positions are exactly
the transferred ones, so the cubic is $p^3N+pLK=s p^2$.
The congruence is equivalent to exact division and the full condition
on $K$ even for $(H,\ell)>1$. For example $(p,t,\ell)=(10889,7,13)$
works. A local square alone does not give a divisor. At ordinary input
599983, 2055 has the class of 53 modulo 2002 but fails division.

At $p=129404911$, trial division through its square root confirms
primality. With $t=7$, ordinary $\ell=59$ and reciprocal $\ell=487$,
both positive signs, CRT gives $14357979\bmod57523466$. The example
uses divisors outside the bit grid. [The certificate](../results/examples.json)
records full words and exceptions.

## 4. Arbitrarily large local mass

Here is a fresh derivation of the [Cycle 2 sieve](../../cycle2/docs/proof.md).
For the positive reciprocal sign the preliminary condition is
$p^{-1}=N+\alpha\lambda^2\bmod H$ with $\lambda$ a unit. Inversion
preserves the uniform distribution on units. At an odd prime $q\mid H$
the nonzero squares give $(q-1)/2$ distinct outputs before removing
the possible zero output. Thus the eligible fraction is at least
$(q-3)/(2(q-1))\ge1/4$. For each lift of the output the root lifts one
digit at a time, since $2\alpha\lambda$ is a unit. Count each prime once.
Parity is automatic. Write $\rho(t)$ for the CRT product of these fractions.

Take $t=60w+7$, integers $Y\le w<2Y$, $B=\log\log Y$ and
$z=Y^{1/(1000B)}$ for sufficiently large integer $Y$. The polynomial
$btd=t(t^2+3)(t^2-5)/16$ in $w$ is integral, avoids 2,3,5 and has unit
leading coefficient modulo every prime $q\ge7$. Its root count $g(q)$
is at most five. Extend $g$ multiplicatively on squarefree products of
these primes. Exactly $Yg(d)/d+O(g(d))$ indices have $d\mid btd$, by
counting residue classes with endpoint error at most one apiece.

Exclude primes $7\le q\le z$. The independent product
$V=\prod(1-g(q)/q)\gg(\log z)^{-5}$ follows by Mertens, as
$\log(1-x)=-x+O(x^2)$ uniformly for $x\le5/7$. Also
$S=\sum g(q)/q\le5B+O(1)$. Truncating inclusion-exclusion at the
least odd $k\ge100B$ gives a **lower** bound. An index with $d>0$
bad primes contributes $(-1)^k\binom{d-1}k\le0$. The discarded normalized
main tail is bounded by $\sum_{i>k}S^i/i!$.
Eventually $S\le6B$, so the successive ratios are at most $0.06$ and
the first term at most $(6e/100)^{100B}=o((\log Y)^{-6})$.
Endpoint errors sum to at most $\sum_{i=0}^k(5z)^i=Y^{0.1+o(1)}$.
Consequently $\gg Y/(\log Y)^5$ indices survive.

The polynomial is $O(Y^5)$ with absolute constant. Each survivor
has $O(B)$ distinct prime factors by comparison with $z$. Keep one,
delete it and all survivors sharing a factor, and repeat. Each deletion
removes at most $1+O(B)(Y/z+1)$ indices by the five-root bound.
The selected size is $\gg z/(B(\log Y)^5)\ge\sqrt z$ eventually.
Their odd parts are pairwise coprime. Each has $\rho(t)\ge4^{-O(B)}$,
so the sum grows without bound as $Y$ grows. These are arbitrarily
large finite choices. No nesting or prime-tuple conjecture is used.

## 5. From a class to a word

Fix a tolerance $\eta>0$. First fix one collection from §4 whose
locally missed fraction $\prod(1-\rho(t))\le\exp(-\sum\rho(t))$
is below $\eta/2$. This uses independence among odd parts under
uniform reduced residues, with a single common parity. Assign each
eligible reduced class of the fixed common modulus a template and
a root $\lambda$.

For an assigned class take auxiliary primes $\ell\equiv\lambda\bmod H$
outside the factors of $N$ and the whole common modulus. The reciprocal
sum diverges by the fixed progression theorem and partial summation.
The actual divisor requirement $Np\equiv1\bmod\ell$ specifies exactly
one unit class and together with eligibility implies the full congruence
by CRT. For a finite list $Q$ the limiting conditional missed fraction
is $\prod_{\ell\in Q}(1-1/(\ell-1))$. All moduli are fixed here.
Choose finite lists making the further loss below $\eta/2$. The
words for these finitely many choices lose only finitely many inputs to
collisions. Their degrees are bounded by $C p$ for a common fixed $C$,
by the affine formulas and at most one extra position. These constants
may be enormous.

The algorithm takes every admissible $t\le B$ and every odd
$1\le\ell\le B$ in both signs, $B$ now the **base bit length**. It
keeps the minimum by degree, support, $t,\ell$, then positive raw
sign first. Thus all fixed choices eventually participate. It takes
$O(B^2)$ candidates with $O(B)$-bit numbers. Even charging $O(B)$
schoolbook multiplications or divisions at $O(B^2)$ each for truncated
powering, gcd, conversions and checks per candidate gives $O(B^5)$
bit operations. This is a conservative bound for an elementary
implementation. It needs no primality or factorization oracle.

For each fixed $f(p)\to+\infty$ the bound $Cp\le p f(p)$ eventually
holds. Taking the input limit for these fixed data, then letting
$\eta$ decrease, gives density one. The algorithm is independent of
$f$. The good set may depend on $f$. Reflection costs at most one,
so use $f/2$ for the two-sign statement. The union bound pairs this
with the old density-one prime construction. This reasoning also gives
tightness, since for each tolerance a **constant** suffices at that
tolerance. No rate of onset follows.

## 6. A finite two-sign cross-check

Take the first 80 disjoint prime triples $t,b,d$ from the Cycle 2 scan.
For each factor $q$ we check $(-\alpha N/q)=1$ by integer powering.
Divide an input unit by $N$ to write the local tests as $1-x$ and
$1+x$ nonzero squares. The one-sign count is $(q-3)/2$. For the
intersection expand $(1+\chi(1-x))(1+\chi(1+x))/4$ on
$x\ne0,\pm1$. The two single sums are each $-1-\chi(2)$.
The product sum is $-\chi(-1)-1$, since $y^2=x^2-1$ has $q-1$
solutions by factoring. Thus the intersection count is
$(q-6-2\chi(2)-\chi(-1))/4$. Choose one sign across all three factors,
giving twice the product of single fractions minus the product of
intersections. Ordinary primes use $p$ where the reciprocal test uses
$p^{-1}$ and require a divisor of $sp-N$, again one unit root.
Taking the product of template miss probabilities and using a union
bound across the two columns gives [the exact lower bound](../results/local.json)
$0.9999999986898245\ldots$ in the limit with arbitrarily many auxiliary
divisors. This percentage makes no prediction at the measured grid sizes.
