# R4 · A progression missed at each finite radius

**Claim.** For every fixed finite multiplier $r$, some reduced
progression of primes has no matched word of degree $\le rp$, apart
from finitely many exceptions. Hence $F(r)<1$ even though $F(r)\to1$.
This proof audits Appendix A of the brief. The altered probability
measure below is used only to exhibit a residue. It gives **no**
lower bound of 29.7% on the ordinary missed prime fraction.

## 1. Reduce to avoidance

Use [R3 `1–4](density.md), taking an integer ceiling first if needed.
After ignoring finitely many primes, every square-product possibility
has primitive roots $A<C<D<B$, as there, and satisfies one of

$$
 p^{-1}\equiv s(N+\beta w^2)\pmod{2Fw},
 \qquad F=ABCD,\quad s=\pm1,\quad
 \beta=\alpha\ \text{or}\ \alpha^{-1}\bmod 2F .
$$

Here $w$ is odd, and $90\mid N$ forces $(w,30)=1$. In particular
$p^{-1}\equiv\pm N\bmod q$ at **every** prime $q\mid w$. No cancellation
of nonunits is involved. There are finitely many candidates, even when
the pairing or method varies with the input.

This also explains the affine variant in the brief. For an infinite
rational affine design with paired differences $p\delta_i$, each
$\delta_i$ is integral by taking two distinct primes. Fix one raw sign
on an infinite subset. The midpoint identity is polynomial, after
division by $p$ as in R3. At zero its midpoint vector cannot be zero,
or the linear term in $p$ would vanish. The resulting rational null
direction forces square product by the determinant in R3. Alternatively
each fixed affine design already has a finite eventual multiplier.
The argument below needs no affine hypothesis.

## 2. A biased distribution of inverse residues

Take the lcm of any finite candidate list. Choose independently at each
odd prime power $q^e$ a uniform unit subject to the condition that modulo
$q$ it avoid $\pm N$ for **all** eligible primitive quadruples with
$C^3<q$. At 2 take the unique unit. To count the exclusions set $C=c$
and $x=(B-D)/2$. Then

$$
 x(x+D)=(c^2-A^2)/4,\qquad 0<x<c/4.
$$

There are $(c-1)/2$ positive odd choices of $A<c$ for odd $c$, and
each $x$ determines $D,B$. With $k=\lfloor(q-1)^{1/3}\rfloor$,
at most $2\sum_{c=1}^k(c-1)c/8=k(k^2-1)/12\le(q-1)/12$ units
are excluded, even counting both signs. There are none for $q\le343$
since $c\ge7$. At level $q^f$, $1\le f\le e$, the probability of
any particular residue is at most $\lambda/\varphi(q^f)$ with
$\lambda=12/11$, since lifts remain uniform.

For each fixed quadruple all primes of $w$ must now be at most $C^3$,
or its event is empty. Also $B=x+(C^2-A^2)/(4x)<C^2$ and $F<C^6$.
Every prime of $F$ above 343 can be tilted, **including** those at most
$C^3$. Charge the factor $\lambda$ once per such distinct prime.
Use $\varphi(Fw)\ge\varphi(F)\varphi(w)$ at overlaps, allowing a
second charge for primes of $w$. Since
$\sum_{j\ge1}1/\varphi(q^j)=q/(q-1)^2$, the probability of all
candidates for this quadruple combined is bounded above by

$$
 \frac{4\lambda^{\omega_{>343}(F)}}{\varphi(F)}
 \prod_{7\le q\le C^3,\ q\ {\rm prime}}
 (1+\lambda q/(q-1)^2).
$$

The four counts are the two signs and two assignments. The midpoint
sign $h$ makes no change to the congruence. Extending a **bound**
to all smooth $w$ is permissible even when the finite lcm has smaller
prime powers.

## 3. Uniform elementary estimates

Put $X=C^3\ge343$. Convexity yields

$$
 1+\lambda q/(q-1)^2\le
 [(1-1/q)^{-1}(1+1/(q(q-1)))]^\lambda.
$$

The logarithmic correction before taking the power is at most
$\sum_{n\ge7}1/(n(n-1))=1/6$. For the other factor write
$\theta(X)=\sum_{q\le X}\log q$ over primes. Divisibility of
$\binom{2n}n$ gives $\theta(2n)-\theta(n)\le2n\log2$.
Sum up to the least dyadic endpoint at least $X$ to get
$\theta(X)<4X\log2$. Keeping the first power of each prime in the
factorial and integrating the increasing logarithm gives

$$
 X\sum_{q\le X}(\log q)/q-\theta(X)
 \le\log(X!)\le X\log X-X+1+\log X .
$$

The difference in changing the denominator from $q$ to $q-1$ is at
most $\log(2)/2+\int_2^\infty 2\log v/v^2\,dv=1+\tfrac32\log2$,
using decrease of the integrand for $v\ge2$.
Hence $\sum_{q\le X}\log q/(q-1)\le\log X+3.9$, since
$5.5\log2+(1+\log X)/X<5.5(0.7)+7/343<3.9$.

In the finite Euler product $\prod_{q\le X}(1-q^{-s})^{-1}$ the
absolute logarithmic derivative on $s\ge1$ is bounded by the preceding
sum. At $s=1+1/\log X$ the product is at most the full sum
$\sum_{n\ge1}n^{-s}\le1+\log X$ by integration. Integrate the derivative
bound back to 1, remove 2,3,5 and use $\log343>5.8$. This gives

$$
 \frac{e^{1/6}}{\log X}\prod_{7\le q\le X}(1-1/q)^{-1}
 \le\frac4{15}(1+1/5.8)\exp(1/6+1+3.9/5.8)<1.97<2.
$$

The product in §2 is thus bounded by $(6\log C)^\lambda$.
Set $a=49/50$. The factor $q^{1/50}(1-1/q)$ increases with $q$.
It exceeds 1 from 19, exceeds $\lambda$ from 344, and the product at
7,11,13,17 exceeds $4/5$. All four small factors are below 1, so a
subset costs no more. Additional powers increase the ratio. Raising
to the 50th power verifies the comparisons. Thus

$$
 \varphi(F)/\lambda^{\omega_{>343}(F)}\ge(4/5)F^a .
$$

It remains to sum the majorants $5(6\log C)^\lambda F^{-a}$.

## 4. Directed finite computation and analytic remainder

Through $C=1000$ enumerate $A,C,x$ from §2. Stop increasing $x$
when $D\le C$, since $D$ decreases. Keep odd, pairwise coprime
roots prime to 30. Conversely every required quadruple determines
this unique triple. Let $j,k$ be the bit lengths of $C,F$, respectively.
By $F<C^6$ we have $k\le60$. With $\log2<0.7$ set

$$
 W=\lceil(21j/5)^{12/11}\rceil,\quad V=\lceil100\cdot 2^{k/50}\rceil .
$$

Then $\lceil10^{12}WV/(20F)\rceil/10^{12}$ bounds the individual
contribution from above. The [certificate](../results/obstruction.json)
records per-$C$ counts and rounded sums. There are 222812 quadruples,
total 262231471352 units, less than $0.263$ after scaling. The isolated
checker fixes $x$ first and joins on $A^2=C^2\bmod 4x$. It verifies
both tables by adjacent integer powers and compares every bin.

For $c=C>1000$, $F>A c^3$ and there are at most $c/4$ choices of
$x$. Since $A^{-a}\le c^{1-a}/A$, integrating over preceding
intervals of length two after the first odd term gives
$\sum_{A<c,\ A\ {\rm odd}} A^{-a}\le c^{1-a}(1+\log(c)/2)$.
With $b=4a-3=23/25$ the remaining sum is bounded by

$$
 \frac54 6^\lambda
 \sum_{c>1000,\ c\ {\rm odd}}
 c^{-1-b}(\log c)^\lambda(1+\tfrac12\log c).
$$

Both summands after expansion decrease beyond 999 since
$(\lambda+1)/\log999< b$. Take half the integral from 999.
Put $u=\log c$ and $l=\log999$. For $k=\lambda,\lambda+1$ use
$(u/l)^k\le\exp(k(u-l)/l)$ to bound the tail by

$$
 \frac58 6^\lambda 999^{-b}
 \left(\frac{l^\lambda}{b-\lambda/l}
 +\frac{l^{\lambda+1}}{2(b-(\lambda+1)/l)}\right)<0.44 .
$$

The directed checks use $6.906<l<6.907$, $6^\lambda<7.065$,
$999^{-b}<0.001741$ and $l^\lambda<8.24$. For logarithms and
exponentials [the generator](../obstruction.py) takes terms through
order 30 and bounds the rest by the last term times $x/(31-x)$.
[The verifier](../verify.py) takes terms through order 49 and adds
at most $5/4$ times the next term for $0<x<8$. All other comparisons
use rational arithmetic and integer powers.

## 5. Finish by CRT

The tilted union bound is below $0.263+0.44=0.703$. Some assignment
avoids every split candidate. Invert it modulo the finite lcm, or
start with the unique class modulo 1 for an empty list. For each
nonsquare pattern and sign from R3, choose a fresh inert odd prime
outside all earlier factors and $2\Delta N$, and one unit lift
modulo its square with $v_q(s-pN)=1$. The argument in R3 supplies
infinitely many such auxiliary primes. CRT combines all requirements
into a single reduced progression. Only the finite common-factor
exceptions remain possible. The fixed progression theorem gives
positive prime density there. This proves the claim without any
assumption about how a matched word is found.

At 170, the 60 eventual split classes project to 48 residues modulo
2002, missing 1. This certifies **split avoidance only**. At 3 there
are 44 ordered zero-sum gap tuples. Thirty require $p=3$, six force
the all-one collision, and eight are permutations and signs of
$(1,1,1,-3)$ with $\Delta=-3$, $N=-1$ after orientation.
For $p\equiv254\bmod3025$, we have $p\equiv4\bmod25$ and
$p\equiv12\bmod121$. The values $p+1,p-1$ have valuation one at
5,11 respectively, both inert for $-3$. This progression excludes
3 as well. Hence it excludes **every** matched word through $3p$.
It imposes no obstruction on unmatched words or larger degrees.
