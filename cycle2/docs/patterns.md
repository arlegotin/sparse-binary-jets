# C2.5. Fixed nonsquare patterns have zero prime density

This is a distinct negative control proposed in the brief, based on
[F1 and F8](../../docs/cubic.md). It concerns a fixed integer vector
$h=(a,b,c)$, with the input prime varying. It does not bound the
coverage of a list that grows with the input.

With the two odd triples $X=Z-h$ and $Y=Z+h$ the norm and cubic
conditions give integral h,Z,

$$
Z\cdot h=0,\qquad
m=abc+aZ_2Z_3+bZ_1Z_3+cZ_1Z_2.
$$

The odd minus even position differences in the chosen pairing are
$a+b+c,a-b-c,b-a-c,c-a-b$ by the quartet formula. Their product

$$
\Delta=(c^2-a^2-b^2)^2-4a^2b^2
$$

is odd, hence 1 modulo 4. Suppose Δ is a nonsquare in the integers.
Then $abc\ne0$ since a zero component makes Δ a square. Eliminating
$Z_3$ gives

$$
c(m-abc)=-ab(Z_1^2+Z_2^2)+(c^2-a^2-b^2)Z_1Z_2.
$$

Below we may ignore distinctness and the other parity tests.

1. If an odd prime s divides both abc and Δ, permute coordinates so
   $a=0$ in the field. Then $b=\pm c$. Since $bZ_2+cZ_3=0$, also
   $bZ_3+cZ_2=0$, including the case $b=c=0$. Expansion gives $s\mid m$.
   For $m=\sigma p^j$ with $\sigma=\pm1$ and j=1,2 this forces p=s.
2. Otherwise $(abc,\Delta)=1$. The negative of an odd square
   is 3 modulo 4. So $|\Delta|$ has an odd prime factor of odd
   valuation. Prescribe auxiliary primes $q\equiv1\bmod8|abc|$, a
   nonresidue at one such factor and 1 at each other prime factor
   of Δ. CRT gives a reduced fixed progression. By reciprocity,
   $(\Delta/q)=-1$ while $(\pm abc/q)=1$.
3. At each such q the displayed binary form has nonzero outer
   coefficients and nonsquare discriminant. A nontrivial zero with
   second coordinate nonzero would give a root of a quadratic with
   nonsquare discriminant. A zero second coordinate forces the first
   zero too. Thus $q\mid m-abc$ implies $q\mid Z_1,Z_2$ and then
   $q^2\mid m-abc$ because q is coprime to c.
4. There are exactly j simple unit roots of $\sigma p^j=abc\bmod q$.
   Of the q lifts of each, just one is a root modulo $q^2$, by the
   invertible derivative. So the forbidden exact-valuation-one
   classes have fraction $j(q-1)/\varphi(q^2)=j/q$. For a fixed finite
   set Q of these primes, CRT and [fixed prime distribution](sources.md)
   bound the upper relative density for this vector, sign and exponent
   by $\prod_{q\in Q}(1-j/q)$. Now enlarge Q. The reciprocal sum in the
   progression diverges, so the bound tends to zero.

A finite union over patterns, permutations, signs and exponents still
has zero relative prime density. The split construction has square
product of the paired differences. C2.5 leaves those and unbounded
families free. It supplies no all-degree exception to D7.

## Audit correction

An initially stronger test asserted divisibility by the **whole**
gcd in step 1. This failed on actual words. A small counterexample
uses E=(0,4,6,8), O=(9,1,3,5) and $m=15$. The pairing gives
$h=(3,3,3)$, $Z=(-2,0,2)$, $\Delta=-243$. Here 3 divides 15 but
the gcd 27 does not. The proof uses only the radical. The regression
test keeps this example and checks all 24 odd-quartet orderings of
the degree-45 representatives. Using only sorted order had supplied
no nontrivial anisotropic divisibility cases in this check. Direct
enumeration at q=17,41 for $h=(1,1,\pm1)$ also checks both signs and
both exponents, with the common-factor case tested separately.
