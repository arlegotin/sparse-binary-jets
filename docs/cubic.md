# Cubic search and additional infinite families

D1 supplies sharpness at weight eight. F1–F3 concern **minimum degree
at that weight**. F4–F6 are independent of any finite exclusion.

## F1. Complete signed coordinates

The even quartet E and odd quartet O must have equal sums and sums
of squares, with odd-minus-even cube difference 6m by D3. Conversely
these conditions suffice. Write A for half either sum. Odd squares
sum to 4 mod 8, hence an odd number of evens are 2 mod 4, so A is odd.
For E take $X=(E_1+E_2-A,E_1+E_3-A,E_1+E_4-A)$, similarly Y for O.
Inverting gives $2E=A+H(X)$ entrywise where
$$H(x,y,z)=(x+y+z,x-y-z,-x+y-z,-x-y+z).$$
The offset sums of orders 1,2,3 are 0, four times the norm squared,
and 24 times the product. Expanding cubes after dividing by two gives
$$\|X\|^2=\|Y\|^2,\qquad \prod Y-\prod X=2m.$$
The triples are odd. Within each one, the six half differences of H
are the pairwise sums and differences up to sign. Thus repeated
absolute entries are exactly the forbidden collisions and the quartet
diameter is the sum of the two largest absolute values. Permutations
and flips of two signs permute H. Conversely these 24 operations
account for all orderings, by distinctness and the inverse formula.

All offsets of an odd triple agree modulo four. Its entry sum is
its product plus two modulo four by checking entries ±1 mod four.
Thus for odd m the two conditions $A+\sum X=0,\ A+\sum Y=2$
mod four are consistent. Choose the smallest such A at least minus
the overall minimum offset. All later choices are common even shifts.
This proves reconstruction and the need to check the **whole** degree.

## F2. Complete algorithms

* Triples. Enumerate odd $0<a<b<c$ with $b+c\le D$. In each squared
  norm bucket sort the positive products. For indices i<j take the
  positive difference in the positive and the negative copy separately.
  For every ordered i,j including equality take the sum (negative to
  positive). This exhausts unordered pairs of the signed list, including
  tied keys. Zero differences cannot match. A sorted scan can stop when
  the difference exceeds twice the largest absolute request. Reverse
  the pair for the negative target. Partition by floor(norm/8) modulo
  the partition count. Each odd square is 1 mod 8 so preselecting a
  using its square quotient has no carry. Each norm appears exactly once.
* Quartets. Subtract the smallest exponent of a solution. A pure
  coefficient changes by the sign of that translation. Enumerate every
  even quartet containing zero, retaining all third sums and positions
  by (sum,sum of squares). Stream all odd quartets and compare every
  third sum in the matching bucket. A matching normalized word gives
  its own sign and gives the other sign at one greater degree.
  Applying the inclusive cap again is necessary. Further even shifts
  never improve degree. No modular division or packed integer is used.
* Both algorithms retain one representative per common even translation
  orbit for counting, minimizing by (degree,sorted support). This does
  not discard equal-key triples. At cap 70, for example, (9,13,45)
  and (5,27,39) have identical norm and product. Every accepted
  representative is evaluated directly and each selected minimum is
  also checked by truncated powering. The small-cap test compares
  complete multisets, including multiplicity. Candidate and rejection
  counters in the JSON refer to the search before and after the signed
  reconstruction separately. Matched pairs generate two signed attempts.

## F3. Finite scope

See the [signed table](degrees.md). Degree starts at zero. At 269 the
two signs of 1 are absent, at 270 both occur, including the negative
word 0,13,19,36,128,133,269,270. There are 100,232 unsigned triples
and 7,601 norms at 270, and 400,995 anchored even and 13,232,835
streamed odd quartets. The two independent algorithms agree at 269,
270 and 360 on **all requested** signed minima, tie breaks and counts.
Later caps use only F2 triples and only remaining misses. At 360,
17 is absent. Its first positive witness occurs at 582.
Every odd prime ≤251 and each of their squares works, for each sign.
This implies weight eight for all odd $|m|\le251$ by D7.
No inference about a global exception follows from a finite exclusion.

## F4. A collision-free class covering primes and prime squares

For **every integer k**, use
$$X=(47,55+66k,105+148k),\quad Y=(37,93+94k,79+132k).$$
Their squared norms agree and the product difference is
$2(207+10342k)$. To check, substitute k=0,1,2 in both polynomials
(degrees ≤2). The possible absolute collisions within X have roots
$(\pm47-55)/66,(\pm47-105)/148,-50/82,-160/214$.
For Y they are $(\pm37-93)/94,(\pm37-79)/132,14/38,-172/226$.
None is integral. F1 proves weight eight for $m\equiv\pm207\bmod10342$,
using an extra shift for sign when needed. Degree grows at most linearly
in |k|, as all offsets do. In particular $3103^2=207\bmod10342$.
Every prime $p\equiv\pm3103\bmod10342$ has its square covered.
Both the prime and square statements give infinite classes by
Dirichlet's theorem (both residues are units). This does not require
the prime itself and its square to be in the same class. For example
20477 is prime by trial division through 143 and has support

    2 13 43 60 150 157 281 282

Neither sign of 20477 lies in either progression supplied in the brief.

The supplied affine lines are stored in BENCHMARKS. The first has no
integral collisions even for negative k. The second has just k=0,
where the two odd 121's coincide and 1,23,5293 are valid steps for
121739. Check by solving every pairwise linear equation. Four distinct
regular sample values give the polynomial identities at orders 0–3
since all slopes are even. For example take k=1,2,3,4. Translating
each sample by an even amount is harmless because vanishing of the
lower entries then holds also before translation by invertibility.
The second class is ±383 modulo 2002. The first extends to all k.

## F5. How the class was found

Set $X=(a,x+2pk,y+2qk), Y=(b,u+2rk,v+2sk)$. Bucket positive
increasing slope pairs by $N=p^2+q^2=r^2+s^2$, and require $apq=brs$.
Choose positive coprime odd a,b, with the four slopes jointly primitive.
For common dot product H write $w=py-qx,z=rv-su$. Then
$w^2-z^2=N(b^2-a^2)$, so factor the right side, taking positive
w−z. Recover the four constants by dividing
$(pH-qw,qH+pw,rH-sz,sH+rz)$ by N. Solve the four linear congruences
requiring each numerator to equal N modulo 2N. Incrementally intersect
the permitted progression of H with the next congruence by gcd and
inversion. The search with unscaled slope bound 120 returns 30 primitive
linear candidates, 11 without any integral collision. F4 is the smallest
step among those 11 besides the supplied 5102. The other rows are kept
as data, with their exceptional parameters. No row intersects the 49
positive misses at cap 360 even after allowing either sign. Among rows
with no exceptions F4 is useful for its small slopes and square class. This is a restricted search.
In a separate square search we required the three coefficients of
$(\prod Y-\prod X)/2$ to equal $f^2,2fg,g^2$ with gcd(f,g)=1.
For odd constants in [−9,9] distinct in absolute value within each
triple and positive increasing slope pairs through 6 there were no
matches. The square consequence in F4 uses modular arithmetic instead.

## F6. A second construction with a free parameter

Let $t\ge7$ be 3 mod 4 and coprime to 15. Put
$$b=(t^2+3)/4,\quad d=b-2,\quad n=(1+b^2)/2,\quad
u=(t^2-2t+5)/8,\quad v=(t^2+2t+5)/4.$$
These are odd, $uv=n$, $1+b^2=t^2+d^2$, and b,t,d are pairwise
coprime. Also n is prime to btd (reduce its two formulas).
Use odd k satisfying
$$vk=-u\bmod b,\qquad vk=u\bmod td.$$
This gives one class modulo 2btd. Set
$$x=(u+vk)/(2b),\quad y=(vk-u)/(2td),\quad z=(t^2y-x)/n.$$
The first two are integers of opposite parity. To see the third is
integral, multiply its numerator by 2btd. The result is
$t[(bt-d)vk-(bt+d)u]$, divisible by n since
$bt-d=2(t+1)u, bt+d=(t-1)v$. Thus z is odd.

Use paired differences $D=(1,b^2,-t^2,-d^2)$ and midpoints
$L=(z+2x,z,2y,0)$. Take $E_i=L_i-(D_i-1)/2-1$ and $O_i=E_i+D_i$.
These have the claimed parities. The actual midpoints are $L_i-1/2$.
Since $\sum D_i=\sum D_i L_i=0$, sums and sums of squares agree.
Expanding cubes about the midpoints gives
$$m=\sum D_i^3/24+\sum D_iL_i^2/2
=\frac{n(t^2-1)(b^2-t^2)}4+\frac{b^2x^2-t^2d^2y^2}n=m_0+k.$$
For the middle equality substitute the expression for nz. Factoring
the difference of squares gives the last equality. An even translation clears negative positions.
When k advances by 2btd the increments in x,y,z are vtd,vb,2t(t+1).
The four increments in L are distinct since $td>b$ and
$vb>t(t+1)$ for t≥7. Hence at most twelve integer parameters can be
lost per class. Test their linear equations exactly. For t=11 there
are **none**, giving all $m\equiv\pm19237\bmod19778$.
Other collision-free choices include t=23,31,43.

There are infinitely many primitive choices of the progression.
For any prime dividing b, t or d respectively, reduce $m_0+k$ using
the two congruences above. The three expressions in their respective
fields are
$$-(2+t)/(1+t),\qquad 799/2048,\qquad -(10+3t)/(5+t).$$
For example $u/v=(t^2-2t+5)/(2(t^2+2t+5))$.
The first can vanish only at 7 with t=−2 mod 7 by $t^2=-3$.
The middle requires 17 or 47. The last requires a divisor of 55
by $t^2=5$, hence 11 with t=4 mod 11 (5 is excluded).
Thus $t\equiv7\bmod(4\cdot3\cdot5\cdot7\cdot11\cdot17\cdot47)$
always works. Each such class contains infinitely many primes even
after removing its finitely many potential collisions. No covering
of all prime classes is claimed.

## F7. Divisor variation and a limit on fixing the paired differences

In F6 replace u,vk in the expressions for x,y by uL,vK with L,K odd.
The divisibility proof for z still applies, as does the parity argument.
The result is $m=m_0+LK$ provided
$$vK\equiv-uL\bmod b,\qquad vK\equiv uL\bmod td.$$
If the F6 class was a modulo H=2btd, these conditions including oddness
say $K=L(a-m_0)\bmod H$. For fixed positive odd L this gives a class
$m_0+L^2(a-m_0)\bmod LH$ with at most twelve exceptions. For t=7,
L=29 the answer is **30963 modulo 58058** with no exceptions. The
eight lines have intercepts and slopes

    -4290 -262 -674  60   -4289 -93 -723 -61
     2730  112  442   0    2730 112  442   0

No same-parity intercept difference is an integral multiple of its
slope difference, and $1515^2=30963\bmod58058$. Independently, the
two classes in F4 and F6 **work simultaneously** for every prime
$p\equiv42363935\bmod102272038$. This residue is 19237 modulo
19778 and its square is 207 modulo 10342. The common modulus is a
multiple of both, and the residue is a unit.

Factoring $m-m_0$ and testing all positive divisors as L gave no hit
on the 212 signed prime and square inputs with t=7,11,23,31,43.
Here is a stronger limitation than that finite failure. For all five
of these t, **any pairing** of that particular pattern of four
differences fails for both signs of every $m\equiv829\bmod102641$.

Indeed suppose a solution has paired differences
$(1,b^2,-t^2,-d^2)$ in some order. Its midpoints are half-integral.
Subtract the fourth one from all of them. The first two resulting
midpoints have the same parity, and so do the last two, by the
residues of the four differences modulo four and even starts.
Thus they are $(z+2x,z,2y,0)$ for integers x,y,z. Equality of squares
forces $nz=t^2y-x$. Consequently the F6 identity requires
$$n(\pm m-m_0)=(bx)^2-(td\,y)^2.$$
For t=7,11,23,31,43 respectively reduce modulo 11,11,7,31,43.
In every case neither sign matches the right side for any x,y.
Each modulus divides 102641. Run **python3 factor_probe.py** to
enumerate all residue pairs and verify the interpolation and CRT tests.
Reversing all differences is covered by swapping the two quartets and
shifting one place.

This limitation is genuine. The positions
0,97,143,294,742,857,1013,1074 give 829 without the restriction.
Also 652797589 modulo 1061513222 lies in the excluded class and in
F4's class 207 modulo 10342, with coprime parameters. Infinitely many
primes are thus covered by F4 while escaping all five fixed patterns.
This is a modular obstruction **only after fixing differences**, in
accord with D7. It gives no all-degree exclusion for unrestricted words.

## F8. Alternative conic coordinates

For comparison set X=Z−h, Y=Z+h in F1. Odd triples give integral
Z,h with opposite coordinate parities. The norm condition becomes
$Z\cdot h=0$. Expanding both products for $h=(a,b,c)$ gives
$m=abc+aZ_2Z_3+bZ_1Z_3+cZ_1Z_2$. If h vanishes then m is zero.
Otherwise permute to put a nonzero component last. Eliminate
$Z_3=-(aZ_1+bZ_2)/c$ to get
$$c(m-abc)=-ab(Z_1^2+Z_2^2)+(c^2-a^2-b^2)Z_1Z_2.$$
Recovery requires exact division, the parity conditions, distinct
absolute entries and F1 reconstruction. The test suite checks the
identity and division on representatives from the degree-45 join.
