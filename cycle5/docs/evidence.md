# Finite results and replay

Figures here are for primitive, unmatched directions in the fixed
coordinates of [Geometry](geometry.md). All starts are allowed. A line
in the tables is a representative after the stated symmetries. It can
give two signed events in each column. Events from distinct lines may
overlap. The denominators in this note measure three different things,
namely parameter pairs, prime classes, and a finite list of slopes.

## Direction census

| Maximum absolute primitive half step | Positive product pairs | With one odd per triple | Productive |
|---:|---:|---:|---:|
| 41 | 12 | 11 | 0 |
| 42 | 14 | 12 | 1 |
| 80 | 115 | 78 | 10 |
| 120 | 288 | 191 | 27 |

The [positive table](../results/positive.json) includes the rows before
the parity shortcut. Each pair consists of different sorted triples of
equal squared length and equal product with joint gcd one. The first
obstructing primes in increasing order accounted for 145 rejections
at 2, 106 at 3 and 10 at 5. All 27 survivors have a constructed
primitive line and a checked specialization. Every positive decision
is infinite by Geometry §5. No step or permanent-collision identity
removed another survivor. Reflection and the quaternion approach agree
on every decision. The first productive nonzero direction at height
42 is $(7,30,36),(9,20,42)$.

The [zero table](../results/zero.json) includes 1,981 directions
through 120. There were 19 with two zeros on one side, 613 further
parity rejects, 571 incompatible first-coordinate parities and 748
remaining directions with no line. Thirty directions gave one essential
line each. The two programs use different orders of solving the integer
equations. One works from the four axial congruences, the other solves
each determinant equation for an odd pair first, then joins axial
progressions. The first line occurs at height 33. The height-42
threshold applies only to **nonzero** product.

### What the parameter fraction measures

For the specific quaternion basis and slice in [Counting §2](counting.md),
the chart data at the first positive survivor are as follows.

| Prime | Modulus | Passes in finite and infinity charts | All projective residues |
|---:|---:|---:|---:|
| 2 | 128 | 16 + 0 | 192 |
| 3 | 9 | 3 + 3 | 12 |
| 5 | 25 | 4 + 0 | 30 |
| 7 | 49 | 35 + 7 | 56 |
| 13 | 169 | 0 + 13 | 182 |

The product of the five pass fractions is exactly $1/3360$. The
checker counts primitive residue **pairs** before dividing by the free
unit action of size $\varphi(L)$ at each modulus $L$. In expanding
centered boxes of side $2B$, each primitive class modulo the combined
modulus $M$ has
$$
 \frac{4B^2}{M^2}\prod_{q\nmid M}(1-q^{-2})+O_M(B\log(2B))
$$
coprime pairs. Use Möbius inversion on divisors coprime to $M$, with
boundary errors $O(B/d+1)$ through $d\le B$ and tail $O_M(B)$.
No primitive class contains the origin. Deleting finitely many
exceptional rays has zero limiting cost. This proves the parameter
fraction for this matrix. A different rational parametrization can
change it. It is not a fraction of primes.

## A transferable line

The [seed](../results/seed.json) has $m=5059,T=27826$ with arrays

~~~text
c    0  1528  798  804  37  1481  1055  557
d    0  -132  -86  -74  -2  -126  -104  -60
~~~

There is exactly one integral ordinary collision, $k=14$, target
394623. The reciprocal residues for the positive and negative raw
signs are 18547 and 9279 modulo 27826. Both have no integral reciprocal
collisions. Their leading cost is $21592958/13913$ and their eventual
degree offsets for positive output are respectively $-66/13913$ and
$13979/13913$. Even though both reach new prime classes, this is a
high price in degree.

The checker tests trial primality, raw class membership, parity, signed
moments and normalized words independently of the generator, including
by raising $-1+z$ to each exponent modulo $z^4$.

| Base prime | Source | Raw sign | Positive output | Degree |
|---:|---|---:|---|---:|
| 530591227 | Seed | + | Ordinary | 2515448 |
| 50593 | Seed | − | Ordinary | 1793 |
| 213329 | Seed | + | Reciprocal square | 331086332 |
| 621451 | Seed | − | Reciprocal square | 964491149 |
| 530591227 | Historical 4003 | + | Reciprocal square | 17337707922 |

See [all five words](../results/cases.json). For $p=530591227$,
$2515448^4<p^3$ and $17337707922<33p$, checked by integer
multiplication. In order, the two positive supports are

~~~text
0 114361 533431 876398 1105220 1371925 2477349 2515448
0 8319737 13084658369 13289739886 15720975030 16318124153 16937320579 17337707922
~~~

This illustrates a joint bound at a single input. The [prime theorem](counting.md)
uses many lines as $X$ increases.

## Historical reconciliation and exact gains

The [pinned catalogue](../../cycle4/results/catalogue.json) includes one
matched entry. All 31 other entries have zero centered slope product.
After permutation and sign changes they recover precisely the thirty
zero-product representatives above. For example the rows with
$(m,T)=(1099,5102),(4003,5102)$ both have normalized slopes
$(0,11,42,0,21,38)$. The transformed starts are
$(19,-7,31,11,-5,35)$ and $(19,29,53,11,47,41)$. Flip the last two
coordinates in each triple of the first start, reverse the parameter
to preserve the rates, then add twice the normalized slope vector.
This gives the second start. The transverse pairs $(635,925)$ and
$(-635,-925)$ have the same absolute determinant difference 290.

The [coverage record](../results/coverage.json) stores the full lcm and
exact rational numbers as numerator and denominator strings. To audit
the old union, invert prime classes and merge equal residues at equal
periods. Among distinct periods only 126893966 and 306607082 share
an odd factor, with gcd 58. Subtract their compatible pairwise
intersections, each of mass $1/\varphi(\operatorname{lcm})$.
The resulting group and all remaining individual periods have
pairwise coprime odd parts and common parity, hence independent unit
coordinates by CRT. This recovers the old exact union $u$ on 62 events,
including the matched row.

The seed period is twice the prime 13913 and has gcd 2 with the entire
old lcm. Its two unit events give exact eventual mass
$$
 u'=u+(1-u)\frac{2}{13912}.
$$
By [fixed-progression equidistribution](sources.md) this changes
**0.4220841998% to 0.4363995989%**, a gain of about **0.0143153991
percentage points** with no degree cap. In particular 213329 lies in
a seed class and no old class. Unit 1 still misses. Each old gap gets
a positive proportion of hits and retains a gap.

### Repeating the gain

Use $r=-42+2839200h,s=13$ for any integer $h$. The pair stays
coprime since $13\mid2839200$ and $13\nmid42$. The vector $W/520$
is an integral polynomial in $h$, fixed modulo $4\cdot3\cdot5\cdot7
\cdot13$, since the increment is 520 times this modulus. Thus it
stays primitive by the minor bound and the seed valuations. Its
step is an integer polynomial of degree four (nonzero leading
coefficient in $F$), always $2\bmod4$, and local primitivity persists.
At $h=0$ the step is $2\cdot13913$. At $h=1$ its residue modulo 13913
is 11899. To avoid any finite list of odd prime factors use
$h\equiv1\bmod13913$ and $h\equiv0$ at the other listed primes.
Take $h$ large to avoid zero steps and obtain arbitrarily large
$\varphi(|T|)$, since $\varphi(n)\ge n/2^{\omega(n)}$.

Consequently any finite catalogue leaving reduced mass $b>0$ uncovered
can be augmented by this family with gain $2b/\varphi(|T|)$, taking
$\varphi(|T|)>2$. This works even for an old period with a higher
power of two, since the new period has only one factor two. Iterating
with fractions below $2^{-j-2}$ at step $j\ge1$ keeps a positive gap
at every finite stage uniformly, by the sum bound on those fractions.
No conclusion about natural density of an arbitrary infinite union
or impossibility of some other finite cover follows.

## Reciprocal leading cost experiment

All positive-product directions satisfying the parity test through
height 500 were included. This gives 5,056 directions, 191 through
120. Their ordered compact JSON list with final LF has SHA-256
`0f952285d3ada27d044f61a208d5c7605958a654d8d5bcacd29b1dc85e732ea3`.
The [cost table](../results/cost.json) gives all seven projected lines
with $R\le500$, in increasing exact order.

| Height | $m$ | $T$ | $R$ |
|---:|---:|---:|---:|
| 93 | 52759 | 204070 | 17935321/102035 |
| 270 | 182797 | 3263974 | 58863006/233141 |
| 93 | 31187 | 1728670 | 222187568/864335 |
| 418 | 852091 | 14402682 | 2888915021/7201341 |
| 99 | 1684313 | 4890718 | 1070680697/2445359 |
| 450 | 7924847 | 18438782 | 4184253027/9219391 |
| 74 | 618289 | 5010066 | 1161525761/2505033 |

The least in this search has $U=(-37,-7,-157,-109,5,-119)$ and
$v=(-3,-62,-72,-8,-18,-93)$. None has $R\le169$. Four rows have
height at most 120. Both implementations exhaust **all 500 heights**
at the same leading cap. The conclusion applies to the nonzero branch
within that slope height, with no intercept cutoff. It does not exclude
finite small-prime successes at a literal cap, higher slopes, or other
word constructions. The historical zero-product class below $33p$
underscores the distinction.

For each listed line the file contains the first prime above the ordinary
rate spread avoiding collisions in each of four signed column classes.
All fourteen reciprocal examples are units modulo every period and each
lies in exactly its own event among the old classes, seed and seven lines.
The same is true of the two reciprocal seed examples. The
`test_exclusive_classes` check implies that each of those sixteen events
has positive marginal mass even against all the others by taking its
example modulo the **combined** lcm. Unit 1 misses all 78 events.
The percentage above counts **only** the seed added to the old list.
No summing of overlapping percentages is needed.
