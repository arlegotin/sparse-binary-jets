# R5 · Measured coverage and ways around matching

## The released choices

All five populations are retrospective. The input is the **positive
primary word selected by v0.3.0** in each square row, fields 8–15
starting at zero. These counts do not classify a prime by all its
possible words. The generator checks both signs by truncated powering,
including the reflection of the selected word. The isolated checker
uses parity moments and verifies matching by multisets, common roots
and the product congruence. It rebuilds the IDs and checks the sealed
uncompressed source data against the old manifest.

| Selected v0.3.0 squares | Prime IDs | Matched | Unmatched | Degree below $p$ | Least observed $d/p$ |
|---|---:|---:|---:|---:|---:|
| Frozen | 9591 | 15 | 9576 | 5849 | 6373/42677 |
| Holdout | 31946 | 0 | 31946 | 20489 | 51997/355427 |
| Stride 100 | 5860 | 0 | 5860 | 3954 | 1418309/9420947 |
| Prefix extension | 36960 | 0 | 36960 | 23834 | 108643/704797 |
| Stride 97 | 6247 | 0 | 6247 | 4572 | 2369639/17306893 |
| Total | 90604 | 15 | 90589 | 58698 | 2369639/17306893 |

Matched IDs were 3, 5, 7, 11, 13, 23, 29, 37, 41, 43, 53, 59, 79, 109
and 1103. A matched pair has a nonzero multiple of $p$ as its gap.
Therefore $d\ge p$. The Cycle 3 conjectural ceiling
$37d^3\le1310^3p^2$ excludes matching for $p>1310^3/37$, i.e. from
60759217 onwards. The particular grid family already has gap
$b^2p\ge169p$, excluding that ceiling for all $p\ge13$. This is an
intrinsic limitation of matching for this optimization problem.

## The controlled comparison

Each column below uses the **base** bit length $B$ even for $p^2$.
Use all admissible $7\le t\le B$, positive odd $w\le B$, both raw
signs and no other source of answers. Each cell gives hits / abstentions.
A hit is a verified minimum-weight witness. Pairing uses the same ID
and either square column. The old primary pipeline had all 90604 pairs
at its separate budgets.

| Panel and complete hit records | Trials per method | Ordinary $p$ | Ordinary $p^2$ | Reciprocal $p^2$ | Pairs |
|---|---:|---:|---:|---:|---:|
| [Frozen](../results/frozen.json) | 306628 | 40 / 9551 | 0 / 9591 | 43 / 9548 | 0 |
| [Holdout](../results/holdout.json) | 1594968 | 115 / 31831 | 1 / 31945 | 120 / 31826 | 0 |
| [Stride 100](../results/large.json) | 497130 | 21 / 5839 | 1 / 5859 | 19 / 5841 | 0 |
| [Prefix extension](../results/prefix.json) | 2217600 | 127 / 36833 | 0 / 36960 | 153 / 36807 | 0 |
| [Stride 97](../results/prospective.json) | 615608 | 27 / 6220 | 0 / 6247 | 18 / 6229 | 0 |
| Total | 5231934 | 330 / 90274 | 2 / 90602 | 353 / 90251 | 0 |

All three pairwise intersections are empty. In particular there is no
common square-hit subset for a paired degree comparison. Each hit ID
gave just one accepted candidate in its method, with zero collisions
on congruent grid inputs. The respective counts with $(H,w)>1$ were
61, 2 and 57. A unit-only implementation would lose these successes.

| Successful outputs only | Minimum degree | Lower median | Nearest-rank p95 | Maximum degree |
|---|---:|---:|---:|---:|
| Ordinary $p$ | 3692 | 664353 | 15811321 | 3126195681 |
| Ordinary $p^2$ | 4896256291 | 4896256291 | 15083233447821 | 15083233447821 |
| Reciprocal $p^2$ | 140418376 | 87264557355 | 3338924418754 | 239441476099618 |

The bit grid tests very few divisors, and small divisors can leave a
large complementary factor. Relative-density guarantees begin only
after arbitrarily large fixed finite choices fit inside the budget.
These measurements give neither a speedup factor nor a useful onset.

### Cost of the one-process generation

On macOS 26.7.1 arm64, Python 3.14.6, the recorded cold payload generation
took 10.686 wall seconds, 10.661 CPU seconds, and peak RSS 151552000
bytes by `resource.getrusage(RUSAGE_SELF)`. Wall time includes other
machine activity. The following clocks exclude interpreter startup
and separate panel parsing and prime generation from the three grid loops.
Shared lazy progression construction is charged on first use.

| Stage | Wall seconds | CPU seconds |
|---|---:|---:|
| Old primary words with reflections | 7.435 | 7.419 |
| Ordinary prime grid | 0.340 | 0.340 |
| Ordinary square grid | 0.501 | 0.500 |
| Reciprocal grid | 0.561 | 0.560 |
| Local bound | 0.093 | 0.092 |
| Seven caps | 0.234 | 0.234 |
| Barrier and explicit examples | 0.286 | 0.286 |
| Catalogue | 0.651 | 0.651 |

Timing is emitted separately on replay. The tables give one observation,
without a claim about repeatability of elapsed times.

## An unmatched family below 33

For the first [historical line](../../jets/families.py), $a=4003$,
$T=5102$. Its even slopes are $0,118,76,42$ and its odd slopes
$112,6,90,28$. For $ap\equiv s\bmod T$, $s=\pm1$, use
$p c_i+((s-ap)/T)d_i$. Modulo $p$, the positions are $s d_i/T$
up to common translation, hence disjoint across the two sides for
$p>118$. The raw coefficient is $s p^2$.

The eight coefficients of $p$ after clearing $T$ are
$0,-23378,-151168,15546,5742,11696,-151088,-25350$.
Their span is 166714. Including the intercept spread and shift
gives degree at most $(166714p+118)/5102+1<33p$ on these progressions.
The residues 3635 and 1467 modulo 5102 already exceed 118.
At $p=8737$ the word is

~~~text
0 137 215459 218836 258870 268703 278899 285492
~~~

Both signs of the raw line count for the positive target by normalization.
Since 2551 is prime, the resulting lower relative density is
$2/\varphi(5102)=1/1275$. Meanwhile $F(33)=0$.

## One bounded catalogue

Use exactly the two benchmarks and 30 outputs of
`jets.families.affine(120)`. The scope is that generator's output.
For its triples $X=(a,x+2pk,y+2qk)$ and $Y=(b,u+2rk,v+2sk)$
use the [Hadamard reconstruction](../../docs/cubic.md) with common
offset $-\sum X$ before halving, so the first coordinate is zero.
Here $p,q,r,s$ denote slope parameters. Equality of squared slope norms
gives $p+q\equiv r+s\bmod2$, making the steps even. Reverse the parameter
if the step of the target is negative and shift to the least positive
residue. Verify each normalized line by four moment evaluations.
The isolated checker instead solves each slope pair's congruences by
Bézout, joins their dot products, and checks all polynomial coefficients.

There are 31 unmatched and one matched rows before deduplication.
The [full catalogue](../results/catalogue.json) includes all 26
original integer collision entries, counted per row, and both
transfers per row. None of those transfers has an integral collision.
Counting both raw signs and merging equal reduced classes gives

| Eventual coverage of these lines only | Classes | Relative density |
|---|---:|---:|
| Matched | 2 | $1/360$ |
| Unmatched | 60 | 0.00144708389784 |
| Union | 62 | 0.00422084199812 |
| Added by unmatched lines | — | 0.00144306422034 |

The unit 1 modulo the recorded common period misses every row.
The generator separates groups with coprime odd parts before CRT
inclusion-exclusion. The checker uses inverse residues and a prime-power
decision tree. Exact fractions are in the catalogue.

**Additional calculation within this catalogue.** For a strict cap
on slope, compare
$\max_i(Tc_i-ad_i)-\min_i(Tc_i-ad_i)$ with $rT$.
Every class passing strictly gives a word of degree $\le rp$ for
all sufficiently large primes there, regardless of bounded offsets.
At 33 the two classes above survive. At 169 ten unmatched classes
survive, giving the unrestricted lower relative density

$$
 \liminf_X\frac{\#\{p\le X:D_8(p^2)\le169p\}}
                  {\#\{p\le X:p\text{ odd prime}\}}
 \ \ge\ \frac{1836021993581}{1280541946715625}.
$$

The numerator counts odd input primes. This is about 0.1434% at a
cap where $F(169)=0$. These lower bounds use only this finite list.
Neither determines the unrestricted density or a minimum degree.
