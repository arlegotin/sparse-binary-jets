# Decision for Artem

**Keep this as a research note and seek mathematical review before
a public release. Keep the existing practical solver.** The useful
result is a limit on a whole search strategy. Eight positions may
start wherever we wish for each prime. Once their rates of motion
are fixed, even an infinite supply of starts reaches a vanishing
fraction of primes under any fixed power saving in the degree.

## What changes

For the productive nonzero-product case we can actually count how
fast the success set grows, up to a subpower factor. With cap
$p^{3/4}$ the exponent is $7/8$. The lower proof builds many different
progressions and controls their overlaps. For the explicit rates
$(7,30,36),(9,20,42)$ the same exponent survives a separate requirement
on the same prime, a square answer below $33p$. At $p=530591227$
the two actual degrees are 2515448 and 17337707922.
[Counting](counting.md) gives the full range and dependencies.

Two restrictions also apply to adaptive searches. At that cap even
switching among all primitive unmatched half steps through
$X^{3/44-\eta}$ for fixed $0<\eta<3/44$ gives zero relative density.
This is a necessary growth constraint with no converse. For a fixed
finite productive nonzero menu even a saving factor that tends to
infinity arbitrarily slowly drives the fraction to zero, with the
precise common-budget convention in [Uniformity](uniform.md).

## What the software adds

* A decision for all starting positions of a direction. The first
  productive nonzero pair is at height 42. The 27 positive decisions
  through height 120 have constructive certificates. The 261 failures
  have explicit local obstructions. All 31 unmatched historical
  lines lie in the finite zero-product branch, including one duplicate.
* The height-42 seed reaches $213329^2$ where every old reciprocal
  class misses, at degree 331086332. It adds about 0.0143154 percentage
  points of limiting prime coverage to the uncapped square catalogue.
  An endless sequence of strictly positive finite gains can still
  leave a uniform gap.
* Two complete searches through height 500 with nonzero product and
  reciprocal leading cost at most 500 found the same seven lines.
  Each adds classes. The best leading multiplier is about 175.776.
  The historical zero-product example already gets below 33 on its
  classes. These results give no practical reason to change defaults.
  The [finite evidence](evidence.md) identifies precisely what was counted.

## Release boundary

The proposed checkpoints survived. A duplicate-generation error in
a development verifier was fixed before sealing and is covered by
a regression. All results are local. The theorems depend on the
[listed analytic inputs](sources.md) and have no external review,
formal proof or priority claim. There is no predicted onset for the
asymptotics and no new solver benchmark. The seven-line minimum
concerns leading span within the specified search only.

The decision between 22 and 24 still requires a construction for
**every** odd prime and its square, or one unrestricted all-degree
exception. Neither a gap in these directions nor a count of primes
settles that question. I would stop this investigation here. The
next useful scrutiny is independent review of the conic reduction,
the modulus multiplicity argument and the two uniform estimates.
