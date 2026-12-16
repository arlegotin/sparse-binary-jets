# Decision memo · Use the short search first

**Recommendation.** Keep the new solver opt-in. Use the bounded
native search for a short word, exact patterns to understand a
miss, and the complete degree query when the proposed degree is
small. Keep the old split solver available because it has a separate
asymptotic guarantee. No default, branch publication or tag changed.

## What became possible

For each of 47,397 original prime IDs we produced eight positions
for the prime and another eight for its square. The earlier union
had 54 pairs. No old successes were lost. The consecutive prefix
now covers all 78,497 odd primes through one million. The prespecified
sample in $(10^7,2\cdot10^7]$ added 6,247 pairs. Every square in that
sample passed the first normal search. Only the smaller-column
prime targets there were already in the dense interval.

The dense run separately certifies all 50 million positive odd
magnitudes through 100 million, and reflection covers their negatives.
The largest minimum degree divided by the cube root of the magnitude
on the verified domain is exactly $1310/\sqrt[3]{37}$. The upper
certificate checks each word. A complete obstruction at degree
1,309 and two words at 1,310 make the constant necessary. Most
individual words could still be shortened. Independent exhaustions
gave minima 156 for 257, 840 for its square and 846 for 16,673,
all on both signs.

## What failed and why it matters

First hits were unreliable guides to degree. The retrospective
recipe needed 988 replacements. The separate first-orbit solver
returned 10,217 indices of degree at least $2^{63}$ among 94,794
original answers. The worst case can persist even after optimization.
For $468253^2$ all 803 restricted patterns through height 39 fail
at every degree. Through 40 the shortest degree has 40 digits.
A pattern outside this family succeeds at 399,929. Thus the
search restriction itself can cause the extreme delay.

The required heights on the original, extension and prospective
panels are exactly 40, 39 and 38. Each statement combines a full
positive list with one all-degree exclusion below the threshold.
Changing search order can affect first choices, counts of work and
costs. It cannot change these extrema or invalidate an already
checked word.

## What remains open

A finite catalogue can be perfect on these panels and cover a
vanishing fraction eventually. The [growing-menu argument](growing.md)
also rules out sufficiently slowly growing nonsquare catalogues in
relative prime density. The bound is asymptotic and potentially
ineffective. The algebra and analytic arguments await external review.
No historical priority or unrelated arithmetic improvement is claimed.

The [D7 decision](../../docs/decision.md) still needs an eight-term
construction for **every** odd prime and its square, or an all-degree
obstruction for one such target across **all** patterns. A violation
of the proposed degree bound by itself would leave that question
open. For the next experiment, fix the square column first and
search for a way to select a split pattern and an actual divisor
for each input, with a proof covering the residue classes that
currently require auxiliary primes. Use the exact nonsquare
optimizer as a control on the hard cases. More fixed nonsquare
patterns alone cannot supply the needed universal argument.
