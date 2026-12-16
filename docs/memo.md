# Decision memo • 16 December 2026

**The uniform overhead in dimension four is 22 or 24.** The
[reduction](decision.md) survives review. For a jet listing the Taylor
coefficients at −1, overhead means the number of ones beyond the
absolute value of the constant coordinate. At target (0,27,0,4)
congruence leaves weights 6 and 22 up to 22. Even after allowing
repeated residues, all 2,403 possible binomial triple sums modulo 27
exclude six. A 22-position word gives equality. Every mixed tail in
the only weight class of concern admits eight positions beyond any
cutoff. In particular

    python3 -m jets verify --support 10,13,39,40,113,114,118,119 --target 0,2,1,0

The key sign in the mixed proof follows by evaluating a temporary
signed polynomial at 1 modulo 16. The conclusion improves November's
20–28 interval. A universal 22 now requires eight positions for every
odd prime and its square in the pure cubic coordinate. One all-degree
exception forces 24. That decision remains open.

**Finite result.** The [signed table](degrees.md) gives exact minimum
degrees at weight eight for all 53 odd primes through 251 and all
53 corresponding squares. Both signs of 1 first occur at 270.
The last case found was 61², with minimum degree 3,140 for both signs.
Independent engines agreed through the requested 360 table. Larger
exclusions use the signed-triple search only. The miss at 360 for 17
disappears at 582. Allowing any weight gives both unit signs at
degree 30 using 24 positions. The [complete tradeoffs](length.md)
cover all 503 signed targets from −251 to 251. The unrestricted table
reaches ±1068.

**Infinite results.** [F4 and F6](cubic.md) add classes beyond the
two benchmarks. Every integer congruent to ±207 modulo 10342 works,
including squares of primes congruent to ±3103. A second construction
gives primitive progressions for infinitely many parameter choices.
[F7](cubic.md) covers both p and p² for all primes p congruent to
42363935 modulo 102272038.
The small direct square search gave no primitive square identity.
[H1–H6](higher.md) establish the full pure-weight classification
from order four onward. The two-order construction reduces the log
of the additive degree bound from order 2^r to O(3^(r/2)).
[The unrestricted degree proof](length.md) gives the proposed sharp
leading constant at every fixed order. The repair costs can still be
substantial in the measured range.

**Arithmetic relevance.** Under the stated local assumptions, substituting
ε = ξ/p sends the base to −⟨p⟩/p injectively. The full clearing cost
of a nonempty word is its degree. After truncation it is the maximum of
zero and j−vₚ(aⱼ) over nonzero coordinates. Shortening a word helps
only the first cost. [No arithmetic estimate improved](cost.md).
[Priority remains unresolved](literature.md).

**Next experiment.** Fixing five patterns of paired differences leaves
infinitely many provable holes even with unlimited degree. For example
each rejects 829 despite a direct degree-1074 witness. Extend the
search to primitive difference vectors with nonsquare product. Use the
binary quadratic form on the midpoint differences to separate local
failures from failures of integral representation. The aim is to find
a rule choosing a suitable vector from the prime or square itself.
A fixed list needs a coverage proof and collision checks.
