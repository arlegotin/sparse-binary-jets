# Decision memo · 16 December 2026

**Keep the Cycle 3 dispatcher. Stop looking for a universal fixed
multiplier within matched words.** For another mathematical investigation,
focus on unmatched constructions. The evidence supports a sharp distinction
between how often matching eventually works and how short a word it gives.

## What became possible

We want eight different positions whose first three Taylor coefficients
at $-1$ vanish and whose fourth equals $p^2$. Matching means the four
evens can be paired with the four odds so each difference is a multiple
of $p$. Call the least possible largest position under this restriction
$M(p)$.

One deterministic search works for almost all primes with degree at
most $p$ times **any fixed function tending to infinity**, however
slowly it grows. Each fixed multiplier, even a huge one, misses a
positive fraction. Both statements can hold because that missed
fraction shrinks toward zero as the allowance increases. The proof
actually gives a reduced arithmetic progression missed by each fixed
budget apart from finitely many primes.

The [algorithm](transfer.md) inverts a prime-line residue to turn a
linear target into a square. A divisor of $1-Np$ supplies the missing
integer parameter. Every fixed finite list needed for a prescribed
error tolerance eventually fits inside a grid polynomial in the bit
length. On the converse side, matching bounds the four scaled gaps.
Only split quadratic forms contribute positive density. Their exact
classes give [a rational cap calculation](density.md), and a
[biased choice of residues](barrier.md) proves a finite union of these
classes always leaves space.

The first positive mass occurs at $14524538/85943$. At equality
one class passes, with density $1/432000$. The limiting distribution
puts twice that mass at this point because a second class approaches
from above. At multiplier 170 the exact density is about **0.0168062%**.

## What still fails

Of 90604 square words selected by Cycle 3, 15 matched. Fully 58698
had degree below $p$, impossible with matching. The small reciprocal
grid found 353 square words versus two with the ordinary square formula.
The ordinary prime grid found 330 prime words. **No complete pair**
appeared under these budgets. The old primary pipeline produced all
pairs. The new proof gives no useful finite onset or speed guarantee.

The same transfer also works without matching. For instance the
unmatched word for $8737^2$ has degree 285492, below $33p$. Within
[one audited catalogue](measurements.md), ten unmatched progressions
give an unrestricted lower relative density of about 0.1434% at
$169p$, where matched success has density zero.

## What would change the decision

[D7](../../docs/decision.md) still requires an eight-term construction
for **every** odd prime and its square to give 22, or an unrestricted
all-degree impossibility for one target to give 24. A progression on
which matching fails below a budget allows larger words and unmatched
words. The next concrete experiment is to generate disjoint slope
quartets with equal first three power sums and solve for integral
intercepts giving a primitive linear target. Test whether their
classes can close gaps such as residue 1 left by the bounded catalogue.

R1–R5 survived local review. The [ledger](sources.md) distinguishes
proofs, finite checks and open questions. Outside review is most
valuable for split necessity and the tilted-measure bound. This work
makes no priority or unrelated arithmetic-window claim.
