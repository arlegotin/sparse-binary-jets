# Decision memo · 16 December 2026

**Keep the result and offer the solver as an option.** The proof is
stronger than the observed performance. A binary word uses each
position at most once. We want four even and four odd positions with
equal sums, equal squared sums and a difference of six times the target
in their cube sums, odd side first.

## What can we prove together?

For a set of primes of relative density one, eight positions suffice
for p **and** eight suffice for its square. The two words may be
different. Eight is optimal by the weight congruence. A deterministic
algorithm polynomial in input bits achieves this coverage, and the
degree as a fraction of the target tends to zero in density.
The [proof](proof.md) separates a residue test from finding a real
divisor. Many independent templates make the first failure rare.
For each fixed eligible class the chance of missing all suitable
auxiliary prime divisors tends to zero. A finite list of 80 templates
already gives a rigorous **asymptotic** joint lower bound above
99.994%, with the exact value about 99.9949%.

A [separate proof](degree.md) gives degrees at most $p^{1-c}$ and
$p^{2-c}$ together for every fixed $0<c<1/2$ on a density-one set
which may depend on c. The original proposal stopped at $c<1/4$.
Counting with a nonnegative weight equal to one on the primes extends
the range. The stronger search costs up to a constant times
$\sqrt p$ times the target bit length in divisor trials. A finite
catalogue of fixed nonsquare difference patterns has
[zero relative prime density](patterns.md).

## What works now?

For 599983 and 359979600289 the old constructor uses 24 ones each.
Run **python3 -m cycle2 witness --m 599983** and repeat for its square.
The progressions cover four reduced classes modulo 3289286. On the
measured panels, adding the split methods also found both answers
for 16673. That was the only additional paired success.

The [experiment](measurements.md) counted 94794 individual targets.
The combined method gained 552 eight-term answers with zero losses.
Using practical mode alone in place of the old control would lose 161
old answers. The proof mode alone gave zero paired successes.
Even the combined method gave zero on both the holdout and larger
sample. At these sizes the residue condition can pass without an
accessible divisor. A small number of terms can also cost a very
large degree. Keep the old dispatcher and use the explicit union
when the extra work is worthwhile.

## What needs review?

The claims above have local proofs with standard, unconditional
inputs. The stronger degree proof is independent of the
Bombieri–Vinogradov calculation. The checker verifies the finite
algebra and the measured search, with no numerical extrapolation.
Independent peer review, historical priority and the full CTU thesis
comparison remain open. There is no improvement to an arithmetic
window estimate. The cycle-1 truncated clearing cost stays fixed by
the target.

## What would settle D7?

Density one permits infinitely many exceptions. To prove 22 requires
a construction for **every** remaining prime and prime square. To
prove 24 requires one exclusion over **all** degrees. A productive
next test is to fix a missed prime, for example 257, and vary the
template itself. Seek a parametric factorization of $p^j-N_t$ with
the correct divisor class and separated positions, or derive an
obstruction surviving arbitrary pairings and template changes. A
failed menu or degree cap cannot supply that obstruction.
