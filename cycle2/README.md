# Eight positions for a prime and its square

**Cycle 2 · Local research release · 16 December 2026**

Choose distinct nonnegative exponents k and add their monomials
$X^k$. Make the value and first two derivatives zero at −1, with
third derivative $6m$. **For almost every prime p the minimum is eight
monomials for m=p and eight for m=p².** The two words may differ.
Here “almost every” means the fraction of exceptional primes up to X
tends to zero as X grows. Proving that even one prime or prime square
has no eight-term word at **any** degree would settle the dimension-four
overhead at 24. The alternatives 22 and 24 remain open.

The proof gives a deterministic search polynomial in the number of
input bits. Its degree divided by the target tends to zero in prime
density. A second, more expensive search gives, for every fixed
$0<c<1/2$, the simultaneous bounds

$$
D_8(p)\le p^{1-c},\qquad D_8(p^2)\le p^{2-c}
$$

on a density-one set. Here $D_8$ fixes weight eight. The stronger
range above the brief's $c<1/4$ comes from a separate argument in this
cycle. These are local mathematical results awaiting external review.
Priority remains unresolved.

**Usefulness today.** Of 47397 prime inputs, adding the split searches
to the old solver increased paired successes from 53 to 54 and
individual eight-term answers from 304 to 856. On the disjoint
31946-prime holdout, individual gains were 144 primes and 234 squares
with **zero paired successes**. Keep the union opt-in. The asymptotic
result gives no threshold for high finite success rates.

## Try it at repository root

Python 3.11+ and the standard library suffice.

    python3 -m cycle2 witness --m 599983
    python3 -m cycle2 witness --m 359979600289
    python3 -m cycle2 witness --m 16673 --mode union
    python3 -m cycle2 certificate --templates 80
    python3 -m cycle2.review
    python3 -m unittest discover -s cycle2/tests
    python3 -m cycle2.mutations
    python3 -I -O cycle2/verify.py cycle2/results/manifest.json

The first pair used to cost 24 terms each in the dispatcher. The
new words have eight terms and degrees 12369 and 15834885213.
Every witness can be checked directly from its exponents. A search
miss is inconclusive.

| Mode | Intended use |
|---|---|
| practical | Default in cycle 2. Bounded factor search with both signs and nonunit factors. |
| union | Preserve the old control, take the best verified eight or return the old upper bound. |
| proof | Search all admissible t and odd L through the input bit length. No lookup. |
| power, degree | More expensive theoretical searches for the quarter and half exponent ranges. |
| one, prime, positive, frozen | Reproduce the five-template benchmarks. |

## Read the evidence

* [Decision memo](docs/memo.md) and [claim ledger](docs/ledger.md)
* [Main proof and exact progression](docs/proof.md), [degree proof](docs/degree.md), [fixed nonsquare obstruction](docs/patterns.md)
* [Benchmark results](docs/measurements.md), [replay and record format](docs/replay.md), [source ledger](docs/sources.md)
* [Release manifest](results/manifest.json), [explicit witnesses](results/examples.json), [80 templates and exact fractions](results/templates.json)
* [Cycle 1 decision](../docs/decision.md) and [construction F6–F8](../docs/cubic.md)

The original dispatcher and manifest remain unchanged. No
publication, tag or remote update is part of this cycle.
