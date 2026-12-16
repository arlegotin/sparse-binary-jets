# Cycle 2 claim ledger • opened 16 December 2026

Baseline HEAD 66d2775dbe05fe3f7dd750790b159a336f8a7ef7 on clean main.
Cycle-1 manifest SHA-256
641edf07ceecbafd274b43673ab1900927c4c60de07f7ba17aa1c2a036f8989f.
Use cycle2/ only, with regenerable data under .runs/cycle2/. No
publication, tag or remote changes. C2.1 through C2.5 entered as
**proposals from the cycle-2 brief**. Priority is unresolved.

|Claim|Dependencies|Opening status|
|---|---|---|
|C2.1 joint progression|D1, F6–F7, pairwise collision test|599983 arithmetic reproduced, progression under review|
|C2.2 eligible classes and 80 patterns|C2.1 map, CRT, reciprocity, fixed PNT in AP|pending|
|C2.3 density one, bit solver|C2.2, elementary template sieve, Mertens|pending|
|C2.4 degree saving|C2.3 families, separate mean-square argument, Bombieri–Vinogradov|pending|
|C2.5 fixed nonsquares|F8, anisotropy, fixed PNT in AP|pending|

The baseline reference script, standalone verifier, all 27 unit tests,
six mutations and five-pattern probe passed. Both 599983 targets cost
24 under the old dispatcher and eight via the supplied factors.
Before tuning, freeze primes in (2,100000] and (100000,500000], plus
every 100th prime in (1000000,10000000], counting from one. Hash the
compact decimal JSON array followed by one LF. No handpicked inputs
were added to the panels. Compare python3 -m cycle2.panels with results/panels.json
inside cycle2/. Joint success always joins on the same input prime.

## Closing review

“Proved” here means a complete local argument with the indicated
standard inputs. It does not imply publication, priority or formal
proof assistant verification. The [literature record](sources.md)
lists the exact external dependencies.

| Claim | Closing status | Primary evidence |
|---|---|---|
| C2.1 | Proved. The supplied class is disjoint from F7. Solving the second congruence also gives a second residue and the two negatives. | [§1](proof.md), examples.json and standalone checker |
| C2.2 | Proved. Exact finite bound 0.9999489988052513… in the limit. | [§§2–3](proof.md), templates.json and trial division |
| C2.3 | Proved. The union of the two bad columns has density zero. Positive bit search includes every fixed finite list eventually. | [§§4–5](proof.md), explicit exceptional fraction |
| C2.4 | Proved using the unconditional maximum-over-residues estimate, also follows from C2.6. | [Parts I, II, IV](degree.md) |
| C2.5 | Proved for fixed odd-difference nonsquare patterns. Full-gcd strengthening refuted by 15. | [Separate proof](patterns.md) and literal quartet tests |
| C2.6 | Added here. Proved for each fixed c below 1/2 by a Selberg weight and integer variance. | [Parts I, III, IV](degree.md), exact weight tests |
| Universal D7, endpoint 1/2, effective onset, minimum degree of new words | Open or unclaimed | No all-degree obstruction or general construction obtained |

The factor search, one-worker replay and multiworker comparison are
[finite measurements](measurements.md). The degree proofs are
independent of benchmark success. The nonsquare obstruction is
independent of the positive sieve. No change was made to the cycle-1
decision proof, original manifest or public dispatcher.
