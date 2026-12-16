# Claim and source ledger · 16 December 2026

This is a local research release for review. The computations are
independently replayable. Proof here means a mathematical argument
with stated dependencies, subject to external review. No priority,
peer review or proof-assistant verification is claimed.

| Claim | Status and origin | Dependencies and scope |
|---|---|---|
| C3.1 and C3.2, signed reconstruction and kernel | Proof. Cycle 1 and cycle 3 brief, rederived | [Geometry](proof.md) uses integral Taylor data. All-degree conclusions require the stated family. |
| C3.3, both signs through $10^8$ | Finite verified result. Pilot result independently regenerated | [Two streams](measurements.md), D1, ceiling, direct checker, 37 lower exhaustion. Different search orders may change the witnesses. |
| Original 47,397 pairs, alternative recipe and 988 repairs | Finite verified results. Pilot benchmarks | [Panels](measurements.md). No pilot files available. Both new code paths start with ID lists. |
| Prefix through one million and every 97th prime in the next interval | Finite verified results from this cycle | [Prespecification](design.md). Extension closes the prefix, stride sample is a systematic test. No distributional inference. |
| C3.4, 25 iterates and fixed-pattern degree | Proof. Proposed in brief | [Automorphism and lines](proof.md), $n\ne0$, fixed positive primitive indefinite h. The case $n=0$ is separate. |
| C3.5, complete all-degree criterion | Proof with classical proper reduction | [Representation classes](proof.md), including content, signed n and full modular roots. No unrestricted absence conclusion. |
| Sharp height 40 on original panels | Finite verified result. Pilot conjecture | [Threshold witnesses and exclusion](measurements.md) depend on C3.4–5. Other first-hit heights are upper certificates unless separately exhausted. |
| Heights 39 and 38 on the two added populations | Exploratory finite verified results from this cycle | Positive catalogues plus all-degree exclusion of one selected square per panel, chosen after the experiment. |
| C3.6, exact family optimization | Proof and finite critical example. Follow-up to optional objective | [Least unit and norm cutoff](minimum.md). Complete menu through 40 on the specified square. This optimality is family-specific. |
| Global examples 257, 66049 and 16673 | Additional finite verified minima, both signs | [Examples](../results/degrees.json) and independent packed-product exclusions. Independent of indefinite reduction. |
| G1, small growing menus have vanishing relative prime coverage | Proof under review. Single bound proposed in brief, paired cutoff developed here | [G2–G5](growing.md), uniform Siegel–Walfisz, quadratic reciprocity and an integer sieve. May be ineffective. Covers varying preselected menus. |
| Bounded positive-discriminant y cutoff | Heuristic | A failed box is unresolved. The successful words are verifiable independently of this cutoff. |
| Sharp upper bound on **every** odd input, or $C_4=22$ | Open | Neither a density result nor a finite certificate handles every prime and square. A degree counterexample alone cannot prove 24. |

## Baseline and differences

The tag v0.2.0, initial local main and control archive were all
`9bd9c3692a6d6ba127befa3edd3b479e5949a7f9`. The checkout
started clean. The pinned cycle 2 manifest hash appears in
[design.md](design.md). Its internal baseline is deliberately
`66d2775dbe05fe3f7dd750790b159a336f8a7ef7`.
The previous two generations of code and data remain unchanged.
The optional companion archive was unavailable. The comparison
is to the brief's stated results. No digest match is claimed for its
unavailable CSV encodings.

A clean archive passed reference_check.py, the first verifier,
27 tests and six mutations, the cycle 2 suite of 24 tests and
eleven mutations, the optimized isolated cycle 2 verifier and
the cycle 2 review. The old union gave 24 terms of degree 132 on
257. In a separate two-worker replay with a serial legacy control,
all three old summaries and the embedded raw hashes, template,
example and population files agreed. See the [baseline protocol](../../cycle2/docs/replay.md).
No baseline correction was required.

The cycle 3 population and budget freeze is commit **50b420c**.
The pilot recipes, endpoints, 37 lower target and proposed single
sieve estimate are inputs. The following differences matter.

* A first dense count stopped partway through the final c. The final
  counter traverses that whole height. The emitted words were unaffected.
* A first sparse implementation used the period-128 mask from y equal
  to its parity, despite starting the interval farther along. A
  retrospective regression was the square of 8922107. With the masks
  disabled the pattern $(2,39,120),\sigma=1$ gave a valid word.
  Rotate by $\lfloor y_{\min}/2\rfloor\bmod64$ before clipping.
  The running prospective process was interrupted before inspecting
  its results. The fixed version restarted all panels at the same
  budgets. The four-file generator digest was
  `cb388ad6855b20339cfe0be8418dfa231b10a5c10e61666a0972b65143d20526`.
  No panel-dependent rule was added. The original implementation
  error and its repair qualify the prospective run.
* During independent extension verification the checker initially
  bounded the entire modulus $4|t|$ by the trial sieve range for
  $|t|$. The square of 16048937 exposed the difference. Stripping
  the two-part first makes the odd part fit the bound. The checker
  verifies the product of prime powers including that two-part.
  No generator records changed. An earlier argument mismatch in the
  filter-report checker was also corrected before the final replay.
* Without the companion's local degree improvement, the first proper
  representatives had much larger indices. C3.6 was implemented
  separately. Its results do not retroactively improve the
  [first-hit comparison](../results/comparison.json).

The independent checks included a separate review of the analytic
extension. The rational unit check, alternate kernel orientation,
primitive and imprimitive candidates, cold generator and original
signed moments are separate validation paths. Small boxes were
also compared to literal integer iteration. The implementation uses
explicit checks under optimization. The source manifest fingerprints
all top-level cycle 3 Python, C++ and header files. Three-worker
records agreed with cold one- and four-worker rebuilds on all
26 mathematical payloads including uncompressed bytes. The one-worker
build used the individual stages, with additional cells for later
experiments. The four-worker build used the single replay command.
New certificates were absent during generation. Sealed data were
copied back only for the comparison. The full stream and additional
ten-million Taylor checks passed with optimized Python.

## Mathematical sources and what they supply

* The [cycle 1 decision](../../docs/decision.md), D1, D3 and D7,
  gives the weight congruence, the 22 witness and the reduction to
  primes and squares. [Cubic coordinates](../../docs/cubic.md),
  F1–F3 and F8, give the predecessor transforms. Cycle 2
  [patterns](../../cycle2/docs/patterns.md) C2.5 supplies the
  fixed-menu obstruction including the correction about the radical.
  The [density](../../cycle2/docs/proof.md) and
  [degree](../../cycle2/docs/degree.md) results use split patterns.
  They are separate arguments and are not assumed in C3.1–6.
* Corentin Perret-Gentil, EPFL semester project,
  [The correspondence between binary quadratic forms and quadratic
  fields](https://c.pgdm.ch/publications/correspondence-bqf-qf.pdf#page=22),
  §1.4, Algorithm 1.54 and Lemma 1.55 on printed p. 21, Proposition
  1.60 on [printed p. 23](https://c.pgdm.ch/publications/correspondence-bqf-qf.pdf#page=24).
  These give the right neighbor, termination and proper reduced cycle
  for primitive integral forms with positive nonsquare discriminant.
  They apply also for square factors in the discriminant.
  C3.4 and M1–3 derive the required automorphism, degree and
  coverage statements directly.
* Ben Lynn, [Binary Quadratic Forms](https://crypto.stanford.edu/pbc/notes/numbertheory/form.html),
  the two unnumbered primitive representation theorems near the end.
  The first-column argument transfers to signed t by Bézout. A root
  of the discriminant congruence concerns *some* class of forms.
  Identifying the given proper class is an additional step.
* J. Sorenson and J. Webster, [Strong Pseudoprimes to Twelve Prime
  Bases](https://arxiv.org/pdf/1509.00864#page=2), v1, Theorem 1.1.
  The least composite strong pseudoprime to the first twelve prime
  bases exceeds $2^{64}$. The production factor routine uses this
  finite bound only below $2^{64}$ and requires exact divisors.
  The negative-certificate verifier instead factors by trial division.
* M2 supplies a proof of the continued-fraction approximation
  criterion, including the rational certification variant.
  G3 uses Tom Sanders, [Topics in Analytic Number Theory, Theorem
  4.8](https://people.maths.ox.ac.uk/~sanders/tant/notes.pdf#page=21).
  The uniform statement and all other analytic dependencies are
  given in the [analytic source ledger](growing.md#sources).
  In particular the ordered-pair conclusion needs the smaller
  cutoff exponent $\epsilon/2$ and an overlap check.

The [earlier literature ledgers](../../docs/literature.md) and
[cycle 2 sources](../../cycle2/docs/sources.md) give further context.
Historical overlap remains unresolved. No inference about
cryptography or arithmetic-window estimates is made.
