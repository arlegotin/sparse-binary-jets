# Replay and audit log

Use Python 3.11+ from the repository root. All computations are local,
CPU only, and use the standard library. The source ledger is separate.
The commands below need no browser, network service, paid solver or
compiler. Temporary search files live under .runs/ and are ignored.

## Quick independent checks

~~~sh
python3 reference_check.py
python3 verify_results.py results/manifest.json
python3 -m unittest discover -s tests
python3 mutations.py
python3 factor_probe.py
python3 frontiers.py 1
python3 frontiers.py | diff -u docs/frontiers.csv -
python3 degree_table.py | diff -u docs/degrees.md -
~~~

The supplied script was copied unchanged. The separate verifier imports
no project code. It enforces canonical decimal strings and recomputes
jets from positions by a coefficient ratio recurrence. It checks the
modulo-27 obstruction, unit gaps, F4, the split-family interpolation,
reported counts and coverage. It **independently repeats** the degree-36
unrestricted search using binomial columns and complements. It checks
350 JSON witness records, including repeated examples in independent
runs, and 2,137 shortest words in the CSV. Only a complete sweep
justifies the larger negative results. The verifier can also take a
single JSON witness in place of the manifest.

The frontier script uses the two published degree tables and reruns
both weight-eight engines through degree 88 on the additional composites.
Its CSV can be regenerated independently of the Markdown table.
The factor probe tests the larger divisor family and the separate
restricted obstruction in F7. It has no bearing on the search coverage.

## CLI and public conventions

~~~sh
python3 -m jets verify --support 0,1,3,4 --target 0,0,3,-3
python3 -m jets verify --support '' --target 0
python3 -m jets construct --target 0,27,0,4
python3 -m jets construct --target 0,-2,-1,0 --weight 8
python3 -m jets construct --target 0,0,0,1 --objective length
python3 -m jets construct --target 0,0,0,0,0,-13
python3 -m jets sweep --degree 269 --coefficients 1,-1 --engine quartets
python3 -m jets sweep --degree 270 --coefficients 1,-1 --engine triples
python3 -m jets sweep --degree 360 --coefficients=17,-17 --engine triples
python3 -m jets sweep --degree 582 --coefficients=17,-17 --engine triples
~~~

Use comma-separated ASCII decimal integers with no leading zeroes,
spaces or plus signs. Use the equals form of an option when a negative
list starts with a minus. Input order of positions is immaterial.
Public words forbid repetitions, booleans and negative positions.
Output supports are sorted. Empty length is zero. Python integer
arithmetic is exact, subject to available memory and interpreter
limits on decimal conversions. The sparse evaluators never index an
array by the largest exponent. Horner and the prefix oracle are
intentionally limited to modest degrees by their intended use.

* **construct** defaults to small weight. Dimensions 1–4 accept general
  targets. The specified-weight interface covers compatible W at least
  |a₀|+8 in dimension four. Oversized requests there return an
  incomplete symbolic recipe before allocation. The expansion limit
  is 100,000 positions. Other modes have separate CLI limits. For
  dimension four, pure odd cubics use the table, selected progressions,
  then trial divisors through 100,001. Failing that, the general
  construction still gives a witness of weight at most 24. A request
  for exactly eight in an unresolved case returns incomplete.
  The CLI makes no automatic optimality claim about a returned word.
  Above dimension four only pure targets are supported, with CLI
  expansion through order 12. Large orders can be very expensive,
  including the independent powering check.
* **length** accepts pure targets of orders 1–3 within the grid limit.
  It uses the exact linear optimum and, for cubics in the CSV, the
  unrestricted optimum. Else it selects the shortest among the
  constructive methods L1, L4 and L6 with compact blocks. Degree is
  measured after all repairs. For arbitrary large orders the L1 and
  L4 functions are available directly in jets/length.py.
* **sweep** searches odd signed cubic targets at **exactly eight**
  positions through an inclusive degree. The JSON keys record explicit
  signs. The command reports an absence only after all partitions
  finish. A witness has its own verified_witness status. The enclosing
  result carries minimum_degree_at_weight or absent_within_cap.
  All-degree weight conclusions use the proofs. No missed target is
  assigned infinite degree.
* For other small examples, import prefixes or frontier from jets.dp.
  The prefix routine exposes the initial empty state then one snapshot
  per position. Without an exact-weight key it keeps only the cheapest
  support per jet, since future increments are identical. With weight
  in the key it keeps one support per exact state and prefix. Recording
  a support whenever the least weight strictly decreases yields all
  undominated pairs. Small-set tests compare the attainable states at
  each prefix against all 32,768 binary words through degree 14.

## Search profiles and reproducibility

~~~sh
python3 -m jets audit --profile core --out .runs/core
python3 verify_results.py .runs/core/manifest.json
python3 -m jets audit --profile research --out .runs/replay --workers 3
diff -qr results .runs/replay
python3 -m jets audit --profile research --out .runs/replay --workers 1 --resume
~~~

Core runs the small certificates, affine and square searches, both
sparse inductions, length measurements, unrestricted oracle and
independent unit searches at 269 and 270. Research adds both 360
sweeps and then the triple engine on just the misses at 720, 1080,
1800, 2700 and 4050. See the [scope table](degrees.md).
The expected triple partitions at these six caps are 4,4,12,32,96,256.
Every quartet sweep and each smaller unit sweep has a single partition.
The audit requires exact agreement of signed representatives, statuses
and counts wherever both engines run. Algorithm identity covers the
search, arithmetic and record code. Case files also bind the engine,
ordered targets, cap, exact weight and partition rule. Worker count
does not affect the mathematical output. All keys use Python integers.

Each partition writes a temporary sibling file and renames on success.
Interrupted work gives no new complete record. Missing indices can
be inspected against the expected list in .runs/checkpoints/NAME/case.json.
Rerun with --resume to compute only missing partitions. A changed
case or hashed search source rejects resumption. Use a fresh output
directory and omit --resume for a clean test. A sweep can specify
--folder .runs/custom --parts 4 --workers 3 --resume with the triples
engine. An old completed output can survive interruption of a later
run, so check the exit code and source manifest before relying on it.
Manifest digests check integrity only. Timings are intentionally
excluded from the deterministic results.

For an isolated reproduction on the current committed branch use

~~~sh
work=$(mktemp -d)
git archive HEAD | tar -xf - -C "$work"
(
  cd "$work" || exit 1
  python3 -B reference_check.py &&
  python3 -B -m unittest discover -s tests &&
  python3 -B -m jets audit --profile research --out regenerated --workers 1 &&
  diff -qr results regenerated &&
  python3 -B verify_results.py regenerated/manifest.json
)
~~~

## Resource record

Apple M3 Max, 14 CPU cores, 36 GiB memory, Darwin 25.6.0 arm64,
CPython 3.14.6. No compiled extension. CPU concurrency limited to four
across the overlapping checks. The [three-worker log](run.json)
records elapsed and CPU seconds plus resource.getrusage high-water
marks for the process and children separately, in bytes here. These
are process-level observations, not a simultaneous sum or a portable
RAM guarantee. The [one-worker search log](one-worker.json) records
the individual clean sweep times. The 4050 run enumerated 345,477,572
unsigned triples across 1,936,525 distinct squared norms. The sorted
window excludes most product pairs without materializing them.
The 360 quartet run streams 42,296,805 odd subsets. Checkpoints and
scratch evidence are excluded from version control.

The clean three-worker run from revision a86ab53 took 149.476
wall seconds, of which 100.005 went to cap 4050. It used 415.951 CPU
seconds. The reported maxima were 330,006,528 bytes for the parent
and 227,098,624 for children. The serial sweep at 4050 took 279.867
seconds. These are measurements on one machine.

The clean serial search was run before adding the independent
unrestricted oracle. Its search code and case definitions stayed
identical. We recomputed all other records, validated the search
checkpoints and compared the full regenerated directory against
the clean parallel output. The reference, arithmetic, mutation and
supplementary probes are separate from audit timings.

## Three review passes and differences from the brief

1. **Proof review.** D1 supplies divisibility and low-order repairs.
   D3–D6 plus D2 imply D7. F1–F3 certify finite degrees. F4–F8
   concern separate classes or restrictions. H1 is independent of
   both inductions. H3 and H4–H6 share only the seed arithmetic and
   formal identities of H2. L1–L6 rely on D1, L7 on the moment
   equations, L8 on F3 and L7. P1–P3 assume the specified ring
   inputs and do not enter any integer proof. The all-prime decision
   and historical priority are unresolved. No formal proof assistant
   was used.
2. **Adversarial review.** Run mutations.py. It edits only temporary
   package copies and requires an assertion failure in the named test.
   Odd signs and a dropped factorial are detected by
   test_odd_shift_factorial_and_inverse. Dropping a product tie fails
   test_product_tie. Duplicates fail test_strict, changing the inclusive
   cap fails test_inclusive_boundary, and accepting missing coverage
   fails test_interruption_and_stale. The latter also tests restart
   with a missing partition and rejection of changed parameters.
   Input tests include malformed decimal strings, booleans, negative
   indices, repeated positions and exponents beyond 64 bits.
   All 15,630 upper and 8,906 mixed examples were checked by powering.
   Random seed 20261216 fixes the extra examples. The large upper cases
   keep the constant component between −9 and 9 to bound output size,
   with the other components up to 10¹⁰ in magnitude. Mixed examples
   use a box through 20 and 500 extras on scale 10³⁰, adjusted into
   the required residue. The supplied preparation's exact random
   inputs were unavailable.
3. **Reproduction and value.** The eight requested positive degrees
   all agree. Negative 15 needs degree 10, against 9 for positive 15.
   The 269 exclusion uses separate runs at that cap. At 360 the positive
   17 miss coexists with its later verified degree-582 word. The
   frontier and unrestricted tables, F4/F6/F7 and H4–H6 add information
   beyond those regression targets. The source review is recorded in
   [the ledger](literature.md). This research release has not undergone
   external peer review.

### Corrected issues and limited searches

* A preliminary length record used the grid endpoint for the last
  position. The minimal regression r=1, m=3 has grid 4, support 0,3
  and no repair. Both quantities are now recorded explicitly.
* At the first successful unit comparison (cap 270), an early audit
  compared source names along with the witnesses. The engines
  necessarily have different source labels. The comparison now uses
  target, status, multiplicity and full sorted support.
* In developing H4, a preliminary bound h≥4x^(4/5) and cubic error
  allowance 0.01h³ failed at the supplied seeds. The actual integer
  quotient floor(h⁵/x⁴) is 346 and the larger discrepancy is about
  0.0204h³. H4–H5 prove the corrected constants 3 and 0.03 through
  the full induction. The tests enforce them.
* An exploratory attempt to move unit supports by Pell transformations
  of paired differences ran into very large fundamental units. It was
  stopped without using its output for any bound. The two-order proof
  is algebraic. The direct bounded square search and the divisor probe
  have only the scopes specified in F5 and F7.
* Resource profiling used the Python resource module because system
  timing metadata was restricted. Reading the named manuscripts used
  public GitHub source ranges. Their text and the temporary checkpoints
  are excluded from the repository. No scientific result depends on
  a network connection.
