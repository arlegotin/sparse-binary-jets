# Reproduce Cycle 4

Use the repository root, Python 3.11+ on Linux or macOS and the standard
library. The new computations use one process, sparse exponents and
integer or rational decisions. No C++ compiler, external packages, web
access or companion archive are used by Cycle 4.

## Check the records or regenerate

~~~sh
python3 -m unittest discover -s cycle4/tests
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --full
python3 -B -m cycle4.replay --out .runs/cycle4/replay
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --compare .runs/cycle4/replay
~~~

Choose a fresh output directory on repeat runs. The generator refuses
a nonempty destination and the tracked results directory. It stages
the files privately and publishes the manifest locally last. If
interrupted, consider the run incomplete. There is no resume mode.
The JSON printed on completion contains machine, clock and resource
observations outside the deterministic files. Errors yield a nonzero
exit code. The comparison checks the full mathematical payload in
addition to the manifest. Use `--full --compare DIRECTORY` together
to check every old reflected word too.

To check the cold path, the following was also run using an archive
of implementation commit `0866b25`. It leaves out all saved Cycle 4
results. Replace the scratch name on each run.

~~~sh
mkdir -p .runs/cycle4/clean-final
git archive HEAD -- jets cycle3/results cycle4 | tar -xf - -C .runs/cycle4/clean-final --exclude='cycle4/results'
(
  cd .runs/cycle4/clean-final
  test ! -f cycle4/results/manifest.json && python3 -B -m cycle4.replay --out .runs/cycle4/replay
)
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --full --compare .runs/cycle4/clean-final/.runs/cycle4/replay
diff -rq cycle4/results .runs/cycle4/clean-final/.runs/cycle4/replay
~~~

The expected SHA-256 of [the manifest](../results/manifest.json) is
`c8a4c1325eb0f2b4cd84a6f51a5cf2ca47f62c8bf273f6f80c0002570b32466e`.
It covers ten canonical compact JSON files with sorted keys and final
LF, plus source hashes for every Cycle 4 package module and the imported
Cycle 1 family generator. Unbounded word, arithmetic and rational
fields use decimal strings. Counts, small bounded parameters and pilot
IDs fit exactly in JavaScript integers. A rational pair stores numerator
then positive denominator.

## Verification boundary

The checker imports no project code and uses explicit failures under
optimized Python. Hashes guard identity. Mathematical validation does
the following additional work.

* `examples.json` records signed words, the joint progression and
  collision data. Rebuild direct scaled midpoints and check signed raw
  moments. Production instead transfers the ordinary line and raises
  $-1+z$ to each exponent modulo $z^4$.
* `caps.json` includes all oriented rows at or below the cap slope,
  including offset failures, and the deduplicated literal classes.
  Rebuild roots by bucketing equal sums, solve the two divisibilities
  afresh, reconstruct at two parameter values and verify beyond
  crossings. Compare every row and class before the aggregates.
  Compute the union in inverse coordinates by a decision tree.
* `obstruction.json` stores every finite-sum bin and the two
  progression examples. Rebuild by a congruence join and bound
  exponentials with a different series cutoff. `local.json` includes
  the first 80 disjoint triples. Check primality and order, enumerate
  normalized residues for small factors, and use the exact character
  identity and supplementary laws for the rest.
* `catalogue.json` records all 32 lines, collisions, transfers and
  unions. Reproduce the line search independently, including the
  congruences for the common dot product, then compare coefficients
  of each moment polynomial.
* The other five files contain one record per winning ID per method.
  All omitted IDs are abstentions within that method and frozen
  population, recoverable by ordered set difference. The checker
  regenerates the entire grid by exact division before congruence,
  including trial counts, collision counts, winner order, empty
  intersections and abstentions. Missing files, missing hits,
  duplicate or altered IDs and changed sources fail verification.

The panel generator reads the sealed old CSVs only to classify and
validate the old primary words. Search receives base IDs alone. The
five arrays are odd primes in $(lo,hi]$, taking every stride-th prime
counting from one. The digest is over a compact decimal JSON array
and LF. Complete recipes and hashes appear in
[the frozen plan](../../cycle3/results/plan.json) and in each shard.

| Population | $(lo,hi]$, stride | SHA-256 of IDs |
|---|---|---|
| Frozen | (2,100000], 1 | `55cc1df463db2155735ecbd55bc9a10976450a86c140194d4fc2ebb9ac04a210` |
| Holdout | (100000,500000], 1 | `b7a40b7704d067f61e65930f021dc817861eac00c77820eecb3a563697cb696f` |
| Large | (1000000,10000000], 100 | `73b536c648c1e9c3169793b4c55ad1e921e9770a29504ec591d24c7639069c52` |
| Prefix | (500000,1000000], 1 | `071e158236a662ba4b93bfa03d63965441aecb271ba44d4498f09e7bb037dca5` |
| Prospective in Cycle 3 | (10000000,20000000], 97 | `030f04b2e6e8808c25cd5d9a656b7b32664c0566c350ecb2c30d2da2cfcbdb06` |

## API and limits

See [README](../README.md) for executable examples.
`square` uses the single specified reciprocal candidate. `--sign`
selects its raw sign. `--target-sign` requests the final sign in
construction, classification and density commands. `search` also
accepts `--method prime` and `--method ordinary_square` for the
controls. `classify` accepts eight comma-separated exponents already
in strictly increasing order. Bases are odd integers at least three.
Primality is a mathematical premise for the prime density statements,
never inferred from a search result. Numeric inputs are canonical
decimal integers or nonnegative integer ratios for radii.

`verified_word` includes degree, weight and the final signed target.
`budget_exhausted` means only a miss on the stated grid or single
candidate. Both are successful executions. `invalid_input` exits 2.
`incomplete` exits 3 for interrupted or unsupported calculations.
`restricted_obstruction` gives a scope and a reduced progression,
with full matched exclusion at 3 and only the eventual split list
at 170. `density --details` returns the full certificate for one radius.
Its default work limit is 2000000 per orientation or intersection
stage, with an upfront radius-squared guard. Raise `--budget` explicitly
if needed. The library function `cycle4.radius.density(Fraction(...))`
has no default budget. Its worst case is exponential. The cap routine
gives relative prime limits, never pointwise claims for a supplied base.

## Baseline and differences

The original working tree was clean at
`730efe4e0bfcbc1ba7cdd9237c8ec0972a6900bb`, the commit resolved by
`git rev-parse 'v0.3.0^{commit}'`. The pinned control used an isolated
Git archive. Only this older full verification needs little-endian
Linux or macOS and a C++17 compiler with signed 128-bit arithmetic.
The release tarball was outside the comparison.

~~~sh
git status --short
git rev-parse HEAD
git rev-parse 'v0.3.0^{commit}'
python3 -m unittest discover -s cycle3/tests
python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --full
python3 -m cycle3 witness --m 257
python3 -m cycle3 degree --m 66049 --limit 840
~~~

All 29 tests passed, both interval streams regenerated, and the last
two calls returned degree 156 and minimum 840. The unchanged old
manifest SHA-256 is
`b2437594988b4ff05b24256fa8b0a6a3d0eae304fca4f54caf68509876ee1239`.

No disagreement with a supplied Cycle 4 numeric checkpoint survived.
During development the independent Taylor helper consumed a one-shot
iterator more than once. It now materializes once. A test incorrectly
expected the opposite target to exchange the two threshold classes.
Reflection at the even degree for 3096461 preserves the degree, and
changing midpoint orientation achieves the same passing class for the
other sign. Finally a direct integer call to the lower-level row iterator
could compute the stabilization index using ordinary division.
Integer floor division now covers both that path and rational inputs.
The public density path already converted its cap to a fraction.
All ten mathematical payloads were byte-identical across that fix.
Regression tests cover these cases, malformed data, omitted or changed
classes and contradictory hit counts.
