# Local replay

All commands run at repository root on Python 3.11+ with only the
standard library. The claims concern exact integers. The measurements
used CPython 3.14.6 on arm64 macOS. No GPU, solver, credentials or
downloads are needed. The checked-in cycle-1 sources and result files
are dependencies of the old control and must keep their pinned hashes.

## Inspect without regenerating results

    git status --short
    git rev-parse HEAD
    python3 -m unittest discover -s cycle2/tests
    python3 -m cycle2.mutations
    python3 -I -O cycle2/verify.py cycle2/results/manifest.json
    python3 -m cycle2.review
    python3 -m cycle2 witness --m 599983 --mode practical
    python3 -m cycle2 witness --m 359979600289 --mode practical
    python3 -m cycle2 witness --m 599983 --mode proof
    python3 -m cycle2 witness --m 599983 --mode degree
    python3 -m cycle2 witness --m 257 --mode union

The two practical commands return eight. The proof budget for 599983
is 20 so L=53 is out of range and this call misses. Degree mode includes
it. Union on 257 gives only an upper bound. Targets are signed odd
integers in canonical decimal. For example use **--m=-599983**.
The mathematical algorithms count bit operations and use sparse lists.
Available memory and the interpreter's decimal conversion limit still
apply to extremely large inputs.

The isolated verifier uses only standard-library imports. It reads
the sealed records and source bytes of the benchmark dependencies
next to it. It regenerates the odd-only prime panels, the greedy 80
templates by trial division and the exact rational products using
reciprocity. It checks all four progression residues, affine moment
identities and pairwise collision equations. It replays every split
method on every input using a separate CRT computation, modular
exponentiation for the necessary prefilter, repeated-factor subset
products and raw moment arithmetic. It checks all winners, costs,
counters, fingerprints, panel sizes and aggregate distributions.
It reconstructs the old 24-term fallback from two small odd steps
satisfying the residual equation and checks all control words. Old
dispatcher selection is covered separately by a clean run of that
dispatcher. The verifier cannot authenticate elapsed times, prove
an infinite assertion by computation or certify a global minimum
degree from these searches.

## Rebuild in a clean tree

Use an empty temporary directory for the archive. This avoids
interfering with any active checkpoints. No branch switch is needed.

    dest=$(mktemp -d)
    git archive HEAD | tar -xf - -C "$dest"
    cd "$dest"
    export PYTHONDONTWRITEBYTECODE=1
    python3 reference_check.py
    python3 verify_results.py results/manifest.json
    python3 -m unittest discover -s tests
    python3 mutations.py
    python3 factor_probe.py
    python3 -m unittest discover -s cycle2/tests
    python3 -m cycle2.mutations
    python3 -m cycle2 certificate --templates 80
    python3 -m cycle2.panels > .runs/cycle2/replay/panels.json
    python3 -m cycle2 benchmark --panel all --workers 1
    python3 -m cycle2.release .runs/cycle2/replay
    python3 -I -B -O cycle2/verify.py .runs/cycle2/replay/manifest.json
    python3 -m cycle2.review .runs/cycle2/replay
    python3 -m cycle2 benchmark --panel all --workers 4 --out .runs/cycle2/multi

To compare the canonical results across builds and worker counts use

    for f in panels.json examples.json templates.json; do
      cmp "cycle2/results/$f" ".runs/cycle2/replay/$f" || exit 1
    done
    for p in frozen holdout large; do
      for d in .runs/cycle2/replay .runs/cycle2/multi; do
        cmp "cycle2/results/$p.json" "$d/$p.json" || exit 1
      done
    done

The comparison includes the digest of the **uncompressed canonical
JSON** in each summary. The isolated check regenerates this digest.
The gzip bytes also matched here. Different zlib versions may compress
the same JSON differently. Manifest hashes of timing files and thus
the full release manifest change on rerun. Old large degree sweeps are
unnecessary for this cycle.

By default the new commands write under .runs/cycle2/. The
**certificate** command regenerates both the example and template
documents. The certificate search stops after the requested number
of prime triples. Only the finite 80-row prefix is certified here.
There is no termination theorem for arbitrary larger requests.
The three panels can be run separately with **--panel
frozen**, **--panel holdout** and **--panel large**. The first call
per panel generates the cycle-1 controls in one worker if missing.
To force their regeneration use **python3 -m cycle2.control** before
the panel commands. Split searches recompute by default. The release
run used that control command separately, the certificate, then
**python3 -m cycle2 benchmark --panel all --workers 1** with the
result folder set to cycle2/results, and **python3 -m cycle2.release
cycle2/results**. Prefer the scratch commands above to preserve the
committed evidence.

## Interruption and coverage

Partition size is 500 input primes. Frozen, holdout and large have
20, 64 and 12 partitions. The published raw documents each have
status complete and contain the whole ordered ID list implicitly in
their rows. There is no random sampling. A separate progress document
per panel tracks completed chunks under .runs/cycle2/. It stays
interrupted until completion. A killed run may leave an older
complete artifact in an output directory. Use the progress and
fingerprint of the current run or a fresh output directory.

To resume a stopped run repeat its benchmark command with **--resume**.
The key binds source digests, the pinned control, schema, ordered
prime list digest, mode parameters and budgets. Each chunk additionally
binds its slice of control rows. Stale or damaged chunks fail. Absent
chunks are computed. Input IDs must match in order with no duplicates.
Atomic replacement is by a temporary file in the same directory.
Timing of reused chunks reflects the original calls. Keep timed
comparisons separate from resumed work. Never run two writers for the
same panel concurrently, even with separate output paths. At most four
workers are accepted. For a new case or changed code rerun without
resume in a fresh tree. Only seal a complete set.

## Reading the evidence

[manifest.json](../results/manifest.json) names twelve files. The
raw [frozen](../results/frozen.json.gz), [holdout](../results/holdout.json.gz)
and [large](../results/large.json.gz) documents use gzip of sorted,
compact JSON with one trailing line feed. Opening one with
gzip.open and json.load gives the configuration, its digest, partition
count, status and rows. Schema 2 uses these arrays to avoid repeating
field names on 94794 target traces.

* A row is [prime decimal string, side for j=1, side for j=2].
* A side is [old fallback degree or null, traces, hit dictionary,
  winning method or null]. A non-null fallback degree is an old
  24-term **upper_bound**. When control has eight, that witness is in
  the hit dictionary. The complete word of a winning union entry is
  obtained by that key. The union has the fallback if no method hit.
* The configuration gives the exact method order and trace columns.
  An absent split method in a complete side has status
  **attempted_without_hit**. The per-input trace distinguishes local
  rejects, tested divisors, nondivisors, wrong congruences, collisions,
  zero shifts and budget cutoffs. The configuration, deterministic
  source and input replay the exact trials. A zero joint count is
  an observed result. An interrupted run cannot supply that result.
* Eight-term records have a signed decimal m, exact sorted support
  and degree, method, weight and D1. Split records add the raw sign,
  t, H, N, α, L, K, translation and budget. The panel adds p,j.
  The verifier first checks feasibility by moments. **minimum_weight**
  also uses the all-degree congruence D1. The certificate file's
  **local_eligibility** concerns residue tests only.
* [Frozen](../results/frozen.json), [holdout](../results/holdout.json)
  and [large](../results/large.json) summaries contain separate
  method counts, common-hit comparisons, work, union origins and
  empirical quantiles in the order median, p95, maximum. Empty
  samples use null. Timing is in each corresponding .time.json file.

## Review passes

1. Re-expanded the midpoint identities, CRT and sieve. Checked the
   distinction between actual divisors and local squares and the
   order of the finite-list limits. Derived the dyadic second moment
   with log weights and again by partial summation, then derived the
   stronger integer-weight proof in two bases.
2. Compared both existing jet evaluators to raw moments. Tested local
   lifting including 7 and 49 at t=331, zero residues and nonunits,
   both raw signs, collisions and exact division. The 11 temporary
   source mutations require passing unmodified tests first. An early
   test only checked the j=1 trace and missed a deliberate use of p
   for both exponents. The revised joint test checks both columns
   against 599983. See [the nonsquare correction](patterns.md#audit-correction)
   for the mathematical overstatement caught in the first test.
3. Rebuilt in a fresh archive with one worker and compared to four
   workers. Both the positive and negative results were reproduced.
   See [measurements](measurements.md) for numerical scope and
   [sources](sources.md) for the limits of the literature check.
