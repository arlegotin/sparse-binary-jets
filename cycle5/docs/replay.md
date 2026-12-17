# Replaying Cycle 5

Use the repository root, Python 3.11+ and the standard library. The
run log uses the Unix `resource` module. No package installation,
network access, solver, pilot code or precomputed slope list is needed.
The baseline is `57cb6971ae1b256da3cd6bde85221519cae5c692`. Source and
arithmetic checks are separate. A new hash only certifies the bytes
you generated.

## Inspect or query

~~~sh
python3 -B -m cycle5 --help
python3 -B -m cycle5 classify 7 30 36 9 20 42
python3 -B -m cycle5 classify 1 10 12 2 4 15
python3 -B -m cycle5 classify 0 11 42 0 21 38
python3 -B -m cycle5 seed 530591227
python3 -B -m cycle5 seed 213329 --reciprocal
python3 -B -m cycle5 seed 621451 --reciprocal --sign -1
python3 -B -m cycle5 seed 394623
~~~

`classify` takes two triples of centered half steps. It returns their
primitive canonical representative and the transformation. A common
gcd is removed, so a verdict is about that direction and its containing
progressions. Invalid, diagonal or all-zero inputs are rejected.
`infinite` supplies a CRT construction and an integer specialization.
`excluded` identifies an obstructing prime and both charts. The zero
branch has `finite`, `no_line` or a structural reason. See
[Geometry](geometry.md) for all exclusions. A trial divisor beyond
2,000,000 or chart modulus above 100,000 returns `incomplete`. These
are implementation guardrails only. Large inputs can be expensive.
An exception or interrupted run has no mathematical verdict.

`seed` uses only the explicit height-42 line, with positive output
and either raw sign. A `miss` is scoped to this specialization. The
last example deliberately hits the collision. The input must be
positive odd and need not be prime for checking the word. The CLI
accepts canonical signed decimal notation. For the library, use
`cycle5.local.classify(v)`, `cycle5.words.Line(U,v)`,
`line.specialize(base, s, reciprocal, target_sign)` or
`cycle5.cost.kernel_search(v, cap)`. For the last function supply a
primitive normalized nonzero direction and an integer or Fraction cap.
The classifier's constructed line is deterministic for the selected
basis. The small explicit seed is a separate choice of parameters.

## Cold regeneration and independent audit

~~~sh
mkdir -p .runs/cycle5
run=$(mktemp -d .runs/cycle5/check.XXXXXXXX)
python3 -B -m cycle5.replay --out "$run/first"
python3 -B -m cycle5.replay --out "$run/second"
diff -rq "$run/first" "$run/second"
diff -rq cycle5/results "$run/first"
python3 -I -B -O cycle5/verify.py "$run/first/manifest.json" --full --compare "$run/second"
python3 -I -B -O cycle5/verify.py cycle5/results/manifest.json --full --compare "$run/first"
python3 -B -m unittest discover -s cycle5/tests
~~~

The generator requires an empty output directory. It fingerprints the
sources before and after generation and writes each JSON file via an
exclusive temporary file and rename, manifest last. It never uses the
Cycle 5 result files as inputs. The checker has no project imports.
It always performs the full check. `--compare` checks the other
directory's inventory, file hashes, canonical bytes and identical
manifest. A changed program or pinned input invalidates the run.
For a completely clean trial move the *archive's* saved answers aside.

~~~sh
run=$(mktemp -d .runs/cycle5/archive.XXXXXXXX)
mkdir "$run/tree"
git archive HEAD | tar -xf - -C "$run/tree"
(
  cd "$run/tree" || exit 1
  mv cycle5/results ../sealed
  python3 -B -m cycle5.replay --out cycle5/results &&
  diff -rq cycle5/results ../sealed &&
  python3 -I -B -O cycle5/verify.py cycle5/results/manifest.json --full --compare ../sealed
)
~~~

The earlier tests and baseline replay use the following commands.
The Cycle 3 suite also requires the C++17 toolchain described in its
[replay guide](../../cycle3/docs/replay.md).

~~~sh
git status --short
git rev-parse HEAD
git rev-parse 'v0.4.0^{commit}'
for suite in tests cycle2/tests cycle3/tests cycle4/tests cycle5/tests
do
  python3 -B -m unittest discover -s "$suite" || exit 1
done
run=$(mktemp -d .runs/cycle5/baseline.XXXXXXXX)
python3 -B -m cycle4.replay --out "$run/replay"
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --full --compare "$run/replay"
diff -rq cycle4/results "$run/replay"
~~~

## Record contract

Schema 1 uses sorted compact JSON keys, one final LF, exact integers
and canonical decimal strings for potentially large values. Rationals
are pairs of decimal strings in lowest terms with positive denominator.
The manifest pins top-level Cycle 5 Python files, the earlier catalogue
and manifest, and six payloads. Its recorded baseline is the inspected
tag, independent of the current commit. Paths are generated from a
fixed allowlist. Extra files, symlinks, duplicate keys, type substitutions
including Boolean integers, missing or duplicate rows and noncanonical
records are rejected. No time, absolute path or Git working state enters
a digest.

| Payload | Information |
|---|---|
| `positive.json` | All 288 directions, transformations, rank, slice, quaternion basis, six-by-three matrix, minor gcd, factorizations, pencil coefficient, per-chart counts and witnesses or obstruction |
| `zero.json` | All 1,981 directions including structural rejects, determinant enumeration counts and representatives |
| `seed.json` | Fixed line, quartic and sextic in descending first-variable powers, resultant, parameter class, content, increment, exceptional-prime test and local fraction |
| `coverage.json` | Historical array indices, symmetries, determinant keys, lcm, exact old mass and seed increment |
| `cost.json` | Height-500 input digest, cap, direction count, sorted accepted lines and four verified signed examples each |
| `cases.json` | The two joint targets, the catalogue escape and both negative raw signs of the seed |

A line records signed `U,v`, constant and step `m,T`, raw starts
and rates `c,d`, rational `R`, both ordinary classes and every bad
parameter and signed target. The two reciprocal entries use
$p=a+|T|j$ with arrays for $j$, the exact exceptional **bases** and
eventual positive-target degree offset. Negative exceptional inputs
are retained. A normalized line takes $T>0$ and the smaller residue
under reversal of the starts, $0<m\le T/2$, breaking ties by the
centered vector. The signed rate vector records the orientation. A
sample contains the actual shift, base, column, signed target, degree,
weight and sparse support. No field certifies minimum degree.

## Verification coverage and run log

* The optimized baseline verifier checked 90,604 IDs, three grids,
  seven caps, 80 templates, 222,812 quadruples and 32 lines. All eleven
  Cycle 4 JSON files agreed on cold regeneration. Its manifest SHA-256
  is `c8a4c1325eb0f2b4cd84a6f51a5cf2ca47f62c8bf273f6f80c0002570b32466e`.
* Two independent output directories under
  `.runs/cycle5/review.scKdhlCQ/` agreed byte for byte with the
  committed records. A separate clean archive of code commit `382eb21`
  with the additional proofs at `39ce161` reproduced them with the
  saved answers outside the extracted tree. All 128 tests passed in
  the clean tree, 27 + 24 + 29 + 23 + 25. The finite data are
  [summarized separately](evidence.md).
* All three replays gave manifest SHA-256
  `e5710edc37cec7ddf3d637f0981d1cc9bd59d44db06a0ca69da91f3cb972cdf6`.
  On macOS arm64 with Python 3.14.6 the first two single-process
  generations took 9.28 and 9.39 seconds wall, 9.28 and 9.39 CPU,
  with peak RSS 268,730,368 and 265,945,088 bytes. These include
  table generation and exclude the independent checker. The production
  search tried 11,305,094 first-coordinate pairs after basis reduction,
  found 73,214 primitive isotropic vectors up to sign within the
  coordinate boxes and retained 61,062 inside the ellipsoids before
  the remaining tests. These work counts depend on the basis.
* In development the second slope enumerator initially returned 5,086
  candidates at height 500. Its lower endpoint used a floor and could
  repeat entries near slab boundaries. It now takes the first odd
  coordinate with squared value at least the residual lower bound.
  The two **entire ordered lists** now agree, including the 5,056
  unique entries at 500. The tests include a smaller cross-slab
  regression. No disagreement with the supplied numerical targets
  remains.
* Tests independently join small Cartesian intercept sets and recover
  projective parameters. They check parity exhaustively mod four,
  both signed transfers, infinity, division before reduction, integer
  quadratics, determinant and lattice invariants, coefficientwise
  divisibility on random small prime powers and the actual examples.
  Tampering tests reseal hashes, changing slopes, chart evidence,
  content, cap, fraction, inverse class, collision, sample or row
  multiplicity. Missing the best bounded line fails a fresh conic
  reconstruction. A changed support also fails an isolated `-O` run.
  These finite tests cannot validate an analytic theorem by sampling.
