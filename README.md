# Sparse binary jets at −1

How few distinct powers of −1+ε realize a prescribed list of integer
Taylor coefficients? How far out must they go? Here ε is a formal variable
and we keep terms through a chosen order.

**[Cycle 4 · Eight positions for a prime square](cycle4/README.md)**
asks how short a word for $p^2$ can be when its even and odd positions
can be paired so each difference is a multiple of the prime $p$.
Every fixed degree cap $rp$ misses a positive fraction of primes under
this restriction. For any fixed function $f(p)$ tending to infinity,
however slowly, one deterministic search reaches $p f(p)$ or less
for almost all primes.

The [first multiplier with positive limiting density](cycle4/docs/density.md)
is $14524538/85943$, just above 169. At 170 the limiting fraction is
about **0.0168062%**. The proofs await external review. For practical
searches, [the measurements](cycle4/docs/measurements.md) favor Cycle 3.

**[Cycle 3 · Certified eight-term solver](cycle3/README.md)** gives
eight distinct exponents for every odd cubic target of magnitude up to
100 million. The same sharp degree bound holds for every odd prime
through one million and its square, with both signs. The extreme
case is 37, which needs degree 1,310 at weight eight.

On the [original benchmark](cycle3/docs/measurements.md), the new
search solved both targets for all 47,397 prime inputs. The
[decision memo](cycle3/docs/memo.md) explains why the universal
question remains open.

**[Cycle 2 · Eight positions for a prime and its square](cycle2/README.md)**
gives a proof that for almost every prime p, both p and p² have minimum
weight eight in the pure cubic coordinate. The fraction of exceptional
primes tends to zero as the input range grows. The
[measurements](cycle2/docs/measurements.md) show how slowly the practical
search can progress. On 47,397 prime inputs, adding the new searches
increased the number solved for both targets from 53 to 54.

**The uniform overhead in dimension four is either 22 or 24.** This is
the worst-case number of extra ones beyond the absolute value of the
constant coefficient. The choice depends on whether every odd prime
and its square can each be represented by eight ones in the cubic
coordinate with the three lower coordinates zero. The first cycle's
[exact degree table](docs/degrees.md) covers odd primes through 251
and their squares. The [reduction](docs/decision.md) explains the
unbounded question.

For the cubic unit the two optimal choices are **8 ones through
degree 270** and **24 ones through degree 30**. The [complete frontiers](docs/frontiers.csv)
cover all 503 targets from −251 to 251. With weight unrestricted,
[shortest words](results/short.csv) are certified through |m| = 1068.

The project also gives additional infinite cubic families, optimal
pure weights in every dimension ≥5, and a sharp leading constant for
unrestricted minimum degree. Historical priority remains unresolved.

## Try it locally

Download the source archive from the [latest release](https://github.com/arlegotin/sparse-binary-jets/releases/latest)
and extract it, or clone the repository. Run these commands from the
project root with Python 3.11+ on macOS or Linux. No third-party Python
packages are required. The Cycle 3 degree search, tests and full
verification also use a C++17 compiler with 128-bit integer support.

~~~sh
python3 -m cycle4 search --base 10889
python3 -m cycle4 density --radius 170
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --full
python3 -m cycle3 witness --m 257
python3 -m cycle3 degree --m 66049 --limit 840
python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --full
python3 -m cycle2 witness --m 599983 --mode union
python3 -I -O cycle2/verify.py cycle2/results/manifest.json
python3 frontiers.py 1
python3 reference_check.py
python3 verify_results.py results/manifest.json
python3 -m unittest discover -s tests
python3 -m jets construct --target 0,0,0,3721
python3 -m jets verify --support 0,1,3,4 --target 0,0,3,-3
python3 -m jets sweep --degree 269 --coefficients 1,-1 --engine quartets
python3 -m jets audit --profile core
~~~

Support is a finite set of distinct nonnegative positions. Degree starts
at zero, length is degree plus one, and weight counts positions. The
empty word has degree −1. Jet coordinates start at the value, followed
by derivatives divided by factorials. So (0,0,0,1) and (0,0,1) are
different unit problems. The CLI labels a construction as a witness.
Minimum degree at fixed weight needs a complete search or a proof.

## Read and reproduce

* [Reciprocal transfer](cycle4/docs/transfer.md), [fixed caps](cycle4/docs/density.md), [the obstruction](cycle4/docs/barrier.md) and [Cycle 4 replay](cycle4/docs/replay.md)
* [Cycle 3 proof](cycle3/docs/proof.md), [family minima](cycle3/docs/minimum.md), [growing families](cycle3/docs/growing.md) and [replay guide](cycle3/docs/replay.md)
* [Prime density](cycle2/docs/proof.md), [degree bounds](cycle2/docs/degree.md) and [cycle 2 replay](cycle2/docs/replay.md)
* [Arithmetic, obstruction and mixed constructors](docs/decision.md)
* [Cubic coordinates, completeness and infinite families](docs/cubic.md)
* [Higher-order units and the faster two-order induction](docs/higher.md)
* [Sharp length theorem, exact repairs and measurements](docs/length.md)
* [Period-ring cost comparison](docs/cost.md) and [sources](docs/literature.md)
* [CLI, full replay, resource record and review log](docs/replay.md)
* [Machine-readable evidence](results/manifest.json)

The standalone verifier checks positive witnesses and compact certificates.
To reproduce the larger finite exclusions run
`python3 -m jets audit --profile research --workers 3` and compare
`.runs/replay` with `results`. The computations run entirely offline.
