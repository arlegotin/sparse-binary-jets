# Sparse binary jets at −1

How few distinct powers of −1+ε realize a prescribed list of integer
Taylor coefficients? How far out must they go? Here ε is a formal variable
and we keep terms through a chosen order.

**The uniform overhead in dimension four is either 22 or 24.** This is
the worst-case number of extra ones beyond the absolute value of the
constant coefficient. The choice depends on whether every odd prime
and its square can each be represented by eight ones in the cubic
coordinate with the three lower coordinates zero. Both signs work
for every odd prime through 251 and its square.
The [exact degree table](docs/degrees.md) and [decision memo](docs/memo.md)
separate this finite result from the unbounded question.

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
project root with Python 3.11+ on macOS or Linux. No third-party packages
are required.

~~~sh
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
