# Cycle 3 · Eight positions for a prescribed cubic coefficient

**Every odd target from −100,000,000 to 100,000,000 passed.**
So did both signs of every odd prime through one million and
its square. The same test passed on 6,247 systematically sampled
primes between ten and twenty million and their squares. The
sharp finite bound is

$$37 D_8(m)^3\le1310^3 |m|,\qquad D_8(\pm37)=1310.$$

Here $D_8$ is the smallest possible largest exponent when eight
distinct nonnegative exponents give Taylor coefficients
$(0,0,0,m)$ at $-1$. Eight is the minimum weight for these odd
targets. Only separate degree exhaustions establish individual
degree optima.

## Try a query

Run from the repository root with Python 3.11+. The first two calls
use the standard library. The degree and native paths need C++17.

    python3 -m cycle3 witness --m 257
    python3 -m cycle3 witness --m 66049
    python3 -m cycle3 degree --m 66049 --limit 840
    python3 -m cycle3 witness --m 219260872009 --native

For 257 the combined solver gives $0,7,25,44,54,67,155,156$.
For its square the default gives degree 870. The all-pattern search
proves **840** optimal and returns $0,95,123,360,366,539,809,840$.
Use **--native** for large magnitudes and **--legacy** to include
the old union. The original dispatcher is unchanged.

## Why the family matters

    python3 -m cycle3 pattern --m 219260872009 --height 39 --exhaustive
    python3 -m cycle3 pattern --m 219260872009 --height 40 --minimize

The first command excludes every degree within the specified
family. Adding height 40 admits a solution whose minimum degree
there has **40 digits**. A definite pattern reaches degree 399,929.
A pattern failure says nothing about unrestricted impossibility.

## Verify or regenerate

    python3 -m unittest discover -s cycle3/tests
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --full
    python3 -B -m cycle3.replay --workers 1
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --compare .runs/cycle3/replay

The full verifier regenerates both dense streams through a pipe.
The replay produces every compressed panel and all exclusion
records from the inputs. See [cold rebuild instructions](docs/replay.md)
for isolation, compiler flags, formats and resource limits.

Start with the [decision memo](docs/memo.md). The [measurement
tables](docs/measurements.md), [geometric proof](docs/proof.md),
[family minimizer](docs/minimum.md), [growing-menu estimate](docs/growing.md)
and [claim and source ledger](docs/ledger.md) separate finite
evidence from general arguments. The proofs await external review.
The all-input 22-versus-24 question remains open.
