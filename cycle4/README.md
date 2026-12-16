# Cycle 4 · Eight positions for a prime square

How far out must eight distinct exponents go to encode $p^2$ in
the cubic Taylor coefficient at $-1$, with the lower three zero?
Here we require four even and four odd positions whose residues
modulo the odd prime $p$ agree as multisets. Let $M(p)$ be the
minimum degree under that extra requirement, infinite if absent.

**Every fixed multiplier misses a positive fraction of primes.
Every allowance tending to infinity, however slowly, suffices for
almost all primes.** In the second statement a single deterministic
algorithm works within $p f(p)$ for each fixed $f(p)\to\infty$ in
relative prime density. Neither statement provides a practical onset.

| Question | Answer in this local investigation |
|---|---|
| At what multiplier does matched coverage first have positive density? | $14524538/85943\approx169.00199$. One class qualifies at equality. |
| What fraction passes at $170p$? | About **0.0168062%** of primes, from 60 eventual classes up to a density-zero set. |
| Does the restriction matter? | At $33p$ matched coverage has density zero. Two unmatched classes alone give unrestricted lower density $1/1275$. |
| Should the bit grid replace Cycle 3? | No. It gave 353 square hits and zero complete pairs across 90604 retrospective IDs. Cycle 3 gave every pair. |

Start with the [decision memo](docs/memo.md). The math is in
[transfer and the density-one algorithm](docs/transfer.md),
[fixed caps and the limiting law](docs/density.md) and
[the obstruction](docs/barrier.md). See the [measurements](docs/measurements.md),
[dependencies and review status](docs/sources.md) and
[replay guide](docs/replay.md). These are local proofs with independently
checked finite steps, awaiting outside review. The unrestricted
[22 versus 24 decision](../docs/decision.md) stays open.

## Try it at repository root

Python 3.11+ and the standard library suffice for Cycle 4.

~~~sh
python3 -m cycle4 square --base 3889 --t 7 --ell 1 --sign 1
python3 -m cycle4 search --base 10889
python3 -m cycle4 classify --base 8737 --word 0,137,215459,218836,258870,268703,278899,285492
python3 -m cycle4 density --radius 14524538/85943
python3 -m cycle4 density --radius 170
python3 -m cycle4 obstruction --radius 3
python3 -m unittest discover -s cycle4/tests
python3 -I -B -O cycle4/verify.py cycle4/results/manifest.json --full
~~~

To construct the unmatched example directly from the old prime line,
run this from the same directory.

~~~python
from jets.families import BENCHMARKS
from cycle4.lines import Line
from cycle4.core import classify

word, shift = Line(*BENCHMARKS[0]).transfer(8737)
print(word, shift, classify(8737, word))
~~~

Every verified odd-target word has minimum weight eight. Its degree
is an upper bound. An empty grid result is an abstention.
This namespace is opt-in. The existing dispatchers, defaults and
certificates are unchanged.
