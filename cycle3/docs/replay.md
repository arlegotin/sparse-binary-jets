# Reproduce the cycle locally

Use a little-endian Linux or macOS checkout. All commands below run
from repository root, with Python 3.11+ and the standard library.
The query and pattern code works without a compiler. Verification
of the lower bound and the batch engines requires a C++17 compiler
with signed 128-bit integers, tested with Apple clang. Set
`CXX=clang++` or `CXX=g++` in the environment. No network, pilot
archive, packages, GPU, external solver or dense polynomial is needed.

## Choose a check

    python3 -m unittest discover -s cycle3/tests
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --full
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --binomial

The first command includes sanitizer builds, agreement of exact and
bounded routines on small domains, and deliberate certificate damage.
The default verifier reads source bytes for integrity and imports
only the standard library. It rebuilds prime IDs, the hard negative
certificates and the two innermost orbit matrices' consequences. It
runs the packed-key lower checker and checks the bundled panel,
repair, ablation and orbit words with parity moments and Taylor data
on both signs. The interval scope in this mode is fixtures and panel
words. To verify the whole finite theorem use **--full**. It builds
the standalone width audit, interval producer and independent stream
consumer, with assertions disabled, and checks both streams and the
exact projections. **--binomial** also makes a second pass through
five million word pairs in Python. No timing is part of the mathematical
hashes. These commands do not prove an asymptotic statement.

## Full reconstruction without access to the supplied answers

Use a fresh archive of the local cycle 3 commit. The following recipe
omits the new results during generation. It restores their copy in
the temporary directory for the comparison only.

    root=$PWD
    dest=$(mktemp -d)
    git archive HEAD | tar -xf - -C "$dest" --exclude='cycle3/results'
    cd "$dest"
    test ! -e cycle3/results
    python3 -B -m cycle3.replay --workers 1
    cp -R "$root/cycle3/results" cycle3/results
    python3 -I -B -O cycle3/verify.py cycle3/results/manifest.json --compare .runs/cycle3/replay --full
    cd "$root"

Use **--workers 4** for a second cold reconstruction in another
fresh directory. The default is one. The number controls concurrent
sparse and orbit workers. The dense stage has one producer and
a streaming verifier. A measurement tagged with three workers can
use fewer for short lists. The replay compares JSON bytes and the
decompressed CSV and JSON payloads, including every deterministic
work report. Gzip framing and **.time.json** files may differ.
The old cycle 2 JSON files are opened only in the comparison stage
after generating the words. They remain part of the checkout.
The producer uses no cycle 3 witness files.

A normal rebuild puts all generated material below **.runs/cycle3/**.
Allow a few minutes on an Apple Silicon workstation. Keep only the
small projected stream in scratch. The full 100-million stream
writes 1,800,000,000 bytes through a pipe. Saving it to disk manually
is unnecessary. A clean replay uses well under 2 GiB of files.
For the reference run allow 4 GiB working memory. Do not start two
generations in the same scratch tree. Binaries, interval projections
and checkpoints have fixed names. Each input list is chunked into
groups of 1,000 targets for bounded scans and 1,000 prime IDs for
orbit scans. Progress and shard files are atomically replaced.
**--resume** checks fingerprints for each reused case, input order
and content digests. A missing shard is recomputed. A mismatched
shard aborts, and incomplete work has no negative interpretation.
After interruption check the progress and final expected/completed
counts. Restart without **--resume** to rebuild a stale case.
Reusing a completed dense projection requires its matching report.
Use a cold rebuild to audit generator changes.

## Individual workflows

    python3 -m cycle3 --help
    python3 -m cycle3 witness --m 257 --mode combined
    python3 -m cycle3 witness --m=-66049 --mode bounded
    python3 -m cycle3 witness --m 219260872009 --native --legacy
    python3 -m cycle3 witness --m 257 --mode bounded --height 16 --best
    python3 -m cycle3 pattern --m 35 --only 1,5,7 --exhaustive
    python3 -m cycle3 pattern --m 219260872009 --height 39 --exhaustive
    python3 -m cycle3 pattern --m 219260872009 --height 40 --minimize --exhaustive
    python3 -m cycle3 degree --m=-66049 --limit 840
    python3 -m cycle3 lower
    python3 -m cycle3 interval --limit 10000000 --degree-policy sharp
    python3 -m cycle3 interval --limit 100000000 --degree-policy sharp
    python3 -m cycle3 benchmark --panel retrospective --workers 1
    python3 -m cycle3 benchmark --panel prefix --workers 4 --resume
    python3 -m cycle3 benchmark --panel prospective --workers 4
    python3 -m cycle3 experiments --workers 3 --resume
    python3 -m cycle3 orbit --workers 3
    python3 -m cycle3.extensions
    python3 -m cycle3.minimum
    python3 -m cycle3.degree

**experiments** reconstructs short choices, repairs and ablations.
**orbit** writes the retrospective height records and the height 39
exclusion. **extensions** adds the later thresholds. The full replay
also summarizes the head-to-head measurements. Individual commands
write reports to the scratch root unless a separate output directory
is supplied. The one-command replay uses its **replay/** subdirectory.
Run verification against the versioned manifest. Do not reseal a
failed comparison.

## Query contracts and limitations

Import `witness` and `pattern` from `cycle3.solver`, and
`query` from `cycle3.degree`. Targets are signed odd integers.
The CLI accepts canonical decimal, without plus signs, leading
zeroes or negative zero. Use `--m=-37` for negative values.
Boolean inputs fail. Zero has the empty optimum, and a nonzero
even cubic target requires 16 terms by cycle 1. Both are outside
these eight-term calls. Invalid values raise ValueError in the
library and return exit code 2 in the CLI. Mathematical large
integers in public witness records are decimal strings.

* **bounded** uses a big-integer Python scan at height 64 by default,
  multiplier 64 below magnitude 10,000 and 3 otherwise. It stops
  before a conservative cumulative allowance of 5,000,000 y slots
  is exceeded. Supply **--height** and **--scale** to change the box.
  **--best** continues through the available budget with both
  orientations. **--degree** requests a limit on the actual signed
  output. A feasible eight above it still has minimum weight.
  **sharp_both** records the separate sufficient even-ceiling test.
* **--native** compiles the sparse engine at default height 256
  and uses a sharp first pass on the magnitude, reflecting for
  negative input. It tries the unrestricted box if necessary or
  when improving. A custom cutoff is checked on the actual signed
  result. Neither policy proves absence. For magnitudes above
  $4\cdot10^{14}$ the call uses the arbitrary-precision reference.
* **pattern** decides the indicated indefinite nonsquare menu,
  limited to heights 1 through 256. **--only** can be repeated.
  Both pattern signs are included. **--exhaustive** disables optional
  filters, and **--minimize** covers all representation orbits for
  an exact family minimum. The default exact height is 40.
  **no_in_family** applies only to the named menu. The production
  factor path needs $0<|n|<2^{64}$ outside the direct zero case.
  It uses deterministic bounded rho splitting and tests primality
  with the first 12 prime bases. A failed split, over 100,000
  intermediate roots or an excessive singular branch returns
  **budget_exhausted**. There is no general practical runtime guarantee.
  The independent negatives factor by trial division.
* **combined** compares the bounded candidate and the family
  minimizer by degree, sorted word and stable method ID. Optionally
  retain the cycle 2 union with **--legacy** for inputs up to
  4,096 bits. Larger inputs record a skipped legacy search. A valid
  24-term fallback receives **upper_bound**. An eight-term
  **witness** has minimum weight. There is no global degree claim
  from this path. Use **--native** on large squares, since the
  Python budget can run out before a short pattern is reached.
* **degree** uses a separate exact all-pattern triple enumeration
  with inclusive degree 0 through 1,500 and odd magnitude up to
  4,000,000,000. It handles all product signs, both assignments of
  rows to quartets, and the genuine union degree. A hit includes
  **minimum_degree**. A miss records **absent_within_cap** and
  **complete_within_cap** alongside **budget_exhausted**.
  The largest supported cap uses about 18 million 12-byte triples.
  Time can grow with the number of near-product pairs.

## Files and failure checks

All CSVs are headerless ASCII with LF, one-based prime stride within
each interval, in panel order then $j=1,2$. Every field except the
method name is decimal. Let a block contain $a,b,c,\sigma$ followed
by eight increasing positions. Zero labels mark dense words. An
entire zero block is an empty result slot.

* **retrospective**, **prefix**, **prospective** rows have
  $p,j,m$, method, primary block and low block.
* **short** rows have $p,j,m$, original block and repair block.
  A repair is present exactly on a failed original ceiling.
* **orbit**, **orbit-prefix**, **orbit-prospective** rows have
  $p,j,m$ and one block. Their companion exclusions enumerate
  ordered h, initial form, complete reduced cycle and two signed
  lists. Each list gives every g with entries of the form
  $[\beta,\mathrm{reduced}(G)]$, using JSON null for nonprimitive G.
  The checker regenerates all candidates, including empty root sets.
* **ablation** starts with all holdout targets, each magnitude then
  definite, positive nonsquare and split blocks. It ends with 512
  magnitudes and two blocks each, first hit and continued search.
* **minimum.json** records two signed-equivalence matrices,
  fundamental unit and winners. **degrees.json** gives example
  optima checked against independent smaller-degree exclusions.
  **comparison.json** pairs the primary and orbit outputs.
  Each grade of evidence is summarized in [the ledger](ledger.md).

The raw dense format is nine little-endian unsigned 32-bit integers
per record, odd magnitude then support. Search order differs from
CSV order. Duplicate, truncated or extra stream rows fail. A missing
or changed CSV ID fails the fixed slot check. A checksum covers
integrity, while separate verification establishes the mathematics.
Timing records describe one execution only.

## Compilers and integer ranges

    mkdir -p .runs/cycle3/manual
    c++ -O3 -std=c++17 -DNDEBUG cycle3/interval.cpp -o .runs/cycle3/manual/gen
    c++ -O3 -std=c++17 -DNDEBUG cycle3/check_interval.cpp -o .runs/cycle3/manual/check
    c++ -O3 -std=c++17 -DNDEBUG cycle3/bounded.cpp -o .runs/cycle3/manual/box
    c++ -O3 -std=c++17 -DNDEBUG cycle3/check_37.cpp -o .runs/cycle3/manual/lower
    c++ -O3 -std=c++17 -DNDEBUG cycle3/degrees.cpp -o .runs/cycle3/manual/degrees
    c++ -O1 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all cycle3/limits.cpp -o .runs/cycle3/manual/limits
    .runs/cycle3/manual/limits
    printf '257\n66049\n' | .runs/cycle3/manual/box 256 3 7 3 sharp first

The native box reads positive magnitudes. Type mask bits 1,2,4
select definite, positive nonsquare and split. Filter bits 1,2
select local and periodic checks. The output is the magnitude,
one block and the 14 counters named in [batch.py](../batch.py).
Use the Python wrapper to validate public inputs.

The basis code handles $1\le c\le256$, $L\le128$, and the sparse
bound above. All initial vector components have magnitude at most c,
and Gauss reduction never increases the larger length. The reduced
product of lengths is at most $2\|h\|/\sqrt3\le2c$ by the angle
test. Each length is at most $2c$. Thus $|A|,|C|\le 8c^3$,
$|B|\le 8c^2$ by the symmetric bilinear norm bound, and
$|\Delta|\le3c^4$ by factorization. The two factors
$c+a+b,c-a+b$ are at least c and the other two are nonzero
odd integers, so $|\Delta|\ge c^2$. With $|n|<2^{49}$, negative
discriminant gives $y^2\le32c|n|$. Positive discriminant gives
$y\le128(1+\lfloor\sqrt{|n|}/c\rfloor)$. Both yield $y<2^{33}$.
Consequently the radicands are below $2^{101}$, and the signed
numerator for x is below $2^{54}$ in absolute value. These products
and local tests use signed 128-bit arithmetic before narrowing.
The routine for square roots corrects its floating seed in both
directions by exact multiplication. The width audit tests perfect
squares and adjacent values through 60 bits.

A tighter finite audit [limits.cpp](../limits.cpp) checks all
435,734 allowed forms through height 256. Put
$T=4|A|(4\cdot10^{14}+N)$ and use the per-form bound Y above
at the maximum magnitude and multiplier. With

$$X=\left\lfloor
\frac{\lfloor\sqrt{T+\max(0,\Delta)Y^2}\rfloor+|B|Y}{2|A|}
\right\rfloor,$$

the upper bound $1+\sum_i(X|U_i|+Y|V_i|+h_i)$ for normalized
degree never exceeds 52,677,670,762. The same bound dominates the
dense search where $P\le10^8$. Its completed-square progression
uses signed 64-bit u and raw increments safely under the preceding
bounds. The last increment beyond the interval is at most
$2|u|+4|A|$. Emitted interval positions are checked for 32-bit fit.
Degree and cubic checks use the stricter $2^{40}$ guard before
cubing, so $37d^3<2^{126}$ and all eight cubic contributions fit.
The stream consumer widens each 32-bit input before products. The
orbit and minimization paths use arbitrary precision throughout.
