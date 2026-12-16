# What the searches actually delivered

All counts below concern verified weight-eight words. A pair means both
$p$ and $p^2$ for the **same** odd prime. Every primary word also passed
the sharp ceiling test, and the mirrored word was checked independently.
The old outputs are positive-target controls. The first three populations
are retrospective. The fourth closes the prefix, the fifth is the
prespecified sample. See [design](design.md) and [input hashes](../results/plan.json).

## Coverage and first-hit choices

| Population | Prime IDs | v0.2 union $p,p^2$, pairs | Low $p,p^2$, pairs | Primary pairs | Sharp rescues |
|---|---:|---|---|---:|---:|
| Frozen | 9,591 | 130 / 126 / 54 | 6,095 / 9,038 / 5,731 | 9,591 | 5 |
| Original holdout | 31,946 | 260 / 248 / 0 | 25,644 / 30,223 / 24,168 | 31,946 | 0 |
| Large stride 100 | 5,860 | 41 / 51 / 0 | 5,425 / 5,521 / 5,100 | 5,860 | 0 |
| Prefix extension | 36,960 | outside control | 32,111 / 34,952 / 30,312 | 36,960 | 3 |
| Prospective stride 97 | 6,247 | outside control | 5,919 / 5,904 / 5,586 | 6,247 | 0 |

Low uses a separate per-target scan at height 64, multiplier 3 with no
degree filter. Some low words exceed the sharp budget. The primary
search takes primes from the 10-million dense stream for the first
four rows and from the 100-million stream for the last row. **All
prime-column IDs were already covered by the interval experiment.**
The 10-million run also supplies 445 original squares. For all larger
squares we search separately, even if a different interval contains
some of them. There are 1,228 odd primes through 10,000, so 1,228
original squares occur inside the 100-million theorem. No extension
or prospective squares overlap that interval.

The sparse primary pass uses height 256, multiplier 3. It first
succeeded on 46,947 of 46,952 remaining original squares, 36,957 of
36,960 extension squares and 6,247 of 6,247 prospective squares.
Retrying just unfilled slots at multiplier 12 resolved the squares
of 3187, 5077, 6337, 6841, 13907, then 794341, 899477 and 965113.
No orbit fallback was needed. All eight IDs came from the first-pass
miss list. No case list enters the generator.

Together the first two rows and the extension certify the consecutive
prefix of **78,497 odd primes through one million**. The five rows
have 90,604 distinct prime IDs and 181,208 positive targets. These
counts must not be added to the interval population.

The original control hit 304 targets and 53 pairs. The old union
hit 856 targets and 54 pairs. The new primary pass gained **93,938**
targets and lost zero. On the 856 common targets its degrees were
shorter on 673, equal on 31, and longer on 152. Retaining the best
of the primary, low and old answers gave 702 shorter and 154 tied,
zero regressions. Against the 304 control answers that union gave
196 shorter and 108 tied. The benchmark comparison is after
generation. The single-query dispatcher uses a different search
budget and the optional exact optimizer. Its measured coverage
cannot be read off this table.

## Degree and storage

Cells for the primary selection give lower median / nearest-rank p95.
Ratio ranks use exact rational $d^3/m$, with cube roots rounded here
for display only. All inequalities in the solvers use integer products.
Exponent bits sum the eight bit lengths, counting zero as zero bits
and excluding framing. Each panel JSON includes exact rank pairs,
maximum, both degree columns under reflection and the work counts.

| Population | Degree $p$ | Degree $p^2$ | $d/m^{1/3}$ for $p$ | $d/m^{1/3}$ for $p^2$ | Square degree bits | Square total bits |
|---|---|---|---|---|---|---|
| Frozen | 622 / 8,699 | 34,213 / 129,704 | 19.3 / 269.1 | 27.7 / 81.9 | 16 / 17 | 92 / 103 |
| Holdout | 1,111 / 15,860 | 221,033 / 695,251 | 16.4 / 246.6 | 51.5 / 138.6 | 18 / 20 | 109 / 120 |
| Large | 4,253 / 40,104 | 3,782,365 / 11,349,576 | 23.4 / 232.5 | 129.0 / 300.8 | 22 / 24 | 133 / 143 |
| Extension | 1,664 / 21,712 | 582,261 / 1,557,565 | 18.3 / 240.3 | 71.2 / 182.9 | 20 / 21 | 117 / 127 |
| Prospective | 6,564 / 59,688 | 10,500,059 / 22,973,979 | 26.7 / 240.5 | 173.4 / 359.9 | 24 / 25 | 142 / 150 |

The largest primary positive degrees by row for p are 17,651,
30,301, 83,665, 39,092 and 104,106. For the squares they are
717,284, 2,306,399, 17,986,248, 3,856,611 and 28,748,053.
The prospective square p95 approaches the allowed ratio of about
393.13. Full success here provides little evidence about larger
magnitudes at the same fixed budget.

## Dense interval and independent degree checks

The SHA-256 values below are over the entire raw streams. Both
match the briefing's first-hit recipe exactly. The full checker
consumes the stream as it is generated. The SHA alone cannot
verify the theorem.

| Endpoint | Words | Last c | Forms | Lattice points | Over budget | Largest d |
|---:|---:|---:|---:|---:|---:|---:|
| 10,000,000 | 5,000,000 | 197 | 199,124 | 854,076,709 | 169,507 | 84,631 |
| 100,000,000 | 50,000,000 | 192 | 183,761 | 8,207,473,177 | 2,972,986 | 182,350 |

* [Ten million](../results/interval-10000000-sharp.json) gives
  `e80bb0eff3a6b3888a7d54b2112cb244a385f3129c48827a7afcb4a47357cdac`.
* [One hundred million](../results/interval-100000000-sharp.json)
  gives `a31a4a23de9e21185e299cc0920bd7de9339ca57051b86336468566487093655`.

Only 37 attained equality in each stream. [C3.3](proof.md) proves
the extremum using a separate exclusion. In an additional targeted
run, [degrees.cpp](../degrees.cpp) joined signed triples, reconstructed
the admissible translation for each candidate and minimized degree
then support. Each row below also has a separate zero-candidate
check by [check_37.cpp](../check_37.cpp) one degree below its answer.
Both methods keep every tied row. For the extra lower checks the
largest diameter is 845, within the original packing bound.

| Magnitude | Initial certified upper | Search cap | Positive optimum | Negative optimum |
|---:|---:|---:|---:|---:|
| 257 | 156 | 156 | 156 | 156 |
| 66,049 | 870 | 870 | 840 | 840 |
| 37 | 1,310 | 1,310 | 1,310 | 1,310 |
| 16,673 | 4,560 | 1,472 | 846 | 846 |

The 1,472 cap came from the family optimizer. These [four
minima](../results/degrees.json) are separate from the first-hit
degree table. For larger targets an interval miss can be caused by
the heuristic box alone. With endpoint 100,000 it misses 61141.
The 10-million stream contains that target.

## Retrospective and mechanism tests

Replaying the alternative pilot recipe gave the full 94,794 original
answers. Use low first hits, additional unfiltered dense passes with
P=500,000 and P=10,000,000 for the corresponding prime groups,
a multiplier-6 square search through height 256 on frozen plus holdout,
and multiplier 128 on its ten outstanding squares. Use multiplier
12 on the 339 outstanding large squares. Keep the lesser degree,
then lexicographically lesser support, across the applicable first
hits. The [short table](../results/short.json) agrees on all reported
median and p95 values.

| Group | Prime degree | Square degree | Over budget $p,p^2$ |
|---|---|---|---|
| Frozen | 431 / 9,198 | 35,275 / 133,187 | 327 / 7 |
| Holdout | 731 / 7,263 | 227,149 / 713,234 | 210 / 81 |
| Large | 2,385 / 10,033 | 4,186,501 / 14,376,051 | 35 / 328 |

The maximum was 121,921,970. Of 988 rejected selections, the
10-million sharp stream repaired 572 primes and the squares of
19 and 61. The other 414 squares needed only multiplier 3 with
the ceiling enforced, reaching c=222. Maximum repaired even ceilings
were 83,666 and 17,986,248. The repaired stream and primary run
use the same IDs and can choose different answers.

The [discriminant ablation](../results/ablation.json) uses the
holdout at the low budget. Definite alone hit 18,381 primes,
24,281 squares and 13,700 pairs. Positive nonsquare alone hit
21,896, 26,701 and 18,103. The split restriction gave zero in all
columns because **no eligible split form occurs through 64**.
The first at height 85 includes $(24,60,85)$. This ablation says
nothing about the reach of the old adaptive split solver. The
union reached 24,168 pairs, allowing different patterns by column.

On the first 256 frozen primes and their squares with H=32, L=3,
unfiltered, local-only, masks-only and both gave identical first
choices on all 512 IDs. They took 8,947,428 / 451,677 / 3,211 /
2,860 exact radicand tests and about 66 / 26 / 56 / 28 ms wall
respectively. Scanning the remaining box with both orientations
took about 39 ms, improving 125 of 236 answers and tying 111.
It left 276 misses. This is a retrospective cost comparison at a
small scale, including setup.

## All-degree pattern results

Use the positive witnesses and the independently replayable
exclusions together. Height is the maximum component in the
restricted [indefinite family](proof.md), with both signs of the
pattern and separate choices allowed across columns.

| Group | Exact minimum height for full coverage | One critical square | Excluded height | Patterns below | Signed tests |
|---|---:|---:|---:|---:|---:|
| Retrospective | 40 | $468253^2$ | 39 | 803 | 1,606 |
| Extension | 39 | $632123^2$ | 38 | 752 | 1,504 |
| Prospective IDs | 38 | $16048937^2$ | 37 | 691 | 1,382 |

The latter two threshold studies were exploratory **after** the
frozen sharp benchmark. The critical IDs were selected by smallest
magnitude attaining the maximum first-hit height. Their exclusions
use all patterns at the preceding height with filters disabled.
Consequently 40 is also sharp on the full consecutive prefix.
For the original exclusion 2,209 square-divisor choices yielded
1,192 middle coefficients, including 750 primitive cases from
$g=1$, 290 primitive cases from $g>1$, and 152 nonprimitive forms.
No proper match survived. [M4](minimum.md) explains the sharp
40-digit cost when height 40 is allowed.

| H | Patterns | Original prime hits | Square hits | Pairs |
|---:|---:|---:|---:|---:|
| 8 | 6 | 10,219 | 7,755 | 1,446 |
| 12 | 23 | 32,156 | 26,619 | 17,828 |
| 16 | 57 | 40,116 | 35,857 | 29,982 |
| 20 | 106 | 44,042 | 40,900 | 37,913 |
| 24 | 186 | 46,991 | 46,129 | 45,728 |
| 28 | 299 | 47,330 | 46,985 | 46,918 |
| 32 | 450 | 47,385 | 47,303 | 47,291 |
| 36 | 626 | 47,397 | 47,388 | 47,388 |
| 39 | 803 | 47,397 | 47,396 | 47,396 |
| 40 | 869 | 47,397 | 47,397 | 47,397 |

These cumulative counts match the brief. The orbit generator takes
the first valid iterate of a proper equivalence. Its original column
medians for frozen were 1,402,174 and 834,228,272, with 10,217 of
94,794 degrees at least $2^{63}$ overall and a maximum bit length of
628. The pilot reported 3,593 and 345 with its own local improvement
rule. Our first choices were often much larger. The independent
[paired comparison](../results/comparison.json) records both
directions for every group. The optional exact minimizer was devised
after this benchmark and does not change the stored first hits.

## Resource ledger

Reference host used arm64 macOS 26.7.1, CPython 3.14.6 and Apple
clang 17.0.0, flags and counters in per-run JSON. Batches requested
three workers, using fewer on short lists. Dense passes use one
producer and one checker. Times are observations in seconds, given
as wall / CPU including subprocesses. No random choices.

| Work | Dense | Normal sparse | Rescue | Separate low | First orbit |
|---|---|---|---|---|---|
| Retrospective | 4.78 / 4.45 | 16.04 / 40.83 | 0.22 / 0.22 | 11.67 / 32.10 | 15.37 / 45.17 |
| Extension | shared | 9.17 / 26.28 | 0.25 / 0.25 | 7.19 / 20.57 | 13.37 / 38.44 |
| Prospective | 28.78 / 30.47 | 29.69 / 82.22 | none | 18.14 / 52.42 | 3.19 / 9.04 |

The primary prospective square run entered 13,379,939 forms and
26,758,734 signs. Local tests rejected 17,836,802 ramified and
6,586,412 inert cases. Masks left 822,074,191 exact tests out of
628,896,410,297 parity slots. There were 18,683 square radicands,
7,051 exact coordinate pairs, no collisions and 1,608 over-budget
orientations before first hits. All panels store these counters
per stage and hash the full shard payloads.

Dense build times were 0.79 and 0.75 seconds. Sparse tables for
height 256 took about 0.21 seconds per worker inside the timed
batch. Costs for compiling the separate drivers and for analysis
are recorded separately. Peak RSS uses getrusage self and children,
in bytes on macOS, KiB on Linux. For example, the prospective
square run logged 180,060,160 and 192,692,224 bytes. These are
process high-water marks and can reflect earlier stages. The
child value is the largest child, with no simultaneous aggregate
measurement. The 1.8 GB dense stream goes through a pipe.
The versioned result directory is about 18 MiB.

Single-query observations in one interpreter, excluding the initial
Python import, were 52 ms wall and 52 ms CPU for combined 257,
then 53 ms wall and 53 ms CPU for its square. These queries returned
156 and 870. For the square of 468253, combined with **--native**
took 1.03 seconds wall and 0.82 CPU, including a fresh compiler
invocation and table construction. The bounded native call alone
took 0.91 seconds wall and 0.79 CPU with the same startup. Both
returned 399,929. These are isolated samples. In batch mode many
targets share each table build.
