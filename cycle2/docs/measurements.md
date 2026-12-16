# How often the solver helped

The practical question was how many input primes gained minimum-weight
answers for **both** targets. The new menus added one such prime to
the old control, 16673. The old control's 53 joint successes were
all in its small table. They survive in the union. Neither the old nor
the combined search obtained a joint answer on the holdout or large
sample. A missed search says nothing about existence at other degrees.

## Design

The input IDs were committed in fingerprint form at 9b5d802 before
testing the menus. The [panel descriptors](../results/panels.json)
fix the endpoints, stride, count and digest of the ordered array.
Both columns use the **same prime ID**.

| Panel | Prime inputs | Count |
|---|---|---:|
| Frozen | All odd primes through 100000 | 9591 |
| Holdout | All primes in (100000,500000] | 31946 |
| Large | Every 100th prime in (1000000,10000000], one-based within the interval | 5860 |

The supplied 599983 example and its square are outside all panels.
16673 was found in the frozen run. It is an illustration of that
run, with no separate holdout credit. The large panel is a systematic
sample. Adding these counts describes the experiment only.

**Control** calls the unmodified cycle-1 dispatcher, including its
table through prime 251, progressions and fallback. **One**, **prime**,
**positive** and **frozen** use t=7,11,23,31,43. One fixes L=1. Prime
allows 1 or a prime through 251. Positive repeats prime at raw sign
+ only. Frozen extracts all powers of odd primes through 251, forms
every subproduct once and adds the complements in the absolute
shifted integer. **Practical** uses the same product rule with odd
primes through 4093 and all 17 admissible t through 127. It tries
templates in increasing H. Both signs are tried independently unless
specified. **Proof** is exactly [C2.3](proof.md), with positive raw
sign on positive input, no lookup and both budgets equal to the
target bit length. **Union** takes the shortest verified eight from
all methods on each side, retaining the old upper bound on a miss.

For the finite menus an inexpensive test at every prime divisor q
of F first requires $\sigma m-N$ in the image of $\alpha x^2\bmod q$,
**including zero**. This follows by multiplication of the required
congruence by L. The filter can only remove impossible pairs, even
for nonunits. A survivor needs an actual factorization, the full
congruence and a collision-free translated word. Products use each
occurrence of a prime at most once. Negative K retains its sign.
The tie order inside a split method is degree, sorted word, t, L,
then sign. Across methods use degree, sorted word, then method name.

## Counts

Each cell gives prime hits / square hits / **joint** hits. Every
hit has weight eight. For abstentions subtract the respective
count from the panel size.

| Method | Frozen | Holdout | Large |
|---|---:|---:|---:|
| Control | 94 / 57 / **53** | 116 / 14 / **0** | 22 / 1 / **0** |
| One | 31 / 0 / **0** | 96 / 0 / **0** | 16 / 0 / **0** |
| Prime | 49 / 24 / **0** | 147 / 46 / **0** | 23 / 16 / **0** |
| Positive | 26 / 13 / **0** | 70 / 20 / **0** | 12 / 9 / **0** |
| Frozen | 66 / 49 / **0** | 226 / 161 / **0** | 33 / 37 / **0** |
| Proof | 20 / 8 / **0** | 56 / 18 / **0** | 11 / 9 / **0** |
| Practical | 67 / 69 / **1** | 240 / 234 / **0** | 35 / 50 / **0** |
| Union | 130 / 126 / **54** | 260 / 248 / **0** | 41 / 51 / **0** |

The frozen variant on the frozen panel recovers exactly 35 prime and
49 square inputs where the old result had 24 terms. The two signs
matter, as shown by the prime and positive rows. The bit solver alone
has 87 prime and 35 square successes over all panels, with zero joint
hits. Each proof-mode miss remains a miss in that column even if an
alternative worked.

| Replacing the control | New prime / square | Lost prime / square | Joint gained / lost |
|---|---:|---:|---:|
| One | 0 / 0 | 89 / 72 | 0 / 53 |
| Prime | 76 / 86 | 89 / 72 | 0 / 53 |
| Positive | 38 / 42 | 162 / 72 | 0 / 53 |
| Frozen | 182 / 247 | 89 / 72 | 0 / 53 |
| Proof | 17 / 35 | 162 / 72 | 0 / 53 |
| Practical | 199 / 353 | 89 / 72 | 1 / 53 |
| Union | 199 / 353 | 0 / 0 | 1 / 0 |

The union has 431 prime hits and 425 square hits. Its individual
gains by panel are 36/69, 144/234 and 19/50. Joint misses are 9537,
31946 and 5860. In particular the 552 additional **target** answers
give just one additional **paired** answer. For 16673 the two
practical records are

| j | t | σ | L | K | Degree |
|---:|---:|---:|---:|---:|---:|
| 1 | 11 | −1 | 11 | −1103443 | 1332159 |
| 2 | 7 | −1 | 633511 | −439 | 271028 |

The first uses a nonunit and the second uses a complementary divisor.
The old dispatcher returned 24 for each. Check the two targets with
**python3 -m cycle2 witness --m 16673** and
**python3 -m cycle2 witness --m 277988929**.

## How long are the words?

For practical hits the paired numbers below are lower median / nearest
rank 95th percentile, each calculated separately. Bits are the target
magnitude and the sum of the eight unsigned index widths, with one
bit for zero and no framing. The summaries report index
maximum width separately as output_bits. Every ratio uses that row's
own m. Summary quantiles sort exact fractions before rounding.

| Panel and target | Degree | Degree / m | Input bits | Eight index bits |
|---|---:|---:|---:|---:|
| Frozen p | 58292 / 14606238 | 1.9981 / 730.93 | 16 / 17 | 98 / 146 |
| Frozen square | 2581083 / 315588693 | .00322 / .04702 | 31 / 34 | 127 / 175 |
| Holdout p | 34705 / 5601074 | .11560 / 19.680 | 19 / 19 | 89 / 130 |
| Holdout square | 192527474 / 6594861693 | .00264 / .04702 | 37 / 38 | 163 / 199 |
| Large p | 739099 / 12153121 | .13096 / 1.4349 | 23 / 24 | 115 / 147 |
| Large square | 37983861740 / 3321991546293 | .00542 / .04702 | 45 / 47 | 211 / 248 |

For p=541, degree 14630109 is over **27042 times** the coefficient.
The largest practical degree is 15083233447821 for the square of
9835781. Storage stays sparse. These are upper bounds for minimum
degree at weight eight.

On common prime hits with control, practical shortened 27/31, 89/96
and 15/16 words respectively. For example on the 96 shared holdout
hits, median degree changed from 418654 to 418653 and median degree
ratio from 1.71232 to 1.70800. The two methods shared **zero** square
hits. Relative to the frozen product search the practical method
shortened 3/49, 3/161 and 4/37 shared square hits, with no shortening
on shared prime hits. For all methods, full common-hit distributions,
including maxima, are in the summary JSON files. The size of an old
24-term fallback is listed separately and never used to certify a
weight-eight minimum degree.

## Work and costs

Reference runs used one worker on macOS 26.7.1 arm64, CPython 3.14.6.
These are wall / CPU seconds summed around the method calls for both
exponents. Control includes its repeated reading of original result
files. No factor counters were inserted into the old control.
The control and frozen baseline were unrestricted. All split
methods were compared against the same ceiling of 16384 tested L
values per target and a 600-second panel wall limit. The bench checks
wall time between chunks, with one shared elapsed budget for the
split methods. Control time is checked separately. No bound fired.
The largest number of tested L values was **312**. Proof mode has
no algorithmic cap independent of the input. The comparison would
reject an over-budget run. Equal ceilings allow unequal actual work,
especially the divisions used to extract factors.

| Method | Frozen | Holdout | Large |
|---|---:|---:|---:|
| Control | 23.849 / 23.789 | 122.284 / 122.175 | 22.544 / 22.534 |
| One | .138 / .138 | .504 / .506 | .080 / .081 |
| Prime | .185 / .185 | .606 / .608 | .113 / .114 |
| Positive | .106 / .107 | .353 / .355 | .072 / .073 |
| Frozen | .227 / .227 | .756 / .759 | .143 / .144 |
| Proof | .139 / .139 | .555 / .557 | .143 / .143 |
| Practical | 1.779 / 1.777 | 5.839 / 5.838 | 1.092 / 1.092 |

All split searches together, including partition overhead before
summary and compression, took 2.79, 9.30 and 1.78 seconds. A separate
four-worker comparison using the stored control took 0.83, 2.56 and
0.56 seconds. Timing is descriptive. Python resource.getrusage
reported a process high water mark of 211648512 bytes for the
one-worker split run and 101990400 for the independent control run.
The four-worker parent peak was 204259328 bytes, with maximum child
metric 33734656. These are cumulative high water marks, with no
summed concurrent-memory claim.

Practical counts below combine the two columns except the last.
A template test is one t and sign. Factor tests count distinct trial
primes visited. Repeated extraction of a power is internal to that
test. Trials count actual generated L values. All zero-shift and
budget-cutoff counters were zero. Full traces include hits before tie
breaking, failed congruences, collisions and proof-mode nondivisors.

| Panel | Templates | Local rejects | Factor tests | L trials | Collisions | Nonunit-only p / square |
|---|---:|---:|---:|---:|---:|---:|
| Frozen | 652188 | 605390 | 25440454 | 325452 | 0 | 17 / 10 |
| Holdout | 2172328 | 2016558 | 85151977 | 1105003 | 5 | 57 / 51 |
| Large | 398480 | 369837 | 15844067 | 208882 | 0 | 11 / 8 |

A fixed collection passes relatively few local tests. Even when
one passes, the shifted integer rarely supplies an accessible divisor
in the required class. C2.2's 99.9949% lower bound is asymptotic for
80 templates and unbounded auxiliary lists. The menus here used five
or seventeen templates with bounded factoring. C2.3 also lets these
budgets grow, with no effective onset estimate.

**Decision.** Leave the old dispatcher unchanged. Use the optional
union to preserve coverage when seeking weight eight. Inspect degree
before accepting an improvement for any application with a length
limit. Recreate the counts and index statistics with
**python3 -m cycle2.review**. See [replay](replay.md) for all records.
