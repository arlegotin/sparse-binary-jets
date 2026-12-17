# Cycle 5 · How often can a fixed set of rates work?

**Free choice of starting positions still leaves most primes out.**
Give eight exponents fixed integer rates of motion, four on each
parity side. Allow the starting positions to depend on the input.
For any productive unmatched direction with nonzero centered slope
product, the number of primes $p\le X$ reached at degree at most
$p^{3/4}$ is
$$
 X^{7/8+o(1)} .
$$
The count grows indefinitely and its fraction among primes tends to
zero. For one explicit direction the count has the same exponent
when the same prime must also have a separate square word below $33p$.

This is a local mathematical result with standard analytic inputs,
awaiting outside review. The [decision memo](docs/decision.md)
recommends keeping the current solver. No historical records or
dispatch rules change.

## Try it

Run from the repository root with Python 3.11+.

~~~sh
python3 -B -m cycle5 classify 7 30 36 9 20 42
python3 -B -m cycle5 seed 530591227
python3 -B -m cycle5 seed 213329 --reciprocal
python3 -B -m unittest discover -s cycle5/tests
python3 -I -B -O cycle5/verify.py cycle5/results/manifest.json --full
~~~

A word is eight distinct nonnegative exponents. The polynomial with
ones at those positions has Taylor coefficients $(0,0,0,m)$ at $-1$.
Degree is the largest exponent. A line gives target $m+Tk$ as its
positions move with integral parameter $k$. We require odd $m$,
$T\ne0$, $\gcd(m,T)=1$, fixed parities, and no permanent collision.
Unmatched means the two quartets of rates have different multisets.
A direction is the primitive pair of centered half-step triples,
up to the [specified symmetries](docs/geometry.md). It is productive
if such a line exists.

| Question | Result |
|---|---|
| Can an entire direction be decided? | Yes. Zero product leaves finitely many essential lines. For nonzero product a finite local test gives either an obstruction or infinitely many starts modulo shifts and finite symmetries. |
| How early does the infinite case occur? | Height 42, uniquely through that height. Through 120, 27 of 288 positive-product pairs pass. |
| How many ordinary primes can one productive nonzero direction reach? | $X^{1-\delta/2+o(1)}$ under degree $p^{1-\delta}$ for $0<\delta<5/12$. The upper bound holds for every fixed unmatched direction and $0<\delta<1$. |
| Can the rate menu grow? | Even choosing any height up to $X^{3\delta/11-\eta}$, $0<\eta<3\delta/11$, reaches a vanishing fraction under that cap. |
| What if the saving is very slow? | For a fixed productive nonzero direction and common degree budget $p/\Lambda(X)$, the fraction is $\Lambda^{-1/2+o(1)}$ whenever $\Lambda\to\infty$ and $\Lambda\le X^{5/12-\epsilon}$ at fixed $0<\epsilon<5/12$. |
| Do these lines improve the old list? | The seed adds two reciprocal prime classes. The exact limiting square coverage of that finite catalogue rises from about 0.4220842% to 0.4363996% without a degree cap. |

## Read or reproduce

* [Geometry](docs/geometry.md) proves the classification, signed transfer and finite cost search.
* [Counting](docs/counting.md) proves the fixed-direction bound and the matching exponent. [Uniformity](docs/uniform.md) treats adaptive rates and slow savings separately.
* [Evidence](docs/evidence.md) gives tables, examples and the gain calculation. [Replay](docs/replay.md) gives cold commands, formats, failure semantics and hashes.
* [Claim and source ledger](docs/sources.md) lists assumptions by theorem. The [initial derivation](docs/derivation.md) records the preimplementation audit.
* [D7](../docs/decision.md) remains open. These theorems count restricted affine constructions. They leave unrestricted prime and square representations undecided.
