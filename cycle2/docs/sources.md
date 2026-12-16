# Dependencies and overlap

Checked 16 December 2026. **Priority unresolved.** The owner supplied
C2.1–C2.5 as proposals for audit, including the 599983 example, sieve
parameters and benchmark targets. C2.6 and the extra class calculation
below the progression proof arose during this cycle. The underlying
algebra F6–F7 is from the [pinned cycle](../../docs/cubic.md).
Only the indicated parts of external works are used. No external
manuscript is needed to run the checker.

## Analytic inputs

* **Fixed progressions.** R. C. Vaughan, [The Bombieri–Vinogradov
  Theorem, §1, pp. 1–2](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=2),
  author's undated PSU notes. Use the character version of
  Siegel–Walfisz after (7) for positive fixed A, $q\le(\log x)^A$,
  with main term x for the principal character and zero otherwise,
  error $O_A(x\exp(-c\sqrt{\log x}))$. For a fixed reduced class,
  (6) gives main term $x/\varphi(q)$ in the von Mangoldt sum.
  Discard higher prime powers at cost $O(\sqrt x\log^2 x)$ and
  partially sum as in (1)–(4) to get $\pi(x;q,r)\sim
  x/(\varphi(q)\log x)$. Thus the fraction of primes in a fixed
  reduced class is $1/\varphi(q)$, also on dyadic intervals.
  Partial summation again gives divergent reciprocal sum there
  when summed to infinity, and mass $\log(b/a)/\varphi(q)+o(1)$
  on $[X^a,X^b]$ for fixed $0<a<b$. This supplies C2.1–C2.6.
  No growing family is passed through a fixed-modulus limit.
* **Mertens.** R. C. Vaughan, [Math 571, Chapter 1, Theorem 19,
  slide 108](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf#page=108),
  24 January 2025. For $x\ge2$ the reciprocal sum of primes through
  x is $\log\log x+B+O(1/\log x)$. Used for the template sieve in C2.3.
* **Reciprocity.** John R. Greene, [Math 5330, Quadratic Reciprocity,
  Theorem 1](https://www.d.umn.edu/~jgreene/Number_Theory/Notes/Quadratic_reciprocity.pdf#page=1),
  Spring 2018. For distinct odd primes the exchange sign is negative
  just when both are 3 modulo 4. The supplementary laws give the
  signs for −1 and 2 modulo 4 and 8. Used for the auxiliary divisor
  progression, character average and nonsquare control.
* **Moving moduli, C2.4 only.** Vaughan, [same notes, p. 3, unnumbered
  Bombieri version](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=3),
  with ψ the von Mangoldt sum in (2). For each fixed $A>0$ the sum
  through Q over moduli of the maximum over reduced classes and
  supremum over $y\le x$ of $|\psi(y;q,r)-y/\varphi(q)|$ is
  $O_A(x/\log^A x+\sqrt{x}Q\log^6(xQ))$. With
  $Q\le\sqrt x/\log^{A+7}x$ the second term is absorbed. This is
  the unconditional statement following the GRH discussion. The
  [application](degree.md) uses the maximum with bounded multiplicities.
* **Weight in C2.6.** See Kevin Ford, [Sieve Methods Lecture Notes,
  Spring 2023, §4, Theorem 4.1 and Lemma 4.3, pp. 43–45](https://ford126.web.illinois.edu/sieve2023.pdf#page=43)
  for Selberg's construction and the coprime totient sum. With local
  density $1/s$ at prime s outside M, $g(s)/(1-g(s))=1/(s-1)$.
  Our cutoff on divisors corresponds to square root of the sieve
  level. Part III derives the weight, its arithmetic progression
  average, the lower bound on G and the centered moment directly.
  The mechanism of squaring divisor sums is classical. Neither a
  pointwise prime estimate for varying moduli nor an assumed joint
  distribution of polynomial values enters this proof.

Elementary inputs throughout include CRT, finite inclusion–exclusion,
the Möbius divisor identity, the prime-field square criterion, and
Chebyshev's inequality. All lifting here uses the explicit nonzero
linear coefficient modulo the prime.

## Nearest comparisons

1. A. Blažek, K. G. Hare and E. Pelantová, [Non-Expansive Matrix
   Based Number Systems, v2](https://arxiv.org/abs/2605.04990), 1 September
   2026, latest version listed on access. Reversing the jet gives their
   final basis digit for $J_n(-1)$ and the pure target $(m,0,0,0)^T$.
   [Theorem 3.6](https://arxiv.org/pdf/2605.04990#page=8) gives fullness.
   [Theorem 4.8](https://arxiv.org/pdf/2605.04990#page=13) optimizes
   weight in dimension two. [Corollary 5.2 and §6](https://arxiv.org/pdf/2605.04990#page=15)
   concern a norm bound on length and the question of optimization
   in general dimension. The eight-digit requirement is extra.
   Adam Blažek's [CTU thesis](https://dspace.cvut.cz/entities/publication/ee45972a-56df-4264-9d47-ea2a13c672cc)
   has an indexed abstract on length and Jordan systems. The [handle](https://hdl.handle.net/10467/180302),
   full item and file API were inaccessible in this review. No
   theorem-level exclusion of overlap there. See the [earlier ledger](../../docs/literature.md)
   for Borwein–Mossinghoff's free first nonzero coefficient and the
   distinction between prescribed vanishing and a prescribed jet.
2. J. Brandes and K. Hughes, [On the Inhomogeneous Vinogradov System,
   v1, 5 October 2021, Theorem 1, (1.4)–(1.6) and p. 3](https://arxiv.org/pdf/2110.02366#page=2).
   Here k=3, s=4 and the shift is $(0,0,6m)$ with the odd quartet
   first. A common shift by two makes all indices positive. Theorem 1
   applies as an upper bound but its parameter η vanishes when the
   first nonzero coordinate is the last one. The count also allows
   repeats and both parities on each side.
3. T. D. Wooley, [Subconvexity in the Inhomogeneous Cubic Vinogradov
   System, v1, 11 February 2022, Theorems 1.1 and 1.2](https://arxiv.org/pdf/2202.05804#page=2).
   These use at least six pairs with first coordinate nonzero, or
   second nonzero with a size condition. We have four pairs and both
   coordinates zero. In the follow-up [Subconvexity in Inhomogeneous
   Vinogradov Systems, v1, 28 February 2022, Theorems 1.1–1.2](https://arxiv.org/pdf/2202.14003#page=2),
   the index of the first nonzero shift must be less than k. These
   comparisons were checked through the cross-references to Brandes
   and Hughes and the earlier cubic paper.
4. D. Koukoulopoulos, [Divisors of Shifted Primes, v3, 15 May 2010,
   Theorems 1.6–1.7](https://arxiv.org/pdf/0905.0163#page=5).
   For fixed nonzero shift s and $B\ge2$, Theorem 1.7 compares the
   number of shifted primes with a divisor in $(y,z]$ to the ordinary
   divisor-interval count divided by log x, under its size, coprime
   divisor and $z-y\ge y/(\log y)^B$ conditions. One column has shift
   $s=-N_t$. Our solver also needs a specified residue of the factor,
   binary distinctness, the quadratic input and joint coverage.
   Compare also Kevin Ford's [Poisson Approximation of Prime Divisors
   of Shifted Primes, author PDF, Theorems 1–2](https://www.ford126.web.illinois.edu/wwwpapers/Kubiliusshift.pdf#page=3)
   under his Hypothesis Z(γ) with a fixed nonzero additive shift.
   We do not assume that distribution model.

The search also used prescribed third moments, parity-restricted
equal sums of like powers, Prouhet–Tarry–Escott, binary polynomials
with prescribed Taylor data, small split prime divisors of polynomial
values, Turán–Kubilius for shifted primes, and divisors in progressions.
Searches by author, title, references and citing papers are incomplete.
None of the checked statements directly supplied the combined
weight, parity, coefficient and density result. That finding cannot
establish priority. No claim concerns arithmetic jet windows or changes
a bound in the OpenAI manuscripts.
