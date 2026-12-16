# Literature and provenance ledger

Reviewed 16 December 2026. **Priority unresolved.** A reference to a
result below means the indicated part was checked, subject to the access
limits stated. It implies no assessment of the rest of a manuscript.
The proofs in this repository are intended to be readable independently.

## Project history supplied by the owner

The July 7 discussion motivated keeping first-order sensitivity. For
positive λ the scalar identity is
$\lambda^{\alpha+\varepsilon}=\lambda^\alpha(1+\varepsilon\log\lambda)$
modulo $\varepsilon^2$. No operator assertion is used. The November 7
private note *Sparse Binary Numeration Near Base −1*, Theorem 2.2,
§§3–6, Theorem 7.1 and §10, is credited per the supplied brief for
the dimension-three results, original 20–28 interval and separation
of length from weight. Neither private source was independently
retrieved. The [research index](https://github.com/arlegotin/research),
PCN and FAM-Jet are context only. D3–D7, the two benchmark progressions,
H1–H3, the proposed length proof and the cost comparison were supplied
in December. They have been rederived here. F4, F6, H4–H6, the extended
table and compact repairs are results of this local cycle, with no
historical priority assertion.

## Closest comparisons

* **N1, known overlap.** Blažek, Hare and Pelantová,
  [Non-Expansive Matrix Based Number Systems, v2](https://arxiv.org/abs/2605.04990v2),
  1 September 2026. [Theorem 3.6, p. 8](https://arxiv.org/pdf/2605.04990#page=8)
  is fullness in exactly this alphabet after reversing coordinates.
  Its existence conclusion leaves minimum weight free.
  [Theorems 4.6 and 4.8, pp. 12–13](https://arxiv.org/pdf/2605.04990#page=12)
  concern length and weight for $(a,b)^T=(J_1,J_0)^T$.
  The latter restricts minimum weight to $|b|+\{0,2,4\}$.
  L5 is an alternative algorithm for the pure slice of the length
  problem in 4.6. [Proposition 5.1 and Corollary 5.2, pp. 14–15](https://arxiv.org/pdf/2605.04990#page=14)
  give a norm-based lower bound that becomes length at least a
  system-dependent constant times $|m|^{1/(r+1)}$ for our pure targets.
  L3–L4 specify the leading constant and a matching upper bound for
  the binary pure slice. They do not address every similar matrix.
  §6 explicitly asks about higher-dimensional optimization.
* **N2, overlap.** Borwein and Mossinghoff,
  [Newman polynomials with prescribed vanishing and integer sets with distinct subset sums](https://doi.org/10.1090/S0025-5718-02-01460-6),
  *Math. Comp.* 72 (2003), 787–800. Checked indexed excerpts of the
  [author copy §1, equation (1)](https://www.cecm.sfu.ca/~pborwein/PAPERS/P170.pdf#page=1)
  and [Corollary 1, p. 5](https://www.cecm.sfu.ca/~pborwein/PAPERS/P170.pdf#page=5).
  The definition there specifies binary coefficients without a separate
  constant-term restriction. The minimum d(r) is for divisibility by
  $(X+1)^r$ with free next coefficient. Removing a leading power of X
  preserves that condition, and can negate our target. Corollary 1
  gives $d(r)\ge2^r+(r-3)/2$. The distinct-subset-sum products have
  the same support constraint as D1. No inference from free multiplicity
  data to a fixed derivative has been used.
* **N3, incomplete.** Adam Blažek, [Representations of vectors in non-standard number systems](https://dspace.cvut.cz/entities/publication/ee45972a-56df-4264-9d47-ea2a13c672cc),
  CTU master's thesis, defended 10 June 2026, [handle](https://hdl.handle.net/10467/180302).
  The indexed catalog abstract describes Jordan blocks, a two-digit
  system and shortest representations. The full-text endpoint could
  not be reached from this environment, including a direct connection
  reset. Exact theorem scope and any subsequent revisions remain to be
  checked. This is a material gap in the priority review.
* **N4, related system.** Caldwell, Hare and Vávra,
  [published article](https://doi.org/10.1016/j.jcta.2023.105828),
  *JCTA* 202 (2024). The accessible [preprint, Theorem 5.3, p. 10](https://arxiv.org/pdf/2110.11937#page=10)
  uses eigenvalue +1 with digits $0,\pm e_n$ for fullness.
  Theorem 6.4 treats alphabet size under similarity. Under a sign
  change of the base and alternating coordinate reversal, signed
  digits would still allow independent signs at each index, whereas
  D1 ties the sign to parity. Journal numbering was not checked.
* **Classical continuous step.** The minimum monic integral in L2 is
  the Korkin–Zolotarev extremal property. See Mastroianni and Milovanović,
  [Interpolation Processes, §1.1.5.2](https://link.springer.com/book/10.1007/978-3-540-68349-0).
  Rescaling the monic $2^{-r}U_r$ on [−1,1] gives L2. The discrete
  parity factor and exact integer repairs are separate arguments.
  Dirichlet's theorem on primes in reduced residue classes is the
  only input about primes in F4–F6. No primality assumption is needed
  to construct a word.

## OpenAI reference locations

Used the public TeX at revision d8a83e95f2784780115951f4e26343f0de305676
via the authenticated GitHub CLI. The links below pin that revision.
These are local comparisons, independent of global claims in the preprints.

* **O1.** *Simultaneous adelic comparison and arithmetic tensor geometry*,
  [Jet windows, lines 10596–10680](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L10596-L10680).
  Lines 10628–36 require $D_+(t-a)\le v$, the appropriate period
  and a term already tapped at a in the corresponding unramified
  subring for the modulo-$p^j$ reading at t.
  [Lines 5779–90](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L5779-L5790)
  give the geometric-series factor and the exterior-power counterpart.
* **O2.** *Beal's conjecture and primes of order three*,
  [lines 1418–71](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L1418-L1471)
  define the two lifts and first discrepancy.
  [Lines 1498–1535](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L1498-L1535)
  restrict layer readings to earlier kernels and state the compatible
  product rule.
* **O3.** *Absolute spectral height inequalities on the projective line*,
  [lines 733–780](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L733-L780)
  define the Witt ring, kernels, brackets and quotients.
  [Lines 921–936](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L921-L936)
  explain lifting by separability and division by regular elements.
  P1 also assumes the stated reduction of Witt vectors modulo p.
* **O4.** *The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions*,
  [lines 1672–99](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L1672-L1699)
  describe frequency and depth conditions on readings used in the
  first-order product. P3 explains why the binary identity alone
  cannot replace them.

## Search coverage and exclusions

Searched arXiv, web-indexed author material including Hare's Waterloo
pages and the Borwein archive, titles and citation leads for N1–N4,
and alternative terms involving minimum Hamming weight for Jordan
blocks, minimum length in non-expansive numeration, prescribed Newman
derivatives at −1, binary odd/even equal power sums, parity-restricted
Prouhet–Tarry–Escott, sparse Hasse derivatives, equal-norm triples with
prescribed product difference, and extremal bounded-density moments
with Chebyshev polynomials. Equal-power-sum problems can omit the parity
condition or leave the next sum free. Hasse derivatives over finite
fields can lose the exact integer data. These are screening criteria,
not exclusions of every paper in those areas. Search indexing and
citation coverage were incomplete. No priority claim or external
submission is made.
