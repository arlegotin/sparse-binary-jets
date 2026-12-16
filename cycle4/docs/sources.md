# Claim and source ledger

16 December 2026. All proposals R1–R5, the parameters of the tests,
the first-threshold prediction, the analytic estimates and the original
numerical checkpoints came from the owner's Cycle 4 brief. No optional
kit was available. The [frozen plan](design.md) preceded implementation.
This is a local mathematical audit, without formal verification or
external peer review. Historical priority remains unresolved.

| Claim | Status and dependency | What changes under a different search order |
|---|---|---|
| R1 | [Proof](transfer.md) by moment interpolation and homogeneity. The split formulas specialize the [old construction](../../docs/cubic.md). | The identity, residue classes and collision sets persist. |
| R2 | [Proof](transfer.md) by fixed progressions and the independently rederived [Cycle 2 sieve](../../cycle2/docs/proof.md). The 80-template rational calculation has its own certificate. | Taking the least degree after testing the whole grid matters. An arbitrary first answer may be too long. |
| R3 | [Proof](density.md) plus a finite computation at seven caps. Uses R1's elementary tests, fixed progressions and reciprocity. Tightness uses R2. | Literal density and offsets are intrinsic to the full matched class. Removing a factor assignment changes the calculation. |
| R4 | [Proof with a finite integer sum](barrier.md). Uses the R3 necessity argument, a separate biased measure and a fresh inert prime for each nonsplit case. | A different valid upper estimate below one suffices. The small explicit progressions are independent certificates. |
| R5 | [Finite checked observations and a proved escape family](measurements.md). The two extra lower bounds count strict-slope classes in this same catalogue. | Different selected v0.3.0 words could change matching frequencies. The catalogue densities refer only to its listed lines. |
| D7 | [Open](../../docs/decision.md). Neither a universal construction nor an unrestricted exception was obtained. | No finite change of search order settles the quantifier over all primes. |

## Analytic inputs used

* R. C. Vaughan, [The Bombieri–Vinogradov Theorem, §1, p. 2](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=2),
  author's PSU notes, unnumbered Siegel–Walfisz character variant after
  (7). For fixed $A>0$, $q\le(\log x)^A$, a Dirichlet character
  modulo $q$ has von Mangoldt sum $\delta_\chi x+
  O_A(x\exp(-c\sqrt{\log x}))$, with indicator of the principal
  character. For a fixed reduced progression use orthogonality (6),
  discard higher powers at cost $O(\sqrt x\log^2 x)$, and partially sum
  to obtain $\pi(x;q,a)\sim x/(\varphi(q)\log x)$. Another partial
  summation gives divergence of reciprocal primes in that class.
  R2 fixes the template and auxiliary lists first, R3 fixes the
  radius and each inert-prime list first, R4 fixes the resulting
  modulus, and R5 uses fixed classes. No moving-modulus theorem
  is required. The alternative [Rudnick notes](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)
  were inaccessible during this check.
* R. C. Vaughan, [Math 571, Chapter 1, Theorem 19, slide 108](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf#page=108),
  January 2025. Mertens' estimate for $X\ge2$ gives the prime reciprocal
  sum $\log\log X+B+O(1/\log X)$ used in the R2 template sieve.
  R4 instead derives its own explicit inequality.
* J. R. Greene, [Math 5330, Quadratic Reciprocity, Theorem 1](https://www.d.umn.edu/~jgreene/Number_Theory/Notes/Quadratic_reciprocity.pdf#page=1),
  Spring 2018. For distinct odd primes the exchange sign is negative
  just when both are 3 modulo 4. In R3–R4 choose auxiliary primes
  congruent to 1 modulo 8, coprime to all discriminant factors.
  The supplementary laws for $-1,2$ give the parity formulas in the
  second local checker. See also the [previous ledger](../../cycle2/docs/sources.md).

## Nearby questions checked

These are comparisons. No theorem here is needed to validate a word
or certify a density. Searches included prescribed cubic moments,
inhomogeneous Vinogradov systems, parity and prime-square residues,
degree-three Prouhet–Tarry–Escott, binary forms and prescribed vanishing.

* Brandes and Hughes, [On the Inhomogeneous Vinogradov System, v1,
  Theorem 1 and (1.4)](https://arxiv.org/pdf/2110.02366#page=2).
  Here $s=4,k=3$ and the shift is $(0,0,6p^2)$. The first nonzero
  coordinate is $\ell=k$, making their saving parameter zero. It is
  an upper estimate for counts in a box, without residue matching.
* Wooley, [Subconvexity in the Inhomogeneous Cubic Vinogradov System,
  v1, Theorems 1.1–1.2](https://arxiv.org/pdf/2202.05804#page=2).
  The asymptotics impose a nonzero first or second shift and larger
  numbers of pairs. Neither condition holds here.
* Gripaios, [Millicharged particles and the degree-3 Prouhet–Tarry–Escott
  problem, v2, equations (1), (2) and Theorem 2](https://arxiv.org/pdf/2610.26092v2#page=3).
  The rational variety for equal sums through the cube includes the
  slope problem for four pairs. A slope solution still needs compatible
  integral intercepts with lower cancellation, cubic shift, parity and
  distinct positions. The paper points to older four-pair parametrizations.
* Clark, Pollack, Rouse and Thompson, [Densities of integer sets
  represented by quadratic forms, Theorems 1.6 and 1.12](https://pollack.uga.edu/CPRT.pdf#page=3),
  author PDF. The binary isotropic/anisotropic distinction and rational
  densities over integers are closely related. Our input is a prime,
  the represented expression varies as $p(s-pN)$, and a height and
  parity condition survives even in the split case.
* Borwein and Mossinghoff, [Newman polynomials with prescribed vanishing
  and integer sets with distinct subset sums, §1, (1)](https://www.cecm.sfu.ca/~pborwein/PAPERS/P170.pdf#page=1),
  Math. Comp. 72 (2003). Their minimum degree at prescribed vanishing
  order allows the leading coefficient to vary. Here the cubic
  coefficient, weight and residue condition are fixed. See the
  [numeration ledger](../../docs/literature.md) for matrix bases.

No novelty, general arithmetic-window estimate or unrelated application
is claimed. The strongest candidate for outside review is the combination
of the pointwise split classification, the fixed-multiplier obstruction
and the independent slowly growing grid theorem.
