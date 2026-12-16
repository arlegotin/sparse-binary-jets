# How fast must a nonsquare pattern menu grow?

**Cycle 3 · Mathematical proof, subject to external review.** Section 8
of the brief proposed the first bound below and asked about the second.
This review verifies both, with a change of cutoff for the second.
It also records the consequence for using a common pattern. No historical
priority or effective numerical onset is claimed.

A finite search can solve every tested target and still cover a
vanishing fraction in the limit. Each fixed nonsquare pattern rules
out some residues at many different primes. As the input scale grows,
these local obstructions accumulate faster than the menus below can
compensate. This argument ignores degree and collisions, giving an
upper bound even with unlimited exponent size. It leaves the
[split construction](../../cycle2/docs/proof.md) available.

## G1. Statements

Write $U=\log X$, $B=\log U$, using natural logarithms. Fix $C>0$
and $0<\epsilon<1/2$. For the interval $(X,2X]$ allow any preselected
menu of integer triples $h=(a,b,c)$ with

$$
\max(|a|,|b|,|c|)\le U^C,\qquad a+b+c\text{ odd},\qquad
\Delta=(c^2-(a+b)^2)(c^2-(a-b)^2)\text{ nonsquare in }\mathbb Z.
$$

Put $N=abc$. Count an input prime p as covered in column $j\in\{1,2\}$
by h whenever for some $\sigma=\pm1$ there is an integer triple Z satisfying

$$
h\cdot Z=0,\qquad
aZ_2Z_3+bZ_1Z_3+cZ_1Z_2=\sigma p^j-N.
$$

Every valid word from this pattern meets this necessary test, by
[F8](../../docs/cubic.md). Use **all** primes in the interval as
denominator.

* With at most $U^{1/2-\epsilon}$ triples, the fraction covered in
  **either** column is $O_{C,\epsilon}(B^2 U^{-\epsilon/2})$.
* With at most $U^{1-\epsilon}$ **ordered pairs** of triples, the
  fraction covered in **both** columns by a listed pair is
  $O_{C,\epsilon}(B^2 U^{-\epsilon/2})$. The first member handles p,
  the second handles its square, and signs are free.

These results are uniform over the chosen menu, which may change
between intervals. The algorithm may adapt its order or stop early
for each p. The size restriction applies to the whole containing menu
for that interval. Bounding only the number of patterns tested per
input would let the union be much larger.

For $0<\eta<1/6$, all triples through height $U^{1/6-\eta}$ give
$O(U^{1/2-3\eta})$ choices. Taking $\epsilon=\eta$ proves that even
one column is covered for only a vanishing fraction. If **the same**
triple must work for both columns, use the diagonal pairs $(h,h)$.
Then all triples through $U^{1/3-\eta}$ still give vanishing paired
coverage for $0<\eta<1/3$. The latter does not allow choosing two
unrelated triples at that height.

## G2. The obstruction

A zero component makes $\Delta$ a square. Odd sum makes $\Delta$
odd and hence $1\bmod4$ by
$\Delta=(c^2-a^2-b^2)^2-4a^2b^2$. If an odd prime s divides both
N and $\Delta$, permute coordinates to set $a=0$ in the field.
Then $b=\pm c$ and $bZ_2+cZ_3=0$, so $bZ_3+cZ_2=0$ even when
both coefficients vanish. The equation forces $s\mid p^j$.
That is impossible for large X since $s\le U^{3C}<p$. Only the
prime divisor is forced, as [the counterexample for 15](../../cycle2/docs/patterns.md#audit-correction)
illustrates. We can now assume $(N,\Delta)=1$.

For prime $q\nmid 2N\Delta$ with $\left(\frac{\Delta}{q}\right)=-1$,
eliminating $Z_3$ gives

$$
c(\sigma p^j-N)=-ab(Z_1^2+Z_2^2)+(c^2-a^2-b^2)Z_1Z_2.
$$

The form on the right has no nontrivial zero modulo q. Dividing by
$Z_2^2$ if possible would give a quadratic root, and $Z_2=0$ forces
$Z_1=0$. Thus if q divides the left side, it divides both variables
and its square divides the left side. Since c is a unit, valuation
exactly one of $\sigma p^j-N$ is forbidden.

Set $E=\sigma N$. For these q, the roots of $l^j=E\bmod q$ are simple
units, so of the q lifts of each root exactly one is a root modulo
$q^2$. This follows by varying l by multiples of q in the binomial
expansion. The other $q-1$ lifts are forbidden. For all
$q\nmid 2N\Delta$ let $r_q$ count the roots contributing forbidden
classes, allowing zero when the obstruction does not apply. With
$\chi_D(q)=\left(\frac{D}{q}\right)$ we have

$$
r_q=\tfrac12(1-\chi_\Delta(q))
\begin{cases}
1 & j=1,\\
1+\chi_E(q)& j=2 .
\end{cases}
$$

## G3. A uniform average as the pattern changes

Choose a fixed $0<\delta<1$, specified at the end, and set
$y=\exp(U^\delta)$ and $z=X^{1/(1000B)}$. Eventually
$2<y<z<X$ and every prime above y avoids $2N\Delta$ uniformly,
since $M=8|N\Delta|\le U^{7C+1}$ for large X. Here
$|\Delta|\le25 U^{4C}$ suffices.

On units modulo M the two symbols are characters by quadratic
reciprocity and the supplementary laws. Negative signs and even N
are absorbed by the factor 8. Some odd prime divides $|\Delta|$ to
odd order. Indeed $\Delta$ is odd, nonsquare, and the negative of
an odd square is $3\bmod4$. Choose a unit congruent to 1 modulo 8,
a nonsquare at that odd prime and 1 at all other odd primes of M.
By CRT this detects both $\chi_\Delta$ and
$\chi_\Delta\chi_E$ as nonprincipal, since $(N,\Delta)=1$.
Repeated prime factors present no problem. The same test applies to
E when it has an odd prime of odd valuation. If only 2 has odd
valuation, choose 5 modulo 8 and 1 at all odd factors. If E is the
negative of a square, choose 7 modulo 8 and 1 at all odd factors.
Thus $\chi_E$ is principal precisely for E a positive square.
Multiplying all units by a unit with character −1 shows that a
nonprincipal real character sums to zero there. Averaging the root
count formula over the units thus gives mean

$$
\kappa=\begin{cases}
1& j=2\text{ and }E\text{ a positive square},\\
1/2&\text{otherwise}.
\end{cases}
$$

A fixed-modulus limit would be insufficient here. Put
$A=(7C+1)/\delta+6$. For every $T\ge y$, $M\le(\log T)^{A-6}$.
The slack also permits replacing T by its integer part. Apply
[Sanders, Theorem 4.8](#sources) with exponent A to the von
Mangoldt sum for each reduced residue mod M. Remove higher prime
powers at cost $O(\sqrt T\log^2 T)$ per class by trivial counting.
Weight the class by its root count, at most two, and sum over at most
M classes. The main terms give $\kappa T$. Uniformly for $T\ge y$,

$$
\sum_{q\le T,\ q\nmid M} r_q\log q
=\kappa T+O_{C,\delta}\big(T/(\log T)^5\big),
$$

where q runs over primes. In particular multiplying by M did not
consume the required saving. Partial summation over $(y,z]$ with
$1/(T\log T)$ gives

$$
\sum_{y<q\le z}\frac{r_q}{q}
=\kappa\big((1-\delta)B-\log(1000B)\big)+O_{C,\delta}((\log y)^{-5}).
$$

The integrated error is bounded by a constant times
$\int_y^\infty dT/(T\log^6 T)$, and the endpoint errors are smaller.
M is held fixed during this calculation at a given X. The constants
do not depend on which pattern at that X was chosen.

## G4. Pairs and the overlap trap

Fix one ordered pair and both signs. Denote the signed products by
$E_1,E_2$. If $E_2$ is a positive square, use only column two's
necessary condition. This already has $\kappa=1$ and bounds every
paired success, including the case $E_1^2=E_2$. For example, with
both triples $(1,1,1)$, both signs positive and $q=5$, the two roots
of $l^2=1$ include the root of $l=1$. The forbidden lifts number 8
in union, while adding the two counts would give 12.

Otherwise $0<|E_1^2-E_2|\le2U^{6C}<y$ eventually. Thus a linear
and a quadratic root cannot coincide modulo any $q>y$. Use their
combined $r_q$, bounded by 3. The two averages in G3 add to a
formula with $\kappa=1$. This needs no independence of the two
discriminant characters and applies even to identical triples.

## G5. An integer sieve and the menu exponents

For one fixed signed test (single or paired), sieve all integers l
in $(X,2X]$. For $q\le y$ forbid zero mod q. For $y<q\le z$
forbid multiples of q and the $r_q(q-1)$ valuation-one classes
modulo $q^2$. The latter are units. Set $r_q=0$ for the sieve at
$q\le y$. The forbidden fractions are

$$
g_q=1/q+\mathbf{1}_{q>y}\,r_q(q-1)/q^2 .
$$

Every successful input prime survives. By [Mertens](#sources), G3
and the convergent sum of $3/q^2$,

$$
S=\sum_{q\le z} g_q
=(1+\kappa)\big(B-\log(1000B)\big)-\kappa\delta B+O_{C,\delta}(1)
\le4B
$$

eventually. Apply inclusion–exclusion through the smallest **even**
integer $k\ge100B$. An integer lying in $v>0$ forbidden events
receives weight $(-1)^k\binom{v-1}{k}\ge0$, and one in none
receives weight 1. Thus this gives an upper bound.

For each choice of i distinct primes the events combine by CRT.
The count in a single progression equals X divided by its modulus
with an error of absolute value at most one. For each small prime
there is one forbidden class mod q. Each larger prime offers at most
$q+3(q-1)\le4z$ classes mod $q^2$. There are at most $z^i$ choices
of primes. Consequently the entire absolute endpoint error is at most

$$
\sum_{i=0}^k(4z^2)^i\le (k+1)(4z^2)^k=X^{0.2+o(1)}\le X^{0.21}.
$$

The main terms divided by X differ from $\prod_{q\le z}(1-g_q)$ by at
most $\sum_{i>k} S^i/i!$, since each i-fold product on distinct
primes appears $i!$ times in $S^i$. Using $i!\ge(i/e)^i$, the first
omitted term is at most
$(4e/100)^{100B}$ and later ratios are at most 0.04, giving
$o(U^{-10})$. Bound the product by $\exp(-S)$ and divide the
survivor count by $\pi(2X)-\pi(X)\sim X/U$ (also from the
modulus-one prime theorem). The prime proportion per signed test is

$$
\ll_{C,\delta} B^{1+\kappa} U^{-\kappa(1-\delta)}
     +U^{-9}+U X^{-0.79}.
$$

* For one column the worst exponent comes from $\kappa=1/2$. Set
  $\delta=\epsilon$ and sum over at most $4U^{1/2-\epsilon}$
  signed tests including both j. This gives
  $O_{C,\epsilon}(B^2 U^{-\epsilon/2})$.
* For pairs $\kappa=1$. Using $\delta=\epsilon$ here would lose
  the entire power saving. Instead take $\delta=\epsilon/2$ throughout
  G3–G5 and sum over at most $4U^{1-\epsilon}$ tests. This gives the
  same bound. The discarded errors in both cases are negligible
  even after multiplication by the menu size.

All estimates are uniform for the chosen fixed parameters. The
conclusions concern the limit and give no usable crossover point.
They neither prove an all-degree exception to D7 nor set a
universal lower bound beyond the elementary cubic scale. A search
seeking positive limiting coverage must escape the menu restrictions,
for example by growing the range or using split patterns.

## Sources

Checked 16 December 2026. This is a review of the proposed argument,
with no priority claim.

* Tom Sanders, [Topics in Analytic Number Theory, Theorem 4.8,
  p. 21](https://people.maths.ox.ac.uk/~sanders/tant/notes.pdf#page=21),
  Oxford notes. For fixed $A>0$, natural x, coprime a and d with
  $d\le(\log x)^A$, the von Mangoldt sum in class a mod d equals
  $x/\varphi(d)+O_A(x/(\log x)^A)$. G3 uses this with the **same**
  exponent in both places. Compare R. C. Vaughan, [The
  Bombieri–Vinogradov Theorem, p. 2, character version after
  (7)](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=2).
  The uniform constant can be ineffective, as explained by Ian
  Petrow, [Introduction to Analytic Number Theory, Theorem 11.2
  and Remark 11.3, p. 83](https://metaphor.ethz.ch/x/2018/hs/401-3100-68L/IANTnotes2018.pdf#page=83),
  ETH Zürich notes, 2018. No assumption on exceptional zeros is made.
* R. C. Vaughan, [Math 571, Chapter 1, Theorem 19,
  slide 108](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf#page=108),
  24 January 2025. The reciprocal sum of primes through $x\ge2$
  is $\log\log x+O(1)$ as used in G5.
* John R. Greene, [Math 5330, Quadratic Reciprocity,
  Theorem 1](https://www.d.umn.edu/~jgreene/Number_Theory/Notes/Quadratic_reciprocity.pdf#page=1),
  Spring 2018. G3 uses the reciprocity sign for distinct odd primes
  and the supplementary laws for 2 and −1.
