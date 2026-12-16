# Degree savings at weight eight

**C2.4 (input from the brief, checked).** Fix $0<c<1/4$. For a
relative-density-one set of primes p, simultaneously for j=1,2,

$$
D_8(p^j)\le p^{j-c}.
$$

Part II checks the proposed Bombieri–Vinogradov route.

**C2.6 (subsequent extension in this cycle).** The same conclusion
holds for **every fixed $0<c<1/2$**. Part III gives a separate proof
using a nonnegative weight on all integers. It needs only fixed-modulus
prime distribution in addition to the inputs of [C2.3](proof.md).
The set can depend on c. Both results hold also for both opposite
signs. Neither addresses the endpoint. These are mathematical proofs
in this local manuscript, without peer review or a claim of priority.

## I. Set-up shared by the two arguments

Choose fixed numbers $c<a<b_0$ below the relevant endpoint. Write
$h=\log(b_0/a)>0$. First fix a large integer k and a tolerance η.
By the finite families of [§4](proof.md#4-arbitrarily-large-mass-without-prime-triples-c23)
choose a **fixed** collection with pairwise coprime odd parts of
$H_t$, such that the sum of eligibility probabilities $S_j$ exceeds
both $2k$ and $8/\eta$ for each j. Modulo $M=\operatorname{lcm}_t H_t$
take a uniform reduced residue. Within either column the eligibility
indicators are independent by CRT, hence the count has variance at most
$S_j$. Chebyshev gives probability at most $4/S_j$ of fewer than k
eligible templates. A union bound and the fixed progression prime
theorem leave at most η in limiting prime proportion outside the
good classes. No cross-column independence is required.

Condition on one such class $r\bmod M$ and one j. Choose k eligible t
and a unit root $\lambda_t$ of $r^j=N_t+\alpha_t\lambda_t^2\bmod H_t$
for each. All $N_t$ are different. In $4N_t=n(t^2-1)(d^2-1)$ each
factor is strictly increasing and positive.

Work on $X<p\le2X$. Let q run through primes in $[X^a,X^{b_0}]$.
For X large they avoid M, every selected $N_t$ and each nonzero
difference between these constants. Let $I_q(l)$ indicate membership
of l modulo q in the union of roots of $l^j=N_t\bmod q$.
The sets for different t are disjoint at q and avoid zero. Write $R_q$
for their combined size, $Z(l)=\sum_q I_q(l)$. Then $R_q=k$ for j=1,
and for j=2 it is the sum over t of $1+(N_t/q)$ with the Legendre
symbol. A square contributes 2. A nonsquare contributes 1 on average
in reciprocal prime mass. Indeed the symbol is a character on units
of the fixed modulus $8N_t$, by quadratic reciprocity. For a nonsquare
choose a nonresidue at one odd prime of odd valuation and 1 at all
others and modulo 8. If only 2 has odd valuation, use 5 modulo 8 and
1 at all odd factors. Thus the character is nonprincipal and its
sum on units vanishes. Partial summation of the fixed progression
prime theorem gives harmonic mass $h/\varphi(8N_t)+o(1)$ per reduced
class in this interval. In particular

$$
k h+o(1)\le \sum_q R_q/q\le 2k h+o(1).
$$

Replacing q by q−1 in the denominator changes this by
$O(k\sum_{n\ge X^a}n^{-2})=o(1)$. The two normalizations will be
used in different probability spaces.

## II. Check of the proposed exponent via primes

Here $b_0<1/4$. Give a prime p in the selected class weight $\log p$.
The denominator is $X/\varphi(M)+o(X)$ by the fixed-modulus theorem.
Let $u_q=R_q/(q-1)$ and $\mu=\sum_q u_q$.

For a single event use moduli Mq. For two distinct q and q' use
$Mqq'$. For each choice of one root per prime, CRT with r gives
**one reduced class**. At a given modulus there are at most $2k$
single terms or $2(2k)^2$ ordered pair terms. Indeed q and q' do
not divide M, so the modulus determines the unordered factors. All
moduli are at most $M X^{2b_0}$. For fixed M this is eventually below
$\sqrt{2X}/\log^{A+7}(2X)$ for any fixed $A>0$.
[Vaughan's statement on p. 3](sources.md#analytic-inputs) bounds the
sum of maximum von Mangoldt errors there by $O_A(X/\log^A X)$.
Take differences at X and 2X. Removing prime powers separately in each
modulus costs at most $O(\sqrt X\log^2 X)$ per modulus by trivial
counting. Their total with multiplicities is $o(X)$ since
$1/2+2b_0<1$. No pointwise estimate for a moving progression is used.

The main terms per root are $X/\varphi(Mq)$ and
$X/\varphi(Mqq')$. Division by the fixed-class mass now gives

$$
\mathbb E Z=\mu+o(1),\qquad
\mathbb E Z(Z-1)=\sum_{q\ne q'}u_q u_{q'}+o(1).
$$

All main sums are bounded for fixed k. Hence
$\operatorname{Var}Z=\mu-\sum u_q^2+o(1)$ and the probability of zero
is at most $1/(kh)+o(1)$. The ratio of largest to smallest log weights
is $1+o(1)$, giving the same unweighted upper bound.

As a second check, integrate the maximal error bound by partial
summation over $(X,2X]$ against $1/\log y$. This makes the summed
error $o(X/\log X)$ and replaces X throughout by
$T=\int_X^{2X}dy/\log y$. In the unnormalized sum of
$(Z-\mu)^2$ the constant, linear and distinct-pair terms contribute
$(T/\varphi(M))(\mu^2-2\mu^2+\mu^2-\sum u_q^2)$ and the diagonal adds
$(T/\varphi(M))\mu$, up to $o(X/\log X)$. Each no-hit prime contributes
$\mu^2$. This gives the same normalization without taking the square
of an approximate first moment. Part III provides an independent
derivation of the needed no-hit bound without this average theorem.

## III. A stronger bound by majorizing primes before taking moments

Now $b_0<1/2$. Choose a constant $\delta>0$ with
$\delta<a$ and $4\delta+2b_0<1$, and set $z=X^\delta$.
The idea is to bound the number of primes missing all q by a
weighted **second moment of integers** in the class r. Only this
nonnegative moment needs an upper bound. In particular we need no
asymptotic for primes in progressions to moduli near X.

Here is the complete weight construction, a form of
[Selberg's upper-bound sieve](sources.md#analytic-inputs).
Let $\mathcal D$ be the squarefree $d\le z$ coprime to M, including 1.
For an integer l define

$$
C_d(l)=\prod_{s\mid d,\ s\ {\rm prime}}(s\,1_{s\mid l}-1),\quad
G=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\quad
W(l)=\left(\frac1G\sum_{d\in\mathcal D}
            \frac{\mu_{\rm Mob}(d)C_d(l)}{\varphi(d)}\right)^2 .
$$

Here $\mu_{\rm Mob}$ is the Möbius function. The weight is nonnegative
and is 1 on primes above z, because there $C_d=\mu_{\rm Mob}(d)$.
Grouping the series of 1/n by squarefree radical gives

$$
G\ \ge\sum_{n\le z,\ (n,M)=1}1/n
       =(\varphi(M)/M)\log z+O_M(1).
$$

Indeed the unrestricted positive integers with radical d contribute
exactly $\prod_{s\mid d}(s-1)^{-1}$ by geometric series, and finite
inclusion–exclusion gives the last equality. The dependence on M
in this bound matters.

Consider **any** one progression of modulus $M Q$ with Q equal to
1, q or $qq'$ for distinct primes in our range. For every $d,e$ in
$\mathcal D$, this modulus is coprime to $[d,e]=\operatorname{lcm}(d,e)$
since $q>z$. Over a full period along the progression the average of
$C_d C_e$ equals zero for $d\ne e$ and $\varphi(d)$ for $d=e$.
A prime occurring just once gives local mean zero. A repeated prime
s gives mean square $((s-1)^2+s-1)/s=s-1$. CRT multiplies the means.
Also $|C_d|\le\varphi(d)$. Consequently

$$
\sum_{\substack{X<l\le2X\\ l\equiv v\bmod MQ}} W(l)
=\frac{X}{M Q G}+O(z^4).
$$

In detail the mean square expands to $G/G^2$. For each pair the
normalized product $C_d C_e/(\varphi(d)\varphi(e))$ is bounded by 1
and an incomplete period plus rounding contributes $O([d,e])$.
There are at most $z^2$ pairs, $[d,e]\le z^2$, and $G\ge1$.
The implied constant is absolute and independent of Q.

Put $v_q=R_q/q$ and $\nu=\sum_q v_q$. Expand the following sum using
the progression estimate, once for the constant, once per root for
single events and once per pair of roots for distinct events.

$$
\sum_{\substack{X<l\le2X\\ l\equiv r\bmod M}}
 W(l)(Z(l)-\nu)^2
=\frac{X}{MG}\left(\nu-\sum_q v_q^2\right)
 +O_{k,a,b_0}(z^4 X^{2b_0}).
$$

Indeed the off-diagonal main term is $\nu^2-\sum v_q^2$, the diagonal
is ν and centering subtracts $\nu^2$. The total multiplicity, including
the centering terms, is $O_{k,a,b_0}(X^{2b_0})$. The error is
$o(X/\log X)$ by the strict choice of δ. This count on **all integers**
explains the denominator q instead of q−1. Every prime missing all
events contributes exactly $\nu^2$ to this nonnegative sum. Divide by
$\nu^2$ and by the actual prime count in the class,
$(1+o(1))X/(\varphi(M)\log X)$. The upper fraction is at most

$$
\frac{\varphi(M)\log X}{M G\nu}(1+o(1))+o(1)
\le \frac{1}{\delta k h}+o(1).
$$

The M factors have cancelled. The surviving constant is uniform
as the fixed template family is enlarged **after** the X limit.

An algebraic second check expands $C_d(l)=\sum_{e\mid(d,l)} e\mu_{\rm Mob}(d/e)$.
The quantity squared in W is $\sum_{e\mid l}\lambda_e$, with
$\lambda_e=e\sum_{d\in\mathcal D,e\mid d}\mu_{\rm Mob}(d/e)
\mu_{\rm Mob}(d)/(\varphi(d)G)$. Then $\lambda_1=1$, $|\lambda_e|\le e$,
and Möbius inversion gives
$\sum_{e:r\mid e}\lambda_e/e=\mu_{\rm Mob}(r)/(\varphi(r)G)$ for
$r\in\mathcal D$. Expanding the gcd by its totient divisors gives
$\sum_{e,f}\lambda_e\lambda_f/[e,f]=1/G$ and the endpoint
cost is $O((\sum|\lambda_e|)^2)=O(z^4)$. This reproduces the progression
estimate by divisor counting.

## IV. From either estimate to actual positions

One q hit selects t but q alone may have the wrong residue.
Before using it, require for **every** selected t and every unit
$u\bmod H_t$ a prime $\ell\le\log X$, outside the factors of M,
dividing $p^j-N_t$, with

$$
\ell\equiv\lambda_t u^{-1}\pmod{H_t},\qquad
  \ell\equiv1\pmod{8N_t}.
$$

For this fixed finite set of requirements the loss is $o(1)$ by
[the auxiliary divisor argument](proof.md#2-fixed-template-lemma-c22)
conditional on r. Indeed first use a fixed finite list per requirement
and then let X grow beyond the exponential of its largest member.
The same CRT fractions hold in dyadic intervals by the fixed prime
theorem there. Expand the lists only after that limit. The correcting
class alone need not pass the template test.

Take u to be the actual residue of q. Then $\ell<q$, so $L=q\ell$
divides $p^j-N_t$, has the correct unit class and gives the required
congruence for $K=(p^j-N_t)/L$. For fixed data,

$$
X^a\le L\le X^{b_0}\log X,\quad K=O(X^{j-a}),\qquad
K/(L+1)\gg X^{j-2b_0}/\log^2 X\longrightarrow\infty.
$$

The last inequality uses eventual positivity and $j\ge1>2b_0$.
Thus the affine slope argument excludes collisions uniformly.
The bound $C_t(1+L+|K|)$ is $o(X^{j-c})$ since $a>c$ and
$b_0<j-c$. The one-position sign change also fits.

For the stronger result the upper limiting exceptional fraction
on a dyadic interval is at most $\eta+2/(\delta k h)$, by the two
column union bound over the finitely many classes. For Part II replace
δ in that expression by 1. First let X grow with all lists and
classes fixed as above, then let η decrease and k grow. The result
is zero. Decompose $(0,x]$ into dyadic intervals. Beyond a fixed
threshold each interval has arbitrarily small exceptional proportion
and the bounded remainder is negligible. This proves both theorems.

## V. Algorithmic scope

The bit solver of C2.3 has no asserted power saving. An explicit
extra search for C2.4 takes $t\le B$ and odd $L\le\lfloor |m|^{1/4}\rfloor$.
For C2.6 take $P=\sqrt{|m|}$ if the magnitude is a square and $P=|m|$
otherwise, and use $L\le\lfloor\sqrt P\rfloor$. For $m=\pm p^j$
this gives $P=p$. Either search eventually includes the respective
$q\ell$ and all fixed templates. No primality test is needed.
The second uses $O(B\sqrt P)$ candidates and at most
$O(B^4\sqrt P)$ bit operations by the C2.3 arithmetic estimate.
This is expensive in input bits. The two extra algorithms are
opt-in modes **power** and **degree** and have no role in the measured
panels. Do not run them on enormous inputs without budgeting the loop.

**Consequence for a single set.** Even the degree search itself is
independent of c. Take increasing $c_i\to1/2$ below the endpoint.
Its exceptional sets (either search misses or exceeds its bound)
increase with i, and each has density zero by the proof above.
Choose successive cutoffs so the i-th exceptional fraction is at
most $1/i$ at every endpoint beyond the i-th cutoff. Between cutoffs
i and i+1 discard the i-th exceptional set. Earlier discarded primes
also belong to that set, up to a finite initial segment. The total
discarded set has density zero. On the remaining set each fixed
$c<1/2$ works eventually in both columns. This yields
$D_8(p^j)\le p^{j-1/2+o(1)}$ there, without a rate or a claim at
$c=1/2$.
