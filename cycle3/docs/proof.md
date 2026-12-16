# From eight exponents to a complete decision at fixed pattern

The geometric construction and the proposed fixed-pattern lemma came
from the cycle 3 brief. This note gives the derivation used for the
release. [Exact degree within a family](minimum.md) adds a separate
optimization argument. The only all-pattern negative below occurs at a
**finite degree** in C3.3. All other exclusions restrict the pattern.

## C3.1 · Coordinates and signs

Fix an odd, possibly signed integer $m$. The four Taylor coefficients
of $P(X)=\sum_{k\in S}X^k$ at $-1$ must be $(0,0,0,m)$. Substitution
of $X=1$ gives $|S|\equiv8m\bmod16$ by integral Taylor expansion.
Thus eight terms prove minimum weight by [D1](../../docs/decision.md).
Splitting such a word into even and odd quartets $E,O$ gives equal
sums and equal sums of squares. In the cubic equation, the lower
powers in $6\binom{k}{3}=k^3-3k^2+2k$ cancel. The odd cube sum
minus the even cube sum must be $6m$.

Put $t=\sum E_i/2=\sum O_i/2$. Odd squares sum to 4 modulo 8, so
an odd number of even positions are 2 modulo 4. Thus $t$ is odd.
Choose an ordering and let $X_i=E_1+E_{i+1}-t$ and
$Y_i=O_1+O_{i+1}-t$ for $1\le i\le3$. These triples are odd. Write

$$
H(x,y,z)=(x+y+z,x-y-z,-x+y-z,-x-y+z).
$$

The quartets equal $(t+H(X))/2,(t+H(Y))/2$. Expansion gives sums
of first, second and third powers of the offsets equal to
$0,4\|X\|^2,24\prod X$ and likewise for $Y$. Thus the remaining
tests are $\|X\|^2=\|Y\|^2$ and $\prod Y-\prod X=2m$. The six
pairwise absolute differences in a quartet are the absolute sums
and differences of two triple entries. They are nonzero exactly when
the three absolute entries are distinct. Its diameter is the sum of
the two largest absolute entries. Equal absolute triples across
the two sides are permitted.

For three odd entries the sum equals the product plus 2 modulo 4,
as one sees by counting entries congruent to $-1$. All offsets of a
triple agree modulo 4, and the two triples have opposite odd classes.
Starting at minus the least of all eight offsets, increase $t$ by
$(-t-\sum X_i)\bmod4$ in $[0,3]$. This is the least value giving
nonnegative positions and the right parities. The increment is even,
so the degree is the union span or that span plus one. Larger choices
are common even translations. The sign of $m$ is fixed by the parity
order.

If $d=\max S$ and $R=d+(d\bmod2)$, reflection $k\mapsto R-k$
preserves the parities and negates the cubic difference by the
lower cancellations. The new degree is $R-\min S$. Hence the policy
$37R^3\le1310^3|m|$ suffices for *both* signs. A policy rejection
only rejects that selection. Direct searches may do better.

## C3.2 · The kernel lattice and local filters

Choose positive $h=(a,b,c)$ with $a\le b\le c$, odd sum,
$N=abc$, and $\gcd(N,\Delta)=1$, where

$$
\Delta=(c^2-(a+b)^2)(c^2-(a-b)^2).
$$

A signed pattern means that some ordering in C3.1 gives
$X=Z-\sigma h,\ Y=Z+\sigma h$, $\sigma=\pm1$.
Equivalently the multiset of paired odd minus even gaps is
$\sigma H(h)$, since the four pairs can be reordered together to
give that vector, and inversion recovers the triples. The two
equations become

$$
h\cdot Z=0,\quad Q(Z)=aZ_2Z_3+bZ_1Z_3+cZ_1Z_2=n=\sigma m-N.
$$

The gcd condition forces $h$ primitive. Set $g=\gcd(a,b)$ and let
$i$ be the least nonnegative solution of $ai\equiv cg\bmod b$.
It exists by division by g. Then

$$
U=(b/g,-a/g,0),\qquad V=(i,(cg-ai)/b,-g)
$$

have cross product h. A Bézout column of dot product 1 with h
completes them to a unimodular matrix, so these two columns span
the full integral kernel. An integral basis change of determinant
$\pm1$ preserves completeness. In $Z=xU+yV$, put
$F=Q(xU+yV)=Ax^2+Bxy+Cy^2$. The alternative pair
$(c,0,-a),(0,c,-b)$ has cross product $ch$, hence index c.
On it the coefficients are $(-N,c(c^2-a^2-b^2),-N)$ with
discriminant $c^2\Delta$. Discriminants scale by the determinant
squared, proving $B^2-4AC=\Delta$. A content prime would divide N
by restriction and divide $\Delta$ by the discriminant, impossible.

If h has one odd component, take it first. Orthogonality gives
$Z_1$ even and $Q(Z)\equiv Z_2Z_3\equiv1\bmod2$. If h is all odd,
$Z_3\equiv Z_1+Z_2$ and $Z_1^2+Z_1Z_2+Z_2^2\equiv0\bmod2$,
so all three $Z_i$ are even. This proves automatic parity. The
kernel basis is independent modulo 2, giving exactly one coset
$(x_0,y_0)$ producing odd X and Y. Enumeration tests all four.

Eliminating $Z_3$ and completing the square gives

$$
-4Nn=\big(2abZ_1-(c^2-a^2-b^2)Z_2\big)^2-\Delta Z_2^2.
$$

Consequently $-4Nn$ must be square, possibly zero, modulo every
prime dividing $\Delta$. At an odd prime where $\Delta$ is a
nonsquare, $F$ has no nontrivial zero modulo that prime. A zero
with $y\ne0$ would give a quadratic root, and $A$ is a unit since
otherwise the discriminant would be square. Hence divisibility
forces both variables divisible, so the valuation of nonzero n
is even by iteration. At 2 for all-odd h the same conclusion
follows from the preceding parity argument and the kernel basis.
No valuation loop is applied to zero. A subset of these tests is
safe. Satisfying them alone gives no witness.

The gcd condition is a restriction on our search. For example
$h=(3,3,3), Z=(-2,0,2)$ gives $m=15$ with $\sigma=1$ although
$\gcd(N,\Delta)=27$. Only prime divisibility follows from
[C2.5](../../cycle2/docs/patterns.md).

## C3.3 · Bounded searches and the finite extremum

We use Gauss reduction of the Euclidean lattice for the bounded
searches only. Nearest-multiple subtraction when twice the absolute
dot product exceeds the shorter squared length strictly decreases
the longer squared length. Swaps and these subtractions are
unimodular. Put the greater absolute diagonal coefficient first,
skip and count $A=0$. All reported bounded successes have complete
word checks. The search makes no completeness claim over h.

For a sparse query complete the square,

$$
(2Ax+By)^2=\Delta y^2+4An .
$$

Check $y\equiv y_0\bmod2$, both square roots with zero once, exact
division by $2A$ and the coset of x. Negating both variables preserves
F, so $y\ge0$ suffices for existence. Test both orientations for
optimization. A negative discriminant bounds $y^2\le4An/|\Delta|$.
For positive discriminants use the heuristic
$L(1+\lfloor\sqrt{|n|/c^2}\rfloor)$. Residue masks keep all square
possibilities for 64 consecutive parity-compatible y values. For
degree at most d the diameter bounds every coordinate of both
triples by d. Therefore $\|Z\|^2\le3d^2$. Taking the cross product
of U with Z proves $y^2\|h\|^2\le3d^2\|U\|^2$, justifying the extra
cutoff in the sharp search.

For a dense interval set $s=\mathrm{sign}(A), M=4|A|$,
$u=s(2Ax+By)$ and $K=\Delta y^2-4AN$. Then
$u^2=K+sM(N+F)$ and $u\equiv sBy+2|A|x_0\bmod M$.
Enumerate this progression in the two intervals cut out by
$K-MP\le u^2\le K+MP$, counting zero once. Increasing u by M
increases the raw coefficient by $s(2u+M)$. Use
$\sigma=\mathrm{sign}(N+F)$ for the positive target $|N+F|$.
For $\Delta<0$ require $K+MP\ge0$. Otherwise use
$L(1+\lfloor\sqrt{(P+N)/c^2}\rfloor)$. Changing P can therefore
change hits below P. Rejecting a large degree leaves the ID open.
The separate stream checker counts each odd ID exactly once,
verifies both parity moments through order three and tests the
integer ceiling inequality. See [measurements](measurements.md).

For the lower bound assume either sign at $d\le1309$. By C3.1
each triple reduces to odd absolute values $a<b<c$ with
$b+c\le1309$. Group the triples by squared norm and sort their
positive products. The signed difference requirement is exactly
a positive product difference of 74 or a sum of 74, allowing a
row with itself and both orders. With sorted products $p\le q$,
$q-p>74$ rules out both for this and all later q. The standalone
[exhaustion](../check_37.cpp) retains all 11,601,851 rows in
194,722 groups and finds neither relation. The key packs each
product below $1309^3<2^{32}$ after a norm below $3\cdot1309^2$.
There are degree-1310 words for each sign in [lower.json](../results/lower.json).
This proves $D_8(\pm37)=1310$.

For any word $|m|\le4\binom d3$ by retaining favorable terms.
The cube-root scale is necessary. For the finite domain consisting
of all nonzero odd $|m|\le10^8$ and the signed panel targets, the
stream and panel certificates together with this lower bound prove

$$
\max_m \frac{D_8(m)}{|m|^{1/3}}=\frac{1310}{37^{1/3}}.
$$

This is a computer-assisted finite statement. No other individual
minimum is inferred from first hits.

## C3.4 · Exact criterion for a signed indefinite pattern

Now impose $a+b<c\le H$ and nonsquare $\Delta$. Denote this restricted
family by $\mathcal H(H)$. The code returns to the original oriented
basis. Let $n=\sigma m-N$. For $n=0$, a nonzero rational zero of F
would make the discriminant square. Test $Z=0$ directly. It works
precisely for distinct components, for example $(1,5,7)$ at 35.
Three distinct positive factors cannot have prime or prime-square
product. For $n\ne0$ the following are equivalent.

1. F represents n over the integers.
2. There is a collision-free word for this signed pattern.
3. There are infinitely many such words modulo common even translation.

A word gives a representation by C3.1–2. In the other direction,
take a determinant-one hyperbolic integral automorphism T of F.
For example choose $r,s>0$ with $r^2-\Delta s^2=1$ and put

$$
T=\begin{pmatrix}r-Bs&-2Cs\\2As&r+Bs\end{pmatrix}.
$$

The matrix after subtracting $rI$ and dividing by s has square
$\Delta I$ and is skew for the symmetric matrix of F. Expansion
gives determinant one and preservation of F. Its trace is $2r>2$.
Existence also follows from the reduction period below, which the
code checks directly. Every nonzero iterate is distinct because
neither eigenvalue is a root of unity. The twelve possible equations
$X_i=\pm X_j$ or $Y_i=\pm Y_j$ for $i<j$ restrict to actual affine
lines in the kernel plane. Their normals have a zero component and
cannot be parallel to h. The conic $F=n$ contains no line, since
over the reals it becomes a nonzero product of two coordinates equal
to a nonzero constant. Each line thus removes at most two iterates.
Any 25 consecutive points include a usable one. Any translation
class accounts for at most $(4!)^2$ orderings and hence finitely
many Z, proving infinitude.

For an effective size bound choose a real eigenbasis P of T with
expanding eigenvalue of magnitude $\lambda>1$. In this basis
$F(Pv)=K v_1v_2$, $K\ne0$, by invariance. Apply an integral power
to bring $|v_1/v_2|$ into $[1,\lambda^2)$. During this and the
next 24 tests the maximum coordinate is bounded by
$\lambda^{25}\sqrt{|n|/|K|}$ after balancing. By C3.1 the degree
is at most

$$
1+\|h\|_1+
\left(\sum_{i,j}|([U\ V]P)_{ij}|\right)
\lambda^{25}\sqrt{|n|/|K|}.
$$

This gives a computable, potentially huge constant for fixed h.

## C3.5 · Complete proper equivalence test

Let $g=\gcd(x,y)>0$ for a representation and $t=n/g^2$ with its
sign. The primitive column $(x/g,y/g)$ extends by Bézout to
$W\in\mathrm{SL}_2(\mathbb Z)$. The leading coefficient of
$F\circ W$ is t. Adding a multiple of the first column to the second
changes the middle coefficient by a multiple of $2t$. Thus for
each $g^2\mid |n|$ enumerate every

$$
0\le\beta<2|t|,\qquad \beta^2\equiv\Delta\bmod 4|t|,
\qquad G=[t,\beta,(\beta^2-\Delta)/(4t)] .
$$

Content is invariant under unimodular substitution by applying the
integral inverse. Discard nonprimitive G. Proper equivalence to one
remaining G is necessary and sufficient, since g times the first
column of W recovers n. Both signs of $\sigma$ are separate tests.

Root enumeration uses the factors of $4|t|$, including the two
additional powers of 2. At each prime power lift a root x mod
$q^i$ by $x+kq^i$. Solve $2xk=(\Delta-x^2)/q^i\bmod q$.
A singular equation gives either all digits or none. CRT gives all
roots, projected modulo $2|t|$ only at the end. Each projected root
has two lifts since adding $2|t|$ changes the square by a multiple of
$4|t|$. The checker uses trial division and an independent quadratic
extension method at large odd primes q. For a nonzero square D pick
a with $a^2-D$ nonsquare. In the quadratic extension,
$(a+\sqrt{a^2-D})^{q+1}=D$ by Frobenius conjugation, and the two
square roots are recovered by halving that exponent and taking signs.
Such an a exists since counting $(a-b)(a+b)=D$ gives character sum
$-1$. Small primes and zero are checked directly.

For $f=[A,B,C]$ set $r=\lfloor\sqrt\Delta\rfloor$,
$k=\mathrm{sign}(C)\lfloor(B+\max(r,|C|))/(2|C|)\rfloor$.
The right step with columns $(0,1),(-1,k)$ has determinant one
and produces $[C,2kC-B,A-kB+k^2C]$. This puts the new middle
coefficient in $(-|C|,|C|]$ for $|C|>\sqrt\Delta$, and in
$(\sqrt\Delta-2|C|,\sqrt\Delta)$ otherwise. No diagonal entry
vanishes. Use the indefinite reduction theorem for integral primitive
forms of positive nonsquare discriminant, with no fundamental
discriminant requirement. [Perret-Gentil, Algorithm 1.54 and Lemma
1.55](https://c.pgdm.ch/publications/correspondence-bqf-qf.pdf#page=22)
give termination at $|\sqrt\Delta-2|A||<B<\sqrt\Delta$.
[Proposition 1.60](https://c.pgdm.ch/publications/correspondence-bqf-qf.pdf#page=24)
identifies the full reduced proper class with the closed neighbor
cycle. We act on columns, transposing the source's row convention.
In particular, stepping again from a reduced form is essential.

If $F\circ U'=G\circ V'$ at a matching reduced form, take
$W=U'(V')^{-1}$. The production code checks determinant, substitution
and represented value. Applying the same identity to the returning
and starting matrices of the F cycle gives an automorphism. Check
its trace magnitude exceeds two before using C3.4. The verifier
uses modular intervals for the middle coefficient, checks the entire
period and also reduces the cyclically permuted kernel basis. It
requires each primitive G in a negative certificate to reduce outside
that period. The exceptional $g>1$ rows are integral to completeness.
The sign of F and improper mirrors are never identified.

The exact algorithm can be expensive. Time includes factorization,
the product of local root counts, reduction of each primitive G,
and the sizes of the transformation matrices. A cycle uses one
matrix per distinct reduced form. Output has a cost proportional
at least to the total exponent bit length. [Replay limits](replay.md)
convert incomplete work to an unresolved outcome. There is no
polynomial bit-time assertion.
