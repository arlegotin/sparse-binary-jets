# Classification with no cutoff on starts

The domain consists of primitive unmatched directions. The classification
concerns an identity in the line parameter, even when some specializations
have a collision. [Counting](counting.md) uses every line in a direction.
[Evidence](evidence.md) explains how to check both the positive and negative
finite results.

## 1. Recovering the coordinates

Let $E,O$ be ordered quartets of even and odd exponents. The constant,
linear, quadratic and cubic Taylor coefficients of $\sum X^t$ at $-1$ are
$(0,0,0,m)$ exactly when the first two power sums agree and the third
power sum of $O$ minus that of $E$ equals $6m$. This follows by using the
falling factorials in increasing order. For an actual word require all
positions distinct and nonnegative. Evaluating the expansion at $1$
gives weight $8m\bmod16$, so weight eight is minimal at an odd target
[by D1](../../docs/decision.md). The degree is the largest exponent.

Let $P(x)=x_1x_2x_3$, $x^\#=(x_2x_3,x_1x_3,x_1x_2)$ and set
$$
H(x)=(x_1+x_2+x_3,x_1-x_2-x_3,-x_1+x_2-x_3,-x_1-x_2+x_3).
$$
Half the common sum $A$ is odd. Indeed the four odd squares sum to 4
modulo 8, so an odd number of even positions are 2 modulo 4. Set
$X_i=E_1+E_{i+1}-A$, and define $Y_i$ using $O$. Then $X,Y$ have odd
entries and $2E=A+H(X)$, $2O=A+H(Y)$. The three power sums of $H(x)$
are $0,4x\cdot x,24P(x)$. The remaining conditions become
$X^2=Y^2$, $P(Y)-P(X)=2m$, where squared length means a sum of squares.
Conversely take $A=-\sum X_i$. All entries of $H(X)$ agree modulo four
and $\sum X_i\equiv P(X)+2\bmod4$ for odd entries. Thus the raw first
quartet is even and the second odd when $m$ is odd. The largest difference
within a quartet is the sum of the two largest absolute coordinates,
since pair differences give all $X_i\pm X_j$ up to sign. This also
identifies collisions. These are the [F1 coordinates](../../docs/cubic.md).

For fixed parities, the eight slopes are even. The change in $A$ is
even by considering consecutive valid parameters. Thus write
$(X,Y)=U+2kv$, $U=(x,y)$, $v=(a,b)$. Comparing powers of $k$ gives
$$
 a^2=b^2=S,\qquad P(a)=P(b)=P,\qquad
 x^2=y^2,\quad a\cdot x=b\cdot y,\quad a^\#\cdot x=b^\#\cdot y,
$$
$$
 E(U)=P(y)-P(x)=2m,\qquad T(U)=b\cdot y^\#-a\cdot x^\#.
$$
Here $E(U)$ denotes a scalar polynomial. The target is $m+kT(U)$.
Conversely these equations suffice. The raw starts $c$ are the eight
Hadamard entries of $U$ less the first one, divided by two. The rates
$d$ are those of $v$ less the first one, without division. They are even
by norm equality modulo two, and $T$ is even for odd $U$ for the same
reason. A productive direction admits odd $U$, odd $m$, $T\ne0$,
$\gcd(m,T)=1$, with no two identical position functions. Isolated
collisions exclude at most twelve integer parameters, six per side.

A common even affine translation has no effect on the target. An odd
translation reverses its sign. For each requested sign the least legal
translation is $-\min(c+kd)$ rounded **up** to the required parity.
It can be negative. The minimum position is then zero or one.

## 2. Symmetries and a local parity obstruction

Permutations and two sign flips within a triple act by permutations of
its Hadamard quartet. These 24 signed permutations exhaust the quartet
permutations by injectivity. Exchanging sides allows the opposite raw
sign after restoring parity. Reversing $k$ changes both slope signs.
Simultaneous negation of the starts reverses their product difference,
keeping $T$ fixed. These operations preserve existence with both raw
signs allowed. For common slope gcd $g$, replace $v$ by $v/g$. This
extends the progression, with new step $T/g$ still even and primitive
when the original was. The old positions recur at multiples of $g$.

Normalize to nonnegative sorted triples in lexicographic order, reversing
$k$ for negative product. For zero product a sign change on a zero permits
any needed correction. The two slope quartets have equal first three
power sums. If they share even one entry, the remaining triples agree
as multisets by Newton's identities. In the normalized coordinates the
matched case consists exactly of identical triples. Equivalently
$$C=(a^\#)^2-(b^\#)^2\ne0$$
characterizes the unmatched case. Indeed the monic cubics with roots
$a_i^2$ and $b_i^2$ have equal constant and quadratic terms and differ
by $Cz$ in the variable $z$. A shared nonzero square, even over a residue
field, forces $C$ to vanish there. Repeated entries **within** a triple
are permitted.

The two triples have the same number of odd slopes by the norm modulo
four, and joint primitivity excludes zero odd slopes. For three odd slopes
the equal dot products imply equal products of their three summands
modulo four by the odd-triple identity above. Cancel the common odd $P$,
contradicting $E(U)\equiv2\bmod4$. For two odd slopes put the even one
last on each side. The two even slopes agree modulo four since the
products agree. Their dot summands agree there too. The sums of the
other two odd summands then agree, hence so do their products (the sum
distinguishes like and unlike signs modulo four). In $a^\#\cdot x$ the
first two terms sum to $a_3(a_2x_1+a_1x_2)\equiv0\bmod4$. Thus
$a_1a_2x_3\equiv b_1b_2y_3$. Multiply the two congruences and cancel
the squared odd factors. Again the intercept products agree, impossible.
Exactly one odd slope per triple remains. The test suite also exhausts
all residue buckets modulo four.

## 3. Zero product gives a finite calculation

If one triple has two zeros and the other one, the cofactor equation
forces a zero start coordinate. With two zeros on both sides the
quartets match. Otherwise take $a=(0,p,q)$ and $b=(0,r,s)$ with positive
remaining entries. Equal positive entries within a triple fail the
parity test. Put $U=(\xi,i,j,\eta,k',l)$ and $n=p^2+q^2=r^2+s^2$.
The equation $pq\xi=rs\eta$ fixes
$(\xi,\eta)=\pm(rs,pq)/\gcd(pq,rs)$ since any common odd divisor divides
$m$ and $T$. Take the positive choice and check oddness.

Let $h=pi+qj=rk'+sl$, $w=pj-qi$, $z=rl-sk'$. Orthogonality in two
dimensions gives
$$
 (w-z)(w+z)=n(\eta^2-\xi^2)\ne0.
$$
Vanishing would put the two positive slope pairs in the same orbit by
their sum of squares and product. For **every** signed divisor $f=w-z$
recover $w+z$ by division and check parity. The four remaining starts are
$$
 (ph-qw,qh+pw,rh-sz,sh+rz)/n .
$$
Each numerator must be $n\bmod 2n$. Solve all four linear congruences
retaining common factors. Two solutions for $h$ give starts differing
by a rational multiple of $v$. The multiplier is integral by primitivity
and even by parity, so there is at most one class modulo $2n$. This
also follows by taking the lcm of the four reduced moduli. Test its
actual step, primitivity and collisions. Flipping the last two signs on
both sides and reversing the parameter negates both determinants, so
keeping $f>0$ after checking both signs loses no orbit. This explains
the [F5 convention](../../docs/cubic.md).

This branch gives finitely many primitive lines modulo shifts and finite
symmetries. On each, a nonconstant centered coordinate grows linearly
in an ordinary prime target. Hence any degree cap $o(p)$ admits only
finitely many such primes per direction. The seed of the other branch
below behaves quite differently.

## 4. The quotient conic and its two parametrizations

Assume $P\ne0$. Let $Q(x,y)=x^2-y^2$ with polar product
$\langle z,z'\rangle=x\cdot x'-y\cdot y'$. Intersect the orthogonal
complements of $v$ and $v^\#=(a^\#,b^\#)$ in this metric. The latter
vector has norm $C\ne0$ and is orthogonal to the null vector $v$.
The radical of the intersection is exactly the line of $v$, by taking
the double orthogonal complement. Quotienting by that line thus leaves
a nondegenerate ternary quadratic space. An integral row $u$ with
$uv=1$ gives a concrete slice $uU=0$. On integers the splitting is
direct, since the projection subtracts exactly $(uU)v$.

In any independent solution $a,x$ are independent. If proportional,
the dot and norm constraints over the reals force $y$ to be the same
multiple of $b$, giving step zero. Otherwise the ordered frames
$(a,x,a\times x)$ and $(b,y,b\times y)$ have identical Gram matrices
and equal positive determinants. They define a unique rational proper
rotation.

**Quaternion construction.** Write vectors as pure quaternions. A nonzero
$q=(w,t)$ acts by
$$
 Q_q z=(w^2-t^2)z+2(t\cdot z)t+2w(t\times z),\qquad R=Q_q/(w^2+t^2).
$$
This is the vector part of $qz\bar q$. It fixes the axis and on the
perpendicular plane has cosine $(w^2-t^2)/(w^2+t^2)$ and signed sine
$2w|t|/(w^2+t^2)$ with the indicated orientation. Conversely for angle
$\theta\ne\pi$ the tuple of $1+\mathrm{tr}(R)$ and the axial components
of $R-R^t$ is $(2+2\cos\theta,2\sin\theta\,\hat t)$, giving the same
rotation by the half-angle identities and rational entries for rational
$R$. At angle $\pi$ use a rational eigenvector of eigenvalue one with
scalar part zero.

The linear equation $qa=bq$ has rational dimension two. One solution
is $a+b$ and left division by this solution identifies the space with
the centralizer of $a$, spanned by $1,a$. Use any rational basis and
$q=rq_1+sq_2$, $n=q\bar q$. Then
$h=Q_q^tb^\#-na^\#$ is perpendicular to $a$ because both products
are $P$, and nonzero since $C\ne0$. The cofactor equation cuts out
$h^\perp$ for $x$. A second axis besides $a$ is $a\times h$. Its
rotated image is $b\times(nb^\#-Q_q a^\#)$ by preservation of cross
products. Together these two triples give a vector quadratic $Z(r,s)$.

Project $Z$ to the slice, clear denominators and remove joint coefficient
content. Write the result as $W=D(r^2,rs,s^2)^t$. Infinitely many distinct
rational rotations give distinct rays of the conic since recovering an
independent ordered frame recovers its rotation. A projective line meets
a nonsingular ternary conic in at most two points. Thus $D$ has rank
three. This gives the entire conic, even over the complex numbers. In
the column basis its equation vanishes identically on $(r^2,rs,s^2)$,
so by comparing coefficients it is a nonzero multiple of $XZ-Y^2$.
The inverse uses $[X:Y]$ when $X\ne0$ and $[0:1]$ otherwise.

**Independent construction.** The checker uses $h=a-b$ and the rational
reflection $R=I-2hh^t/(h^th)$, taking $a$ to $b$. Now
$x=a\times(R^tb^\#-a^\#)$, $y=Rx$ give an independent point by the same
cofactor argument. Project, clear denominators and divide by gcd to
obtain $P_0$. Build the integer slice by unimodular column divisions.
Choose two basis columns $I,J$ completing $P_0$ *over the rationals*.
For $t=rI+sJ$ the second point on the secant has coordinates
$$
 Q(t)P_0-2\langle P_0,t\rangle t .
$$
Substitution proves isotropy. This expression cannot vanish on a
projective parameter, since a two-dimensional totally isotropic plane
cannot lie in a nondegenerate ternary space. Each point other than $P_0$
is reached on its secant. The single tangent direction returns $P_0$.
This independently parametrizes the entire conic, with potentially
different content and local moduli.

## 5. Removing content and deciding productivity

Use coprime $r,s$ and let $\Delta$ be the positive gcd of all three-row
minors of $D$. Applying each three-row adjugate to $W$ shows
$g=\gcd(W_i)\mid\Delta$, since $\gcd(r^2,rs,s^2)=1$. Set $w=W/g$.
In the plane spanned by $v,w$ every integral vector is $dw+ev$ with
integer $e=uU$ and integer $d$ by primitivity of $w$. They remain
independent modulo every prime, by the slice equation and primitivity.
Expansion using both linear constraints gives
$$
 E(dw+ev)=d^3E(w)+ed^2T(w),\qquad T(dw+ev)=d^2T(w).
$$
Even $d$ makes $m$ even, and each odd prime dividing $d$ divides $m,T$.
Thus $d=\pm1$ for primitive lines. Choose the positive sign, since
negating $U$ is allowed. Only $e\bmod2$ matters, and an odd entry of $v$
fixes that bit if a valid lift exists.

**No unlisted odd prime can obstruct primitivity.** Suppose
$q\nmid 2PC$ divides both $E(U)$ and $T(U)$. Over $\mathbb F_q$ the
two products $P(x+ta)$ and $P(y+tb)$ agree as polynomials. Factorization
matches the ratios $\lambda_i=x_i/a_i=y_i/b_i$ after a permutation.
The norm polynomial gives
$\sum_i(a_i^2-b_i^2)\lambda_i^j=0$ for $j=0,1,2$ since 2 is invertible.
Group equal ratios. Vandermonde invertibility gives zero total weight
per group. Two or three groups imply a singleton, impossible by the
shared-square test in §2. One group makes $U$ proportional to $v$,
impossible in this primitive lift. The identical argument over
$\mathbb C$ rules out common projective zeros of $T(W)$ and $E(W)$
since $D$ has rank three.

**Finite tests.** For every prime $q\mid 2PC$ put $j=v_q(\Delta)$,
$L=q^{j+1}$ for odd $q$, $L=2^{j+2}$ at two. Use the disjoint charts
$(t,1)$ for every residue mod $L$, and $(1,t)$ for multiples of $q$.
Every primitive pair is represented up to unit multiplication. Evaluate
$W$ and first remove its full common $q$-power, at most $q^j$. The
residue still determines the resulting vector mod $q$, or mod four at
two. Reducing before cancellation can erase a valid line.

* At odd $q$ require at least one of $E,T$ nonzero modulo $q$.
  The common-vanishing test is invariant under unit scaling and axial
  translation by the two expansion identities.
* At two try the parity lift along $v$. Require all six entries odd
  and $E\equiv2\bmod4$. An odd unit multiple of an admissible vector
  is still admissible. Restoring the chosen axial lift changes it by
  an even multiple of $v$, preserving $E\bmod4$ because $T$ is even.

This proves necessity and independence from the other primes of the
content. Also check that the step quartic is nonzero and that no pair
of equal rates has identically equal starts on the conic. The latter
are quadratic identities in $r,s$ after restoring the common factor,
since the axial term cancels. An identically bad pair, or an identically
zero step, prohibits all lines. The pencil argument below independently
rules out an identically zero step.

For sufficiency, choose a passing pair per prime and combine coordinates
by CRT to $(R,S_0)\bmod M$, the product of the test moduli. Take a fixed
nonzero $s$ in the second class and require $r\equiv1$ modulo the part
of $|s|$ supported outside $M$. This leaves infinitely many distinct
rays with $\gcd(r,s)=1$. At most four are lost to zero step and at most
two per potentially permanent collision, hence at most 28 exclusions.
Trying 29 such parameters suffices. Each remaining ray supplies an
actual primitive line after lifting. Isolated collisions on the line
are then found by solving each affine difference equation. Thus one
local failure proves impossibility for the direction, and success
produces infinitely many inequivalent starts even after taking any
finite symmetry quotient. Resource limits in the implementation
return `incomplete`.

## 6. Why the step is a squarefree binary quartic

Here squarefree means over the algebraic closure, including the point
at infinity. On the quotient in §4 consider $Q$ and $Q_1=-T$.
Adding a multiple of $v$ preserves both on the common linear kernel.
In ambient coordinates put $u_0=(a,-b)$, $u_1=(a^\#,-b^\#)$.
The symmetric matrix of $zQ+2Q_1$ has blocks $N_a,-N_b$ with diagonal
$z$ in $N_a$ and off-diagonal entries $a_3,a_2,a_1$ in positions
$12,13,23$. Call the full matrix $M$. Then $Mv=zu_0+2u_1$. Expanding
the three-row determinants and cofactors gives
$$
 \det N_a=\det N_b=f(z)=z^3-Sz+2P,\qquad
 a^t\operatorname{adj}(N_a)a=Sz^2-6Pz+4(a^\#)^2-S^2 .
$$
For example the diagonal contribution to the latter is
$Sz^2-\sum a_i^4$ and the off-diagonal one is $2(a^\#)^2-6Pz$.

Use a change of basis $J$ with columns $v$, three quotient lifts,
and two vectors dual to $u_0,u_1$ for the ordinary dot product. The
cofactor at the first dual vector in $J^t M J$ equals $-4$ times the
restricted determinant, by the first row and column. By the inverse
matrix formula it also equals
$$
 (\det J)^2\det M\ u_0^tM^{-1}u_0
 =(\det J)^2(-f^2)(4C/f).
$$
Work first away from singular values and extend by polynomial identity.
The quotient determinant is a nonzero constant times $f$. As a check the
two implementations specialize this cubic at different sets of four
integers in different saturated bases.

We have $S^3>27P^2$ by AM–GM, since equality would force all squared
slopes equal on both sides. Thus $f$ has three simple roots. A tangency
of $Q=Q_1=0$ on the projective plane would give a kernel vector $w$
for a singular pencil member (the $Q$ matrix itself is nonsingular).
A simple determinant zero has corank one, since otherwise the adjugate
would vanish. Its symmetric adjugate is proportional to $ww^t$. The
determinant derivative is then proportional to $Q(w)=0$, a contradiction.
This also excludes a common component. Hence restriction of $T$ to the
conic gives a binary quartic with four simple projective zeros. This
property drives the [prime count](counting.md).

## 7. Ordinary and reciprocal specializations

For raw positions $c+kd$, ordinary inputs require
$k=(\sigma p-m)/T$ integral. For the square take instead
$$
 pc+\frac{\sigma-mp}{T}d,\qquad mp\equiv\sigma\bmod |T| .
$$
Homogeneity of the three moment identities gives target $\sigma p^2$.
For primes in that class $p$ is coprime to $T$, and reduction gives
$\sigma d/T\bmod p$ before common translation. Disjoint quartets
remain disjoint when $p>\max d-\min d$. Check individual words for
collisions and parity in all cases. These two uses of a line are
distinct from substituting $p^2$ in its ordinary target.

Set $B_0=U-E(U)v/T(U)$. With $H_8$ denoting both Hadamard quartets,
the reciprocal leading cost is
$$
 R=\tfrac12\operatorname{range}H_8(B_0)
  =\operatorname{range}(c-md/T).
$$
The expansion identities make $R$ invariant under axial shifts and
simultaneous negation of the starts. On $p=a_0+|T|j$ let the raw
reciprocal functions be $b_i+d'_ij$. All $d'_i$ are even. Eventually
the least and greatest pairs $(d'_i,b_i)$ lexicographically determine
the extrema. If their intercepts are $l,h$, the degree for positive
target is
$$
 Rp+h-l+((l+\mathbf1_{\sigma<0})\bmod2)-Ra_0 .
$$
The checker uses $j=1+\max b-\min b$, beyond all possible crossings
of distinct integer rates. The enumerator records every integer
collision. Direct evaluation decides a finite input. For an exact
leading tie the offset decides eventual inclusion. A cap on actual
degree $R_0p$ implies $R\le R_0+\operatorname{range}(d)/(|T|p)$ from
the spread of the constant terms. For a finite set of directions one
can therefore enlarge the leading cutoff by a fixed amount first,
then inspect the finitely many remaining lines and their crossings.

## 8. Two complete cost searches

Choose a saturated six-by-three basis $L$ for the two linear equations
and $uU=0$. Each kernel step uses a unimodular column change to isolate
the gcd and drops its pivot. Shortening uses only integer shears and
swaps. Check rank and gcd one of maximal minors. Put $N=v^tv$ in the
ordinary Euclidean metric, $G=L^t(NI-vv^t)L$, positive definite since
the slice excludes $v$. Each triple of $B_0$ has its largest two absolute
entries summing to at most $R$. These dominate its length, since for
$d\ge e\ge f\ge0$, $f^2\le2de$. Projection away from $v$ decreases
length, so $U=Lz+ev$ at $R\le R_0$ implies
$$
 z^tGz\le 2NR_0^2,\qquad z_i^2\le 2NR_0^2(G^{-1})_{ii}.
$$
The second inequality is Cauchy–Schwarz in the $G$ metric. Enumerate
the two smallest coordinate bounds up to common sign. Solve the signed
norm equation in the last variable by exact integer roots, including
linear, repeated-root and identically vanishing cases. Saturation
identifies primitive $z$ with primitive projected vectors. Check the
ellipsoid, parity lift, primitivity, collisions and exact $R$ again.

The independent checker constructs a fresh conic matrix and discards a
direction only for a proved local failure. Put $J=(NI-vv^t)D$,
$G'=J^tJ$. For each possible exact content $g\mid\Delta$ the vector
$t=(r^2,rs,s^2)$ satisfies
$$
 t^tG't\le 2N^2 R_0^2g^2 .
$$
Thus the first and third inverse diagonal entries bound fourth powers
of $r,s$. The [content lattices](uniform.md) reduce this box before
enumeration. For basis $(a,b),(c,d)$ and box half-widths $R_1,S_1$,
the first coefficient has absolute value at most
$(|d|R_1+|c|S_1)/|ad-bc|$, and likewise for the second. If one
coefficient is zero the other must be a unit by primitivity. Check
the actual content, ellipsoid and every lift again. The two searches
agree through height 500 on the complete normalized lines and their
signed examples. Neither uses a free cutoff on the starts.
