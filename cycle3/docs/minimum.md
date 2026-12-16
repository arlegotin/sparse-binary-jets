# Why one square forces 40 digits in a restricted family

**C3.6 · Proof and finite application, awaiting external review.**
The brief suggested exact minimization as an option. The algorithm
below uses the squared Euclidean norm to prove where to stop.
It does not assume the first cycle automorphism generates the group.

The smallest degree inside $\mathcal H(40)$ for either sign of
$468253^2=219260872009$ is

$$
4003972175554899473924450194063091471312 .
$$

This is a property of the specified menu. With $(4,6,9)$, a negative
discriminant, the eight positions
$0,1,96030,96041,202931,202950,399922,399929$
already give the positive target. The two computations explain the
cost of imposing a particular search restriction.

## M1 · Generate the full proper stabilizer

Fix a pattern from [C3.4](proof.md) and its form $F=[A,B,C]$.
Write $D=B^2-4AC$, and set

$$
K=\begin{pmatrix}2A&B\\B&2C\end{pmatrix},\qquad
J=\begin{pmatrix}-B&-2C\\2A&B\end{pmatrix}.
$$

Every $T\in\mathrm{SL}_2(\mathbb Z)$ with $T^tKT=K$ commutes with J.
Indeed J is the product of the standard alternating matrix with
K, and a determinant-one matrix preserves the alternating matrix.
Since $J^2=DI$ and D is nonsquare, for any nonzero rational column v
the pair $v,Jv$ is a basis over the rationals. A commuting matrix
is determined by its image of v and hence has the form
$T=(rI+sJ)/2$. Here r is the integral trace. The off-diagonal entries
and the difference of the diagonals force $sA,sB,sC$ integral,
hence s integral by primitivity. Determinant one is exactly

$$r^2-Ds^2=4.$$

Conversely an integral solution gives an integral matrix since
$r\equiv Bs\bmod2$. Direct multiplication proves preservation of K.
The eigenvalue on the $+\sqrt D$ eigenspace is
$(r+s\sqrt D)/2$ and the other is its reciprocal.

Up to an overall sign and inversion, every nontrivial automorphism
therefore corresponds to $r,s>0$. There is such a solution by the
period of C3.5, or the ordinary Pell theorem. The least positive s
gives the least eigenvalue $\lambda>1$ on this branch. Dividing
any positive eigenvalue by a power of $\lambda$ brings it to
$[1,\lambda)$, where only 1 occurs by minimality. The eigenvalue
determines the matrix. Thus all proper automorphisms are exactly
$\pm T^k$, $k\in\mathbb Z$, for the least unit T. This proof includes
imprimitive discriminants.

## M2 · Find and independently certify the least unit

Here $c\ge3$, $a+b\le c-1$, $b-a\le c-3$. Hence
$D\ge(2c-1)(6c-9)\ge45$. Each positive solution has

$$
0<r/s-\sqrt D=\frac4{s^2(r/s+\sqrt D)}<\frac1{2s^2}.
$$

By Legendre's criterion the reduced fraction is a regular
continued-fraction convergent of $\sqrt D$. The common divisor of
r and s is 1 or 2. Thus for each convergent $P/Q$ test
$P^2-DQ^2=4$ and $=1$, the latter giving $(2P,2Q)$.
Keep the least s and stop once the next denominator is at least
the best s. Doubling a denominator can step past another candidate,
so stopping at the first positive Pell identity would need care.
The recurrence in [minimum.py](../minimum.py) uses the complete
quotient $(\sqrt D+a)/b$ and rationalizes the reciprocal of its
fractional part at every step. Integer square root suffices for its
floor. Convergents have nondecreasing denominators tending to infinity.

For the certificate the checker needs only Euclidean division of
the **rational** r by s. A hypothetical smaller solution $r',s'$
would satisfy
$0<r'/s'-r/s<1/(2s'^2)$, by the same estimate and strict decrease
of $\sqrt{D+4/s^2}$. Its reduced fraction must be one of the
convergents of r/s. Test both scales on each. This independently
establishes minimality without recomputing the irrational expansion.

For completeness, the approximation criterion used here follows
from the two finite regular expansions of a positive reduced p/q.
For a nonintegral fraction, end the canonical expansion in a digit
$a\ge2$ or replace it by $a-1,1$. Appending a real tail $u>1$
after either expansion produces
$(pu+p_0)/(qu+q_0)$ where $p_0/q_0$ is its preceding convergent.
The determinant with the last column is $\pm1$ by the recurrence,
with opposite signs in the two cases. As u varies from infinity
down to 1 these intervals reach distance $1/(q(q+q_0))\ge1/(2q^2)$
on each side. Interior points have the displayed prefix and thus
p/q as a convergent. For integral p, the prefixes $[p]$ and
$[p-1,1]$ give the same conclusion. This works also for a rational
point by taking the final tail in its canonical form.

## M3 · All orbits, with a finite stopping test

For each signed n in [C3.5](proof.md) use every $g,\beta$ and
keep a single proper equivalence $G=F\circ W$ per matching class.
Any other such equivalence $W'$ satisfies
$W'W^{-1}\in\operatorname{Aut}^+(F)$. Thus the primitive-column
argument covers every representation by taking

$$
p_k=\pm T^k g W e_1,\qquad Z_k=[U\ V]p_k .
$$

For $n=0$ test zero directly. For $n\ne0$, both eigencoordinates
are nonzero since F is a nonzero constant times their product.
Consequently

$$
\|Z_k\|^2=\alpha\lambda^{2k}+\gamma+\beta_0\lambda^{-2k},
\qquad \alpha,\beta_0>0 .
$$

This function is strictly convex, tends to infinity on both tails,
and has a nondecreasing sequence of first differences on integers.
Walk to a neighbor with smaller squared norm until neither
neighbor is smaller. Inspect both directions from that center,
including ties. The squared norm is nondecreasing on either walk.
An incumbent of degree d lets us stop a direction as soon as the
squared norm **exceeds** $3d^2$, by C3.3. Before any incumbent
exists, the 25-iterate lemma ensures a valid point on a nonempty
orbit. Test both vector signs, collisions, exact translation and
degree. All integer comparisons include ties in degree, with the
lexicographically least support retained. This proves termination
and optimality in the requested family, including the two different
signs of the input.

## M4 · The critical certificate

The [height 39 exclusion](../results/exclusion.json.gz) has no
match for either pattern sign. The independent checker enumerates
all 66 added patterns at height 40 and all their signed candidates.
For the positive target exactly two classes survive, both at
$(9,30,40),\sigma=-1$, $D=91561$, $F=[-1200,781,-108]$,
$g=1$, $t=-219260882809$. Their middle coefficients are
60946944829 and 377574820789. Negating the target just interchanges
the two pattern signs.

[minimum.json](../results/minimum.json) gives each centered
determinant-one matrix and the unit. The checker substitutes each
matrix into F, verifies M2 by integer division, and computes both
neighbor norms. For each of these two classes, both neighbors exceed
the central norm and three times the claimed degree squared. By M3
only the centers can possibly attain or beat the claim. The checker
reconstructs both orientations and both target signs, verifies the
power moments and compares the resulting minima. Thus the large
answer persists under optimization of **every** representation
in this family. The compact test of the two innermost points is
specific to this certificate.
