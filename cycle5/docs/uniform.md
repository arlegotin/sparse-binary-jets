# Changing the slope budget or the degree budget

These are two different extensions of [the fixed-direction theorem](counting.md).
The first permits adaptive choice among all primitive unmatched half
steps up to a height. The second keeps the directions fixed. Both count
ordinary prime targets, with either raw sign. See [sources](sources.md)
for the external inputs.

## 1. Uniformity in the height

Let $N(X,D,B)$ count odd primes up to $X$ reached at degree at most $D$
using any primitive unmatched affine line whose primitive slope height
is at most $B$. Starts, directions and parameters may depend on the prime.
For $1\le B,D\le X$ and every $\epsilon>0$,
$$
 N(X,D,B)\ll_\epsilon X^\epsilon
 \left(\sqrt{XD}\,B^{11/6}+D B^{17/6}\right).
 \tag{1}
$$

### Counting the slope pairs

Use shells $A\le\max |v_i|<2A$ starting at 1. The ordered quartets
$H(a),H(b)$ have equal power sums of orders 1 through 3 with distinct
multisets. Their entries have magnitude at most $6A$. Translate both by
the same integer in $[7A,9A]$. This injects pairs with a translation
choice into off-diagonal ordered solutions in $[1,16A]$, since the
mean recovers the translation and the labeled Hadamard map is injective.
The Vaughan–Wooley estimate for $J_{4,3}(P)-T_4(P)$ is
$O(P^{10/3}\log^{35}(2P))$, with every permutation solution removed
including repetitions. Divide by the number of translations to get
$O_\epsilon(A^{7/3+\epsilon})$ slope directions. Bounded small $A$ can
be absorbed into the constant.

An elementary alternative gives $O_\epsilon(A^{3+\epsilon})$. For
nonzero product fix the first triple, then use divisor counting for
ordered factorizations of its absolute product. For zero product choose
the two nonzero slots on one side (allowing a further zero), then one
slot besides a prescribed zero on the other. The last square is fixed.

### Uniform sizes and the content problem

For nonzero product choose the rational quaternion plane basis
$a+b,(a+b)a$ after the [symmetries](geometry.md), and a Bézout slice
from a succession of two-integer gcd problems. Every entry of these
vectors has size $X^{O(1)}$. Indeed each gcd combination may use
coefficients bounded by the current absolute entries plus one, and
there are only five combinations. The resulting integer vector
quadratic $W=D_0(r^2,rs,s^2)^t$ uses a bounded number of products
and sums, so its coefficients and minor gcd $\Delta$ also have
polynomial size. At a hit the centered coordinates are bounded by $D$.
Projection to the slice costs another polynomial factor. The projected
vector is $\pm W/g$, $g\mid\Delta$. Applying the adjugate of any
nonsingular three-row submatrix and dividing by its nonzero integral
determinant bounds $|r|,|s|$ by $X^{O(1)}$. All these exponents can
be taken absolute.

We claim that the number of relevant projected lines per direction
with $0<|T|\le Z$, $Z\ge1$, is
$$
 \ll_\epsilon X^\epsilon\sqrt Z .\tag{2}
$$
The height restriction just proved is part of relevance. Directly
bounding $|T(W)|\le \Delta^2 Z$ in the fixed-direction estimate would
lose uniformity. Instead absorb the possible exact content into the
lattice before counting.

### A coefficientwise covering lemma

Fix $g\mid\Delta$. At $q^h\parallel g$ consider one component $f$ of
$W$, a homogeneous quadratic. Remove its common coefficient power of
$q$ and reduce the depth by the same amount. If depth is exhausted,
there is no restriction. Otherwise the first projective digit lies at
a root of the reduced nonzero polynomial. Use $(t,1)$ for finite
residues and $(1,t)$ with $t\equiv0\bmod q$ for infinity. The sum of
root multiplicities is at most two.

At a root of multiplicity $m$ in the chosen chart translate and substitute
$t=t_0+q t'$. In the formal polynomial the coefficient of degree $m$
has valuation exactly $m$, since its translated coefficient was a unit.
Higher degrees have strictly greater valuation. All coefficients are
divisible by $q$. Divide out their common power, between one and $m$,
and reduce the depth accordingly. When depth remains, the polynomial
modulo $q$ is nonzero of degree at most $m$. Its children have total
multiplicity at most $m$. Consequently the search terminates within
$h$ digits with at most two final balls. The argument includes $q=2$
and uses coefficients even when a polynomial vanishes at every element
of a residue field.

Each ball has a congruence $r\equiv\alpha s\bmod q^j$ or its reverse.
On substituting $r=\alpha s+q^j t$ and homogenizing, **every coefficient**
is divisible by $q^h$. This holds on the entire lattice including
nonprimitive pairs. Balls compatible on primitive pairs within a
prime are nested in the same chart, since their digit strings agree
through the smaller depth. Intersect the six lists, at most $2^6$
choices, retaining the deepest compatible condition. Combining the
primes by CRT yields at most $64^{\omega(g)}$ lattices of index at
most $g$. Index is the product of the selected prime powers by
surjectivity onto the separate cyclic quotients. The case $g=1$
requires just the original lattice. Both the number of $g$ and the
number of lattices per $g$ are $X^{o(1)}$ by the divisor bound.

Use an integral two-column Hermite basis $M$ of each lattice, whose
entries are bounded by its index. If $(r,s)^t=M(i,j)^t$ is primitive
then $(i,j)$ is primitive, and the two-row inverse shows its height is
still $X^{O(1)}$. The substituted vector $W(M(i,j)^t)/g$ is integral
coefficientwise by the preceding argument. Applying $T$ yields an
integral binary quartic $G$ of nonzero discriminant by the pencil proof
and invertibility over the rationals. For pairs of exact content $g$ its
absolute value is the required period. We can count other pairs as well
for an upper bound.

### A uniform area bound

Bean's Corollary 1 gives an absolute bound on the area of
$\{|G(x,y)|\le1\}$ for these forms. Here is a separate derivation of
the weaker constant-free estimate needed in (2). The area equals
$\int_{\mathbb R}|G(t,1)|^{-1/2}\,dt$ by setting $x=ty$ and integrating
$|y|$ over $|y|\le |G(t,1)|^{-1/4}$. A unimodular substitution may
first move the point at infinity away from the roots, preserving both
area and absolute discriminant.

Write $G(t,1)=a\prod_{i=1}^4(t-z_i)$. Replace each root with a real
point $x_i$ within $|\Im z_i|$ of its real part, in increasing order
of those widths. Keep real roots unchanged. For width $w>0$ choose
a point at least $w/4$ from all previous points. At most three excluded
intervals of length $w/2$ cannot fill length $2w$. Then
$|t-x_i|\le2|t-z_i|$ for real $t$, and $|z_i-z_j|\le17|x_i-x_j|$
by the triangle inequality and the larger width bound. Distinct real
roots already obey the latter inequality.

For three distinct real points $a_1,a_2,a_3$,
$$
 \int_{\mathbb R}\prod_{i=1}^3|t-a_i|^{-2/3}\,dt
 =K\prod_{i<j}|a_i-a_j|^{-1/3},
\qquad K=\int_{\mathbb R}|u(u-1)|^{-2/3}\,du<\infty .
$$
Substitute $u=(t-a_1)(a_2-a_3)/((t-a_3)(a_2-a_1))$ on the two
intervals separated by the pole. Apply Hölder with four equal
exponents to the geometric mean of these four triple integrands,
omitting one $x_i$ each time. Each root occurs three times, each pair
twice. The quartic area is therefore
$$
 \ll |a|^{-1/2}\prod_{i<j}|z_i-z_j|^{-1/6}
 =|\operatorname{disc}(G)|^{-1/12}\le1
$$
up to an absolute constant, since the nonzero discriminant is integral.
Thus the uniform estimate does not need a sharp isoperimetric constant.

### Summation including long periods

In the chart $|i|\le|j|$ group $K\le|j|<2K$. On $[-1,1]$ the set
$|G(t,1)|\le Z/K^4$ is a bounded number of intervals of total length
$O(\sqrt Z/K^2)$ by the area estimate. Distinct primitive ratios
up to sign are at least $1/(4K^2)$ apart. This gives
$O(1+\sqrt Z)$ per shell. Interchange coordinates for the other chart.
There are $O(\log(2X))$ shells. Bounded sign and parity choices and all
content lattices together now give (2).

The actual word gives $|T|\ll AD^2$. A centered coordinate with
slope magnitude at least $A$ gives $O(1+D/A)$ possible integer
parameters. For $Z\le|T|<2Z$ count at most
$$
 \ll_\epsilon X^\epsilon\sqrt Z\,(1+\min(D/A,X/Z))
$$
targets per direction. The second summand after multiplication is
at most $\sqrt{XD/A}$ apart from $X^\epsilon$. Sum the additive one
geometrically to get $O(D\sqrt A)$ up to that loss. This covers
periods above $X$, which can still hit a prime. In the zero branch
the nonzero signed divisor problem has right side $O(A^6)$, so only
$X^{o(1)}$ essential lines occur per direction. Its
$O_\epsilon(X^\epsilon(1+D/A))$ cost is absorbed by the second term
of (1) after summing.

Multiply by the slope count and sum the dyadic shells up to $B$.
Distribute an arbitrarily small exponent allowance among all divisor
and logarithmic losses to obtain (1). For $D=X^{1-\delta}$ and
$B\le X^{3\delta/11-\eta}$ with $0<\eta<3\delta/11$, the first power
of $X$ before losses is at most $1-11\eta/6$ and the second at most
$1-5\delta/22-17\eta/6$. Thus coverage is $o(\pi(X))$. The elementary
slope count gives powers $5/2,7/2$ of $B$ instead and height
$X^{\delta/5-\eta}$ for $0<\eta<\delta/5$. These necessary growth
tests give no sufficiency threshold.

## 2. Arbitrarily slow savings for fixed directions

Fix $\epsilon\in(0,5/12)$. Suppose $Z=\Lambda(X)\to\infty$ with
$Z\le X^{5/12-\epsilon}$. For a fixed productive nonzero direction
the **fraction among odd primes up to $X$** attaining ordinary degree
$\le p/Z$ is
$$
 Z^{-1/2+o(1)} .\tag{3}
$$
This uses the **same** $Z$ for all inputs through $X$. It also holds
for a fixed finite union containing such a direction, and with the
joint square condition for the seed. [Counting §4](counting.md) proves
the lower bound in this full range. A fixed finite list of zero-product
lines eventually contributes nothing, since the ratio of degree to
prime is bounded away from zero on each line, including its finitely
many small inputs. Only the upper bound needs further argument.

### Through medium periods

For any $Y\ge1$ there are $O_v(\sqrt Y)$ possible projective parameters
with $0<|T|\le Y$ even without a height bound. Indeed
$0<|F|\le\Delta^2Y$ and the [Mahler estimate in Stewart–Xiao](sources.md)
counts all integral pairs for this fixed squarefree quartic, including
the reducible case. This avoids an additive $\log X$ which could
overwhelm the saving.

At periods $t=|T|\le Z$, one nonconstant centered component restricts
the parameter to an interval of length $O_v(X/Z)$. For either sign
the primes must lie in a reduced class in an interval which we may
enlarge to length $y=C_v t X/Z$ for fixed sufficiently large $C_v$.
A left endpoint below zero can be moved to zero without missing
positive inputs. Then $y>t$ and $\log(y/t)\gg\log X$. The interval
Brun–Titchmarsh inequality bounds the relative fraction per line
by $O_{v,\alpha}(Z^{-1+\alpha})$ for each $\alpha>0$, using
$t/\varphi(t)\ll_\alpha t^\alpha$. Summing gives
$O_{v,\alpha}(Z^{-1/2+\alpha})$. For $Z<t\le X^{4/5}$ use
Brun–Titchmarsh on the full interval and sum
$O_{v,\alpha}(Y^{-1/2+\alpha})$ over dyadic blocks beginning at $Z$,
taking $0<\alpha<1/2$. This gives the same order.

For $t>X^{4/5}$ count integers by $O(1+X/t)$. The second part costs
$O_v(X^{3/5})$ by the same period count, negligible even for the
largest $Z$ after division by $\pi(X)$. Projection leaves $O_v(X/Z)$
parameter pairs, which controls the additive one if $Z\ge(\log X)^4$,
at relative cost $O_v(Z^{-3/4})$.

### Very large periods at very slow savings

Suppose now $Z<(\log X)^4$. Up to $Y_1=X^2/(\log X)^{12}$ the
additive one costs $O_v(\sqrt{Y_1})$, giving relative cost
$O_v((\log X)^{-5})$. Beyond $Y_1$ each progression gives at most
one prime for each sign for large $X$. We show that only a power-saving
number of parameters can hit even an integer of the required size.

Use a fixed integral unimodular substitution so $F$ is nonzero at
both coordinate points, for example columns $(n,1),(n+1,1)$ for
large fixed $n$. Coprimality of the projective forms $F,E$ persists.
Use both charts and in one write $|r|\le|s|$, $H\le|s|<2H$. Then
$$
 \sqrt X/(\log X)^3\ll_v H\ll_v\sqrt X .
$$
The lower bound follows from $|F|\gg Y_1$, the upper from projection.
There are finitely many content and sign choices. For an actual word
the expansion in [Geometry §5](geometry.md) gives
$$
 E(r,s)-kF(r,s)=\pm 2g^3p
$$
for some **integer** $k$, absorbing the signed axial coefficient
times $g$. Here $E$ denotes the homogeneous sextic on the parameters.
Put $e(t)=E(t,1)$ and $q(t)=F(t,1)$, interchanging variables in
the other chart.

Fix $\rho=3/100$. Delete the portions of $[-1,1]$ within $H^{-\rho}$
of any real root there of $q$ or of $P_3=q^4(e/q)'''$.
Successive quotient differentiation increases numerator degree by
at most three per derivative, so $\deg P_3\le15$. It is nonzero
because $e/q$ has a pole over $\mathbb C$ by coprimality and
$\deg q=4$, whereas an identically zero third derivative would make
it quadratic. At each denominator there are $O_v(H^{1-\rho}+1)$
removed integer numerators, hence $O_v(H^{2-\rho}+H)$ in the shell.
All remaining subintervals have
$|q|\gg_v H^{-\rho}$ by simplicity and
$|P_3|\gg_v H^{-15\rho}$ by factoring with multiplicities. Roots
outside the compact interval contribute fixed lower bounds.

For each fixed $s$ split remaining numerator intervals into blocks of
length at most $H^\rho$. There are $O_v(H^{2-\rho})$ blocks over the
shell. On each, $L(r)=s^2 e(r/s)/q(r/s)$ has third derivative of
constant nonzero sign with
$$
 H^{-1-15\rho}\ll_v |L'''|\ll_v H^{-1+4\rho}.
$$
At a hit $|L(r)-k|\le 2g^3X/(|s|^4 |q(r/s)|)
\ll_v H^{-2+\rho+o(1)}$, using $X\le H^{2+o(1)}$.
Four distinct integral hits in the block would give a third divided
difference of $L$, equal to $L'''(\xi)/6$ by the interpolation
remainder theorem (or Rolle's theorem three times). Replacing its
four values by the corresponding integers perturbs this by at most
four times the displayed error, since each denominator is a product
of three nonzero integer differences. It remains nonzero because
$-2+\rho<-1-15\rho$. But the resulting rational has denominator
dividing the product of the six pair differences, at most $H^{6\rho}$.
Its absolute value cannot be $O_v(H^{-1+4\rho})$ since
$-1+4\rho<-6\rho$. Hence there are at most three hits per block
for large $H$.

Summing shells costs $O_v(X^{1-\rho/2})$ including the deleted
ratios. This is negligible relative to $\pi(X)Z^{-1/2}$ in this slow
range. Taking arbitrarily small fixed $\alpha$ in the medium-period
bound finishes (3). This handles the tail without inferring the density
of an infinite union from finite congruence calculations.
