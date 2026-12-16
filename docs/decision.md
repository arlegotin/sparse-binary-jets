# The uniform decision

Status of D1–D7 is proved here, subject to ordinary mathematical review.
The finite runs are cross-checks. The only assumption in the **22** direction
of D7 is the stated coverage property. This note uses no period-ring facts.

## D1. Arithmetic and baseline costs

Work in Z[z]/(z^n), with X = −1+z. For a finite set of nonnegative
positions the word is the sum of the corresponding powers of X. A jet
lists coefficients in increasing order. Coordinate j contributes
$(-1)^{k-j}\binom{k}{j}$ at position k. Thus derivatives need the factor
1/j!, including at order three. Use integral binomials before any reduction.
Multiplication by X takes $(a_0,a_1,\dots)$ to
$(-a_0,a_0-a_1,\dots)$, giving the upper Jordan block after reversal.
Multiplication by $X^s$ convolves with the signed binomials for s,
also for inverse shifts since X is a unit. A pure order r word has
coordinates $(0,\ldots,0,m)$ through order r, with all higher entries free.

Write W for cardinality and D for the largest index (−1 for empty).
Length is D+1. A shift adds to D even when span stays fixed. At z=2,
X=1 and truncation disappears modulo $2^n$. Thus
$W\equiv\sum 2^ja_j\bmod 2^n$, also for Laurent and signed polynomials
with W replaced by their value at 1. Binary words have $W\ge|a_0|$.
For pure nonzero m the lower bounds are $2^r$ for odd m and
$2^{r+1}$ for even m.

A product of $1+X^h$ with positive odd h has first coefficient the
product of the steps, in order equal to the number of factors. Binary
requires distinct subset sums. Each step exceeding the previous sum
suffices. For even nonzero m take r−1 steps from each geometric sequence
starting at 1 of ratios 3 and 5, products A,B. They are coprime odd.
Solve $Au-Bv=m$. Adding multiples of $(B,A)$ makes u,v simultaneously
odd (initially of equal parity) and larger than their prefix sums.
Append u,v and translate the second product by a sufficiently large
odd shift. This attains the even lower bound for every r≥1. Subtracting
one fixed odd product first gives the odd upper bound $3\cdot2^r$.
Only the two endpoints are possible minima by congruence. Use empty for zero.

## D2. Low dimensions and November comparisons

Let $w_n$ minimize W over all finite D and $C_n=\sup(w_n-|a_0|)$.
Place $|a_0|$ positions of the required parity. A remaining linear b
costs zero for zero, two for odd b, four for even nonzero b by splitting
into 1 and b−1. Use odd steps of the absolute sizes with start parity
giving the sign. Thus $C_1=0,C_2=4$ (use b=2 for sharpness).

Four positions for a pure quadratic must split into equal-sum pairs
of opposite parity. In increasing order only extremes vs middle can
work, hence the positions are $t,t+u,t+v,t+u+v$ with odd $0<u<v$.
The coefficient is $(-1)^tuv$. This proves the minimum degree at weight
four is $\min_{uv=|m|,\,0<u<v}(u+v)+[m<0]$ for odd |m|≥3.
For the units four is impossible, twelve follows from 3+3−5 and a
sign shift. D1 settles the even cases. For general n=3 and nonzero b
move the linear part by an even h to increase the quadratic residual by
hb. Avoid ±1 so at most eight more positions suffice. With b zero
use the pure classification directly. Hence $C_3=12$.

In n=4 put $B_u=(1+X)(1+X^u)$. A translate by t gives quadratic
$(-1)^t u$ and cubic $-(-1)^tu(t+(u-1)/2)$. The word
$B_3+X^{2v}B_3+X^{2t+1}B_5$ gives $(0,0,1,9+10t-6v)$.
For odd K choose $5t-3v=(K-9)/2$, increasing by (3,5) to give
$t\ge3,v>t+4$. For even K use K−15 and a separated even translate
with steps 1,3,5. The weights 12 and 20 are minimal by congruence
and the four-position exclusion.

For positive odd s the steps 2s+1 and 4s+1 and offsets 0,2,…,2s−2
give weight 4s, length 8s+1, quadratic $m=s(2s+1)(4s+1)$.
The four copies of the offset list are disjoint by their gaps, whereas
every weight-four length is at least $2\sqrt m+1$ by the pair formula.

## D3. The lower bound 22

For $(0,27,0,4)$ the weight is 6 modulo 16. At six there are two
triples. Odd minus even raw power sums must be 27,27,51 since
$J_2=(S_1-S_2)/2$ and $6J_3=S_3-3S_2+2S_1$.
The residue-count differences mod 3 vanish by the invertible Vandermonde
matrix on 0,1,2. Equal counts over Z would give equal cube sums mod 9,
impossible. The only other possibility is two distinct monochromatic
classes u,v (a difference ±3 consumes a whole triple). Their sums
agree mod 9, say at s. Expand around each class. Squares reduce to
$2uk-u^2$ mod 9, cubes to $3u^2k-2u^3$ mod 27. Subtracting gives
$2s=3(u+v)$ mod 9 and
$$S_3=3(u^2-v^2)s-6(u^3-v^3)=-3(u-v)^3/2\pmod{27}.$$
Here 2 is invertible. This gives 12 or 15, inconsistent with 24.

Independently, Pascal addition through row 81 gives zero mod 27 in
columns 1–3 there. Vandermonde convolution gives period 81. Allowing
repeated residues and ignoring parity, the 91,881 unordered triples
give 2,403 distinct sums of binomial columns mod 27, disjoint from
their translate by (0,0,4). Run the reference script or obstruction()
in jets/construct.py. Equality at 22 follows by direct evaluation of

    0 2 3 4 5 7 8 10 11 12 13 15 16 27 257 258 281 282 293 294 474 475

Appending coefficient −5 at order four and higher zeros gives residue
6 for every n≥5. Projection excludes six, so $C_n\ge2^n+6$ there.

## D4. Constructive 24 and the residue test

Subtract the **whole jet** of the constant positions. For a residual
$(0,b,c,d)$ work strictly beyond any cutoff. Pure cubic follows from D1.
Otherwise form the linear part as in D2. If the quadratic residual C
is zero then b is nonzero, and moving those blocks by two sets C to 2b.
For odd C subtract a positive B₃ (B₅ if C=3). The remaining R is
nonzero even. Put U=2|R|+1, V=U−R. Both are odd ≥3 and distinct,
and gcd(U,V)=gcd(U,R)=1. Use B_U and B_V with even and odd starts
respectively. Compute the cubic by summing contributions, appending
a fixed positive product 1,3,5 if needed to correct parity. For the
resulting cubic $d_0$, shifts 2i,2j on the last two quadratic blocks
change it by −2Ui+2Vj. Solve $Ui-Vj=(d_0-d)/2$. Add large multiples
of (V,U) until both intervals lie after every fixed block and are
disjoint. Their unequal positive speeds guarantee termination even
under doubling. Positions before this last step are formal sums of
blocks. The final union is binary. Cost ≤4+4+8+8=24.

All overheads are even. Only weight class 8 can need 24 for a tail,
as weights are fixed modulo 16. If every such tail has weight eight,
apply this to the residual **after** multiplying it by $X^{-s}$ for
an even s beyond the constants, and shift the answer back by s.
The class stays fixed at z=2. Other classes already cost at most 22.
Conversely one failure forces 24 by congruence and D4.
For $b=0,c\ne0$ in this class, c is even. The two quadratic blocks
alone give the right cubic parity by congruence, hence cost eight.

## D5. Mixed tails at weight eight

Assume b nonzero and $b+2c+4d=4\bmod8$. Then b is even. Take
$r=1+\max(b,0),s=1+\max(-b,0)$ and write
$$A(q,x)=q x(x-1)/2+\binom q2 x+\binom q3.$$
Even t and odd u starting the steps r and s yield linear b,
$C=-rt-\binom r2+su+\binom s2$ and $D=A(r,t)-A(s,u)$ by expansion.
Use the polynomials formally until the last step. Solve C(x,y)=c,
possible since one step is 1. Under $(x,y)\mapsto(x+sh,y+rh)$ C
is constant and $F(h)=D-d$ has quadratic coefficient
$rs(s-r)/2=-rsb/2$. Pick a nonroot $h_0$ among 0,1,2. Let q be
the exact 2-part of $F(h_0)$. For $h=h_0+4qk$, $2F$ is integral
as a polynomial so $F(h)=F(h_0)\bmod 2q$. Doubling positive k
eventually gives $M=|F(h)|/q\ge3$, odd.

Take $\sigma=-\operatorname{sgn}b$, $rT-sU=\sigma$. Set
$t=x+sh+M(T+s\ell), u=y+rh+M(U+r\ell)$.
Then $C=c-\sigma M$, and $D=d\bmod M$ by doubling and cancelling 2.
Choose the parity of $\ell$ for even t. Since
$\binom r2-\binom s2=b/2\bmod2$ and $c=-b/2\bmod2$,
u must be odd. Now set $v=(D-d)/(\sigma M)-(M-1)/2$.
The leading coefficient in $\ell$ is $-rsbM/(2\sigma)>0$.
Hence along this parity t,u eventually exceed any cutoff, their
intervals separate by unequal slopes and v exceeds both ends.

To finish, give $X^v B_M$ the temporary multiplier
$\sigma/(-1)^v$. Its quadratic is $\sigma M$ and cubic
$-\sigma M(v+(M-1)/2)$, as required. The signed polynomial at 1
is 0 or 8. D1 forces 8, proving the multiplier positive.
This proves D5 without a hypothesis about primes.

## D6. Specified weights

For compatible $W\ge|a_0|+8$, place the constants and
$(W-|a_0|-8)/2$ additional even-odd pairs. If anything was placed,
move the last position by two when necessary. This changes its linear
coefficient by ±2 without altering its constant. The residual is in
class 8 with nonzero b. D5 finishes beyond the last position. Otherwise
W=8 and the target itself is a tail. D4–D5 suffice except for pure
cubics. This proves an alternative upper bound using the unique
compatible increment among 8,10,…,22 or 24 in the exceptional case.
It gives no decision for smaller increments.

## D7. What remains

The only tails left are pure odd cubics. A shift by one handles sign.
The unit is witnessed by 0,1,137,142,234,251,257,270. For a composite
with odd factors $1<a<b$ use 1,a,b. Since b≥a+2 the product is binary.
Every odd composite other than a prime square admits this split
(take the least prime divisor). Thus $C_4=22$ **iff** every odd prime
and its square admit weight eight. Any genuine exception gives 24.
For every modulus q an odd target m is matched modulo q by choosing
odd $1<u<v$ congruent to 1,m modulo 2q and using steps 1,u,v.
Consequently no test of the target alone modulo a fixed q can exclude it.
