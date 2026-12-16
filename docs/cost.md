# A restricted period-ring comparison

**Scope.** These are deductions under the local algebra assumptions in
the brief and [O2–O3](literature.md). They require no global height
inequality. None of the search and length results uses this comparison.

## P1. The alphabet and its injection

Fix a prime p, completed algebraic closure $\mathbb C_p$, and
$A=W(\mathcal O_{\mathbb C_p^\flat})$. Fix compatible roots giving a
multiplicative bracket $\langle p\rangle$ and let $\xi=p-\langle p\rangle$.
Assume A is a domain, evaluation has kernel $(\xi)$ and quotient
$\mathcal O_{\mathbb C_p}$, and reduction mod p is the tilt valuation
ring with the image of $\langle p\rangle$ of valuation one in units
where $v_p(p)=1$. This last convention rescales logarithmic valuations.
In particular ξ is nonzero and regular in A and in A[1/p].
Write $H=A[1/p]/(\xi^n)$, with residue field $\mathbb C_p$ modulo ξ.

The ring homomorphism
$$\mathbb Z[z]/(z^n)\hookrightarrow H,\qquad
 z\mapsto \xi/p,\quad X=-1+z\mapsto -\langle p\rangle/p$$
is well defined. If the first nonzero coefficient is $a_j$, the image
before truncation is $\xi^j$ times an element with residue $a_j/p^j$.
Membership in $(\xi^n)$ would force the factor into $(\xi^{n-j})$
by cancellation, impossible. This proves injectivity. Evaluation of a
word in this single alphabet preserves exactly the specified jet
identity. There is no bracket of a sum or identification of all H with
integer jets.

## P2. Two distinct costs

The minimum nonnegative e clearing a word into A **before** truncation
is D for nonempty words. Clearing by D leaves only the top term
$(-\langle p\rangle)^D$ mod p, which is nonzero even at p=2.
Any smaller clearing exponent would instead make that reduction zero.
The empty word costs zero.

For a jet $a=(a_0,\dots,a_{n-1})$ the cost **after** truncation into
the image of A is
$$E=\max(\{0\}\cup\{j-v_p(a_j):a_j\ne0\}).$$
This suffices term by term. For necessity we first check injectivity of $A/(\xi^n)$ into H.
Each layer $(\xi^i)/(\xi^{i+1})$ is isomorphic to $A/(\xi)$ by
regularity, hence has no p-torsion. Induct through the filtration to
deduce the same for the quotient, then localize. If E is positive,
multiply by $p^E$. Among the resulting integral scalar coefficients of
$\xi^j$, at least one is a p-adic unit (denominators are powers of p).
In $A/p$ each surviving term has tilt valuation j. The smallest such
index is unique and below n. The sum therefore has that valuation and
survives modulo $(p,\xi^n)$. A clearing with E−1 would have made it a
multiple of p in $A/(\xi^n)$, a contradiction.

For positions 0,1,3,4 in dimension three the jet is (0,0,3). Full cost
is 4 and truncated costs are 1 at 3 and 2 at 2. An even shift by eight
gives full cost 12 with identical truncated costs. In dimension four
the same shift changes the cubic from −3 to −27. The code checks the
integer denominator formula against direct divisibility, assuming p
prime. It does not construct Witt vectors or validate the ring inputs.

## P3. Boundary of the comparison

At the second layer the algebraic lift is
$\widetilde t=\langle t\rangle+\xi\,\partial t\bmod\xi^2$.
For compatible bracket choices multiplication gives
$\partial(ab)=a\partial b+b\partial a$. With the choices in O2,
$\partial 1=0$ and $\partial p=1$, incompatible with additivity on p
copies of 1. Compatible powers give $\partial(p^k)=kp^{k-1}$
by multiplication (and inversion for negative k). Ordinary valuation
already separates p and its square.

O1's small-slab equivalence requires the indicated unramified subring,
a full period and a floor reading. The simultaneous constraints are
not implied by this embedding. For instance the pairs (1,1) and
$(1+z,1)$ have the same two constant readings and different product
linear entries. O2 reads successive layers on earlier kernels, and O4
uses extra window information for the cross terms. Equal truncated
jets can change higher coefficients and therefore do not authorize
substitution in probes of full lifts. For real z>0 the negative log
derivative of $(1-e^{-z})^{-1}$ is $1/(e^z-1)$ as in O1. This scalar
calculation imposes no statistical model on the supports.

**No arithmetic estimate improved.** Shortening a word helps the
full clearing cost. The truncated cost depends only on the target.
No replacement maintaining the higher data, share, frequency and
floor constraints of a named inequality has been established.
