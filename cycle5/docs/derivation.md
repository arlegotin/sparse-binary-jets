# Preimplementation derivation and checks

17 December 2026. Clean main and v0.4.0 both resolve to
`57cb6971ae1b256da3cd6bde85221519cae5c692`. The pinned Cycle 4
manifest SHA-256 is
`c8a4c1325eb0f2b4cd84a6f51a5cf2ca47f62c8bf273f6f80c0002570b32466e`.
The 27, 24, 29 and 23 baseline tests passed. A fresh one-worker replay
agreed byte for byte and the isolated optimized checker passed.
No pilot ZIP was present. The owner's numerical values and A through D
are hypotheses to challenge. All existing files and defaults stay fixed.

## Start with the quotient

Write $Q(x,y)=x^2-y^2$ for the signed squared length and $E=P(y)-P(x)$
for the signed product difference. In half-step coordinates $U+2kv$,
the conditions are that $Q$ vanish identically and $E$ have no quadratic
or cubic term. Polarizing gives two linear constraints on $U$ besides
$Q(U)=0$, namely orthogonality in the signed metric to $v$ and
$w=(a^\#,b^\#)$. The vector $v$ lies in their common kernel and
$Q(w)=C$. If $C=0$, the coordinate squares on the two sides have all
three elementary functions equal, hence the slope multisets coincide.
For $C\ne0$, removing the nonisotropic $w$ leaves a nondegenerate
five-space. Modding out a hyperbolic plane containing $v$ then gives a
nondegenerate ternary conic. Concretely slice the kernel by an integral
row $u$ with $u v=1$. This slice and $\mathbb Z v$ sum directly on
the integer lattice, without index loss.

For any primitive integral ray generator $W_0$ in the slice, every
integral lift has form $dW_0+ev$. Expanding both products gives
$E=d^3E(W_0)+ed^2T(W_0)$ and step $d^2T(W_0)$. Thus $|d|=1$ for
primitive lines. Only two parities of $e$ are possible, and an odd
slope fixes which one. Negating the start and reversing the input
parameter changes the raw target sign up to a parameter reversal.
Keep the transformations explicit. The amount controlling reciprocal
span is the value of the centered affine line at target zero,
$U-(E/T)v$. Multiplying its coordinates by $p$ and adding
$2\sigma v/T$ gives exactly the centered reciprocal word.

## Two conic routes

For nonzero product, the two ordered pairs of triples have equal Gram
matrices. Off the ray of $v$ the orientation-preserving identification
of these frames is unique. Conjugation by a quaternion carrying $a$
to $b$ leaves one free projective parameter. The pullback of $b^\#$
minus $a^\#$ cuts a plane containing $a$. Crossing with $a$ chooses
its other axis. Clearing the quaternion norm gives vector quadratics.
Independently reflect through the plane normal to $a-b$. This already
supplies a rational point by the same plane condition, with the opposite
orientation. In a three-column basis beginning with that point $P$,
polarize $Q(P+\lambda t)$ to recover the other point through $P$.
Tangency returns $P$ itself. Neither route bounds possible starts.

The gcd of maximal minors controls the normalization loss in any one
vector parametrization. Work on both projective charts and remove local
content *before* testing residues. For primes away from $2P(a)C$ a
common zero of the target and step forces equality of the three scaled
roots in the product polynomials. Group the equal roots. Equal norms
force the weights of each group to sum to zero. A singleton would
identify one squared slope and force $C=0$. One group would identify
the start with the slope in the slice. Both are impossible. This is
also a check on the homogeneous resultant in characteristic zero.

For zero product the fixed first entries are proportional to the
opposite slope products. Primitivity fixes their common scale.
In the remaining two-dimensional coordinates take the common axial
dot product and the two transverse determinants. Their squared
difference is constant. Test every signed factor pair, including
the ones related by reversing both transverse signs, before merging.

## Falsification plan

* First enumerate unrestricted positive slope pairs below and at 42,
  with repetitions, and seek local obstructions in independent
  coordinates. Exhaust small parity residues and direct bounded
  intercepts. Then run the complete classifier through 120.
* For leading cost at most 500 enumerate the projected lattice at
  slope height through 500 and independently bound coprime conic
  parameters through 120. Test signed normalization, actual collision
  inputs and membership of all old lines. Keep leading slopes separate
  from finite degrees and count residue unions only after deduplication.
* In the quotient, the step is a second quadratic. Compute the
  determinant of its pencil with $Q$ and check transversality. Simple
  quartic roots and spacing of primitive fractions should give a
  square-root period count. Balance the degree interval with the
  progression length, keeping one possible hit for each long period.
  For the reverse inequality check the progression source first and
  control modulus multiplicities and pair intersections separately.
* For varying slopes test coefficientwise content removal on full
  lattices and verify external uniform constants. For slow savings
  check the four-hit divided difference argument and the losses from
  prime counts in short intervals. A failure at either extension must
  leave the independent earlier results usable.
* All certificates must survive an isolated standard-library replay
  and fail after targeted corruptions even with recomputed hashes.
  No publication, larger panel, new default solver or D7 inference.
