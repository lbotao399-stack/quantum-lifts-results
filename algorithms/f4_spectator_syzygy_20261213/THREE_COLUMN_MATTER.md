# Simultaneous three-column inhomogeneous matter equation

This checkpoint resolves the compatibility of the three local matter equations
in the **unstraightened** three-cube presentation, and exhibits an exact native
counterexample to automatic scalar straightening of their simultaneous
particular solution. It is not a solution of the full nine-scalar Ward system.
The canonical score is unchanged at 76/100.

## The actual old affine family supplies compatible data

Use the native colour map K, ordered-pair bracket J, and exact rational
right inverse L on ker J from [MATTER_LOCAL_SOLVER.md](MATTER_LOCAL_SOLVER.md).
Thus KL R=R when JR=0. Label the three determinant triples by 1,2,3;
K_i and L_i act on the indicated tensor factor and leave both other
factors and every ghost coefficient untouched. All maps here are on
ordinary ordered colour tensor factors. In their source pullbacks the
original flavour signs and graded derivation signs are included.

For each marked column let R_i be the native metric tensor of the
actual old-functional matter right-hand side, with the mark in column i.
The old functional has its three prescribed scalar values and **both**
old homogeneous coefficients free. As in the one-column proof, its
identity is hhat Q0=eta Q1. We already have J_i R_i=0. The R_i are
related by the literal relabellings of the three determinant factors.

For distinct i,j, choose arbitrary ordered-pair colours in columns i,j,
arbitrary full cube words in the remaining column, and all eight first
ghosts. Use the double-matter predecessor A: in each marked column,
replace the two complementary scalar flavour slots by its matter
letter and leave the scalar carrying the third flavour. Its Taylor
degree is 17 and its length is 15, with exactly two second jets and
no higher jets. The other letters are first jets. No singlet
contraction or finite-colour relation has been dropped.

On this input Q0 splits precisely the two matter letters. Order the
two odd matter letters consistently. The product derivation gives
one split with the opposite sign to the other; the remaining
first scalar letters are even, and the eight first ghosts have
even total parity. In the native metric pullback the two splittings
are the two commuting colour transposes K_i^*, K_j^*, with the
same local flavour coefficient as in each single-matter equation.
Consequently the value hhat Q1 Q0 A, up to the common source
orientation, pairs the two ordered-pair factors with

    K_j R_i - K_i R_j.

This statement can also be obtained by using the same split
convention as in the one-column Jacobi predecessor: the two
orders of replacing its marks agree on the terminal colour tensor,
and their Koszul signs in Q0^2 A are opposite. It is an identity
of the pulled-back functionals for every colour coefficient.

The previously proved excess-slot count excludes Q2 on A and Q0 A.
It follows, without assuming vanishing of an induced higher map, that

\[
\widehat h Q_1 Q_0 A
=-\widehat h Q_0Q_1A
=-\eta Q_1^2 A
=\eta(Q_0Q_2+Q_2Q_0)A=0.
\]

Nondegeneracy of the complete native tensor metric now gives

\[
J_i R_i=0,\qquad K_j R_i=K_i R_j\quad (i\ne j).
\]

These are compatibility conditions on the full tensor data, not
conditions on a particular selected set of old coefficients.
This uses the actual prescribed affine Ward identity; it is not
asserted for arbitrary old coefficients violating the three scalar
value equations. Both homogeneous directions remain free.

## Exact simultaneous particular solution

For each nonempty subset S of {1,2,3}, let R_S be the result of applying
the K maps in S other than one chosen i in S to R_i. The pair identities
and commuting actions show that the choice of i is immaterial. Each
marked factor of R_S lies in ker J, since the J and K maps in different
factors commute. Thus all uses of L in the following formula are on
already proved compatible right-hand sides:

\[
\begin{aligned}
H_{\rm m}={}&L_1R_1+L_2R_2+L_3R_3\\
 &-L_1L_2R_{12}-L_1L_3R_{13}-L_2L_3R_{23}\\
 &+L_1L_2L_3R_{123}.
\end{aligned}
\]

For example, applying K_1 gives

\[
R_1+L_2R_{12}+L_3R_{13}
-L_2R_{12}-L_3R_{13}-L_2L_3R_{123}
+L_2L_3R_{123}=R_1 .
\]

The other two are identical after relabelling. The construction is
permutation covariant and hence symmetric in the three determinant
factors when the actual RHS has that symmetry. This is a direct
inhomogeneous solve, not an application of a spectral selection operator
to an arbitrary cochain. It uses neither a chosen old representative
nor a discarded homogeneous correction.

Every simultaneous solution is H_m+Z with all three K_i Z=0. Indeed
the difference satisfies each homogeneous equation, and conversely
any such Z is allowed. In a basis extending a basis of ker K in each
cube, the three equations are exactly the requirement that the
corresponding coefficient lie in all three kernels, so the complete
unstraightened homogeneous space is the tensor product of three
copies of ker K, tensored with the untouched ghost factors. This
description is a kernel identity, not a choice of arbitrary
representatives. Gauge covariance and the ghost-only conditions are
preserved by these local operations; the metric transpose and polynomial
L commute with the native simultaneous colour action, and all
old-functional ghost relations are carried by spectator coefficients.

## Scalar straightening is a genuine remaining equation

Do **not** infer that H_m is a nine-scalar flavour singlet. Its
permutation symmetry is weaker than the full column transfer
conditions. The control below starts with a known fully straightened
three-column tensor v tensor v tensor v, with v a decomposable cube,
and manufactures all three compatible RHS by literal K. The symmetric
particular formula satisfies every original local matter coefficient
but fails the first-to-third column transfer. Therefore even compatible
data known to have a straightened solution can require a nonzero
homogeneous correction.

With the original full balanced domain, impose all six column
transfers, not just the four that remain when the first pair is
already straightened. The same literal identity proved in
[COMPACT_TRANSFER.md](COMPACT_TRANSFER.md) gives the complete
endomorphism

\[
18I-2(\Omega_{12}+\Omega_{13}+\Omega_{23}).
\]

Its kernel is the simultaneous zero locus of all six transfers by the
positive word-form proof given there. In particular the entire residual
of this operator on H_m must be cancelled by Z. Simultaneously impose
the complete differentiated-scalar equation on H_m+Z. No homogeneous
component of Z is declared zero. This is an equivalent coupled
inhomogeneous formulation of the matter and straightening equations;
it is not the solution of that coupled system.

If the original 30112-coordinate terminal representation is used,
one can instead check the full matter RHS directly in that complete
straightened domain. In either route, retain both compatibility rows
of PR23, both old homogeneous freedoms, the three prescribed scalar
values and every native row. After any prospective third-order
certificate all its homogeneous freedom must be retained for order
four.

## Executed native controls

The independent sparse arithmetic implementation
[three_column_matter_control.js](three_column_matter_control.js)
decodes the original 52-colour structure constants, rebuilds the
native metric-transpose numerator, constructs all three R_i literally,
and verifies each mixed compatibility and each full output residual.
It uses BigInt throughout. A separate direct exterior transfer uses
global insertion/removal signs, not the compact operator formula.
For these controls the known tensor has zero transfer by direct
evaluation.

| Known cube v (native zero-based colours) | Nonzero terms in H_m numerator | Nonzero transfer residual terms | First residual coefficient |
|---|---:|---:|---:|
| (0,4,7) | 6859 | 14288 | -512/5103 |
| (0,4,8) | 6859 | 14288 | -3872/27783 |
| (0,4,7)+2(0,4,8) | 54872 | 112784 | 19520/35721 |

All three full matter equations, all three pair compatibility equations,
and all three local Jacobi checks pass for every control. The controls
are literal native colour tensors, **not** new physical invariant
cochains or differential certificates. The nonzero transfer coefficients
are retained with their full row labels and integer numerators in
[three-column-matter-control.json](three-column-matter-control.json).
The common denominator of the stored numerators is
226577585153563951104. Reproduction:

~~~sh
node algorithms/f4_spectator_syzygy_20261213/three_column_matter_control.js
~~~

The analytic compatibility proof, direct sparse residual checks and
literal exterior-transfer test are distinct checks. The actual
old-functional R_i coefficient assembly, simultaneous residual solve,
complete augmented membership and fourth-order chain remain open.
The execution verifies the native input CRC and length; the portable
Node replay additionally authenticates its SHA-256. No score gate
changes. No new SU3 scan was made because the complete through-level-30
second-order result is already on PR22.
