# Exact singlet projection of the constructed SO11 chain

## Why this step is explicit

The polarized Pfaffian relation R is a flavour/dotted singlet. The selected
native odd-trace reversal h is a non-equivariant choice of primitive.
`Q0 h(R)=R` alone does **not** prove that h(R), or its class, is a singlet.
The first image being a singlet does not repair that inference.

For the SO11 singlet task, define the output to be the **singlet projection
of every coefficient of the generated chain**. The projection below is a
finite rational polynomial in the original flavour and dotted actions. It
is a concrete formula for a representative, with no supplied source vector
or answer table. It does not rescale Q0, Q1, any field, any trace, or the
coefficient of S^6.

In this note `E_ij` means the usual native flavour action
`theta_i partial_theta_j` on each Taylor-jet letter, extended to traces and
products by the derivation rule. For the dotted action the indices run over
the original two dotted variables and the action uses the original
divided-power jet convention. These are representation actions, not a new
physical energy or coupling normalization.

## Exhaustive finite tensor bounds

The four chain coefficients have total flavour and dotted degrees

| Coefficient | Flavour degree | Dotted degree |
|---|---:|---:|
| O0 | 9 | 6 |
| O1 | 6 | 8 |
| O2 | 3 | 10 |
| O3 | 0 | 12 |

Each jet's flavour representation is an exterior power of the fundamental
three-dimensional representation; its dotted representation is a symmetric
power of the fundamental two-dimensional representation. Therefore each
cochain space is a subquotient of the corresponding complete tensor power.
Colour invariance, cyclic/exterior signs, and finite-colour identities
commute with both actions and cannot introduce an extra representation.

All flavour types at degrees 6,3,0 occur at degree 9 after multiplying the
Young diagram by the appropriate determinant character. This changes the
GL3 degree by a multiple of three and preserves the SL3 representation.
All even dotted degrees at most 12 are covered by degree 12 through the
same GL2 determinant padding. The degree bounds therefore cover every
allowed nonsinglet direction in the entire chain, including finite-colour
quotients.

## Flavour projector

Use the native operator

\[
3\sum_{i,j=1}^3 E_{ij}E_{ji}
-\left(\sum_{i=1}^3E_{ii}\right)^2.
\]

On a highest-weight vector of a GL3 partition, the diagonal products give
the sum of the three squared row lengths. For `i<j`, the raising generator
annihilates that vector, while its commutator with the lowering generator
gives the difference of those row lengths. Thus at total degree 9 the
eigenvalue is exactly
`3*(first_row^2 + second_row^2 + third_row^2 + 2*first_row - 2*third_row) - 81`.
These code labels denote the three Young-diagram row lengths only; they
do not replace any physical charge notation. Every partition of nine with
at most three rows is listed:

| Row lengths | Eigenvalue |
|---|---:|
| (9,0,0) | 216 |
| (8,1,0) | 162 |
| (7,2,0) | 120 |
| (7,1,1) | 108 |
| (6,3,0) | 90 |
| (6,2,1) | 72 |
| (5,4,0) | 72 |
| (5,3,1) | 48 |
| (5,2,2) | 36 |
| (4,4,1) | 36 |
| (4,3,2) | 18 |
| (3,3,3) | 0 |

For each of the nine distinct nonzero values, apply the factor
`identity minus the displayed operator divided by that value`.
Their product is exactly the projection onto the flavour singlet:
it is one on eigenvalue zero and zero on every other allowed representation.
Semisimplicity of finite-dimensional SL3 representations in characteristic
zero excludes a residual nilpotent part. This is an exhaustive spectral
projection, not an empirically selected set of eigenvalues.

## Dotted projector

Use the native dotted operator

\[
2\sum_{a,b=1}^2 E_{ab}E_{ba}
-\left(\sum_{a=1}^2 E_{aa}\right)^2.
\]

The same highest-weight computation gives the squared difference of the
two row lengths plus twice that difference. For even total degree at most
12, the possible differences are exactly
`0,2,4,6,8,10,12`, with eigenvalues

\[
0,\quad 8,\quad 24,\quad 48,\quad 80,\quad 120,\quad 168.
\]

For each of the six nonzero values, apply
`identity minus the dotted operator divided by that value`.
Their product projects onto every dotted singlet and removes every
allowed higher-spin component, including weight-zero components of those
higher spins.

## Apply both projectors to the whole chain

[singlet_chain_projection.py](singlet_chain_projection.py) implements these
operators with the existing `full_extremal.action`, including its divided-jet
coefficients. It generates the spectra from every allowed partition and
provides `project(expr)` for an arbitrary native trace expression. The
[execution receipt](singlet-chain-projection-receipt.json) records exact
`P(S^6)=S^6`, idempotence, both flavour raising/lowering identities and Q0/Q1
intertwining on all nine native two-letter fermion/scalar controls, the Lie
commutators, and annihilation of an explicit dotted spin-one example.
These finite controls validate the implementation; the exhaustive spectral
proof above supplies the all-direction justification.

The flavour and dotted projectors commute. Their product also commutes
with Q0 and the native quantum terms: the native kernels contract only
the corresponding invariant tensors, and the generator actions on the
unchanged superfield convention intertwine those contractions. The
projector preserves jet excess, colour reflection, and all finite relations.

Apply this same finite product of operators to O0,O1,O2,O3 and to every
displayed chain equation. Since the projector is the identity on R, the
projected leading source still satisfies `Q0 O0=R` before finite-colour
specialization and is closed after specialization. The first two
continuation equations remain exact. The scalar/flavour singlet target
S^6 is fixed pointwise, so the terminal coefficient is **exactly the same
native coefficient** before and after projection.

The complete lower-page target detector annihilates the larger unprojected
ambiguity space. It therefore also annihilates all projected homogeneous
corrections. No ambiguity is lost by the projection. A nonzero terminal
class then proves that the projected leading source represents a nonzero
class on the required page; it cannot have been projected to a boundary.

This argument certifies every omitted nonsinglet direction using a concrete
finite polynomial formula. An implementation may retain the projected
representative in this factored differential-operator form instead of
expanding a very large trace polynomial. The output metadata must identify
that form explicitly. It must not assert that the unprojected h(R) itself
is singlet or that h intertwines the symmetry action.
