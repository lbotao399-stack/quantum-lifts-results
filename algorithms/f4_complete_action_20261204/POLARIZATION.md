# Literal Taylor conversion

This construction uses the existing native Taylor coefficients `(a,b,S)`.
There is no change of field or differential normalization, no colour map
selecting a summand, and no Taylor projector applied to a cochain.

## The two Taylor evaluations

The cochain construction is a polynomial super-functor of the Taylor
coordinate space. The superfield is odd. Consequently a first Taylor
coefficient has parity opposite to its Taylor coordinate. In the native
evaluation there are two even dotted coordinates and three odd scalar
coordinates. In the existing auxiliary evaluation there are four odd
coordinates. The Taylor Schur label is **(4,4,3,3)** in both evaluations.
Its ordinary auxiliary highest weight is the transposed partition
**(4,4,4,2)**; its native highest weight is **(4,4,2,2,2)**.

The old auxiliary first and second jets are the actual Taylor coefficients.
The old auxiliary third jet has the opposite sign to the three-odd-coordinate
coefficient: this follows by comparing `global_source_jacobi.split` with
the pinned native `Q_letter`. `polarization.letter_map` preserves that
existing sign explicitly. In particular it intertwines the old positive
Jacobi formula with the pinned native negative three-scalar formula.

## An explicit substitution

Introduce eight exterior bookkeeping parameters, one for each pair of an
auxiliary coordinate and a dotted coordinate. These are coefficient-ring
variables, not fields. Substitute each native dotted coordinate by the sum
of **auxiliary coordinate times its bookkeeping parameter**, in that order.
Substitute the three native odd coordinates by the first three auxiliary
coordinates. Expand the native superfield in the auxiliary coordinates.

The coefficient of an auxiliary monomial is a finite sum of native Taylor
coefficients multiplied by exterior bookkeeping monomials. This defines
the map on every auxiliary letter. Extend it to products with the full
Koszul sign when a bookkeeping coefficient passes a native fermion. The
component containing all eight bookkeeping parameters is the required
map on the selected highest-weight cochains. Every target has four of each
dotted index and two of each scalar index.

`polarization.py` computes this substitution without factorial division.
It checks the entire letter action for all **14** first/second/third
auxiliary jets against the pinned native rule. It also checks the native
rule's nilpotence on all **37** native jets of degree at most three and
the **42** auxiliary raising/differential commutators. These checks establish
the executable signs; they alone would not establish multiplicity-space
injectivity.

## Why no selected colour copy is lost

Over characteristic zero, decompose the degree-fourteen cochain functor
under the symmetric group on its Taylor slots. Its colour multiplicities
are unaffected by a substitution in the Taylor coordinate space. On the
fixed Schur label **(4,4,3,3)**, a natural substitution therefore acts as
the identity on every colour multiplicity and the same map on its Taylor
factor. This statement applies separately to the one-third-jet,
two-second-jet, one-second-jet and first-jet cochain functors; it does not
identify their different multiplicities.

It remains to show that the relevant highest-weight component of that
Taylor-factor map is nonzero. This can be checked on one model tensor.
The use of Young row and column relations in this proof is solely an
explicit model for the irreducible Taylor factor. The executable cochain
map remains the coefficient substitution above; no Young operator or
idempotent is applied to an arbitrary cochain.

The auxiliary highest tensor has rows

| Row | Auxiliary indices |
|---|---|
| 1 | 0,1,2,3 |
| 2 | 0,1,2,3 |
| 3 | 0,1,2 |
| 4 | 0,1,2 |

In the unnormalized Young tensor (row supersymmetry after column
superantisymmetry), each auxiliary column contains identical odd indices.
The permutation sign and the odd interchange sign cancel. The column
factor is therefore

\[
4!\,4!\,4!\,2!=27648.
\]

Inspect the coefficient of the native tensor with rows four plus indices,
four minus indices, `(0,1,2)`, `(0,1,2)`, and extract all eight bookkeeping
parameters in their fixed interleaved order. Only the first two auxiliary
rows can permute: a permutation of either lower row would put a wrong
scalar index in a fixed target slot. There are

\[
4!\,4!=576
\]

surviving terms. For each term the two row-permutation signs cancel the
bookkeeping-parameter sorting sign. Moving those eight coefficients past
the eight physical gauginos contributes

\[
(-1)^{0+1+2+3+4+5+6+7}=1.
\]

Thus the substituted coefficient is

\[
27648\times576=15925248.
\]

In the native highest Young tensor, the two repeated odd indices in each
of its first three columns contribute `2!`, and the four identical even
indices in each of its first two rows contribute `4!`. Its same coefficient
is

\[
2!\,2!\,2!\,4!\,4!=4608.
\]

The common Taylor-factor multiple is therefore the nonzero integer

\[
15925248=3456\times4608.
\]

No division by **3456** is performed. Each selected colour multiplicity
is mapped injectively with the actual substitution coefficients. The
native and auxiliary selected multiplicity dimensions already agree by
the existing exact character calculation, so this gives the required
isomorphism once complete native auxiliary bases exist. It does not
construct those bases or settle an incoming rank.

## Current scope

The new exact inventory is

\[
10007=904+9103,
\]

where **904** is the one-third-jet predecessor space and **9103** the
two-second-jet predecessor space. The selected middle and terminal spaces
have dimensions **3720** and **704**. Their complete fresh invariant
bases and complete exact action matrices are still required. This packet
does not close **L-C04**.
