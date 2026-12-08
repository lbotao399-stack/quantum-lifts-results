# Review of the complete descendant test

This is a mathematical review of the method used by the Sp(4) continuation.
It does not replace the independent coefficient checks of the parent, its
lowering identities, the product census or the frozen novelty comparison.
Its conclusion is conditional on all of those exact certificates passing.

The native letter `(a,b,theta)` and `Q0` are unchanged. The flavour set `theta`
is ordered; its cardinality is the existing component degree. The symbols for
flavour raising/lowering, translations, conformal transformations and odd
actions have their meanings in the continuation scripts and the pinned native
complex. No new operator normalization is introduced here.

## 1. The positive form is already fixed

The [existing physical metric specification](../physical_block_20261124/README.md)
gives the native radial one-letter norm

\[
\frac{(a+b+|\theta|-1)!}{a!b!},
\qquad a+b+|\theta|\geq1.
\]

Compact colour generators have a positive Hermitian covariance. The symmetric
Fock space for even letters and exterior Fock space for odd letters therefore
have a positive inner product. Restriction to gauge-invariant polynomials stays
positive; the null vectors of their formal trace presentation are precisely the
finite-colour polynomial identities. Thus the quotient by the full finite trace
ideal has a positive form. This is an existence argument for that form, and
does not claim that a large Gram matrix has been computed.

The adjoints in the continuation follow directly from factorial ratios. For
conformal lowering in the plus direction the equality is

\[
(a+b+|\theta|-1)
\frac{(a+b+|\theta|-2)!}{(a-1)!b!}
=a\frac{(a+b+|\theta|-1)!}{a!b!}.
\]

For `theta_i partial_z_plus`, insertion increases the flavour degree by one and
decreases `a` by one. Its target/source norm ratio is `a`. The reverse action
has coefficient `a` and the opposite suspended Grassmann sign, so its radial
adjoint is **minus** `z_plus partial_theta_i`. For odd annihilation, removing a
flavour changes the factorial in the numerator by a factor
`a+b+|theta|-1`; insertion has the opposite suspended sign. Thus its adjoint is
minus the corresponding odd creation action. These signs cannot be dropped,
although a nonzero overall sign does not change an image or kernel.

The compact flavour generators are mutual adjoints; so are dotted raising and
lowering. The minus-direction factorial equality is obtained by exchanging the
already existing `a,b` slots.

## 2. All lowering generators are included

The residual positive-energy algebra on the one-sixteenth-BPS letters is
`psu(1,2|3)`, with the central BPS generator acting trivially. Its complete
noncompact lowering list has two conformal generators and nine odd generators.
Appendix A, equation (A.9), of
[Bianchi--Dolan--Heslop--Osborn, hep-th/0609179v1](https://arxiv.org/pdf/hep-th/0609179v1)
lists the residual generators. Equation (5.28) independently displays the two
translation directions and the `3+6` odd descendant directions. Relabelling the
distinguished supersymmetry index to the repository convention changes none of
these counts.

The literal native list checked here is:

| Lowering type | Number | Native letter change | Coefficient before the word derivation sign |
|---|---:|---|---|
| Conformal | 2 | Decrease one dotted exponent | `a+b+|theta|-1` |
| Odd annihilation | 3 | Remove flavour `i` | `(a+b+|theta|-1)*(-1)^(|theta|+removal_position)` |
| Odd linear | 6 | Decrease one dotted exponent and insert flavour `i` | `(-1)^(|theta|+insertion_position)` |

An impossible removal/insertion is zero. Degree-one annihilations also vanish,
so the excluded constant ghost is never introduced. Each odd action has the
usual graded derivation sign from preceding native letters.

There is also a direct occupation-number check of completeness. A native letter
has bosonic occupation numbers
`(a+b+|theta|-1,a,b)` and the three fermionic occupations specified by `theta`.
They obey

```text
(a+b+|theta|-1) - a - b - |theta| = -1.
```

The two conformal actions annihilate the first boson and one dotted boson.
Three odd actions annihilate the first boson and one flavour fermion. The other
six exchange a dotted boson for a flavour fermion. Their adjoints are the two
translations, three odd creations and six opposite exchanges. Together with
the compact flavour/dotted generators and Cartan generators, these exhaust the
bilinears preserving the displayed occupation constraint. The norm follows
from the existing divided Taylor factorials; no basis rescaling is made.

Checking only the six odd linear actions would miss three odd annihilators and
both conformal generators. The compact highest-weight conditions are required
in addition to the eleven noncompact lowering conditions.

## 3. The operators act on cohomology and its stable subspace

The native free-tensor calculation gives zero graded Q0 commutator for the
lowering generators and the six opposite odd linear actions. For the creation
actions it gives

```text
[Q0, translation_alpha] = inner gauge action of lambda_alpha,
{Q0, odd_creation_i}    = minus the inner gauge action of phi_i.
```

An inner graded commutator has zero trace, and its derivation on a product of
invariant traces is zero. All the operators and all their radial adjoints
therefore commute or anticommute with Q0 on the full invariant complex. The
finite-colour ideal is preserved because each is a literal derivation of the
matrix coefficients.

Taking the adjoint of the commutation equation for an adjoint generator shows
that the original generator also commutes or anticommutes with the radial
adjoint of Q0. Consequently the operators preserve the harmonic realization
of classical cohomology. This use of a harmonic realization is a mathematical
proof of a quotient statement; it does not discard any cochain direction or
assert a new all-order physical state.

The formulas are independent of gauge rank. Evaluation of the universal trace
complex intertwines them and their adjoints with the finite-colour actions.
The image of universal cohomology is therefore an invariant subspace under
every generator and its adjoint. Its orthogonal complement realizes exactly
the quotient by stable classes. Orthogonal projection onto this complement
commutes with every residual generator.

For a lowering component, an exact certificate

```text
Q0(lowered parent - eta) = 0,
eta = a rational linear combination of explicit finite Pfaffian identities
```

proves that the component lies in the image of universal cohomology. The full
space of possible identity preimages need not be sampled completely: one
explicit exact preimage suffices for this zero statement. Conversely, an
unsuccessful search cannot prove nonvanishing and cannot complete the test.

## 4. Five compact highest components exhaust eleven actions

The parent has compact flavour highest weight `(7,2,2)` and dotted spin zero.
Its flavour dimension is `6*1*7/2=21`. The six odd linear lowerers transform as
a flavour fundamental times a dotted doublet. Their flavour decomposition is

```text
(7,2,2) tensor fundamental = (8,2,2) + (7,3,2),
21*3 = 28+35.
```

The three odd annihilators transform as a flavour antifundamental:

```text
(7,2,2) tensor antifundamental = (7,2,1) + (6,2,2),
21*3 = 48+15.
```

The two conformal lowerers give one dotted doublet of the unchanged flavour
type. There are therefore exactly five highest components, with no compact
multiplicity omitted. The continuation constructs them from the literal
eleven actions with its explicit coefficients `-1/6`, `1/7`, `-1/7` and verifies
every compact raising equation. Once each of these five highest components is
stable, equivariance implies the same for all eleven actions on every compact
partner of the parent.

## 5. The joint product-and-descendant quotient

Being outside the product span and outside the descendant span separately
would not prove independence from their sum. The following invariant-subspace
argument is needed.

All residual generators and their adjoints are graded derivations. Therefore
the span of **all** proper products of cohomology classes is invariant under
them. Add the stable subspace and take its orthogonal complement in classical
cohomology. The resulting space realizes the joint quotient by stable classes
and proper products, and every generator still has the stated adjoint there.
If an old accepted family is present, its complete invariant multiplet span
must be added as well; a finite list of selected representatives is insufficient.

The exact nonzero reverse-return pairing proves that the parent remains
nonzero modulo stable classes and all proper products: four odd derivations
carry every proper product into the complete proper-product span in the omega
sector, while the full omega dual annihilates that span and pairs `72` with the
returned parent. Old-family independence requires the separate frozen
inventory/equivalence review.

After the five lowering certificates pass, the image of the parent in this
quotient is annihilated by every noncompact lowerer and every compact raising
generator. Its inner product with the image of any adjoint raising generator
is zero. Every nonempty descendant word ends in such an image after using the
triangular decomposition; compact reordering only takes linear combinations
of the same generators. Thus the parent is orthogonal to the entire descendant
span in the quotient. Positivity and its nonzero norm prohibit it from lying in
that span. This proves independence from the **joint** span, rather than two
separate nonmembership statements.

## Review boundary

The argument establishes a sufficient exact classical primitive test. It
requires the complete finite quotient and nonzero dual, exact parent transport,
the complete product census, the full native module/adjoint identities, all five
lowering-component decisions and the old-family comparison. Missing any one
leaves the primitive gate open. It gives no quantum-lift, perturbative all-order,
instanton, physical anomalous-dimension or resource-benchmark conclusion.
