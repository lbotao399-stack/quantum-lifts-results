# Complete primitive quotient: representation reduction and certificates

This document concerns the registered classical native `Sp(4)=USp(8)`
length-eleven parent at dotted-first weight `(1,1,7,2,2)`, and the registered
omega at `(3,3,7,0,0)`. It does not assert a quantum lift or all-order
protection. The defining trace, Taylor conventions, and differential are
those of the frozen native engine. The suspension-sign correction is the
one already recorded in `PARENT_TRANSPORT_CONVENTION_CORRECTION.json`.

## Certificate status

The product argument and both translation-predecessor saturation
arguments below are complete. The exact dimensions are `8+1=9` and
`10+3=13`. The initial expectation `12+1=13` for the second predecessor
was incorrect: the complete twelve-dimensional highest source has
ten-dimensional differential image. The three missing directions are
explicit finite identities with independent stable cohomology images.
The failed transport attempts and the corrected rank are retained in
`descendant_attempts.json`. Independent full native differential,
highest-weight, minor and recipe checks accompany the certificates.
The complete omega quotient, its Casimir value `-37`, the registered
parent, and its exact literal return `72*omega` are separate certificates;
the frozen old-family review is also required for the F-C04 decision.

## 1. Covariant tensors and the native parity convention

Here `V` denotes the existing coordinate superspace with the two even
coordinates `z_plus,z_minus` and three odd coordinates `theta_1,theta_2,
theta_3`. A native positive Taylor letter `(a,b,theta)` has coordinate
degree `a+b+len(theta)` and native parity `1-len(theta)` modulo two.
Thus the coordinate-degree-`d` letter space is the parity shift of the
degree-`d` super-symmetric power of `V`. The diagonal suspension conjugation
is precisely the extra sign already implemented in the registered odd
action; it is not a new field or trace normalization.

At fixed total coordinate degree, all cochains are subquotients of direct
sums of parity-shifted tensor powers of `V`: symmetrize the coordinate
slots within each letter, impose the supercommutation of the letters,
then impose the gauge-invariant trace contractions. Finite-rank ideals,
kernels, images and cohomology are therefore homogeneous polynomial
representations of `GL(2|3)` in that same degree. The degree-`d` Schur
superalgebra is semisimple in characteristic zero. Consequently these
particular modules, including their parity shifts, split into covariant
hook Schur modules; the statement is not one of semisimplicity for all
rational representations of `GL(2|3)`.

One direct reason is super Schur--Weyl duality: the symmetric group algebra
in characteristic zero is semisimple; its centralizer on `V` tensor
powers is a direct product of full matrix superalgebras. The exact theorem
is Hemmer--Kujawa--Nakano, *Representation type of Schur superalgebras*,
[Theorem 1.3.1(a)(i)](https://arxiv.org/pdf/math/0411390).
Covariant characters and their ordinary Schur/Pieri multiplicities are
also described by Berele--Regev,
[doi:10.1016/0001-8708(87)90007-7](https://doi.org/10.1016/0001-8708(87)90007-7).

In particular, taking a full `GL(2|3)` highest-weight space is exact in
this category. This is what permits a finite computation of a multiplicity
complex instead of all individual weight spaces. A parity shift of the
odd differential does not change its rank or any of these multiplicities.

The all-linear-letter chain space has an additional sign twist on its
adjoint permutation slots, since every letter has the global parity
shift. Hence adjoint-slot Young diagrams in the invariant character
calculation must be **transposed** to obtain coordinate Young diagrams.
`primitive_representation_inventory.py` performs that transpose explicitly.
Its coordinate diagrams use the same even-first `gl(2|3)` Casimir
convention as `casimir_omega.py`.

## 2. Which complete covariant module contains omega?

The even highest weight of omega is `(3,3)` for the two even coordinates
and `(7)` for the three odd coordinates. The super Schur branching rule
therefore requires a vertical strip of seven boxes over `(3,3)`.
There are exactly three possibilities, each with multiplicity one:

| Coordinate diagram | Odd-first highest native weight | Sum of box contents | Casimir |
| --- | --- | ---: | ---: |
| `(3,3,1,1,1,1,1,1,1)` | `(0,0,9,2,2)` | `3+0-2-3-4-5-6-7-8=-32` | `-13+2*(-32)=-77` |
| `(4,3,1,1,1,1,1,1)` | `(1,0,8,2,2)` | `6+0-2-3-4-5-6-7=-21` | `-13+2*(-21)=-55` |
| `(4,4,1,1,1,1,1)` | `(1,1,7,2,2)` | `6+2-2-3-4-5-6=-12` | `-13+2*(-12)=-37` |

The native full quadratic Casimir has eigenvalue minus the coordinate
degree plus twice the sum of box contents, because the superdimension
of `V` is `2-3=-1`. The independent raw-superalgebra verification in
`casimir_omega.py` checks every matrix-unit bracket and every commutator
with the native differential on its complete declared letter domain.
Its actual exact class pairing is `-37`, selecting the last row.

In that last module, the odd-first highest weight has the smallest
possible number of even coordinate slots, namely two. At length eleven
and coordinate degree thirteen its physical energy is
`(11+13+2)/2=13`. The energy changes by one half when an odd linear root
replaces a theta coordinate by a z coordinate. The parent has minimal
energy throughout this entire irreducible module. A positive-energy
linear symmetry descendant therefore has zero projection to its
odd-first highest-weight line. This is an irreducible-module statement;
annihilation by the six odd lowering operators on an isolated vector
would not by itself suffice.

These are assertions about the **cohomology class**. The complete omega
cohomology is one-dimensional and its actual Casimir pairing is `-37`.
Thus the class of the raw registered four-operator parent belongs to
this covariant module. A literal cochain representative may still have
components in other modules that are boundaries, and its literal
raising residuals need not be zero polynomials. The exact literal reverse
return is `72*omega`. That return and the complete omega dual suffice to
certify the class and transport its separator. No literal quadratic Casimir projection and
no uncomputed full parent-block census is assumed here.

## 3. All native descendant generators

The positive generators of the native residual `PSU(1,2|3)` consist of six dotted
Poincare supercharges, three undotted Poincare supercharges, and two
spacetime translations, together with compact rotations and Cartan
generators. Their native representatives are, respectively:

| Positive native residual generators | Native action on a Taylor letter | Change of coordinate degree |
| --- | --- | ---: |
| Six dotted supercharges | the six registered `z_direction partial_theta_i` actions, with the fixed suspension signs | `0` |
| Three undotted supercharges | insertion of `theta_i` with coefficient `(-1)^(len(theta)+number_of_existing_entries_below_i)` | `1` |
| Two translations | increase `a` or `b` by one with coefficient `a+1` or `b+1` | `1` |

The first row is the positive-energy odd part of `gl(2|3)`; all compact
even rotations are already included in the same linear algebra. The
remaining five generators are called translations in the coordinate
superspace below. The negative residual generators are the conjugate
special supercharges and special conformal generators. They are
lowering operators, and do not add a new positive descendant image.
For the full generator inventory see Baiguera--Harmark--Lei,
[*The Panorama of Spin Matrix theory*, equations (2.6)--(2.8)](https://arxiv.org/pdf/2211.16519).
The native superfield/relative-Chevalley identification is
Chang--Yin, [equations (2.7)--(2.11), (3.3)--(3.5)](https://arxiv.org/pdf/1305.6314).

These coordinate formulas act on the relative invariant complex, not
only on unconstrained free letters. Temporarily restore the constant
ghost in the full Chevalley complex and use its full differential.
Ordinary differentiation of the generating superfield commutes with
that differential. Removing the constant ghost subtracts its adjoint
gauge action. Differentiation of that subtracted term gives, on every
positive Taylor letter,

```
[Q0, M_z_plus]  = ad(c_z_plus),
[Q0, M_z_minus] = ad(c_z_minus),
{Q0, M_theta_i} = -ad(c_theta_i).
```

On a trace, the graded derivation by `ad(c)` is the trace of the graded
commutator with the entire word, which is zero. On a multitrace it is
zero factor by factor. Thus the nonlinear gauge compensations in this
relative Chevalley presentation vanish in the invariant quotient. They
do not create an additional native descendant channel. The positive-jet
complex already uses the superfield presentation of the classical
letters and relations. Here the residual action is the oscillator
action commuting with the cubic classical charge, as in the cited Spin
Matrix presentation. The claim concerns the pinned relative
holomorphic-jet complex specified by the gate. It does not identify
all interacting composite-operator transformations with these linear
formulas and does not assert an all-order physical
superconformal-charge transport theorem.

`supertranslation_controls.py` checks the displayed inner-action
identities on all 127 letters in its complete rectangular domain.
The independent `translation_controls.py` checks them on all 199 letters
with `a,b<=4`, and also verifies all 24,875 matrix-unit covariance
identities

```
[E_ij, M_k]_graded = delta_jk M_i.
```

The formulas also have a uniform coefficient proof, so these finite
controls do not substitute a finite cutoff for a universal assertion.
They show that the five translations transform as the standard `V`.
All operators preserve letter count. Their derivation property shows
that they preserve the subspace of proper products. The stable-to-finite
specialization is equivariant, so every descendant of a stable class is
again stable after specialization.

The PBW ordering of the residual positive algebra reduces any composite
descendant to linear generators and a last translation. Commuting a
linear generator through a translation only produces another one of
these same five translations. Therefore the two cases just listed,
linear descendants at degree thirteen and one last translation from
degree twelve, exhaust the native descendant image. This argument does
not enlarge the admissible physical algebra to arbitrary formal
coordinate changes.

## 4. The complete degree-twelve translation predecessor inventory

Tensoring with the standard `V` adds one box. To reach
`(4,4,1,1,1,1,1)`, a predecessor must be obtained by removing a removable
corner. There are exactly two:

| Coordinate diagram | Full odd-first highest native weight | Source identity multiplicity, length 11 | Terminal identity multiplicity, length 12 |
| --- | --- | ---: | ---: |
| `(4,3,1,1,1,1,1)` | `(1,0,7,2,2)` | `17` | `9` |
| `(4,4,1,1,1,1)` | `(1,1,6,2,2)` | `12` | `13` |

These are complete character computations, not an Euler-characteristic
inference about cohomology. The native adjoint permutation-character
formula gives the finite invariant multiplicities in each partition.
The stable-minus-Sp4 difference gives the identity multiplicity. At
length twelve all letters are linear. At length eleven there is exactly
one quadratic letter and ten linear letters: branch off its one
adjoint slot, transpose the ten linear slots, then multiply the
coordinate Schur function by the two-box symmetric function. The script
performs the full partition sum with exact rational arithmetic and
retains the values above.

For either row consider the short exact sequence of complexes

```
0 -> finite trace identities -> stable trace complex -> Sp4 trace complex -> 0.
```

At length twelve and coordinate degree twelve the differential is zero,
since every letter is linear. The fortuitous part of length-eleven
cohomology is the kernel of

```
terminal identities / Q0(source identities) -> stable length-twelve cohomology.
```

Thus surjectivity of `Q0` onto all terminal identities is neither required
nor expected. A complete certificate consists of enough independent
identity differentials and complementary identities with stable
nonzero cohomology images.

### First predecessor: eight plus one

`descendant_relations.py` lowers one even coordinate of already certified
degree-thirteen finite identities, applies the four registered odd
operators, and takes the exact common kernel of all nine raising
operators. Lowering a Taylor label and setting a resulting bare ghost
to zero is a linear substitution of adjoint matrices and therefore
preserves every finite identity. No commutation of this lowering map
with `Q0` is assumed or needed. The constructed highest rows have eight
independent exact native `Q0` images, certified by a nonzero modular
minor retained with its actual coordinate words.

`translation_stable_witness.py` constructs one more terminal identity:
the rank-eight Pfaffian on ten fundamental indices multiplied by a
distinguished sixth pair trace. Its full nine-raising kernel is taken
in the 48-dimensional decorated pair domain; its rank is 47. The actual
highest native polynomial has 1,414 terms and vanishing differential.
Its literal Cartan specialization at symplectic rank six, seed 12461,
is `-4339200`. Any stable `Q0` boundary vanishes on supercommuting Cartan
matrices, because every native generating-letter differential is a
graded commutator. Therefore this identity is independent of all eight
boundaries even in stable cohomology. The dimension equality is

```
8 identity differentials + 1 stable-detected identity = 9 terminal identities.
```

This proves zero fortuitous predecessor multiplicity in the first row.

### Second predecessor: ten plus three

`minimal_relation_witness.py` enumerates all 32 six-pair trace monomials
in weight `(1,1,6,2,2)`. The complete nine-raising equations have rank
31. Applying the five-pair Pfaffian to each choice of five out of the
six factors gives a 7,974-term terminal identity. Its highest and `Q0`
residuals vanish exactly. Its coefficient at the saved six-trace word
is `-6`. Every length-eleven cochain has at most five nonzero traces,
and `Q0` preserves trace count, so this coefficient annihilates every
stable boundary. This is an exact stable separator.

The direct construction in `pfaffian_source_relations.py` applies the universal rank-eight
Pfaffian to ten adjoint inputs and replaces a fresh input by a graded
Lie commutator of two genuine native letters. The result is an honest
length-eleven, coordinate-degree-twelve finite identity. It includes
all declared quadratic-letter contents, takes all nine raising kernels
exactly, and retains the complete source recipes and image minor. The
2,274 substitutions give 1,524 independent source-weight rows. The exact
successive kernel dimensions are

```
1524 -> 952 -> 203 -> 109 -> 67 -> 67 -> 12 -> 12 -> 12 -> 12.
```

All nine equations were also rechecked on every final polynomial.
The actual differential image has rank ten. Its decisive exact minor
has determinant `2548039680`, with residue `32036` modulo `1000003`.
The independent checker reconstructs all ten complete images with a
separately written Taylor splitter and all nine highest equations with
independently defined supermatrix units. A second independent checker
replays every sequential linear combination from the 1,524 source rows,
including each primitive-integer gcd, and obtains all twelve exported
highest polynomials exactly.

The remaining two stable directions are constructed by
`cubic_relation_witness.py`. The fully graded-symmetric product of three
symplectic adjoints is again a symplectic adjoint: transposition reverses
the three factors, the three adjoint signs give minus one, and the
graded symmetrization absorbs the reversal Koszul sign. Replace a fresh
input in the five-pair Pfaffian by this cubic. The result is an honest
length-twelve finite identity with at most five traces. Before expansion,
take the full nine-raising kernel in the decorated domain of four pair
traces, one distinguished single letter, and one graded-symmetric triple.
The domain dimension is 455 and the equation rank is 452. The second
and third resulting highest polynomials have 20,054 and 20,008 terms;
all their literal raising and differential residuals vanish.

Use the saved six-trace coefficient, then the two literal rank-six
Cartan evaluations at seeds `56311` and `56321`. On the six-trace
identity and these two cubic identities, respectively, the full pairing
matrix is

| Functional | Six-trace identity | Cubic row 1 | Cubic row 2 |
| --- | ---: | ---: | ---: |
| Six-trace coordinate | `-6` | `0` | `0` |
| Cartan seed 56311 | `7747159296` | `-3593045760` | `-2500599168` |
| Cartan seed 56321 | `65746944` | `-41001984` | `-38403072` |

Its exact determinant is `-212726807662952448`. The first functional
kills all stable boundaries by trace count; the other two kill every
stable boundary because all generating-letter differentials are graded
commutators. The nonzero integer determinant proves three independent
stable images. No assertion that the full finite supercommuting-matrix
scheme is its Cartan quotient is used. The exact saturation is

```
10 identity differentials + 3 stable-detected identities = 13 terminal identities.
```

The same equality forces the rational image rank to be exactly ten,
so a possible modular rank drop cannot affect the conclusion. It proves
zero fortuitous predecessor multiplicity in the second row. Together
the two rows exclude **all five** translations, including the three
odd superspace translations.

## 5. All admissible proper products

Every nonconstant gauge-invariant factor has length at least two:
the trace of one symplectic adjoint matrix is zero. In a proper product
of total length eleven, every factor has length at most nine. Regrouping
a product of more than two factors into a binary product preserves this
bound and exhausts every factorization.

There are no Sp4 trace identities through length nine, for any parity
alphabet or coordinate degree. The complete adjoint permutation
characters at ranks four and five agree on every cycle type of each
length one through nine, as checked by
`primitive_representation_inventory.py`. Since rank-five-to-rank-four
specialization is onto, equality of every permutation character means
its kernel is zero, including every Schur and every parity projection.
The same stable statement also follows from the first symplectic
fundamental-index Pfaffian relation at ten adjoint inputs.

For a factor of length at most eight, finite closure therefore implies
stable closure: its outgoing differential has length at most nine and
lies in a zero identity space. Every factorization except `2+9` has
only such factors. Products of their stable closed lifts are stable.

For `2+9`, the length-two factor has coordinate degree at least two,
so the length-nine factor has degree at most eleven. Its possible
degrees are precisely nine, ten, and eleven.

* Degree nine: no length-ten target of this degree exists, so closure
  is stable term by term.
* Degree ten: the terminal first-identity module is
  `Sym^5(Lambda^2 V)`. Its projection to five pair traces is an
  isomorphism. Thus it injects into stable cohomology and gives no
  fortuitous length-nine class.
* Degree eleven: the other factor necessarily has degree two. Its
  entire chain space is the pair-trace module `Lambda^2 V`. The vertical
  two-box Pieri rule shows that only the three diagrams below can
  contribute to the desired parent diagram. All three have zero
  length-nine Sp4 cohomology by the previously certified complete
  `(3,3,5,0,0)` block.

For the degree-ten assertion, the first identity is the Pfaffian on
ten fundamental indices of an eight-dimensional symplectic space.
Contracting with ten symmetric adjoint tensors and a fixed matching
gives a relation with leading product of five pair traces. Among all
945 perfect matchings, only the matching equal to the fixed matching
gives five traces; its coefficient in the original defining trace is
one. Every other matching gives at most four traces. Polarization is
natural for even and odd inputs, with the ordinary Koszul signs.
The complete character difference consists of exactly the seven
adjoint-slot diagrams with even row lengths,

```
(10), (8,2), (6,4), (6,2,2), (4,4,2), (4,2,2,2), (2,2,2,2,2),
```

each once; their multilinear dimensions sum to 945. After the native
parity transpose these are exactly `Sym^5(Lambda^2 V)`. The explicit
leading projection is injective and the complete character supplies
the matching dimension, so there are no further first identities with
zero leading projection. Every incoming boundary has source length
nine and hence at most four nonzero traces. `Q0` preserves trace count.
The five-trace projection consequently kills every boundary and
detects every nonzero identity in this module. This proves the claimed
stable injection without a conjecture about the stable cohomology ring.

For completeness, the coefficient rule in `minimal_relation_witness.py`
is the literal contraction rule. Write each adjoint as the product of
the inverse symplectic form and a symmetric two-index tensor. Superpose
a Pfaffian matching with the fixed matching, follow the alternating
cycles, and write the corresponding trace in that traversal order.
The sign is the Pfaffian matching sign, times one minus sign for each
symplectic edge traversed against its ordered orientation, times
`(-1)^5` from eliminating the five fixed inverse-form contractions.
Reordering odd adjoint coefficients into that traversal order contributes
the ordinary Koszul sign. This gives exactly the routine's `cycles`
and integer coefficient for every one of the 945 terms. The fixed
matching has coefficient one. The same contraction is valid for
arbitrary homogeneous adjoint inputs. Replacing a fresh input by
`XY-(-1)^(parity(X)*parity(Y))*YX` preserves its adjoint transformation
law and gives the length-eleven source identities used above. The
placeholder is a distinct formal input and is eliminated before any
native differential or highest-weight operation is applied.

For degree eleven the complete possible factor diagrams are

```
(3,3,1,1,1,1,1), (4,3,1,1,1,1), (4,4,1,1,1).
```

They are exactly the diagrams containing even highest weight
`z=(3,3), theta=(5,0,0)`, each once. The complete old rank-four block
has

```
dim C9 = 2870,
rank incoming = 1672,
rank outgoing = 1198,
dim H9 = 2870 - 1672 - 1198 = 0.
```

The full character/rank proof and nonzero determinant are retained in
`../fortuitous_duals_20261123/rank_persistence/README.md` and its replayable
certificates. Semisimplicity makes the absence of this even highest
weight equivalent to the absence of each of the three full covariant
modules. Other length-nine classes cannot contribute to the parent
diagram by the complete Pieri list above.

It follows that the projection of every proper product to the parent
diagram is stable. A fortuitous separating functional annihilates their
entire joint linear span; separate tests on selected products are not
being used as a substitute for completeness.

## 6. Joint quotient and previous families

The omega quotient, `-37` Casimir pairing, exact `72*omega` parent return,
and both predecessor saturation certificates show that every proper
product and positive descendant in the target highest module lies in
the stable specialization image. The parent is fortuitous by its exact
return to omega.

The separating functional must be defined on the **entire** parent
weight space. The saved 55-word omega outgoing detector is certified on
the complete even-highest omega block, so applying it directly after
four reverse odd operators to an arbitrary parent vector would omit
this domain condition. Insert the dotted `SL2` singlet projection first.
After the four reverse operators the native weight is `(3,3,7,0,0)`.
The flavour-highest equations are automatic because the last two
flavour counts are zero. Its total dotted degree is six; at dotted
weight zero the allowed spins are `0,1,2,3`. In the existing
`casimir_omega.unit` index convention, `E10 E01` consequently has
eigenvalues `0,2,6,12`. The exact singlet projector is

```
(1 - E10 E01/2)(1 - E10 E01/6)(1 - E10 E01/12)
= [144 - 108(E10 E01) + 20(E10 E01)^2 - (E10 E01)^3]/144.
```

Thus the complete parent functional is the following explicit sequence:
apply the four registered reverse odd operators, apply this singlet
projection, apply `Q0`, and pair with the complete 55-word outgoing
detector. The projection commutes with `Q0` and preserves finite trace
ideals. Every exact parent cochain is therefore killed by nilpotence;
every parent finite identity is sent to an omega highest finite identity
whose differential is killed by the complete omega detector. Every
stable closed parent is also killed. These statements give a
well-defined functional on the full finite parent cohomology.

The four reverse operators and singlet projector lie in the enveloping
algebra of the coordinate `gl(2|3)`, and `Q0` is equivariant. They preserve
the covariant irreducible summands of cohomology. The complete even-highest
omega cohomology is one-dimensional and has Casimir `-37`, so every
other irreducible module contributes zero to this functional. In its
one surviving module, the complete product and descendant arguments
above place the entire excluded span in the stable image. On the
registered candidate the reverse operation is literally `72*omega`,
the singlet projector fixes omega, and the detector's original pairing
is one. The full parent pairing is consequently exactly `72`.

This single functional separates the candidate from the **joint**
product-and-descendant span throughout the native parent sector, not
merely from individual products or from a chosen highest representative.

Previously accepted families are an additional quotient, not a synonym
for products or descendants. Their frozen public/inventory review and
permitted family identifications are recorded separately in
`novelty_review.json`. Neither representation theory nor the numerical
rank change automatically establishes novelty. Any identification in
that review prevents the new-seed claim even if all calculations here
succeed.

## Reproduction and independence

The construction scripts save complete canonical trace polynomials,
full highest-equation recipes, exact `Q0` images, actual minor rows and
columns, and integer nonzero determinants modulo 1000003. A nonzero
modular minor is a rigorous lower bound on rational rank; the exact
character dimensions and explicit complementary stable detectors give
the upper bounds. Exact zero checks are performed over the integers or
rationals; a modular zero is never used as a zero proof.

The source transport route retains hashes of every independently
bounded-CRT-certified input identity. The direct Pfaffian route retains
every fresh-placeholder commutator recipe and needs no random vanishing
test for finite closure. Literal integer matrix controls in the stable
witness constructors are additional implementation checks. The
constant-ghost and tensor-category arguments above are uniform proofs,
with separately written exact generator controls.

The independent cubic audit additionally reconstructs all 103 active
decorated-domain contributions using a separate cubic substitution,
accumulation and gcd calculation; both final gcd values are one. It
reproduces every coefficient of the two exported polynomials, every
highest and differential residual, and the complete stable separator
matrix. A literal non-Abelian `Sp4` matrix control gives zero for both
full polynomials, while a deliberate single-monomial corruption gives
`-10655744`. The universal Pfaffian identity supplies the exact finite
proof; these matrix controls independently check its native implementation.

Portable commands, all source and artifact hashes, the exact saturation
matrices and the independent receipts are in
[`descendant_certificates/README.md`](descendant_certificates/README.md)
and its `MANIFEST.json`.
