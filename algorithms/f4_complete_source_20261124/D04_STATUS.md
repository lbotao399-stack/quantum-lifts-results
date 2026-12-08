# Seventh-power second map: open

The complete source and first-correction counts are

```text
217297 -> 62866 -> 8553
23895 - 2959 = 20936 homogeneous first corrections.
```

The first-page target pairing is `-194893931232000`. Its complete rational
Ward replay checked all 2704 ordered scalar inputs, 1378 symmetric scalar
columns, 1117 differentiated-scalar components and 18948 mixed-ghost
components. Of the differentiated-scalar equations, 1074 have nonzero terms
that cancel exactly. The 68 homogeneous coefficients are retained.

The intermediate classical map has full terminal rank 2959. The freshly
rebuilt order-68 homogeneous matrix has determinants

| Prime | Determinant |
|---:|---:|
| 1009 | 909 |
| 1013 | 962 |
| 1000003 | 176568 |

Thus every classical second-source cycle admits a first correction, and all
20936 homogeneous first corrections remain free.

The public scalar Ward reduction has exact character counts

```text
129428650 - 40998203 = 88430447
641 + 1614 + 1387 = 3642
3642 - 1 = 3641.
```

The scalar quotient has 35 distinct irreducible colour types. Every type and
its complete invariant-tensor multiplicities in the three dotted channels are
listed in `seventh_ward_complete_inventory.json`. This is a character
inventory. It is not an explicit native basis for those multiplicity spaces.
The replay uses the recorded 54 scalar-weight rank saturations; those large
native matrices were not regenerated here.

The remaining differentiated-scalar colour shapes are `(3,2,1)` and
`(2,2,1,1)`, of unreduced dimensions 438534720 and 223835430. The
`(2,2,2)` summand is the scalar part of a total derivative; its unreduced
dimension is 129428650. These large numbers are colour-module dimensions
before the full bracket and invariance conditions, not dimensions of physical
cohomology.

The complete unresolved calculation is to impose every mixed-ghost equation
and both remaining differentiated-scalar types on the full Ward extension,
including all invariant multiplicities and homogeneous corrections. It must
test the full intersection with the scalar-bracket image. The previously
tested Albert-word families cannot replace this system.

No nonzero or zero full second-map coefficient is certified here. D04 remains
open; the first-page and intermediate calculations are its verified inputs.

## Five undifferentiated scalar spectators

Mark the differentiated scalar in the six-scalar flavour singlet. The other five
slots have Young shape $(2,2,1)$. The classical split of a matter fermion
inserts the bracket of two scalar colours. In each of the 32 dominant
four-adjoint weights, the computed image rank plus the rank of explicit
rational kernel vectors exhausts the input dimension. For example, at weight
zero and flavour degree $(2,2,1)$ the equality is $80788+5324=86112$.
The kernel vectors are classical boundaries and multiples of the closed
bilinear. Both lower bounds come from elimination modulo 1000003.

Alternating the four flavour-weight image dimensions in the order
$(2,2,1),(3,2,0),(3,1,1),(4,1,0)$ extracts the highest flavour weight
$(2,2,1)$. Across all colour weights this gives

$$
14262508-3653130-8521760+1288430=3376048.
$$

The hook formula gives $15226900$ scalar colours. The quotient has dimension
$15226900-3376048=11850852$. Its 22 irreducible summands each occur once.
An independent calculation applies row symmetrization and column
antisymmetrization directly to the integral bracket with three spectators.
Its nonzero minors attain the rational rank on every weight. At weight zero
the direct rank is $80788-20826-48272+7334=19024$.
[All weight blocks](data/seventh-spectators/bracket-blocks.json) ·
[Independent Young projections](data/seventh-spectators/young-ranks.json)

Restoring the distinguished adjoint gives $52\cdot11850852=616244304$
colours. Pair with the four-ghost harmonic of Dynkin label $(0,0,2,1)$ and
each five-ghost harmonic. Erasing the scalar mark sends a spectator bracket
to a six-scalar bracket. Erasing the total derivative of a six-scalar tensor
gives six copies of that tensor. The image of the total derivative therefore
surjects onto the full unmarked six-scalar quotient, including each indicated
invariant multiplicity.

| Five-ghost Dynkin label | Before spectator brackets | After spectator brackets | Total derivatives, at least | Remaining rows, at most |
|---|---:|---:|---:|---:|
| $(0,0,3,0)$ | 24731 | 11270 | 1202 | 10068 |
| $(0,1,0,3)$ | 37532 | 17057 | 1803 | 15254 |

The two bounds count differentiated-scalar rows before the remaining Ward
equations. The incoming second differential still requires the actual
intersection of their image with the prescribed scalar-bracket image.
[Complete colour character](data/seventh-spectators/character.json)

From this directory use the [pinned native checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164)
as `production` and a writable directory as `scratch`.

~~~sh
native="$production/algorithms/dual_singlets_20261118/f4/j36_source/first_page"
c++ -std=c++17 -O3 "$native/sparse_rank.cpp" -o "$scratch/rank"
c++ -std=c++17 -O3 seventh_young_rows.cpp -o "$scratch/young"
python -B seventh_spectators.py --repository "$production" --solver "$scratch/rank" --out "$scratch/weights"
python -B seventh_spectator_review.py --repository "$production" --producer "$scratch/young" \
  --ranker "$scratch/rank" --out "$scratch/young.json"
python -B seventh_spectator_character.py --repository "$production" --blocks "$scratch/weights" \
  --direct "$scratch/young.json" --out "$scratch/character.json"
cmp "$scratch/young.json" data/seventh-spectators/young-ranks.json
cmp "$scratch/character.json" data/seventh-spectators/character.json
~~~

## Mixed-ghost equations on four scalar colour types

After the scalar-bracket equations there are 3642 homogeneous coefficients.
For each scalar colour representation, the two five-ghost factors range over
the same two highest-weight modules $(0,1,0,3)$ and $(0,0,3,0)$.
Identical factors contribute their symmetric square and distinct factors
contribute their tensor product. The following ranks hold over the rationals.

| Scalar Dynkin label | Copies in six-scalar quotient | Coefficients per copy | Mixed rank per copy | Free per copy |
|---|---:|---:|---:|---:|
| $(0,0,0,0)$ | 1 | 2 | 1 | 1 |
| $(0,0,0,2)$ | 1 | 9 | 8 | 1 |
| $(2,0,0,0)$ | 1 | 11 | 10 | 1 |
| $(0,0,2,0)$ | 2 | 40 | 38 | 2 |

The first three scalar representations are the eigenspaces of the quadratic
Casimir on the symmetric square of the adjoint, of eigenvalues $0,26,40$
in the native metric. The fourth is the kernel of the bracket contraction in
the third exterior power. Fix the highest vector in the first five-ghost
factor and the lowest in the other. The remaining scalar tensor has weight
equal to the difference of their highest weights. The simple-root raising
and lowering equations determine its allowed coefficients. For identical
ghost factors the longest Weyl element implements their exchange. The
computed seed dimensions agree with the Weyl-character multiplicities in
each of the three ghost channels.

The mixed bracket inserts one ghost of each dotted species. Its transpose
therefore has two four-ghost factors and one open adjoint slot. Contraction
within either four-ghost factor commutes with the mixed contraction, so only
the four-ghost harmonics enter. Each is the irreducible $(0,0,2,1)$. Take the
highest vector in the first and the lowest in the second, and run over all 52
adjoint colours. This tests the entire mixed equation. Indeed, diagonal
raising generates the second factor from its lowest vector while fixing the
highest vector in the first. Diagonal lowering then generates the first
factor by induction on the lowering degree, since its action on the second
factor is already in the span.

The rational calculation implements the adjoint action on scalar tensors.
The check transfers it onto individual dual coordinates, reconstructs the
mixed bracket from the native metric and structure constants, and compares
every allowed entry modulo 1009. For each block the certified minor and
the displayed rational kernel exhaust its coefficient space. The two tests
share the native Casimir identity. The four minor determinants modulo 1009 are
$243,629,823,702$ in table order. In the singlet the native norms $-2,4$
give $(-2\cdot741,4\cdot748)=-2(741,-1496)$, recovering the original
Ward line in the exported coordinates. [Exact matrices and kernel generators for
the symmetric square](data/seventh-mixed/square.json.gz) · [Third exterior
harmonic](data/seventh-mixed/harmonic-three.json.gz) · [Symmetric-square
minors](data/seventh-mixed/square-review.json) · [Exterior
minors](data/seventh-mixed/harmonic-three-review.json)

The scalar quotient contains two independent copies of the fourth type.
Thus the upper bound on the remaining homogeneous coefficients is

$$
3642-1-8-10-2\cdot38=3547.
$$

The other scalar colour types and the inhomogeneous differentiated-scalar
equations still enter the $d_2$ decision at $S^7$.

~~~sh
for scalar in square harmonic-three
do
  python -B seventh_mixed_square.py --repository "$production" --scalar "$scalar" --out "$scratch/$scalar.json"
  python -B seventh_mixed_dual.py --repository "$production" --packet "$scratch/$scalar.json" --out "$scratch/$scalar-review.json"
  cmp "$scratch/$scalar-review.json" "data/seventh-mixed/$scalar-review.json"
done
~~~

## Symmetric powers of the 26-dimensional colour representation

The highest Dynkin label of the native 26-dimensional module is $(0,0,0,1)$.
In its symmetric power of degree $k$, the highest vector to the power $k$
spans the top weight $(0,0,0,k)$. Its Casimir eigenvalue in the native metric
is $k(k+11)$. For any lower dominant highest weight the difference of Casimir
eigenvalues is the inner product of the weight difference with the sum of
the two weights and twice the Weyl vector. The first argument is a nonzero
sum of positive roots and the second is strictly dominant. Thus this
eigenvalue selects precisely one irreducible copy.

| Scalar Dynkin label | Casimir | Ghost-channel multiplicities in character-inventory order | Mixed rank | Rational nullity | Minor modulo 1009 |
|---|---:|---|---:|---:|---:|
| $(0,0,0,3)$ | 42 | $4,3,7$ | 13 | 1 | 507 |
| $(0,0,0,4)$ | 60 | $6,6,12$ | 23 | 1 | 51 |

The 52 matrices satisfy all $52\cdot51/2=1326$ native bracket identities.
The simple-root intertwining equations on the minimal module determine the
longest Weyl representative up to a scalar. Its square is the identity and
preservation of the invariant cubic fixes its sign. The independent
calculation instead multiplies simple-root exponentials and fixes the torus
factor on the native adjoint. On each integral extremal vector it tests the
simple-root strings, the normally ordered Casimir and the identical-ghost
exchange. The independent seed ranks equal the three character multiplicities
in each row.

For the cubic row, all $1512\cdot14=21168$ possible matrix entries agree with
the transposed bracket calculation modulo 1009. For the quartic row, all
$7380\cdot24=177120$ agree. The nonzero minors give rational rank lower
bounds. Multiplication of the full integer numerator matrices by the
respective primitive kernel vectors gives zero in every coordinate.
Each scalar representation occurs once in the six-scalar quotient, so the
remaining homogeneous dimension is at most

$$
3547-13-23=3511.
$$

[Cubic matrix](data/seventh-mixed/minimal-cube.json.gz) ·
[Cubic rank and seed checks](data/seventh-mixed/minimal-cube-review.json) ·
[Quartic matrix](data/seventh-mixed/minimal-fourth.json.gz) ·
[Quartic rank and seed checks](data/seventh-mixed/minimal-fourth-review.json)

Use the same pinned production checkout as above. Obtain the minimal matrices
from [their immutable source](https://github.com/lbotao399-stack/quantum-lifts-results/blob/d7f5f88bc17ba457654cc00d00fc412c778e4064/algorithms/f4_resume_20261204/native26.json.gz).

~~~sh
for scalar in minimal-cube minimal-fourth
do
  python -B seventh_mixed_square.py --repository "$production" --minimal "$minimal" \
    --scalar "$scalar" --out "$scratch/$scalar.json"
  gzip -dc "data/seventh-mixed/$scalar.json.gz" | cmp - "$scratch/$scalar.json"
  python -B seventh_mixed_dual.py --repository "$production" --minimal "$minimal" \
    --packet "$scratch/$scalar.json" --out "$scratch/$scalar-review.json"
  cmp "data/seventh-mixed/$scalar-review.json" "$scratch/$scalar-review.json"
done
~~~

## A differentiated-scalar constraint on the singlet

The six-scalar quotient has $4-3=1$ gauge singlet. Evaluate a scalar polynomial on three commuting native Cartan colours $0,1,2$ after projecting it to gauge invariants. This functional kills every scalar bracket. On the flavour singlet $\det(\kappa(\gamma^I,\gamma^J))_{I,J=1}^3$, where $\kappa$ is the native colour metric and $I,J$ label scalar flavours, its value is

$$
\det\begin{pmatrix}4&-2&0\\-2&4&-2\\0&-2&2\end{pmatrix}=8 .
$$

The mixed-ghost equations leave the invariant five-plus, five-minus ghost pairing with weights $(741,748)$. Its value on the spin singlet $S^5$ is $5!(741\cdot952952+748\cdot629356)=141227486400$. The three ghost-bracket relations are closed under dotted spin rotations. Spin-singlet projection therefore lands on the same one-dimensional mixed-kernel line and preserves its nonzero value on $S^5$. The product of these scalar and ghost functionals solves the homogeneous scalar, pure-ghost, mixed-ghost and spin equations.

In the first five-ghost harmonic the native highest exterior word is $(19,29,45,46,47)$ and the lowest is $(9,11,12,18,42)$. Use the four-plus word $(29,45,46,47)$ and the full lowest five-minus word. Weight conservation admits only colour 19 in the ghost produced by the differentiated-scalar split. Inserting it gives the extremal pairing $(-2)741=-1482$. Its metric dual is minus colour 42.

Differentiate the Gram determinant once in the plus direction. Act by colour 19 on its marked scalar alone. The classical split brackets that marked occurrence with the new plus ghost, so the scalar calculation applies adjoint actions 42 and 19 to the same occurrence. There are six choices of the mark. After projection to scalar gauge invariants, the two open adjoint colours give a multiple of the invariant metric. Contracting them with the inverse metric gives the native Casimir 18 on one marked adjoint. Since the adjoint dimension is 52 and the metric on $(42,19)$ equals $-1$, the scalar evaluation and squared Ward component are

$$
6\cdot8\cdot\frac{18}{52}(-1)=-\frac{216}{13},
\qquad
\left((-1482)(-1)\left(-\frac{216}{13}\right)\right)^2
=24624^2=606341376 .
$$

The test has one marked scalar, five undifferentiated scalars and nine first ghost jets. Projection of this test to the simultaneous gauge, flavour and dotted-spin singlets preserves the displayed Ward evaluation because the functional and $Q_0$ are equivariant. The nonzero component has rank one on this homogeneous line. Other colour types may cancel it in a linear combination. Thus imposing the differentiated-scalar equations reduces the mixed-kernel upper bound by at least one.

The independent contraction starts with the ordered native colour pair $(42,19)$. On its tensor product, let $C$ be the diagonal quadratic Casimir. Apply $(1-C/18)(1-C/26)(1-C/36)(1-C/40)$. The discarded part lies in the image of $C$, which every invariant functional kills. All 52 diagonal bracket actions annihilate the resulting tensor. Inserting it into each of the six occurrences in each signed determinant monomial gives $-216/13$ directly. [Exact receipt](data/seventh-mixed/marked-scalar-singlet.json)

~~~sh
python -B seventh_marked_singlet.py --repository "$production" --verify data/seventh-mixed/marked-scalar-singlet.json
~~~

## The adjoint marked-scalar sector has zero second pairing

Consider a classical cycle whose differentiated-scalar terms transform in the adjoint on the six scalar slots, one of which is marked. Allow arbitrary matter-fermion and second-ghost terms in the cycle. Its incoming second pairing at $S^7$ vanishes.

First remove brackets among the five scalar spectators. Replace such a bracket by its matter-fermion primitive. Applying $Q_0$ gives the original marked term plus a signed matter-fermion term. Their sum is a classical boundary and $Q_1$ vanishes on the marked term. The [first Ward identity](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/focused_powers/seventh_ward.md) therefore gives zero prescribed pairing on the split of the original term.

The distinguished scalar is an adjoint. Self-duality gives its adjoint multiplicity after this reduction by pairing the five-spectator quotient with the adjoint tensor square. In the following equations the integers denote irreducible colour dimensions.

$$
\operatorname{Sym}^2(52)=1\oplus324\oplus1053,\qquad
\Lambda^2(52)=52\oplus1274.
$$

In this order the five-spectator quotient has multiplicities $(0,0,0,1,0)$. There is exactly one marked adjoint copy. The unmarked six-scalar quotient has multiplicities $(1,1,1,0,0)$. [Five-spectator character](data/seventh-spectators/character.json) · [Six-scalar character](seventh_ward_complete_inventory.json)

Use the [marked Gram determinant above](#a-differentiated-scalar-constraint-on-the-singlet). Before splitting, act with one external adjoint colour on the marked scalar. After splitting, the emitted ghost supplies the other adjoint action on that same occurrence. Antisymmetrization in the two actions gives their commutator summed over the six occurrences. This is the total gauge action on an invariant polynomial and vanishes. Thus the colour map factors through $\operatorname{Sym}^2(52)$ already before dividing by scalar brackets.

Project the ordered pair of open colours onto the three native Casimir eigenvalues $0,26,40$. Evaluate the resulting scalar polynomials on the commuting Cartan triple $(0,1,2)$. For diagonal input pairs $(0,0)$ and $(3,3)$ the results are

$$
\begin{pmatrix}
864/13 & 3520/91 & -736/7 \\
432/13 & 720/91 & -288/7
\end{pmatrix},\qquad
\frac{864}{13}\frac{720}{91}-\frac{432}{13}\frac{3520}{91}
=-\frac{69120}{91}.
$$

Every scalar bracket vanishes on this triple. Each column is nonzero, so the split is nonzero on each of the three distinct irreducible summands even after passage to the quotient. Its full colour image therefore meets the scalar-bracket image in zero. This also shows that the marked Gram construction spans the one surviving adjoint copy. Tensoring with the quotient by the pure and mixed ghost brackets preserves the zero intersection. Taking gauge, spin and flavour invariants preserves it as well.

Extend the prescribed matter-fermion functional by zero on this complementary image. The spectator-bracket terms already have zero prescribed value. This solves all differentiated-scalar equations from the marked adjoint simultaneously with the matter-fermion and ghost equations. A nonzero incoming second pairing consequently requires a differentiated-scalar component of another marked colour type.

The homogeneous constraint can also be read in the existing [symmetric-square mixed kernels](data/seventh-mixed/square.json.gz). Pull a covector back through the Gram colour map and use the three stored primitive kernel vectors in Casimir order. With the native highest four-plus word and the two lowest five-minus words, the only external colours allowed by weight are respectively $47$ and $31$. The two rows are

$$
\begin{pmatrix}
741 & -1457790048 & 455559390 \\
-1496 & 2943122688 & -919725840
\end{pmatrix}
=
\begin{pmatrix}741\\-1496\end{pmatrix}
\begin{pmatrix}1&-1967328&614790\end{pmatrix}.
$$

Raising the lowest ghost while fixing the highest, then lowering the first factor by induction, generates both complete tensor products. These two rows thus give rank one on three mixed-kernel lines. This accounts for the rank one already used in the bound $3510$. The inhomogeneous test on the other marked colour types remains open. [Exact rows](data/seventh-mixed/marked-adjoint.json) · [Independent character, Gram-cofactor and transposed ghost check](data/seventh-mixed/marked-adjoint-review.json)

~~~sh
python -B seventh_marked_adjoint.py --repository "$production" --verify data/seventh-mixed/marked-adjoint.json
python -B review_seventh_marked_adjoint.py --repository "$production" --verify data/seventh-mixed/marked-adjoint-review.json
~~~

## The fifth Cartan power in the mixed-ghost equation

The six-scalar quotient contains one copy of the highest summand of the fifth symmetric power of the 26-dimensional module. Its Dynkin label is $(0,0,0,5)$ and its Casimir is $5(5+11)=80$. The two identical-ghost channels and their mixed channel have $12+6+7=25$ independent extremal columns. The transposed bracket calculation reconstructs the native Weyl action, checks the seed spaces, and gives an order-23 minor with determinant $479$ modulo $1009$. The rational Ward matrix therefore has rank at least 23.

The 23 selected rational rows have two independent primitive integer null vectors. Substitute both in the native Casimir descent on the highest four-plus and lowest four-minus ghosts. For each vector the 52 external adjoint colours admit 30,480 scalar monomial coordinates, and every coefficient vanishes. Equivariance gives the full ghost tensor test. Indeed, raising the lowest four-minus vector while fixing the highest four-plus vector generates the second factor. Lowering the first factor and subtracting the action on the already generated second factor gives the whole tensor product. Thus the rational rank and nullity are $25-2=23$ and $2$. The homogeneous bound becomes $3510-23=3487$. [Selected rows and integer vectors](data/seventh-mixed/minimal-fifth.json.gz) · [Independent native minor](data/seventh-mixed/minimal-fifth-minor.json) · [All 60,960 residuals](data/seventh-mixed/minimal-fifth-direct.json)

A shorter replay uses the four Cartan actions and the six root colours $4,5,27,28,50,51$ that kill both extremal four-ghost words. The longest Weyl element exchanges those words up to scalars. Exchange of the two ghost species preserves the vanishing of the Ward polynomial. Its kernel in the external adjoint is therefore stable under all these operations. Starting from twelve native colours gives successive rational span dimensions $12,37,52$. Substitution on the initial colours tests 7,638 coordinates per vector. [Generators and rational closure](data/seventh-mixed/minimal-fifth-kernel.json)

~~~sh
packet=data/seventh-mixed/minimal-fifth.json.gz
minor=data/seventh-mixed/minimal-fifth-minor.json
python -B seventh_mixed_dual.py --repository "$production" --minimal "$minimal" --packet "$packet" --minor-only --out "$scratch/fifth-minor.json"
cmp "$scratch/fifth-minor.json" "$minor"
python -B seventh_extremal_kernel.py --repository "$production" --minimal "$minimal" --packet "$packet" --minor "$minor" --verify data/seventh-mixed/minimal-fifth-kernel.json
python -B seventh_extremal_kernel.py --repository "$production" --minimal "$minimal" --packet "$packet" --minor "$minor" --all-colours --verify data/seventh-mixed/minimal-fifth-direct.json
~~~

## Total derivatives of six-scalar brackets

Use the three scalar flavours $\gamma^1,\gamma^2,\gamma^3$ and the native adjoint metric $\kappa$. Antisymmetrize the two triples of flavour labels independently. For permutations $\pi,\sigma$ of the three flavours, the signed tensor polynomial is

$$
\sum_{\substack{\pi,\sigma\in S_3\\\mathrm{flavour\ permutations}}}
\operatorname{sgn}(\pi)\operatorname{sgn}(\sigma)
[\gamma^{\pi(1)},\gamma^{\pi(2)}]\otimes
(\gamma^{\sigma(2)}\wedge\gamma^{\sigma(3)})
\,\kappa(\gamma^{\pi(3)},\gamma^{\sigma(1)}).
$$

Its coefficients are six-scalar brackets of flavour shape $(2,2,2)$. Restrict the external coefficients to the adjoint tensored with the 1274-dimensional kernel of the bracket on the exterior square. Mark one scalar by taking the total derivative. Evaluation on a commuting triple annihilates every bracket among the five unmarked spectators. Take the first three native Cartan basis vectors $(e_0,e_1,e_2)$ and vary the first scalar by $e_5$. Here the subscripts enumerate native colour basis vectors. Only the displayed bracket differentiates to a nonzero value. The full result is

$$
e_5\otimes(8e_0\wedge e_1+16e_0\wedge e_2+8e_1\wedge e_2).
$$

Each Cartan wedge belongs to the 1274-dimensional module. Its tensor product with the adjoint is multiplicity-free. Project the displayed tensor using the native diagonal Casimir. The coefficient in the table is on $e_0\otimes(e_0\wedge e_5)$, except at Casimir 54, where it is on $e_0\otimes(e_1\wedge e_5)$. The last two columns pair each differentiated scalar type with the four-ghost harmonic and the five-ghost harmonic of Dynkin label $(0,0,3,0)$ or $(0,1,0,3)$, respectively.

| Dynkin label | Dimension | Casimir | Projected coefficient | First ghost channel | Second ghost channel |
|---|---:|---:|---:|---:|---:|
| $(1,0,0,0)$ | 52 | 18 | 0 | 1 | 1 |
| $(0,0,0,2)$ | 324 | 26 | $-16/91$ | 2 | 2 |
| $(0,1,0,0)$ | 1274 | 36 | $-4/9$ | 3 | 5 |
| $(0,0,1,1)$ | 4096 | 39 | $-1024/2457$ | 8 | 11 |
| $(2,0,0,0)$ | 1053 | 40 | $-2/7$ | 2 | 3 |
| $(1,0,0,2)$ | 10829 | 48 | $-2/27$ | 10 | 16 |
| $(0,0,2,0)$ | 19448 | 54 | $764/441$ | 11 | 18 |
| $(1,1,0,0)$ | 29172 | 60 | $88/63$ | 12 | 18 |

The coefficient map is equivariant. Each nonzero projection of its evaluated derivative detects an entire irreducible summand in the image modulo spectator brackets. The adjoint has multiplicity zero in the unmarked six-scalar representation of shape $(2,2,2)$, so the original coefficient map already kills it. The derivative rank on this family is exactly $52\cdot1274-52=66196$.

Erasing a mark after differentiating a six-scalar polynomial multiplies that polynomial by six. Erasure to the unmarked quotient thus kills all seven new images, whose original polynomials are scalar brackets. On a lifted basis of the unmarked quotient the same erasure is six times the identity. This proves independence from the total derivatives counted by the unmarked character. The seven nonzero rows of the table add 48 and 73 to the two derivative lower bounds. The remaining marked-row upper bounds are

$$
11270-(1202+48)=10020,\qquad
17057-(1803+73)=15181.
$$

The marked quotient and the unmarked quotient each contain exactly one copy at $(0,0,4,0)$ and $(0,0,0,6)$. Erasure therefore makes their entire marked multiplicity spaces total derivatives. Their ghost multiplicities $(13,19)$ and $(6,9)$ were already included in the original subtraction. The same equality of colour multiplicities at the trivial representation contributes zero in both ghost channels. The other marked types still enter the inhomogeneous Ward intersection.

The independent replay takes the exact central difference in the varied scalar, which occurs twice in each monomial. It acts on all three ordered tensor slots with the native brackets. Nine Casimir powers on 602 ordered coordinates recover all eight projections and verify their annihilating polynomial. [Derivative and character calculation](data/seventh-spectators/bracket-derivatives.json) · [Independent moment reconstruction](data/seventh-spectators/bracket-derivatives-review.json)

~~~sh
packet=data/seventh-spectators/bracket-derivatives.json
python -B seventh_bracket_derivatives.py --repository "$production" --verify "$packet"
python -B review_seventh_bracket_derivatives.py --repository "$production" --packet "$packet" --verify data/seventh-spectators/bracket-derivatives-review.json
~~~

## Ten further marked derivative types

In the preceding flavour antisymmetrization, use the nested bracket and two exterior projections

$$
\sum_{\substack{\pi,\sigma\in S_3\\\mathrm{flavour\ permutations}}}
\operatorname{sgn}(\pi)\operatorname{sgn}(\sigma)
\bigl([\gamma^{\sigma(1)},[\gamma^{\pi(1)},\gamma^{\pi(2)}]]
       \wedge\gamma^{\pi(3)}\bigr)\otimes
\bigl(\gamma^{\sigma(2)}\wedge\gamma^{\sigma(3)}\bigr).
$$

On the same Cartan triple and variation the derivative is $-4(e_1\wedge e_5)\otimes(e_0\wedge e_1)$. Both exterior factors have zero native bracket. Each therefore belongs to the 1274-dimensional kernel of the bracket on the adjoint exterior square. All coefficients of the original polynomial lie in the six-scalar bracket ideal, and evaluation of their derivatives on this triple descends through spectator brackets.

The allowed scalar types occur both in the tensor square of the 1274 and in the six-scalar flavour shape $(2,2,2)$. For each distinct Casimir eigenvalue in that intersection, project the derivative by solving the moment equations for consecutive powers of the diagonal Casimir. At eigenvalue 60 there are two possible highest weights. To isolate $(0,0,0,4)$, act with the native positive-root exponentials in the order recorded in the certificate. The factor for colour $r$ is $\exp((r+1)\operatorname{ad}e_r)$. The resulting coefficient on $(e_{19}\wedge e_{20})\otimes(e_{46}\wedge e_{47})$ is $-988758349492262877216/7$. This coordinate has weight $(0,0,0,4)$. A different dominant weight of equal Casimir cannot lie above it in the dominance order, since the Casimir strictly increases along a nonzero dominant-weight difference in the positive-root cone.

The ten nonzero summands below are distinct from the preceding seven. Each contributes at least one more copy of the indicated scalar colour type.

| Dynkin label | Dimension | Casimir | First ghost channel | Second ghost channel |
|---|---:|---:|---:|---:|
| $(0,0,0,3)$ | 2652 | 42 | 4 | 5 |
| $(1,0,1,0)$ | 8424 | 46 | 9 | 13 |
| $(0,1,0,1)$ | 19278 | 52 | 13 | 20 |
| $(0,0,1,2)$ | 34749 | 56 | 17 | 27 |
| $(0,0,0,4)$ | 16302 | 60 | 6 | 9 |
| $(1,0,1,1)$ | 106496 | 63 | 32 | 49 |
| $(0,1,0,2)$ | 160056 | 70 | 28 | 46 |
| $(2,0,0,2)$ | 160056 | 74 | 22 | 33 |
| $(1,0,2,0)$ | 420147 | 80 | 36 | 54 |
| $(0,2,0,0)$ | 226746 | 84 | 14 | 21 |

The additional derivative rank is at least $1154906$. Erasure again kills their image in the unmarked scalar quotient. The two independent marked-row bounds become $10020-181=9839$ and $15181-277=14904$. The independent calculation takes the finite difference of the original six-scalar expression and uses the six pair interactions among four ordered adjoint slots. Its 21 Casimir moments verify all ten projected coefficients at each of the primes $1009$ and $1013$. [Rational projections](data/seventh-spectators/nested-derivatives.json) · [Independent native checks](data/seventh-spectators/nested-derivatives-review.json)

~~~sh
packet=data/seventh-spectators/nested-derivatives.json
python -B seventh_nested_derivatives.py --repository "$production" --verify "$packet"
python -B review_seventh_nested_derivatives.py --repository "$production" --packet "$packet" --verify data/seventh-spectators/nested-derivatives-review.json
~~~

## Sixth Cartan power in the mixed Ward equation

The six-scalar quotient contains one copy of the $342056$-dimensional colour module of Dynkin label $(0,0,0,6)$. Its quadratic Casimir is $6(6+11)=102$. The exact simple-root string, Casimir and Weyl-exchange equations on the extremal seeds give $13+7+7=27$ independent columns, equal to the three ghost-channel multiplicities. On native adjoint colour 26 alone, 25 monomial rows and the first 25 columns have determinant $485$ modulo $1009$. The transposed calculation reconstructs the bracket with the inverse metric and reproduces all $25\cdot27=675$ rational entries modulo the prime. [Extremal seeds, selected rows and two integer null vectors](data/seventh-mixed/minimal-sixth.json.gz) · [Independent minor](data/seventh-mixed/minimal-sixth-minor.json)

Both integer null vectors solve the complete mixed bracket equation. For the highest and lowest four-ghost words, the 52 external colours contain

$$
24\cdot1812+24\cdot2410+4\cdot3249=114324
$$

scalar monomial coordinates per vector. Direct substitution gives zero on all $2\cdot114324=228648$ coordinates. The extremal four-ghost pair generates the full tensor product under the diagonal colour action, as in the fifth-power calculation above. The two vectors are independent, so the rational rank and nullity are $27-2=25$ and $2$. The homogeneous upper bound decreases to $3487-25=3462$. The inhomogeneous marked-scalar equations still enter the second differential at the seventh glueball power. [Full rational substitution](data/seventh-mixed/minimal-sixth-direct.json)

~~~sh
packet=data/seventh-mixed/minimal-sixth.json.gz
minor=data/seventh-mixed/minimal-sixth-minor.json
python -B seventh_mixed_dual.py --repository "$production" --minimal "$minimal" --packet "$packet" --batch-minor --out "$scratch/sixth-minor.json"
cmp "$scratch/sixth-minor.json" "$minor"
c++ -std=c++17 -O3 -I"$gmp/include" seventh_ward_polynomial.cpp -L"$gmp/lib" -lgmpxx -lgmp -o "$scratch/ward-polynomial"
python -B seventh_ward_polynomial.py --repository "$production" --minimal "$minimal" --packet "$packet" --minor "$minor" --engine "$scratch/ward-polynomial" --verify data/seventh-mixed/minimal-sixth-direct.json
~~~

Here `gmp` is the installation prefix of GMP. The exact replay clears the rational denominator at each descent step, checks four external colours per batch and frees each polynomial after its last use. It reproduced all 228648 zero coefficients with a one-second sampled process-tree peak of 440369152 bytes on the recorded Mac run.

## The sextic scalar at Casimir 75

The same sixth symmetric power of the 26-dimensional module contains the $212992$-dimensional colour type $(0,0,1,3)$. The six-scalar Ward quotient contains one copy. To isolate this type, multiply the symmetric-power weight character by the Weyl denominator. Among dominant weights of native Casimir $75$, the only nonzero highest-weight multiplicity is one at $(0,0,1,3)$. Thus imposing Casimir $75$ on the scalar monomials selects precisely this copy.

The extremal equations give $25$ columns in the first identical-ghost channel, $30$ in the mixed channel and $10$ in the other identical-ghost channel. On adjoint colour 26, the selected $64\times64$ minor has determinant $8$ modulo $1009$. Transposition reproduces all $64\cdot65=4160$ selected coefficients. A primitive integer null vector of the selected rational rows gives zero at every one of the $114324$ scalar coordinates across all 52 colours. Its span is the full rational kernel, of dimension $65-64=1$. The homogeneous upper bound becomes $3462-64=3398$. [Selected rows and kernel](data/seventh-mixed/sextic-0013.json.gz) · [Transposed minor](data/seventh-mixed/sextic-0013-minor.json) · [All-colour substitution](data/seventh-mixed/sextic-0013-direct.json)

~~~sh
packet=data/seventh-mixed/sextic-0013.json.gz
minor=data/seventh-mixed/sextic-0013-minor.json
python -B seventh_mixed_square.py --repository "$production" --minimal "$minimal" --scalar minimal-sixth --weight 0 0 1 3 --seeds-only --out "$scratch/sextic-seeds.json"
python -B seventh_mixed_dual.py --repository "$production" --minimal "$minimal" --packet "$packet" --batch-minor --out "$scratch/sextic-minor.json"
cmp "$scratch/sextic-minor.json" "$minor"
python -B seventh_ward_polynomial.py --repository "$production" --minimal "$minimal" --packet "$packet" --minor "$minor" --engine "$scratch/ward-polynomial" --verify data/seventh-mixed/sextic-0013-direct.json
~~~

## Dotted-spin projection of three mixed kernels

The mixed covectors on five ghosts of each dotted species have dotted weight zero. A weight-zero vector in a finite-dimensional spin representation is a singlet exactly when one root operator kills it. Test the dual action by changing one minus ghost to a plus ghost in each four-plus, six-minus exterior word. The three ghost brackets form a spin triplet, so the resulting covector still annihilates both same-species bracket ideals. The four-ghost quotient is irreducible. The six-ghost quotient has highest weights $(0,1,1,2)$ and $(1,0,0,5)$. For each of these two factors, the highest four-ghost word tensored with the lowest six-ghost word generates the tensor product under the diagonal colour action. Testing both pairs on every allowed scalar monomial is therefore sufficient.

| Scalar Dynkin label | Mixed nullity | Spin rank | Singlets | Scalar coordinates on the two tests |
|---|---:|---:|---:|---:|
| $(0,0,0,5)$ | 2 | 1 | 1 | $327+108$ |
| $(0,0,0,6)$ | 2 | 0 | 2 | $1352+568$ |
| $(0,0,1,3)$ | 1 | 0 | 1 | $1352+568$ |

In the ordered fifth-power kernel basis, the first six-ghost test at scalar monomial $(0,5,7,8,18)$ gives the row

$$
66616626945556227456\,(38548285,45867484).
$$

Its independent transposed residues are $(427,960)$ modulo $1009$. The primitive combination $(45867484,-38548285)$ vanishes on all 435 coordinates of the two spin tests. Both sixth-power kernel vectors and the Casimir-75 kernel vector vanish on all 1920 coordinates per vector. The previously constrained scalar-singlet line is itself a dotted-spin singlet, so its marked-scalar constraint stays independent. The homogeneous upper bound is $3398-1=3397$. [Rational spin rows, kernel combinations and independent residues](data/seventh-mixed/dotted-spin.json)

~~~sh
python -B seventh_dotted_spin.py --repository "$production" --minimal "$minimal" --engine "$scratch/ward-polynomial" --verify data/seventh-mixed/dotted-spin.json
~~~

## Independent check of three symmetric-26 mixed blocks

The complete scalar types $(0,0,0,3)$, $(0,0,0,4)$ and $(0,0,0,5)$ have coefficient dimensions $14,24,25$, rational ranks $13,23,23$, and nullities $1,1,2$. Independent dual-coordinate reconstruction checks every allowed row at primes $1009$ and $1013$; its separate rational contraction annihilates every kernel vector. Each type occurs once in the complete six-scalar quotient. The earlier bound therefore improves to

$$
3547-13-23-23=3488.
$$

All $20936$ homogeneous first corrections remain available. The other scalar types, differentiated-scalar equations and actual inhomogeneous intersection remain open. [Complete calculation, input pins and independent review](../f4_mixed_symmetric_20261207/README.md).

The later combined homogeneous bound is 3397. The three ranks in the independent check above are already included in that bound; this integration supplies no further subtraction or score.
