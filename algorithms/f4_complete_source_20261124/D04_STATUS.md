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

## Three further symmetric-26 mixed blocks

The complete scalar types $(0,0,0,3)$, $(0,0,0,4)$ and $(0,0,0,5)$ have coefficient dimensions $14,24,25$, rational ranks $13,23,23$, and nullities $1,1,2$. Independent dual-coordinate reconstruction checks every allowed row at primes $1009$ and $1013$; its separate rational contraction annihilates every kernel vector. Each type occurs once in the complete six-scalar quotient. The earlier bound therefore improves to

$$
3547-13-23-23=3488.
$$

All $20936$ homogeneous first corrections remain available. The other scalar types, differentiated-scalar equations and actual inhomogeneous intersection remain open. [Complete calculation, input pins and independent review](../f4_mixed_symmetric_20261207/README.md).
