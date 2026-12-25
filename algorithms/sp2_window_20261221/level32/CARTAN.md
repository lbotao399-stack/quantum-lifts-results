# Restricting all 38 columns to the Cartan

[Prediction](TEST.md) · [Colour and Taylor paths](restriction.cpp) · [Independent builds](restriction.py) · [Pivots](restriction.txt)

Use the [classical cycle bases](RANKS.md) with letter number $Y$. A Taylor packet carries several Taylor slots and one adjoint colour. On restriction each colour lies in the two-dimensional Cartan. The split $Q_0$ replaces one packet by a commutator, so every boundary restricts to zero.

## Scalar test

First separate the $Y$ colour slots from the Taylor slots. A colour diagram with more than two rows vanishes by antisymmetrization. For each remaining diagram take the scalar cochain space with $Y$ singles and Taylor degree $Y$. Its outgoing split vanishes. Its incoming split has one double and $Y-2$ singles. The resulting image is the invariant commutator ideal in this component, by [replacement of a commutator by a double and compact averaging](../../so_sp_product_map_20261221/LOCALIZATION.md#two-scalar-directions).

Here $A,B,\ldots$ denote row lengths $1,2,\ldots$ in the transposed convention. The [top classical multiplicities](data/sp2-32.json.gz) and [diagonal ranks on trace products](data/cartan.txt) coincide term by term.

| $Y$ | Diagrams in order | Both ranks |
|---:|---|---|
| 8 | $H,GA,FB,EC,DD$ | $3,1,2,0,1$ |
| 10 | $J,IA,HB,GC,FD,EE$ | $3,2,2,1,1,0$ |

The diagonal map factors through the scalar quotient. Its lower bound already equals the dimension of that quotient. Thus testing against the full left annihilator of the incoming split detects exactly the restriction in characteristic zero. The two primes have unit minors for these ranks. This step needs no reducedness assertion about the commuting scheme.

## Retaining the Taylor slots

Fix one tableau in the single-slot prefix of each shape. The Taylor and colour permutations on this prefix are paired. Schur–Weyl decomposition gives one copy of the multiplicity calculation per shape. Prefixes with more than two rows already vanish on restriction.

For each remaining packet, expand the full Taylor strip by the inclusion `F.E` of [the strip rule](../../frontier_20261220/paths.hpp). Independently add **one** colour box in either allowed row by the projection `D` of the one-slot frame. On the rectangular array of colour and Taylor coordinates the program performs

~~~cpp
addmul(target[j], D, mm(col[j], tr(F.E)));
~~~

The product sums over the incoming frame coordinates. Add all intermediate adjoint representations and edge multiplicities for the same outgoing paths before continuing. Keep different prefix shapes, Taylor strips and colour paths separate. Iterating the inclusions and projections resolves the restriction by the one-box and vertical-strip decompositions. At the last packet only the singlet remains. Apply the scalar test to each resulting colour array. The Taylor inclusions merely expose slots, so they introduce no extra commutator relations.

| Type | Test rows retained | Columns | Stable rank | With next column | All |
|---|---:|---:|---:|---:|---:|
| $DCC_8$ | 0 | 1 | 0 | 0 | 0 |
| $CBBBB_8$ | 2 | 2 | 1 | 2 | 2 |
| $CCCAA_8$ | 11 | 3 | 2 | 3 | 3 |
| $DCCBB_{10}$ | 153 | 10 | 9 | 10 | 10 |
| $ECBBB_{10}$ | 571 | 38 | 36 | 37 | 38 |

Both builds regenerate the same 108 subdiagrams. Each positive full rank has an explicitly inverted square minor. The full ranks lift by the [incident split ranks](RANKS.md#saturation-of-the-bounds). The zero at $DCC_8$ follows independently from its single stable column and the vanishing diagonal component. At $ECBBB_{10}$ the first 37 columns exhaust [all ordinary products](RANKS.md#the-last-proper-product). The remaining direction therefore has nonzero restriction even modulo these products.

The lowest level of $ECBBB_{10}$ is $2\cdot14+4=32$. Its two dotted counts are $(2,2)$, hence right spin $J_R=0$. Twice the left spin $2J_L=14-10=4$ gives cusp energy $E=16-2=14$ and internal charges $(R_1,R_2,R_3)=(5,3,2)$. The $SU(3)$ flavour labels are $(5-3,3-2)=(2,1)$. The component count is
$$
\frac{(2+1)(1+1)(2+1+2)}{2}=15 .
$$
The [full adjacent compact spaces](PHYSICAL.md#the-new-bottom) have dimensions 1,524 and 292.
