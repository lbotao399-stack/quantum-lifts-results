# The seven remaining first ranks

[Window and checks](README.md) · [Fixed tests](REGISTRATION.md) · [Products in the finite quotient](probes.cpp) · [Output](probes.txt)

Use the [orthogonal](../so7_window_20261221/README.md) and [symplectic](../sp3_window_20261221/README.md) exact sequences. In each, $C$ denotes the stable trace complex and $I$ its finite evaluation kernel. The letter count is $Y$. Letters $A,B,C,\ldots$ in a diagram encode successive row lengths $1,2,3,\ldots$ after transposition. The sum of the row lengths is the Taylor degree.

## What can move

A stable class has a [closed completion](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). Its outgoing obstruction vanishes whenever the class is still present. The [two odd Ward identities](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) and the even weights force the following source and target for the order-$r$ map on a transposed diagram $t$:
$$
(t_1,t_2,t_3,t_4,\ldots)_Y
\longrightarrow (t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y+1-r},
\qquad t_3\ge 2+r .
$$
Indeed, with dotted entries first, the highest weight must have $r$ of every flavour left below the first two untransposed rows. The top two rows gain $r$ boxes each. The covariant modules are simple and the weight displacement is a Berezinian power. A nonzero map between matched copies therefore has full rank at every corresponding weight. The weight truncation preserves a pair because the level is unchanged. On $Sp(3)$ all the classes outside the stable image have $t_3=2$. Consequently every page differential vanishes there.

At $Y=8$ on $SO(7)$ the [current calculation](../orthogonal_current_20261220/PAIR.md) and [nonzero target](../so7_recombination_20261204/README.md) give
$$
CCC\longrightarrow BBBB,\qquad (7-9+1)3\cdot4\cdot5=-60 .
$$
In the scalar stable space $BBBB$ occurs once. Antisymmetry between the four rows requires four symmetric traces, hence four quadratic traces. The symbol is the determinant of their Gram matrix. Its finite class is killed by every Taylor lowering because the degree equals $Y$. Simultaneous translation commutes in the graded sense with $Q_0,Q_1$ by the [difference and affine argument](../so_sp_product_map_20261221/THREE.md#passing-from-an-identity-to-a-product). The [nonrow calculation](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) makes every allowed vertical strip of translations injective on this target. Those strips supply the full 1,284 source components in the [list](receipt.txt).

## Multiplying the first image

The only remaining sources outside the stable image have $Y=10$. By the [page product identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3495) a product of $BBBB$ with a closed quadratic hook, and any simultaneous translation of this product, is a first image. We need its rank **after** finite identities and split boundaries. Polarize in the ordinary slot space of the transposed diagrams. The insertion, projection and multiplication tensors commute with slot permutations, including the signs upon specialization. Every retained output has fourth row at most two. A nonzero multiplicity on such a diagram stays nonzero upon evaluation on the native three flavour and two dotted slots. All input diagrams for the product are subdiagrams.

At degree ten the scalar factor $B$ adds a horizontal pair to $BBBB$, giving $DBBB,CBBBA,BBBBB$. In all three $H^{10}(C/I)=0$. At degree eleven take the hook $BA$. The following is a dual test, using the two independently reduced sections of the [eight-mark calculation](../so7_window_20261221/README.md#saturation).

1. Form the stable scalar dual at degree ten by [marking edges](../so11_window_20261220/scalar.hpp) and keep terms through ten unmarked edges. The entry with two unmarked edges is restriction to the ideal. The entry with ten is the original stable functional.
2. Remove one slot and insert an exterior pair by the [same operation](../so11_window_20261220/OPERATIONS.md#one-exterior-pair) on both entries. On the marked side test closure and take the open and single-hook coordinates in the dual of $H^{10}(I)$. At excess one there is no hook preimage correction. On the unmarked side append the coefficient of four scalar quadratic factors in $BBBB$ and one hook $BA$. The three Pieri multiplicities for this hook are all one. This last row evaluates the product up to a nonzero choice of basis.
3. A rank increase supplies a stable functional vanishing on all identity classes and nonzero on the product. Both fields give the following minors.

| Diagram | Columns used | $\dim H^{10}(I)$ | Restriction rank | With product | $\dim H^{10}(C/I)$ |
|---|---:|---:|---:|---:|---:|
| DBBBA | 5 | 3 | 3 | 4 | 1 |
| CBBBAA | 3 | 0 | 0 | 1 | 1 |
| CBBBB | 1 | 1 | 1 | 1 | 0 |

The first two increases persist over the rationals. The restriction ranks already attain the rational bounds, and all sections use unit pivots in the corresponding local rings. The zero in the last row follows from the full classical table.

## The double image at degree twelve

Now use $BAA$. Transpose the one-pair operation to the primal complex. This odd lowering replaces two slots in one packet by one, kills singles and descends to the finite quotient. In $BBBB$ times $BAA$ it can act only on $BAA$. Thus on the dual side only replacement in the hook $BA$ contributes to this coefficient. Apply the [mixed action](../so9_window_20261221/RESTRICTION.md#the-mixed-action) using, for single slots $v,w,x,y$, the cyclic boundary relation
$$
[v\wedge w\mid x\wedge y]
=[w\mid v\wedge x\wedge y]-[v\mid w\wedge x\wedge y].
$$
The two projections in the [code](probes.cpp) remove one box and insert a vertical pair on the dual. In the primal direction the resulting nonzero components of the lowering are

| Degree 12 | Intermediate diagram | Degree 11 | Modulo 251 | Modulo 239 |
|---|---|---|---:|---:|
| CCCBA | CBBBA | DBBBA | 36 | 82 |
| DCCB | DBBB | DBBBA | 124 | 118 |
| DCBBA | CBBBA | CBBBAA | $-108$ | 102 |

Thus all three products survive in the finite classical target. The scalar multiple at degree ten vanished in every diagram. It follows that every one-pair lowering annihilates the degree-eleven products. In particular the nonrow translation argument on $DBBBA$ gives nonzero images in $EBBBA$ and $DCBBA$.

For independence, on an exterior packet the dual of total translation is contraction by a linear functional. Its anticommutator with a slot substitution is a linear replacement. On a generating slot the contraction of $v\wedge w$ is the value on $v$ times $w$ minus the value on $w$ times $v$, and the anticommutator extends by the even Leibniz rule. Hence a lowering of any translated $DBBBA$ product belongs to the original $DBBBA$ module. It has zero projection to $CBBBAA$. The last row detects a second copy of $DCBBA$.

## Upper bounds and final page

The lower bounds now equal the full source multiplicities except where the target is zero.

| Source | Target | Source multiplicity outside stable | First rank | Components removed from source |
|---|---|---:|---:|---:|
| DCCB | CBBBB | 1 | 0 | 0 |
| DCCAA | CBBBAA | 1 | 1 | 63 |
| ECCA | DBBBA | 1 | 1 | 264 |
| DDDA | CCCBA | 1 | 1 | 2 |
| EDD | DCCB | 1 | 1 | 21 |
| EDCA | DCBBA | 2 | 2 | 32 |
| FCCA | EBBBA | 1 | 1 | 20 |

At $DCCB$ there are eight copies, seven stable. The incoming image from $EDD$ is stable by construction. The remaining copy outside the stable image has $t_3=3$ and no later outgoing obstruction. Every other surviving source is stable, so no later incoming obstruction can remove it either. This completes the page calculation independently of the comparison of total dimensions.
