# The last two rank-two relations through level 31

[Ordered second term](SECOND.md) · [Rank computation](lower.cpp) · [Two bases](receipt.txt) · [First-image test](../SECOND-TEST.md)

Use the [marked relative complex](../PRODUCTS.md) of $SO(5)$ and $Sp(2)=USp(4)$ with the two defining traces. A constant relation has scalar coefficients independent of the loop parameter $\hbar$ and vanishes in regular cohomology modulo torsion. Under the marked Ward identities the **entire Laurent kernel agrees through 31**. Its dimension with the unit included in the input space is
$$
44\,566\,382-16\,080\,718-20\,139=28\,465\,525.
$$
The two regular lattices still differ. This statement concerns products of the marked generators. It does not prescribe the two-point form at inverse couplings.

## Two lowering operations

Use the odd superfield $C$ of the [moment construction](../../so7_sp3_window_20261221/MOMENTS.md), with odd coordinates $\theta_1,\theta_2,\theta_3$ and two commuting coordinates $z^+,z^-$. With the same invariant form $\kappa$, insert the quadratic current
$$
\frac12\int d^3\theta\,\kappa(C,\theta_1\theta_2\partial_{\theta_3} C).
$$
At $\theta_1=\theta_2=0$ the derivative is independent of $\theta_3$. The integral is the scalar quadratic in that derivative, with no constant ghost. Its vector field is divergence free, so the two variations cancel the half. The tree action on $C$ is $\theta_1\theta_2\partial_{\theta_3}C$. Use the [two-insertion and marked-edge identities](../../so_sp_product_map_20261221/SHEAR.md#the-marked-edge). This gives a regular chain operation acting by derivations in marked-product cohomology.

On a translated single graviton at order $n\ge1$ the two current slots are contracted. The $2n+1$ edges supply three odd differences each. The $n$ cubic integrations and at most $n+1$ derivatives at the root leave at least
$$
3(2n+1)-3n-(n+1)-1=2n+1
$$
relative odd variables, using the undifferentiated current expression with one derivative. Its two coordinate factors can only increase this lower bound. For $n\ge2$ there are only three independent relative variables after integration. At $n=1$ the quadratic pairing contracts the antisymmetric cubic bracket against two symmetric root colour slots. Hence the tree action on single generators is exact in the marked ring. It closes on translated hooks. Indeed variation of $C$ by a vector field varies $dC$ by the Lie derivative of the one-form, including the derivative of the vector field coefficients. On $\operatorname{Tr}(dC)^k$ this is the Lie derivative of the whole form. It preserves the closed-form relation and acts on its Taylor coefficients.

The [linear Taylor substitutions](../../so7_sp3_window_20261221/MOMENTS.md#no-added-terms-on-single-generators) act on those same generators without corrections. Their graded commutators with this insertion therefore give the ordinary brackets of vector fields on the inputs. They also give the corresponding tree actions on the reduction of any divisible value. For example replacing $\theta_2$ by $z^+$ gives $\theta_1 z^+\partial_{\theta_3}$. For either dot,
$$
[\theta_3\partial_{z^\pm},\theta_1 z^\pm\partial_{\theta_3}]
=-\theta_1(\theta_3\partial_{\theta_3}+z^\pm\partial_{z^\pm}).
$$
Use flavour 2 for the other dot and add. Up to a common sign this gives $\theta_1 E$, where $E$ counts the Taylor degree in all five coordinates. This is the [Euler lowering](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels).

The same brackets generate every divergence-free quadratic field. For a monomial times a derivative in an absent coordinate, change the two factors successively by linear substitutions. This includes a repeated commuting factor. At fixed coordinate $x$, terms containing the differentiated variable are multiples of $xy\partial_y$. For distinct coordinates $y,w$ different from $x$, bracket $xy\partial_w$ with $w\partial_y$. The two nonzero coefficients tie the $y,w$ components by their divergence equation. They span the kernel on these components by holding $w$ fixed. If $x$ is commuting, $[y\partial_x,x^2\partial_y]$ also supplies the $x^2\partial_x$ component. For odd $x$ that component is zero.

## Reading the two components on Taylor diagrams

Use the [transposed slots](../RANKS.md) with $A=1,B=2,\ldots$ and letter count in the subscript. The Euler lowering is right contraction times $k-1$ on an exterior packet of size $k$. The second operation removes two slots of the same packet and appends one. In ordinary exterior polarization an ordered placement of the removed pair gives $k(k-1)$ choices. The Euler operation has the same factor from $k$ placements times $k-1$. Signs come from moving the active packet to the front and restoring its position after reduction. A common nonzero factor on a row has no effect on the rank.

| Input | Euler output | Remove a vertical pair | Reinsert a slot |
|---|---|---|---|
| $DDDB_{10}$ | $DDCB_{10}$ | $DDCA$ | $EDCA_{10}$ |
| $CCCBB_9$ | $CCBBB_9$ | $CCBBA$ | $DCBBA_9$ |

In the last column the target is not a subdiagram of the input. Their intersection is exactly the diagram in the preceding column. Thus the intermediate shape is forced. To check that the divergence constraint loses no coefficient, let $V$ denote the transposed Taylor slot space. First allow every tensor in $\bigwedge^2 V^*\otimes V$. Taking two slots and inserting one gives the indicated nonzero Pieri map. Indeed the initial inclusion, contracted against all two-slot covectors, spans the simple intermediate module. Tensoring this image with $V$ and projecting to the indicated output is onto. All shapes are in the physical three-even, two-odd hook. These statements follow by tensor-power Schur–Weyl decomposition and the vertical strip rule, as in the [page argument](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map).

If the map vanished on divergence-free fields it would factor through contraction to $V^*$. By duality this would require the input to occur in the output tensored with $V$, contrary to noncontainment. Therefore the single numerical multiplicity map with that intermediate shape is detected by the available fields. No non-volume-preserving insertion is assumed.

## Two determinants

Take the first two [product paths](../PATHS.md) starting at $DCC_8$. Their shifted versions start at $CBBB_7$. On each row of the table apply the two operations to both paths. [lower.cpp](lower.cpp) splits the vertical strip with the first coordinate of `split`, merges with the second and passes the selected slots across every spectator. It checks closure at source and destination. Project onto the left kernel of the entire incoming split. None of the four lower targets is hit by a positive state differential.

| Prime | Source | Incoming ranks in row order | Zero-based rows | Euler row | Pair row | Determinant modulo the prime |
|---:|---|---|---|---|---|---:|
| 251 | $DDDB_{10}$ | 4754, 6214 | 30, 6 | $(-62,113)$ | $(103,-121)$ | 130 |
| 239 | $DDDB_{10}$ | 4754, 6214 | 30, 6 | $(-71,59)$ | $(-118,-72)$ | 124 |
| 251 | $CCCBB_9$ | 1489, 4787 | 2, 152 | $(-13,-118)$ | $(29,-56)$ | 134 |
| 239 | $CCCBB_9$ | 1489, 4787 | 2, 152 | $(57,-44)$ | $(118,72)$ | 214 |

For example $(-62)(-121)-113\cdot103=-4137\equiv130\pmod{251}$. The incident [classical ranks](../RANKS.md#rational-ranks) are exact. Starting cycles and left annihilators lift on the same unit minors. Each nonzero determinant therefore proves rank two over $\mathbb Q$.

## Kernel comparison

At $DDDB_{10}$ the reduced image has dimension $5-1=4$. The diagonal has rank two and kills both paths from $DCC_8$. These paths form a basis of the kernel of restriction on the reduced image. The first divided space is all of $CCCBB_9$, of dimension two. The shifted paths form a basis there.

Take a constant relation at one end. Its value at the other end has zero diagonal. Apply the two operations. Project the resulting inputs onto $DDCB_{10}$ and $EDCA_{10}$. Both are common constant relations by the [lower-level computation](../PRODUCTS.md#constant-relations). Projection is legitimate because the kernel on constant inputs is invariant under the linear Taylor actions, and tensor powers split by the Taylor diagrams. A multiplicity relation is tested on the entire simple module. The first two determinants force the original reduced value at the other end to vanish.

Divide by $\hbar$ and reduce. A regular chain operation on a divisible value acts on this reduction by its tree term. The projections to $CCBBB_9$ and $DCBBA_9$ receive first coefficients only from $DDCB_{10}$ and $EDCA_{10}$, respectively, by the [unique inverse shift](../../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product). All components of the lowered expression have zero reduction before this step. The last two determinants therefore kill the first divided value. The only remaining possible term is $BBBBBB_8$, detected injectively by the diagonal. Its value is zero too. Interchange the two ends to obtain equality.

The 42 inputs have four independent reduced values and two independent first gains. There is no additional constant value at higher order, so $42-4-2=36$ independent **constant** relations span the Laurent kernel here. Together with the other [product ranks](../README.md#product-comparison) this proves the displayed dimension.

## Replay

From this directory run `python3 -Bu verify.py` with the [parent dependencies](../README.md#replay) and assertions enabled. The [second calculation](SECOND.md) uses the same two independently constructed colour bases.
