# Restriction intertwines the reverse Taylor operations

[Quadratic moment](../../so_sp_product_map_20261221/SHEAR.md) · [Contraction for a centralizer](../../centralizer_20261222/CHAIN.md) · [Restriction on ordinary classes](../../centralizer_20261222/RANK.md)

In the same ordered theory let the reverse operation replace a chosen dot by flavour $i$ at tree order. Use the first moment of the dressed bracket with
$$
 \frac12\int d^3\theta\,\kappa(\Psi,\partial_{\theta_i}\Psi)
$$
with the conventions of the linked construction. It is an odd chain operation, by the two-insertion Ward identity. Use the identity on the jet complex including the constant ghost before passing to the relative complex. On cohomology the operation commutes with corrected restriction to a semisimple centralizer with the inherited form. This includes the maps setting all free fluctuations to zero after restriction. Here the full fluctuation map is used before taking a constant term.

## The graph on removing the root

At order $n>0$ remove the operand vertex (the root) of the moment graph. There were $n$ cubic vertices, a quadratic vertex and the root, with $2n+1$ edges. Both slots on the quadratic vertex are contracted by the valence bound. The root meets at most $n+1$ edges. In the remaining graph every edge retains the odd differences in the two flavours other than $i$. In fact use independent superspace arguments at the integration vertices. At the current only flavour $i$ is differentiated, and root test fields can first be kept at independent arguments. A cycle in the remaining graph gives a zero exterior product already in one untouched flavour. Taking the moment in a dotted coordinate does not alter this reasoning.

There are at least $n$ remaining edges on $n+1$ vertices. They must therefore form a tree, and exactly $n+1$ root letters were contracted. The sum of the cubic valences is $4n+2-2-(n+1)=3n-1$, leaving exactly one new field. It carries a positive dotted derivative by the [degree-two vertex argument](../../so_sp_product_map_20261221/SHEAR.md#the-current-and-its-first-moment). Thus the operation lowers length by $n$. The colour is an iterated Lie bracket in the contracted tests, since the quadratic vertex just pairs two legs. If all tests lie in the centralizer, the output does too, with precisely the smaller coefficient and form.

In each untouched flavour all odd arguments on this tree and its incident root tests agree modulo the edge differences. Hence the operation intertwines the weight derivation in that flavour. This uses that the weight of the output bracket is the sum of the input weights. The tree-order operation on a test is $z^\pm\partial_{\theta_i}\Psi$ and has the same intertwining property for each other flavour. Both orders also intertwine contraction of the constant ghost, with the graded sign. Indeed a new field of positive order has a dotted derivative, and the tree variation differentiates away the constant ghost.

## Applying the homotopy

Choose a separating scalar background $t\theta_k J$ with $k\ne i$. Translation by this background commutes with the operation. The new field at positive order cannot be replaced by this background, the tree variation kills it, and translations on spectators cancel. Denote the two operations by $D,D'$ and the corrected fluctuation map by $R_t$. Consequently the defect
$$
 R_tD-D'R_t
$$
is closed in the complex of maps from the shifted source to the target. It is zero on pure centralizer lists, is horizontal for the constant ghost, and is annihilated by the weight sum in the remaining flavour distinct from $i,k$. At each order its length change is bounded below. These are the exact hypotheses of the [full contraction](../../centralizer_20261222/CHAIN.md#solving-the-map-equation), using one unused flavour. The defect is null homotopic. Precompose with the translation and take the constant term as in the [composition proof](../../centralizer_20261222/RANK.md#two-independent-scalar-directions). Independence of the separating direction allows every $i$.

In the target the free centre has the linear substitution on its own jets. A positive-order connected tree cannot use a central test because its new bracket would vanish. Setting all free jets to zero thus commutes with this operation as well. No commutation with extraction of a **nonconstant** spectator monomial is asserted. In particular a dotted spectator can turn into a scalar.
