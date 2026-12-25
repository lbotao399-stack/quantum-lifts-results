# Vanishing between the rank-two lifts

[Positive images](RANK_TWO.md) · [Comparison degrees](DEGREES.md)

For odd $k\ge8m-9$ the second differential in the specified family vanishes. Here $m=4$ for $SO(5),Sp(2)$ and $m=6$ for $G_2$. It is insufficient to show vanishing at each rank-one block, since the preceding diagonal row in the [comparison cone](RANK_TWO.md#two-branches-at-the-origin) now has even length. We give the required compatibility on that row.

## Restriction before the first unsolved equation

Write $\mathbf Q$ for the full series of the ordered supercharge. Use $P_\alpha$ for filtered restriction from $G$ to the Levi at a wall, $T_\alpha$ for the filtered Levi-to-Cartan map and $S$ for the direct Cartan map. Use the [chain maps at zero background](../centralizer_20261222/RANK.md#two-independent-scalar-directions). Choose normalizer averages at the blocks and Weyl average at the Cartan. For polynomial inputs $A$ satisfying $\mathbf Q A=0\bmod\hbar^2$ one has
$$
 T_\alpha P_\alpha A=S A\bmod\hbar^3 .
$$

Here is the order check, since the hypothesis on $A$ involves only the first equation. In the two-shift proof of transitivity the first comparison is between successive shifted restrictions and the direct shifted restriction. The second comparison moves the second translation past the first restriction. Both equalities at order zero are strict identities of substitutions. Thus in the [recursive subtraction of a closed difference](../centralizer_20261222/CHAIN.md#solving-the-map-equation) one starts the homotopy at positive order in $\hbar$. The inverse of a scalar weight uses a background parameter, never an inverse loop power. Precomposing with translations, postcomposing with the other restriction and taking the two constant background coefficients preserve this order. At each fixed order and input the coefficient extraction is finite by the length filtration in the two-shift proof. The same comparison with equal final centralizers proves independence of separating elements with the same positive-order homotopies. The Cartan target has zero differential, so every difference is a positive-order homotopy applied to $\mathbf Q A$. It vanishes modulo $\hbar^3$. This remains true after the stated averages. In particular one can average the Cartan-target values of conjugate paths, all of which agree to this order. The leading maps remain ordinary substitutions.

## Match the second primitives

Let $U$ be any first survivor and $A=U+\hbar X$ a solution of its first equation. Choose spin-zero corrections by averaging. On either block $P_{\alpha,0}U$ has even length and the normalizer forces an even number of central letters. Hence every simple factor has even length. Its class admits a completed representative built out of the [seventeen quadratic block generators](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md#quantum-consequences) and free central letters. These quadratics are polarized scalar traces and their translations. The [marked restriction identity](../centralizer_20261222/RANK.md#products-and-divisibility) sends each such completed product exactly to its leading diagonal in the Cartan, where boundaries are zero. Restore the precise leading representative by adding a full quantum boundary. This gives completed block cycles $W_\alpha$ with
$$
 W_{\alpha,0}=P_{\alpha,0}U,\qquad T_\alpha W_\alpha=\delta P_{\alpha,0}U .
$$
All operations may be averaged on the indicated weights.

The coefficient of $\hbar$ in $P_\alpha A-W_\alpha$ is a classical cycle at first-correction length $Y=k+12$, which is odd. Its diagonal is zero by the normalizer element $-1$. Consequently the two coefficients lift together to a classical cycle on $G$ up to block boundaries by [surjectivity at the first correction](DEGREES.md#results) and the cone sequence. Subtract that cycle from $X$ and absorb the remaining first-order boundaries by adding $\hbar$ times a full boundary to $W_\alpha$. This does not affect the leading representative or its Cartan value. With these choices write
$$
 \begin{aligned}
 B_\alpha&=[\hbar^2](P_\alpha A-W_\alpha),\\
 F_2&=Q_2 U+Q_1 X,\qquad
 Q_0 B_\alpha=P_{\alpha,0}F_2 .
 \end{aligned}
$$
The latter equality follows from the chain identity. Since the first two coefficients now vanish, taking the diagonal gives
$$
 \delta B_\alpha=[\hbar^2]T_\alpha(P_\alpha A-W_\alpha)
                =[\hbar^2]S A .
$$
The right side is one common Weyl polynomial. Also $\delta F_2=0$ by the split equation on either block. Thus the cone image of $F_2$ is the boundary of the tuple with this common polynomial, both $B_\alpha$ and zero shifted terms. The [second-image injection](DEGREES.md#results) shows $F_2$ is a classical boundary in $G$. This proves vanishing after the full homogeneous freedom. It makes no assertion about the next differential.
