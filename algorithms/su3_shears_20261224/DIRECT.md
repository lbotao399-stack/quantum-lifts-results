# The cubic with one and two additional dots

[Examples](README.md) · [Colour matrices](wedge.py) · [Undotted cubic](../su3_edge_20261224/CUBIC.md)

Let $U$ be the specified undotted product at first excitation, or a weight coefficient in its common flavour polarization. Take the [three-colour dressing](../su3_edge_20261224/README.md) or the [orbit product](../collision_multiplets_20261224/PRODUCT.md#products-on-one-wall) in $SO(5), Sp(2), G_2$. The undressed polynomial can be chosen highest in the flavour order $1,2,3$. The prescribed restrictions are highest and the restriction map admits an equivariant splitting onto its image. The cycle-to-class map admits the same splitting at fixed length and degree. The twice-translated orbit dressing is highest because the initial scalar polynomial uses only flavour one, and the two appended flavours are alternating. The length-eight dressing is highest by the same argument with its antisymmetric mixed term.

The common flavour orbit at spectator degree $k$ is therefore an irreducible symmetric power of degree $k+2$ times a determinant power. At its top the [isolated component](../su3_lower_20261224/DIRECT.md#an-isolated-component) of $Q_0Q_2 U$ is nonzero by the [three-colour calculation](../su3_edge_20261224/CUBIC.md) or the [orbit gradient argument](../root_collision_20261224/TRANSFER.md#closure-on-the-product-representatives). The projection onto this component is equivariant for flavour $SL(3)$, since it selects two first derivatives of the ghost and one double derivative of the field strength, and both kinds of letters are flavour singlets. The projection is thus injective on that orbit. Fix an orbit separately when there are two.

## Following the ghost coefficient

Write $\lambda_\sigma$ for the first ghost derivative of sign $\sigma$ and $f_{--}$ for the divided double-minus jet of the field strength. For the two plus ghosts and $f_{--}$, all remaining letters undotted, the coefficient has the form
$$
 \langle A,[\lambda_+,\lambda_+]\rangle .
$$
The invariant form is the supplied one. Here $A$ is the colour polynomial with the $f_{--}$ colour tested and the constant coefficient of the cubic included. Select a nonzero coefficient in the remaining nonscalar variables. The result is a nonzero polynomial in the three scalar matrices $x_i$. The two plus ghosts arise by splitting the double-plus ghost. A split joining $f_{--}$ and one of the plus ghosts would need a three-dot letter, while both outputs of $Q_2$ on undotted words have just two dots each.

The length and total number of flavour indices in $U$ are $13+k$ and $26+k$. Write $\theta_i$ for its flavour counts. The three field strengths consumed by the cubic leave $10+k$ undotted letters and counts $\theta_i-3$. Each letter other than a pure $x_i$ costs at least one of the other two indices. Thus **every monomial** in $A$ has at least
$$
 10+k-\big(26+k-\theta_i-6\big)=\theta_i-10
$$
pure copies of $x_i$.

Each forward shear anticommutes separately with $Q_0$ and $Q_2$ by the [ordered identity](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). We can apply it directly to $Q_0Q_2U$. That polynomial has at most three dotted letters since a split on a two-output fan adds at most one. After $P_{+\leftarrow i}$ select three $\lambda_+$ and $f_{--}$. After also applying a minus shear select three $\lambda_+$, one $\lambda_-$ and $f_{--}$. In each selection the number of dotted letters has increased by the maximum. Every added jet must come from an untouched pure scalar. The original two plus dots force the two old ghosts to be $\lambda_+$. Thus these tests differentiate exactly $A$ and wedge the new first ghosts, with no competing source of the same coefficient.

For a linear map $R$ of the colour Lie algebra denote by $\mathcal W(R)$ the alternating three-form
$$
 \mathcal W(R)(X,Y,Z)=
 \langle RX,[Y,Z]\rangle+
 \langle RY,[Z,X]\rangle+
 \langle RZ,[X,Y]\rangle .
$$
With $D_i$ the ordinary directional derivative in $x_i$, the first test gives $\mathcal W(D_i A)$ up to a nonzero integer factor. For $P_{+\leftarrow i}P_{-\leftarrow j}$ it gives
$\mathcal W(D_i D_j A(\,\cdot\,,H))$ for arbitrary minus colour $H$. In the latter notation the first argument differentiates in $x_i$ and the second in $x_j$. The two-plus bracket and the extra plus direction produce the three cyclic terms with the same sign.

## The kernel of the three-form

For a simple colour algebra of rank at least two, $\mathcal W(R)=0$ forces $R$ skew with respect to the invariant form. Here is an argument independent of the three-colour matrices.

Use a compact real form with positive invariant pairing, then complexify. Write $R=S+K$ with $S$ symmetric and $K$ skew. The images $\mathcal W(S),\mathcal W(K)$ are orthogonal. In an orthonormal basis, terms with the two maps applied to the same argument pair through the adjoint Casimir and vanish by symmetry. In a cross term fix the third basis vector $Z$. The resulting matrix trace pairs $S$ with the skew matrix $\operatorname{ad}_Z K\operatorname{ad}_Z$ up to sign, hence vanishes as well. Therefore $\mathcal W(S)=0$, or
$$
 S[X,Y]=-[SX,Y]-[X,SY].
$$

Take a Cartan subalgebra and nonzero root vectors $E_\alpha$. Applying the identity to two Cartan elements shows that the $\alpha$ component of $S H$ for Cartan $H$ is $c_\alpha\alpha(H)E_\alpha$. Choose a root $\beta$ independent of $\alpha$ with $\alpha+\beta$ a root. Such a root exists by irreducibility and the root string property, taking a nonorthogonal nonparallel root with the appropriate sign. In the identity on $H,E_\beta$ the $\alpha+\beta$ component yields
$$
 (2\beta+\alpha)(H)(S E_\beta)_{\alpha+\beta}
   =-c_\alpha\alpha(H)[E_\alpha,E_\beta].
$$
Independence forces $c_\alpha=0$. Hence $S$ preserves the Cartan, and the same identity now gives
$$
 S E_\beta=b_\beta E_\beta+d_\beta E_{-\beta},
 \qquad \beta\circ S=-2b_\beta\beta
$$
on the Cartan. For independent roots $\beta,\gamma$ whose sum is a root the three $b$ coefficients agree by linearity. But applying the identity on the two root vectors gives $b_{\beta+\gamma}=-b_\beta-b_\gamma$ and $d_{\beta+\gamma}=0$. Every root is such a sum by the preceding choice of a neighbouring root. All coefficients vanish, and the roots span the dual Cartan. Thus $S=0$.

In three colours the [integer matrix calculation](wedge.py) uses the six off-diagonal matrix units and two simple coroots. The matrix of $\mathcal W$ has 56 rows, 64 columns and rank 56. Adding all 36 equations for skewness leaves rank 56. The eight inner directions lie in the kernel and are independent. A separate test imposes $\mathcal W$ on a derivative of a polynomial once more differentiated in the same scalar. The resulting $448$ by $288$ matrix on a symmetric Hessian has rank $288$.

## Nonvanishing on the displayed representatives

If $\mathcal W(D_i A)=0$ identically, the derivative is skew everywhere. The second derivative paired with a third direction is then symmetric in the two differentiation slots and antisymmetric in the last two slots. These two transpositions satisfy the braid relation, so the tensor is zero in characteristic zero. Thus $A$ is affine in $x_i$. This is impossible if every term has degree at least two there. This applies to the first-flavour test at level 73.

For the ordered pair $(i,j)$ with $i\ne j$ apply this reasoning to $D_j A(H)$ for each $H$. If every monomial contains at least two $x_i$ and one $x_j$, some such derivative is nonzero and cannot be affine in $x_i$. For $i=j$ the vanishing would give a symmetric Hessian with skewness in the last two slots, hence zero. At least two $x_i$ suffice in this case. This also proves the equal-pair test at $(18,8,8;1,1)_{23}$.

For an unequal-pair singlet the plus and minus directions enter the symmetric tensor
$$
 D_iD_j A(X,H)+D_iD_j A(H,X).
$$
If the selected coefficient vanished, this tensor would be zero by the same symmetry and skewness argument. That would make $D_iD_j A$ antisymmetric in its colour directions. Differentiating once more in $x_i$ gives a third derivative symmetric in the first two directions and antisymmetric in the last two. It must vanish. But degree at least two in $x_i$ and at least one in $x_j$ excludes that possibility. Independently, the [differentiated symmetry matrix](wedge.py) on the three direction slots with a fixed output has rank 288 and absolute determinant $2^{120}$ in the eight-dimensional algebra.

In the balanced weights at levels 74, 94 and 126 each final flavour count is at least eleven. Adding back the replaced indices gives at least twelve in every differentiated flavour before the shears. The monomial bounds above apply to every indicated ordered pair and every singlet representative. Thus $Q_0Q_2O=-Q_1^2O\ne0$ on each of them. For any $Q_0X=-Q_1O$ one has $Q_0Q_1 X=Q_1^2 O$. The ordered coefficient of $Q_2O$ in the closed residual is forced to be one.
