# A common kernel of marked expressions

[All ranks](README.md) · [Shifts](data/orders.csv) · [Colour minors](marked/remainders.txt) · [Independent common columns](marked/planes.txt)

Use the marked operation, associativity on cohomology and the [two current identities](../so7_sp3_window_20261221/MOMENTS.md) of the relative complex. An input is a polynomial in the polarized even defining traces and their translated hooks, modulo the universal hook relations. Its dimension at a fixed Taylor type and length is the stable dimension. Work in regular cohomology modulo torsion over $\mathbb Q[[\hbar]]$. Reduction modulo $\hbar$ then gives the last page by cancellation of the classical and [first pairs](FIRST.md). In particular we subtract **all incoming** orthogonal first images from the classical stable rank.

## Possible changes of a constant relation

On the kernel of reduction, divide the value of a fixed expression by $\hbar$ and reduce. Repeat on the kernel of this operation. The [linear Taylor actions on marked inputs](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) force the order-$r$ test at transposed type $t$ and letter count $Y$ to land at
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},
\qquad t_3\ge 2+r.
$$
Here and below $A=1,B=2,\ldots$ in the row-length encoding. The target is the **entire** final space. In particular a possible second term into an already generated class has to be tested for a constant relation.

Restriction to the three diagonal planes gives the same map on the two algebras. The eigenvalue pairs coincide and the additional zero weight makes no contribution. [Both diagonal frames](../so7_sp3_window_20261221/SATURATION.md#what-the-diagonal-detects) give the same [894 ranks](data/cartan.txt). These ranks bound the reduced images from below. [products29.py](products29.py) tests every input with a nonzero diagonal kernel against both final pages. There are 22 nonempty shifts on 21 inputs. For all other inputs the two reduced ranks equal the diagonal rank. Their full diagonal kernels are exact constant relations, since there is no destination at any positive order.

## First coefficients

At length ten the [first simple zero](../so7_sp3_window_20261221/SATURATION.md#the-four-simple-zero-rows) at $FCC$ gives $-112[\omega_{\rm low}]$ in the $Sp(3)$ type $EBBB_9$. A translation of a vanishing marked expression has divided reduction the corresponding translation of its first coefficient. The latter is injective on the admitted vertical strips from the nonrow bottom module by the [lowering calculation](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles). This gives one copy on each of the following inputs, reaching their full odd targets. The orthogonal reduced rank already exceeds the symplectic one by one at each.

| Input | FCC | GCC | FDC | FCCA | GDC | GCCA | FDCA | FDD |
|---|---|---|---|---|---|---|---|---|
| Target | EBBB | FBBB | ECBB | EBBBA | FCBB | FBBBA | ECBBA | ECCB |
| Components | 630 | 630 | 630 | 440 | 168 | 30 | 30 | 42 |

Their sum is 2,600. At length twelve take $C$ to be the universal complex, $I$ the specialization ideal and $Q_i$ the order-$i$ supercharge. Each reduced relation below is a classical relation since no incoming state differential lands there. Write its marked representative $P$ at leading order as $P_0=A_0+Q_0 K$ for an identity cycle $A_0\in I$. Then
$$
Q_0(P_1-Q_1K)=-Q_1P_0+Q_1Q_0K=-Q_1 A_0 .
$$
The connecting map on the finite length-eleven target is injective since $H^{11}(C)=0$. All four types have no incident state differential there. Conversely every tested identity cycle gives a relation, since $H^{12}(C)$ is spanned by the marked inputs and $H^{11}(C/I)$ is zero **at each source type**. Thus the [full first-remainder test](../so9_sp4_marked_20261221/REMAINDERS.md#the-first-coefficient) is the induced $Q_1$ on identities. Project the three removed slots alternately and the inserted two symmetrically, with the [same signed matching contraction](../so9_sp4_marked_20261221/COLOUR.md) at seven and six colours. [The replay](marked/remainders.py) checks all input and boundary dimensions against the independent endpoint calculation and the anticommutator on the full blocks.

The following entries are nonzero minors in the two residue fields. The target cohomology dimension is one in each tested case, which bounds the rational rank from above. At the empty orthogonal destination the rank is zero by dimension.

| Input | Target | $SO(7)$ at 251, 239 | $Sp(3)$ at 251, 239 | Components |
|---|---|---|---|---:|
| HCC | GBBB | $114,-2$ | $-104,44$ | 147 |
| GDC | FCBB | $82,73$ | $-72,36$ | 168 |
| FDCA | ECBBA | $-63,-21$ | $43,-69$ | 30 |
| GCCA | FBBBA | empty | $61,-104$ | 30 |

This gives $147+168+30=345$ and $2\,600+345+30=2\,975$ new reductions. All first-order gains land in odd length outside each reduced image. It remains to prove that the unused directions vanish **as the same constant combinations**.

## Why the quartic current preserves constant relations

Take the moving current of the [quartic calculation](../so9_sp4_marked_20261221/CURRENT.md). Write $C$ here for the odd generating superfield, and $\partial_{\theta_k}$ for a left flavour derivative. The action of
$$
\frac14\int d^3\theta\,\operatorname{Tr}\big(C(\partial_{\theta_k} C)^3\big)
$$
is a derivation of marked cohomology by [twisted Jacobi on the marked edge](../so_sp_product_map_20261221/SHEAR.md#the-marked-edge). The tree variation is $(\partial_{\theta_k} C)^3$, up to the common nonzero factor from the invariant form in the given group. Transpose with the defining bilinear form makes the cube skew, so no dimension-dependent trace subtraction occurs.

To control **all** coefficients on a generator, polarize its symmetric derivative slots by one odd direction $v$. Thus the generator before simultaneous translation is $\operatorname{Tr}((\partial_v C)^m)$ for even $m$. Allow exterior coefficients on the two dotted derivatives of $v$. Recover individual components by polarization, and all translations by varying the common Taylor argument of the root. In the three-dimensional flavour space choose a coordinate annihilated by both $v$ and $\partial_{\theta_k}$. This is possible on the dense set of independent flavour parts, hence polynomial continuation gives the assertion for every choice, coefficient by coefficient in the exterior parameters.

At order $n>0$ the two-insertion graph has $2n+1$ physical edges. In the unused coordinate it has $2n+1$ odd differences on $n+2$ vertices. Neither vertex differentiates this coordinate. The differences span at most $n+1$ independent linear forms, so their exterior product is zero **before** cubic integrations and common translations. The entire positive bracket on the single generator vanishes.

There is also a potential correction from expressing the tree output in the hook basis. Work at the common argument on the two formal odd directions $v,\partial_{\theta_k}$. They square to zero and anticommute. By the classical split and invariance the tree output is a closed single trace there. In the universal complex the split preserves the number of connected factors. Its one-factor cohomology is the translated hook space, so subtracting the corresponding single hook gives a split boundary with a single-trace primitive in the same two directions. Equivalently take the full stable decomposition and project the primitive to the same trace number and zero degree in all spectator coordinates. Substitution of the two directions and simultaneous translation are chain maps for the split. Each positive ordered charge on this primitive vanishes by the unused odd difference along the input path. Thus the primitive is valid for the full charge. This proves that the action on a marked polynomial agrees in cohomology with the constant derivation on universal hooks. It carries a constant relation to a constant relation on either side.

## Common columns

Use the [signed-plane frames and cubic-slot weights](../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes) at six and three planes. [planes.py](marked/planes.py) builds identical scalar multiplication and translation recipes through length twelve and excess four. The six-plane recipes attain every stable dimension used, so they determine universal coordinates. At three planes they give the diagonal ranks. For the current at excess one to two, with $X_i,B_{ij},C_{ijk}$ the ordered linear, quadratic and cubic components of the generating field on a single plane, the [two terms](../so9_sp4_marked_20261221/CURRENT.md#tree-action) are
$$
\delta X_i=3X_k^2 B_{ik},\qquad
\delta B_{ij}=3X_k^2 C_{ijk}-6X_k B_{ik} B_{jk}.
$$
Polarization and the linear Taylor actions give the horizontal three-slot projection.

[span.py](marked/span.py) starts with the exact constant kernels having no possible shift. In increasing degree apply scalar multiplication, translation and the displayed derivation to already proved relations. All three operations preserve constant relations. For each new column check zero restriction to three planes. At six planes take its coordinates in the pivot recipes. The table counts independent columns. The upper bound is the input dimension minus the larger of the two ranks after the first gains.

| Input | Stable | Diagonal kernel | Products and translations | With quartic | Upper bound |
|---|---:|---:|---:|---:|---:|
| $EED_{12}$ | 28 | 21 | 20 | 21 | 21 |
| $FDCA_{12}$ | 161 | 107 | 104 | 105 | 105 |
| $GCCA_{12}$ | 128 | 74 | 72 | 73 | 73 |
| $GDC_{12}$ | 114 | 75 | 73 | 73 | 73 |
| $HCC_{12}$ | 95 | 55 | 52 | 53 | 53 |

At $EED_{12}$ the order-two target $CCBBB_{10}$ has one surviving diagonal copy. The 21st column excludes a correction even into this earlier image. On all 16 input types at length ten the first two operations suffice. In particular the dimensions $7,17,8,16$ at $DCCB,DCCBA,DDCB,ECCB$ exclude any first gain on the predicted quotient types. Every use of a modular kernel above has a unit maximal minor of the known rational rank. Solving on that minor lifts its basis over the local ring. Thus the nonzero minors of the propagated columns certify rational lower bounds.

## Laurent and regular comparison

Choose the independent reduced columns on each side. Add the simple-zero columns divided once. At each charge their reductions are independent, including between different Taylor types. A Laurent relation among them would contradict this after clearing the lowest power. The constant kernel just proved has the complementary dimension, so its Laurent extension is the full kernel on both sides.

The two quotients by regular products in cohomology modulo state torsion each have free rank 321. Their torsion is 345 and 2,975 copies of $\mathbb Q[[\hbar]]/(\hbar)$, respectively. The marked identification from the orthogonal to the symplectic saturated image has determinant valuation $2\,975-345=2\,630$ across the window. These are orders of product zeros at the two weak ends. The state calculation has only first differentials. A genuine [second state differential](../g2_d2_20261219/README.md) involves $Q_2$.
