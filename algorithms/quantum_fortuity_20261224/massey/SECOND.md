# Sixteen primitive directions from one second differential

[Three endpoints](README.md) · [First pairs](ANOMALY.md) · [Original nine](../BIRTH.md) · [Scalar selection](../DRESSING.md) · [Two rank tests](overlap.py)

Keep four colours and the sum-of-cubes interaction. The three endpoints are a scalar bilinear $J$, the gaugino bilinear $S$, and the antisymmetric derivative
$$
 \partial_+G_-^X-\partial_-G_+^X,\qquad
 G_\pm^X=\operatorname{Tr}(X L_\pm),\quad
 L_\pm=\partial_\pm c,\quad \partial_\pm=\partial_{+\dot\pm}.
$$
All three have closed higher-colour expressions. The two adjacent products at four colours are removed at **different orders**. This produces a secondary operation at $(E,J_L,J_R)=(8,1,0)$. The following counts refer to independent directions modulo the higher-colour image, proper survivor products and translations, allowing division by the formal parameter.

| For active field $X$, then permute | Choices | Rank in the undotted projection | Rank of completed operations |
|---|---:|---:|---:|
| $J=\operatorname{Tr}(Y^2),\operatorname{Tr}(Z^2),\operatorname{Tr}(YZ)$ | 9 | 9 | 9 |
| $J=\operatorname{Tr}(XY),\operatorname{Tr}(XZ)$ | 6 | 0 | 6 |
| $J=\operatorname{Tr}(X^2)$ | 3 | 0 | 1 |
| Total | 18 | 9 | **16** |

The first row counts leading classes which **require** fortuitous completions and first lose their ancestors at order two. The last two rows count particular secondary operations whose leading classes **also admit extending product completions**. The seven additional directions are part of the 20 first visible on the [first dotted row](../CENSUS.md#the-two-later-contributions). They are included in the 105 primitive directions at these charges. They do not count seven more second differentials or seven more leading failures.

## The pair surviving to the second page

For any doublet $G_\pm$ write $\operatorname{curl}G=\partial_+G_- -\partial_-G_+$. The two known [target columns](../RELATION.md#the-two-products-in-three-colours) satisfy the exact identity
$$
 T=\operatorname{curl}(S G^X),\qquad
 P=4S\operatorname{curl}G^X-T .
$$
Use the nonzero tree and triangle factors $c_0,c_1$ of the [native calculation](../RELATION.md#how-to-check-the-matrices). On the second page $T$ vanishes by the [first preimage of $S G^X$](SPIN.md#two-ways-to-get-a-doublet). For the lifting operator $O_0=-\operatorname{Tr}(X^2 A X A)$ with $A$ the trace dual paired with $X$, the [level-14 pair](../FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) therefore gives
$$
 d_2[O_0]=\frac{16c_1^2}{3c_0}[P]
 =\frac{64c_1^2}{3c_0}[S\operatorname{curl}G^X]\ne0 .
$$
The first endpoint product $J S$ is already zero on that page. Thus on the second page with differential $d_2$ one can take zero for its primitive and $3c_0[O_0]/(64c_1^2)$ for the other primitive. In the [triple convention](README.md#what-the-operation-measures) the result is represented by
$$
 -\frac{3c_0}{64c_1^2}[J O_0]\quad
 \text{in}\quad \langle J,S,\operatorname{curl}G^X\rangle_{d_2}.
$$
The ordinary ambiguity of this operation is multiplication by closed elements on this page. In the undotted projection only $J$ times a closed leading factor at level 14 can contribute. That factor has no higher outgoing order by the slot count, and admits an actual completion. The [dual tests](../BIRTH.md#why-the-product-becomes-primitive) kill every such product. They separate exactly nine independent leading values. The other nine reduce to products already by the [overlap identity](../DRESSING.md#the-identity-behind-the-first-row).

## The completed operation

Write $\widehat O$ for the [three-row input](../BIRTH.md#completed-singlets) of $O_0$ before dressing, and use the [spin-half preimage](SPIN.md#two-ways-to-get-a-doublet) $\widehat V^X$. At four colours
$$
\begin{aligned}
 \mathbf Q\widehat O&=\hbar^2\frac{16c_1^2}{3c_0} P,\\
 \widehat O'&=\widehat O+\hbar\frac{c_1}{3c_0}\operatorname{curl}\widehat V^X,\\
 \mathbf Q\widehat O'&=\hbar^2\frac{64c_1^2}{3c_0} S\operatorname{curl}G^X,\\
 \mathbf Q\widehat L_J&=32\hbar c_1 J S.
\end{aligned}
$$
The correction is forced to occur one order earlier than the second image. The following operator is closed,
$$
 \boxed{\quad
 \widehat O'\star J-
 \hbar\frac{2c_1}{3c_0}\widehat L_J\star\operatorname{curl}G^X .
 \quad}
$$
Indeed both variations are $\hbar^2(64c_1^2/3c_0)J S\operatorname{curl}G^X$. Each positive correction to a product of the endpoints vanishes by the [marked slot count](README.md#what-the-operation-measures). Replacing either primitive by another solution of its equation adds a product of surviving states. The leading page alone does not prescribe this operation on the full complex.

For the fixed word lifts let $D_0$ be the rational tree split and $V^X,L_J$ the leading preimages. Before imposing trace identities the first variation of the boxed operation is the **whole** obstruction cochain
$$
 \frac{\hbar c_1}{3}\left(
 J\,\operatorname{curl}(D_0 V^X)
 -2(D_0 L_J)\operatorname{curl}G^X
 \right).
$$
Both terms are identities at four colours. The right side follows by the chain rule, since the two tree variations contain only scalars and ghost jets. The first and second corrections to the short preimages give exact equalities in words on all higher rows. In particular no unspecified contact term can alter this connecting class.

For $J=\operatorname{Tr}(Y^2)$ choose $Z$ as the third field in $L_J$. The [explicit corrections](contacts.py) require no contact insertion on $\widehat L_J\star\operatorname{curl}G^X$. For $J=\operatorname{Tr}(YZ)$ the same step adds 27 terms. Both completions solve the equations, with row sizes $(1,34,23)$ and $(1,44,43)$. The direct $Q_2$ is zero on these sources. The nonzero $d_2$ uses the triangle twice, including its action on the first correction.

## When the scalar trace contains the active flavour

Take $J=\operatorname{Tr}(XY)$, allowing $Y=X$. The [identity with an arbitrary test matrix](../DRESSING.md#the-identity-behind-the-first-row) supplies the column $K$ with
$$
 E=J\left(O_0+\tfrac14 t_X\,\mathrm{XAA}\right)-\tfrac13 D_0K\in I,\qquad
 D_0 E=0,\qquad t_X=\operatorname{Tr}(X^2).
$$
Here $I$ consists of four-colour identities. The rational word `XAA` denotes the trace with its two dual phases. It has a universal completion with first correction `4 A+L-` minus `4 A-L+` at four colours. Add one quarter of that extending product with $J t_X$ to the boxed operation and subtract the full boundary $\mathbf Q K/(3c_0)$. The leading term is now $E$ and hence zero at finite rank.

Write $u$ for the resulting first correction after removing the factor $\hbar c_1/c_0$, and $\rho$ for the displayed obstruction cochain divided by $\hbar c_1$. Then
$$
 D_0u=\rho-D_1 E,\qquad D_1 u\in D_U U_{\ge2}
$$
where the last inclusion views the triangle in row two, $D_U$ is the stacked universal differential in rational rows and $U_{\ge2}$ permits every later input. The two [checks](overlap.py) are as follows.

1. Reduce $\rho$ on row one by all $D_U I$, arbitrary later rows, translated classes and products on row one. The three squares give the same nonzero coset. The two different-flavour choices per active field give one nonzero coset in each permutation of character $120$.
2. Independently construct $u$ by the [scalar insertion](CHECKS.md#contact-terms) on $O_0$ and on both factors of the extending product, including $-D_1K/3$. Reduce the input modulo identities and universal cycles allowing an identity in the undotted input, then remove all survivor products and translations. The gains are again one and six. Even allowing all ordinary classical products leaves the six mixed projections.

The [full level-18 count](../CENSUS.md#removing-all-proper-products) proves that a cancellation among earlier proper products cannot add a missing column here. All remaining later rows are exhausted by translations. This is why the calculation gives the full rank, even though a second-order input correction need not be unique. The same argument explains why the first nine directions, already independent in the undotted quotient, cannot cancel any of the seven later ones.
