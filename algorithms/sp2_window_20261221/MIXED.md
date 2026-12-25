# A Cartan-visible class outside the marked image

[Prediction](MIXED-TEST.md) · [Computation](mixed.cpp) · [Two-field output](mixed.txt) · [Cartan ranks](data/cartan.txt)

Use the [Taylor multiplicities](RANKS.md) of $Sp(2)$ or $SO(5)$ and write $\rho_C$ for restriction to Cartan-valued letters. For $CCCAA_8$ at level 24 the full restriction and the restriction of stable traces have ranks three and two. Thus the third class survives restriction although the marked traces miss it. It is outside the Laurent marked image. This is a failure of generation before localization, consistent with [reconstruction after inverting a scalar discriminant](../so_sp_product_map_20261221/LOCALIZATION.md).

## Proof by the first mixed product

Take a basis of the $612-609=3$ source classes by splitting the full kernel modulo the incoming image. Multiply each by the polarized quadratic and project to $ECCAA_{10}$. For a fourth column take the $104-103=1$ class at $DCC_8$, translate to $DCCA_8$ and multiply by the same quadratic into $ECCAA_{10}$. This column has zero Cartan value because $DCC_8$ has zero diagonal image. Translation and multiplication commute with classical restriction.

The full target dimension is
$$
13746-9025-4711=10 .
$$
The diagonal word rank there is nine. Hence the Cartan kernel has dimension at most one. The four columns are closed. After applying the left kernel of all incoming columns, the indicated four rows have the following determinants.

| Prime | Rows, zero-based | Determinant in the residue field |
|---:|---|---:|
| 251 | 45, 46, 410, 47 | 207 |
| 239 | 45, 46, 419, 47 | 15 |

For example the first determinant is
$$
\det\begin{pmatrix}
-2&114&-62&63\\
119&-83&27&-51\\
-7&-78&-107&70\\
27&78&-71&43
\end{pmatrix}
\equiv207\pmod{251}.
$$
Both incident ranks are exact at each source and destination. The fourth column therefore spans the entire rational kernel of restriction at the target, and the mixed map from the three-dimensional source is injective modulo that kernel. Consequently $\rho_C$ is injective at the source. The full diagonal space there has dimension three and the stable part has dimension two. This proves both registered rank predictions. Multiplication in the opposite order along $DCC_8,ECCA_{10},ECCAA_{10}$ gives zero since $H^{10}(ECCA)=0$.

The marked diagonal image depends only on the defining trace labels, with no dependence on $\hbar$. The [global restriction](../so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) of a Laurent combination of marked products has every coefficient in that image. Any regular lift of a third source class outside the stable span has constant diagonal term outside that image. This excludes generation even with poles. At level 28 its product lies in a fully marked sector, where the possible first correction in $DBBBAA_9$ is invisible on the diagonal. The rank test alone leaves that correction open.
