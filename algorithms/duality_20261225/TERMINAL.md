# Ten last pairs at every rank from five on

[Spin table](spins.csv) · [Earlier two maps](../so_sp_magnetic_20261223/FIRST.md) · [Prediction](FINAL_ROW_TEST.md) · [Coefficient check](terminal5.py)

Use $r$ for the rank of $SO(2r+1)$, $e=2J_L$ for twice the left spin weight and $Y$ for letter number. Keep $R_i+J_L=(2r-1,4,3)_i$ and $J_R=0$. In the [classical identity calculation](../so_sp_magnetic_20261223/RANKS.md#from-finite-identities-to-the-physical-spaces) only three transposed Taylor diagrams can contribute to the rank from $e=1$ to $e=0$. The first differential $d_1$ preserves $Y=2r+4$ here. The table gives its full rank on each multiplicity space and the number of copies at these magnetic charges.

| Source | Target | Rank | Copies |
|---|---|---:|---:|
| $(2r-1,3,3)$ | $(2r-2,2,2,2)$ | 1 | 5 |
| $(2r-2,4,3)$ | $(2r-3,3,2,2)$ | 1 | 3 |
| $(2r-2,3,3,1)$ | $(2r-3,2,2,2,1)$ | 1 | 2 |

The first row follows from the [quadratic multiple](../sp_product_family_20261221/CURRENT.md#the-terminal-quotient) and the second from the [mixed quadratic](../so_sp_magnetic_20261223/FIRST.md#the-new-scalar-product). The last row needs a fifth polarized label.

## A coefficient in the terminal quotient

Start with the [orthogonal current](../orthogonal_current_20261220/PAIR.md#current-residue) at source $(2r-3,3,3)$, letter number $2r+2$. Its multiplier is $-12(2r-1)$. Write $f$ for its image of type $(2r-4,2,2,2)$, suppressing this multiplier. Use the [same ordinary polarization](../so_sp_magnetic_20261223/FIRST.md#the-new-scalar-product) with first scalar $X$, next two scalars $Y,Z$ (in trace words only), and $W$ for the symmetric ordinary pair after removing the two odd dotted polarizations. Use $V$ for a fifth ordinary label.

The first map is a derivation and kills the quadratic. Thus the projection of
$$
 f\,\operatorname{Tr}(XV)
$$
onto $(2r-3,2,2,2,1)$ is in its image. To check this assertion under specialization, the full image is a Taylor submodule and multiplication by the entire quadratic multiplet preserves it. On ordinary slots the required horizontal strip adds boxes in rows one and five. The source strip adds them in rows one and four. All intermediate shapes fit the three-flavour, two-dot hook. Ordinary multiplicities in those shapes are preserved by [graded specialization](../transfer_20261212/SP.md#1-exact-test-on-the-identity-complex). In particular the fifth label does not prescribe an extra physical flavour. For the raw current all summands obtained by the first horizontal pair have fourth row at most two. Restoring the two opposite dots embeds their multiplicities. Intertwining kills every summand except the current type in the finite quotient. Multiplication by the closed trace preserves those zeros.

First use rank four. At target $(5,2,2,2,1)$ the [nine-colour cochains](../so9_window_20261221/data/so9.json.gz) give identity dimensions $4,8,4$ at lengths $10,11,12$, with split ranks $4,4,0$. Thus there are no terminal relations in the one-dimensional stable component.

Take the trace lengths $(4,2,2,2,2)$. For trace $i$ let $v_i$ be its polarization vector in the basis ordered $X,Y,Z,W,V$. A bracket denotes the determinant on the first as many components as entries, in that vector order. Pair with the highest dual
$$
 [12345][2345](v_1^1)^3.
$$
Its column heights are $5,4,1,1,1$. Use the [symmetric trace pairing](../sp4_product_20261221/CURRENT.md#multiplication-before-translation), dividing by each trace multinomial and multiplying by the stabilizer order divided by $4!$. Ordering within each trace kills split boundaries.

Use the [original pencil](../orthogonal_current_20261220/IDENTITIES.md#the-connecting-map) with the three auxiliary rows $U_i$ in the $H,E,F$ basis and external row labels $i=1,2,3$. Write $G_{ij}=\operatorname{Tr}_2(U_iU_j)$. Write $P_t$ for the mixed derivative with one $W^2$ path. The odd polarization gives $2P_t$. In the above test $V$ lies on the quadratic spectator $XV$. The mixed path must occupy a separate quadratic since the long trace contains at least three $X$'s. The remaining terms of the trace logarithm have coefficients $-1/4$ on the ordered quadratic with one Gram entry and $-1/16$ on the ordered quartic with two entries. Each row below includes $WW,XV$.

| Other three trace words | Dual | Coefficient before applying the marker differential |
|---|---:|---:|
| $XXXX,YY,ZZ$ | $-1/2$ | $-G_{11}^2G_{22}G_{33}/128$ |
| $XXXX,YZ,YZ$ | $1/4$ | $-G_{11}^2G_{23}^2/64$ |
| $XXXY,XY,ZZ$ | $1/16$ | $-G_{11}G_{12}^2G_{33}/16$ |
| $XXXZ,XZ,YY$ | $1/16$ | $-G_{11}G_{13}^2G_{22}/16$ |
| $XXXY,YZ,XZ$ | $-1/32$ | $-G_{11}G_{12}G_{23}G_{13}/8$ |
| $XXXZ,YZ,XY$ | $-1/32$ | $-G_{11}G_{12}G_{23}G_{13}/8$ |

Hence the full polynomial tested is
$$
 \frac{G_{11}}{256}
 \left(
 G_{11}G_{22}G_{33}-G_{11}G_{23}^2-G_{22}G_{13}^2-G_{33}G_{12}^2
 +2G_{12}G_{23}G_{13}
 \right)
 =-\frac{G_{11}(\det U)^2}{128}.
$$
The auxiliary trace form has determinant $-2$. [The direct expansion](terminal5.py) verifies all 42 nonzero coefficients and the vanishing of the remaining coefficients. The original marker differential gives $-135/4$. The two [inverse-form and radial tests](../sp_product_family_20261221/CURRENT.md#evaluating-the-same-differential) give $-135/8,-45/2$.

## Every larger rank

Delete $r-4$ whole $\operatorname{Tr}(X^2)$ factors with multiplicity and project to the rank-four target. The [two-plane coefficient](../sp_product_family_20261221/DELETION.md#descent-and-highest-weight) respects every finite relation and split boundary. The spectator contains $V$. Each deletion acts on the pencil by $-G_{11}/4$. A type contributing to the highest projection can add at most $2(r-4)$ first-row boxes. The initial weight already requires all of them. Thus the test sees only $(2r-3,2,2,2,1)$ at the initial rank.

Let $F(U)=G_{11}^{r-3}(\det U)^2$ be the original differential polynomial and $[U^\alpha]F$ its coefficient for the nine marker exponents $\alpha$. Applying it to the deleted answer gives
$$
 -\frac{(-1/4)^{r-4}}{128}
 \left.F(\partial_U) F(U)\right|_{U=0}
 =
 -\frac{(-1/4)^{r-4}}{128}
 \sum_{\substack{\alpha\in\operatorname{supp}F\\\mathrm{marker\ monomials}}}
 \alpha!\,\big([U^\alpha]F\big)^2
 \ne 0.
$$
All coefficients are real integers. At ranks $4,5,6$ the answers before the common current multiplier are $-135/4,756,-35235$. This proves the last row. All three rows attain the independent upper bounds. The total last rank is $5+3+2=10$. At rank four the mixed quadratic in row two vanishes and the rank is seven. At rank three the earlier full table gives zero.
