# One primitive copy at each end

[Classical calculation](PROOF.md#forcing-equality) · [Plane tests](PLANES.md) · [Symbolic determinant](primitive.py) · [All product ancestors](range_check.py) · [Physical products](WEAK.md)

The groups $B,C$ denote $SO(2r+1),Sp(r)$ at $r\ge5$. Use as common inputs the graded symmetric algebra on even defining traces and all their single-trace Taylor hooks. The marked evaluation uses the [ordered product](../../so_sp_product_map_20261221/README.md#the-common-domain). First remove state torsion. Then invert the loop parameter $\hbar$. A primitive in this calculation survives outside the span of these traces and all proper products of positive-level states. We check lower translations too.

## Products which first appear after division

A classically vanishing recipe with leading cochain $P_0=R+Q_0K$ has a closed identity $R$ and a universal primitive $K$ of its difference from $R$. Here $Q_0$ is the split. For the completed product $P$ with quantum differential $\mathbf Q$, evaluate at finite colour. The constant coefficient of $P-\mathbf QK$ is zero. Hence
$$
 (P-\mathbf QK)/\hbar
$$
is a closed finite cochain. Its leading class maps to $-[Q_1R]$ under the connecting map, where $Q_1$ is the first correction. The complete calculation for the [specified symplectic column](../../sp_product_family_20261221/CONTACTS.md#passing-to-every-rank) gives a pairing of $18\,247\,680$ on $Q_1R$. The same recipe survives at order zero in $B$. Its input has no fourth row, so no incoming first hit. The two translates used in [the plane calculation](PLANES.md#nine-components-and-two-translations) have no fourth row either.

To check the translates on the output side, work modulo the stable span at length $2r+3$. The first target $(2r-1,2,2,2)$ has excess two. Its possible one-box predecessors have no outside copy, by [the complete four-type list](PROOF.md#forcing-equality). Every lowering therefore kills the class in the quotient. The [translation composite](../../su_windows_20261220/PROOF.md#taylor-lowering) is positive on each allowed added box, so both required translates survive. This proves the following simple gains, one per ordinary multiplicity.

| Input of length $2r+4$ | Output of length $2r+3$ | Excess | Copies at $(2r-1,4,4;0)$ |
|---|---|---:|---:|
| $(2r,3,3)$ | $(2r-1,2,2,2)$ | 2 | 9 |
| $(2r+1,3,3)$ | $(2r,2,2,2)$ | 3 | 1 |
| $(2r,4,3)$ | $(2r-1,3,2,2)$ | 3 | 2 |

Each first coefficient is independent of the leading products. On all three inputs the generated common relations have codimension one inside the diagonal kernel. They have zero first coefficient by [the scalar and current construction](PLANES.md#generating-common-columns). At the remaining possible target $(2r-3,2,2,2,2)$, the unique first input is $(2r-2,3,3,2)$. All thirteen relations there are generated. No first coefficient reaches this fourth target. The extra four-row relation from [the symbol calculation](PLANES.md#thirteen-components-with-third-row-one) has third row one and has no possible positive shift.

## Higher coefficients and the full kernel

Use the [two Taylor currents](../../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) successively on any constant recipe whose earlier coefficients vanish in the torsion-free quotient. An order $m>0$ first nonzero coefficient from $t$ has length $Y-m$ and requires $t_3\ge2+m$. At first order an even input goes to odd length. There is no surviving odd space in $B$, and the four $C$ possibilities have just been exhausted.

At second order $t_3\ge4$ requires exactly $(t_1,4,4)$. Its target is $(t_1-2,2,2,2,2)_{Y-2}$. Each such even target injects into the diagonal on the final graph. At the distinguished weight this is [equality with the diagonal kernel](PROOF.md#forcing-equality) at that target and the absence of any surviving outside copy there. At lower-only types the target is at most the first identity length, covered by the even-row rule. Below that length there are no high coefficients. The [marked restriction theorem](../../so_sp_product_map_20261221/LOCALIZATION.md) sends a constant diagonal relation to zero after inverting the scalar discriminant. In particular its first nonzero reduction in a diagonal-injective destination would vanish there. Diagonal polynomials, including the coefficients of each exterior monomial, have no discriminant torsion. This excludes a second coefficient even into an earlier product image. No third order can satisfy the row bound.

Consequently the leading reduced kernel for $B$ and the kernel after the first remainder test for $C$ are spanned by the same constant recipes and are identically zero under the respective Laurent evaluations. Take a complement to these recipes by first choosing independent diagonal columns and then the three indicated types of additional columns. These are independent at order zero for $B$. In $C$ subtract the stated boundaries and divide the extra columns once. Their leading images are independent modulo the diagonal columns. A Laurent relation would give a nontrivial relation at the first nonzero order in one of these independent frames. This proves equality of the **whole** Laurent kernels, allowing changes of homogeneous completion and combinations mixing dot numbers.

## Which orthogonal classes were already composite

Here use $a=2r-4$ for the first row of the lowest four-row scalar image. The two first images at length $2r+2$ needed below are
$$
 f=(a,2,2,2),\qquad g=(a-2,2,2,2,2).
$$
Use the letters also for their nonzero scalar vectors from [the current calculation](SCALARS.md#first-length-on-the-orthogonal-side). In the scalar targets at length $2r+4$ the [first ranks](PROOF.md#forcing-equality) are
$$
 V=(a,2,2,2,2)\quad 2,\qquad W=(a+1,2,2,2,1)\quad 1 .
$$
By [scalar generation](SCALARS.md#two-and-four-extra-letters) these scalar hits are products of first-length hits with a quadratic. The other generating columns are actual identities, hence zero in finite cohomology. By the horizontal pair rule the only possibilities are $f$ and $g$ at $V$, and $f$ at $W$. Thus at $V$ their two projections are independent. This permits independent scalar dual functionals on them. In particular no choice of relative normalizations for $f,g$ is necessary.

We need their translated products at $Z=(a+1,2,2,2,2)$ of excess one. Use the [exterior-pair operation](../../so11_window_20261220/OPERATIONS.md#one-exterior-pair) on finite cohomology and the [transposed recursion](../../so9_sp4_window_20261221/FIRST.md#propagation-to-excess-two). The operation replaces two slots of the same exterior packet by one and kills singleton letters. Commuting it past a translation gives a sum of linear replacements on all old slots of that factor. Thus the following rows are pullbacks of **finite** dual functionals, even if the formal two-factor presentation has relations.

Number the added boxes from one through four and use zero-based row numbers in paths as in [primitive.py](primitive.py). Symmetrize boxes one and two of the quadratic and antisymmetrize the new boxes three and four. For translation on the quadratic take the sum of exchanges $(1\,4)+(2\,4)$. For translation on the original factor take the content of box four less this sum and $(3\,4)$. Indeed the content operator sums the exchanges with every earlier box. Branch off the last box. For two adjacent contents of difference $d$ (second less first), use diagonal $1/d$ and exchanged coefficient $1-1/d$ when the exchanged path exists.

| Initial factor | Row path | Last row removed |
|---|---|---:|
| $f$ | $(4,4,0,1)$ | 1 |
| $f$ | $(0,4,0,4)$ | 0 |
| $f$ | $(0,4,1,4)$ | 1 |
| $g$ | $(0,0,0,1)$ | 1 |

Keep the two translation placements on the $f$ path $(0,4,4)$ in the order quadratic then first factor, followed by first-factor translation on $f$ at $(4,4,0)$ and on $g$ at $(0,0,0)$. The matrix is block diagonal. Its final entry is $4a/(a-1)$. Its other block is
$$
\begin{pmatrix}
-\dfrac{a(a+2)}{2(a-1)(a+4)}&
 \dfrac{a(a+2)}{2(a-1)(a+4)}&
 \dfrac{a(3a+10)}{(a-1)(a+3)}\\
-\dfrac{(a+5)^2}{(a+4)^2}&
-\dfrac{(a+5)(a^2+4a+1)}{(a+4)^2}&
-\dfrac{2(a+5)^2}{(a+3)(a+4)}\\
 \dfrac{5(a+5)}{4(a-1)(a+4)}&
-\dfrac{5(2a^2+5a-1)}{4(a-1)(a+4)}&
 \dfrac{5(a+5)}{2(a-1)(a+3)}
\end{pmatrix}.
$$
Hence the determinant of all four tests is
$$
 \frac{60a^3(a+3)(a+5)^2}{(a-1)^3(a+4)^3}>0,\qquad a\ge6.
$$
All branches used on the original factors and on the resulting four columns fit the three-flavour, two-dot hook. The auxiliary test operates before graded specialization. It preserves the four independent columns there. By the derivation property of $d_1$ each product of a first image with a translated quadratic, or of a translated first image with a quadratic, is an actual first image from a proper product.

Conversely, for the five outside copies at $(2r-2,3,3,2)_{2r+4}$ any proper product outside the stable span must use an outside factor of length $2r+2$ and a quadratic. There is no shorter outside factor. [The exhaustive check](range_check.py) removes the horizontal pair for the scalar quadratic and uses $[2,1]=[2][1]-[3]$ for its first translation. A twice-translated quadratic would need an outside factor of excess zero, which is absent. Every entry below has multiplicity one.

| Outside factor | Excess | Quadratic excess |
|---|---:|---:|
| $(2r-2,3,3)$ | 2 | 0 |
| $(2r-3,3,3,1)$ | 2 | 0 |
| $(2r-4,3,3,2)$ | 2 | 0 |
| $(2r-3,3,3)$ | 1 | 1 |

The four product sources exhaust the upper bound and $d_1$ is injective on their span modulo stable products. Of the five outside classes the one surviving the first differential was already classically primitive. A translation from a lower outside copy at this length cannot add a column. The possible outside parents at excess one have first ranks two and one into $V,W$, exhausted by the scalar products just proved. Every other parent is stable. At the symplectic end $2r+3$ letters cannot split into an outside factor and a positive-level factor, and no outside predecessor has excess one.

## What the quotient counts

At lower levels every surviving class is generated by marked traces over the Laurent field. A proper product or a translation from below therefore lies in their image. The remaining quotient in the chosen range has one lowest copy on each side. It occurs at level $4r+14$, $2J_L=2$, $J_R=0$, conserved highest triple $(2r-1,4,4)$. Its flavour dimension is
$$
 \frac{(2r-4)(2r-3)}2=(r-2)(2r-3).
$$
At rank four the [nine-colour input](../../so9_window_20261221/data/so9.json.gz) has 73 classical copies at $FCCB_{12}$, 69 stable and 72 in proper products. The [three outgoing images](../../so9_sp4_window_20261221/FIRST.md#upper-bounds) are products. At rank three the [orthogonal bottom](../../so7_sp3_window_20261221/PHYSICAL.md) is classically a product involving a factor that lifts. The survivor becomes primitive in the quantum product algebra. At both small ranks the protected quotients are computed by the earlier full windows. Equality of the quotient representations leaves the normalization and the duality transport of their generators open.
