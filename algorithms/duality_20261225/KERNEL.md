# Identifying the protected trace expressions

[Prediction](KERNEL_TEST.md) · [Plane calculation](occupied.py) · [All spins](FAMILY.md) · [Physical scope](PHYSICAL.md)

Work in the [ordered relative theory](../n4_d2_20261219/WARD.md) with its marked product and [two Taylor currents](../so7_sp3_window_20261221/MOMENTS.md). At rank $r\ge5$ take $R_i+J_L=(2r-1,4,3)_i$ and $J_R=0$. In the [common domain](../so_sp_product_map_20261221/README.md#the-common-domain) keep all even defining traces and their translated single-trace hooks. We prove that the two kernels after removing state torsion and extending to $\mathbb Q((\hbar))$ coincide. Here $\hbar$ is the original loop parameter. At ranks three and four use the [three-plane](../so7_window_20261221/level30/RING.md) and [four-plane](../so9_sp4_window_20261221/SATURATION.md) calculations.

## A bound using only the coefficient with every plane occupied

Fix the common dotted count $s$, letter number $Y$ and twice the left spin $e=2r+6-s-Y$. On one plane let $H$ be the span of the translated trace polynomials, keeping their full weights. They are independent in a hook basis by the [circle calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations). Embed $H$ in the vector space of all positive even-length plane monomials in the graded jets. On $r$ planes each such defining trace takes twice the sum of its one-plane values. For a column with $n$ traces factor out the nonzero $2^n$ during row reduction only.

Sort terms in the polynomial by the number of distinct planes actually occupied. For $n\le r$ the component on $n$ distinct planes is the graded symmetrization of the $n$ single-trace factors. This map is injective on their graded symmetric power. Consequently a relation is determined by its terms with $n>r$. In the component using $r$ distinct planes the unknown terms with $n\le r$ contribute only products in the graded symmetric power of $H$. Project out this subspace. Every relation among the restricted products gives a vector in the kernel of the resulting matrix on the $n>r$ columns.

When $e>0$, $Y\le2r+5$ and $Y$ is even. Thus the only possible high terms have $r+1$ or $r+2$ traces. The former must merge two factors to occupy exactly $r$ planes. The latter must merge three, or two disjoint pairs. Sum over all such set partitions with the Koszul signs. At $e=0$ every merged factor belongs to $H$ and the projected test is zero. The high column count itself suffices. At $Y\le2r$ no high terms occur.

[The program](occupied.py) constructs a basis of each hook from all divided Taylor translations. The pivot words give coordinates on this basis, and the other words complete it to a basis of the full one-plane space.

* At $1000003$ multiply only the groups being merged. Express the resulting words in the completed basis and discard terms consisting entirely of hook factors.
* At $1000033$ reverse both pivot choices and translation order. Expand every factor into raw monomials first. Recursively assign the next trace either a fresh plane or each already occupied one. From each monomial with $r$ planes extract a distinguished occupied plane of length at least four, retaining all choices with their signs. Take its quotient by $H$, leaving the other factors as raw words. This vanishes on every contribution from $r$ separate hooks.

All denominators are units at the working prime. The hook dimensions are checked by [the tableau formula](FAMILY.md#universal-count). A pivot basis therefore lifts, including its complementary projection. The modular ranks are lower bounds on the corresponding rational ranks.

## The rank bounds

Each cell is the number of columns with more than $r$ traces minus the rank just obtained. The entry equals the loss of the symplectic classical marked image computed **independently** by the [finite identity complexes](../so_sp_magnetic_20261223/RANKS.md). Those relations vanish on the diagonal, giving the opposite inequality. The extra zero test at $s=0,e=4$ is included.

| $s$ | $e$ | $Y-2r$ | $r=5$ | $r=6$ | $r=7$ | $r=8$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 6 | 347−0 | 370−0 | 376−0 | 377−0 |
| 2 | 0 | 4 | 189−0 | 190−0 | 190−0 | 190−0 |
| 3 | 1 | 2 | 32−20 | 32−20 | 32−20 | 32−20 |
| 1 | 1 | 4 | 2532−1087 | 2589−1127 | 2593−1130 | 2593−1130 |
| 2 | 2 | 2 | 1079−968 | 1080−969 | 1080−969 | 1080−969 |
| 0 | 2 | 4 | 761−427 | 779−442 | 780−443 | 780−443 |
| 1 | 3 | 2 | 1639−1555 | 1643−1559 | 1643−1559 | 1643−1559 |
| 0 | 4 | 2 | 67−67 | 67−67 | 67−67 | 67−67 |

For $r\ge9$ there are seven slots other than the first flavour $X$. Among $n\ge r+1$ factors at most seven contain such slots and at most two have length greater than two, since $Y\le 2r+6$. Hence every upper monomial contains $\operatorname{Tr}(X^2)$. Differentiation in that generator is injective on these monomials together. Terms with at most $r$ factors contribute only terms with at most $r-1$ factors. The derivative of a diagonal relation is a diagonal relation at rank $r-1$ by the [extra-plane coefficient](../sp_product_family_20261221/DELETION.md#descent-and-highest-weight). The dimension of the diagonal kernel cannot grow. The matching lower bound stabilizes at eight by [the endpoint proof](../so_sp_magnetic_20261223/RANKS.md#why-the-finite-test-suffices).

Thus the symplectic classical kernel equals the diagonal kernel in every indicated weight. All maps commute with compact rotations. The result holds separately on every compact summand containing that magnetic weight. At the level of Taylor multiplicities, the same conclusion follows by containment and the sum of the nonnegative defects times their strictly positive weight multiplicities.

## Passing to the Laurent kernel

Use the [first and last maps](TERMINAL.md). On the orthogonal side the kernel at leading order after state pairs are removed consists of the classical relations and the preimages of the incoming hits. All these vanish on the diagonal by the [image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). For every diagram and length [the comparison](family.py) gives
$$
 \begin{aligned}
 &\text{orthogonal loss in the stable image}
       +\text{orthogonal incoming rank}\\
 &\qquad=\text{symplectic loss in the stable image}
       -\mathbf 1_{\{t=(2r,3,3),\ Y=2r+4\}} .
 \end{aligned}
$$
Here $t$ denotes the transposed Taylor diagram. Thus both reduced kernels are precisely the same diagonal kernel except for one line at the displayed type. In that type the [full first coefficient calculation](../so_sp_product_map_20261221/README.md#classical-kernels-and-first-remainders) identifies the symplectic kernel after the first test with the orthogonal reduced kernel. It tests the entire kernel, including its homogeneous ambiguities.

For a constant kernel expression, after removal of state torsion a first nonzero term of positive order $m$ in the marked evaluation would have length $Y-m$ and would require $t_3\ge2+m$ by the [two-sided current identity](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product). Here $t_2+t_3+\cdots\le7$, so $t_3\le3$. Only $m=1$ is possible. The orthogonal odd space vanishes. The sole symplectic odd space is the already tested target $(2r-1,2,2,2)$ of length $2r+3$. There is no other source at shift one. Hence all the common kernel expressions vanish identically over the Laurent field.

Take independent diagonal columns and one extra column at the exceptional input. The latter is independent at the orthogonal reduction, and independent after one division on the symplectic side. Nonzero first reductions imply Laurent independence even against combinations mixing dot counts. This proves equality of the entire kernel. All survivors are spanned. In these bases the unique map prescribed by identical trace expressions has entries one on the common units and $\hbar$ on the exceptional line. The two [dominant magnetic weights](FAMILY.md#compact-multiplicities) in this window carrying the extra line belong to a single flavour representation. Count it once in the complete compact sum.
