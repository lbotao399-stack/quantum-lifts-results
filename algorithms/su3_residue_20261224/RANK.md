# Exact second rank in the sign opposite to length

[Examples](README.md) · [Count and factor checks](threshold.py) · [Source](SOURCE.md) · [First image](FIRST.md)

For every integer $k\ge10$ the whole $C=(-1)^k$ part of the source
$$
 (10+k,8,8;0,0)_{13+k}
$$
has dimensions $125,91,90$ on $E_1,E_2,E_3$ respectively. Here $C$ is minus transpose on the letters. There are no incoming positive-order images at zero dotted degrees. The two outgoing ranks are **34 and 1**. This computation gives no upper bound on the other sign at $k=10$.

## Source injectivity at the endpoint

At $k=10$ the polynomial source injects into the comparison cone. Indeed column one of the reduced gauge complex has no incoming Lie cohomology differential. Its Laurent terms have the ordinary sign by [the sign calculation](../su3_lower_20261224/ORIGIN.md#computing-the-linear-split-first), here negative in the source. The chosen sign is positive. The comparison on the block and diagonal side holds by [the source proof](SOURCE.md).

At $(20,8,8;0,0)_{22}$ in the preceding diagonal row, the [leading products and Weyl matrices](../su3_lower_20261224/WALLS.md) leave at most one dimension. All twelve species lists are checked directly. Among 691 unpaired rows only one $11$ by $11$ matrix has a deficit, of one. These are lower bounds on rational ranks from nonzero minors. The [transported residue](SOURCE.md#transport-by-the-cubic) uses this entire dimension and excludes it from the polynomial image. Hence restriction to Levi cohomology is injective as well as surjective on the specified sign. At $k\ge11$ use [the earlier comparison](../su3_lower_20261224/README.md#lifting-the-source-directly).

In the Levi algebra a central letter has sign minus while the simple factor has sign plus. Thus every simple component has odd length and vanishes on the diagonal. The [odd block count](../su3_collision_20261224/README.md#full-source-and-both-incident-first-maps) gives exactly 125 independent classes. The smallest central first-scalar exponent is $k-2$. Of the 125, exactly 34 have positive excitation and zero or one graviton. They have independent first images by [the block theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md), hence also before restriction. One class has positive excitation and two gravitons, precisely $t^k w^2 O_1$. Its first image is zero and its second is nonzero by [the new endpoint](FIRST.md) and [the earlier result above it](../su3_lower_20261224/README.md). The remaining 90 have excitation zero.

## Two three-colour inputs for all 90 classes

The [level-30 and level-32 inputs](SOURCE.md#a-nonzero-residue-at-four-units-of-each-remaining-flavour) restrict to nonzero multiples of $t^3 O_0$ and $t^4 O_0$. At level 32 the full restriction follows also by the odd basis. The first translation of $O_0$ would require four first indices on three central letters. Both inputs survive the first and second differentials by the existing [three-colour calculation through level 36](../su3_window_20261221/level36/README.md). In fact their first targets already have classical dimensions zero. The second statement uses the complete second-order test in that calculation.

Write $t_i$ for the three central scalars and $t=t_1$. Multiplying by $p=\operatorname{Tr}x_1^2/2$ or $q=\operatorname{Tr}x_1^3/3$ supplies $3t^2$ or $-2t^3$ on $O_0$, since $sO_0=0$ for the simple scalar square $s$. Thus the two inputs generate $t^nO_0$ for all $n\ge3$. Flavour polarization supplies $f(t_1,t_2,t_3)O_0$ for every homogeneous scalar polynomial of degree at least three. All these operations preserve survival through the two equations by the [marked chain product](../centralizer_20261222/CHAIN.md#marked-multiplication) and the ordinary flavour action.

Order the threshold basis by the number of odd translations on the simple primary. When applying translations to a polarized input, its term with all translations on $O_0$ is the specified translated primary times the old scalar polynomial. Every other term has fewer simple translations.

A simple scalar trace or one of its first translations annihilates $O_0$ by the [odd spectrum](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) at length nine and total exterior degree fourteen or fifteen. To multiply such a factor by a translated $O_0$, commute the translations successively using the Leibniz rule. Each surviving term puts at least one translation on that factor. A twice-translated quadratic is a linear combination of the gravitons $w_i=(w_2)^i$, which further odd translations kill. In particular these multipliers strictly lower the number of simple translations. The filtration is preserved under further such products. This justifies dropping simple scalar traces and their first translations in the associated graded calculation below.

## Leading products

For the central letters write $c_{ij}=L_jt_i$ for $i<j$ and $c_{123}=L_3L_2 t$. Keep the number of simple translations fixed and take the terms of **least** central two-index fermion degree. At this stage scalar coefficients are freely available whenever the unused scalar seed degree is at least three. Each coefficient multiplying a product is implemented by a polarized seed before translation. No division by $t$ is required.

The first translates of $p$ divided by six give $t c_{12},t c_{13}$. The restriction of $\operatorname{Tr}(x_1x_2)/6$ on this graded piece is $t t_2$. Translating that quadratic by $L_3$ gives $t c_{23}+t_2 c_{13}$. Thus $t^2 c_{23}$ is available by multiplying the latter expression by $t$ and subtracting $t_2(t c_{13})$.

For the twice-translated invariants $D_2=L_3L_2p,\ D_3=L_3L_2q$ take their leading terms at central fermion degree zero. They satisfy
$$
 \begin{pmatrix}t&1\\2t&-1\end{pmatrix}
 \begin{pmatrix}w_1+6t c_{123}\\2t w_1-6t^2 c_{123}\end{pmatrix}
 =\begin{pmatrix}3t w_1\\18t^2 c_{123}\end{pmatrix}.
$$
The omitted terms have two central fermions. Cyclic permutations of $D_2$ give $w_i+6t_i c_{123}$ at this degree. Multiplying by $t^2$ and using the second output of the matrix also gives $t^2w_i$ for $i=2,3$.

Take a basis element with central powers $(p_1,p_2,p_3,h_{23},h_{12},h_{13},f)$ in the order $t,t_2,t_3,c_{23},c_{12},c_{13},c_{123}$, and graviton powers $r_1,r_2,r_3$. The required power of $t$ for the above leading products is at most
$$
 h_{12}+h_{13}+2h_{23}+2f+r_1+2r_2+2r_3 .
$$
At $k=10$ subtract this expression from $p_1$. The frequencies among the 90 basis elements are

| Power left | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|
| Multiplicity | 7 | 23 | 24 | 19 | 17 |

Every scalar coefficient therefore comes from an allowed polarized input. Increasing $k$ adds one to the spare power per step. Each construction has the desired leading monomial, and all other terms have fewer simple translations or, at the same number, more central fermions. These are finite triangular systems. They span the 90 threshold restrictions, and by injectivity they span the 90 classes in the polynomial source. The generating inputs and products pass both equations. Together with the 34 first images and the one second image this proves the two ranks.
