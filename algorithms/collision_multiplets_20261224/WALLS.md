# The diagonal comparison at every excitation

[Degree bounds](ORIGIN.md) · [Three-colour base](../su3_lower_20261224/WALLS.md) · [Two-orbit bases](../root_collision_20261224/RANK_TWO.md#simultaneous-interpolation-on-the-two-orbits) · [Checks](graph.py)

For the first image, the preceding diagonal row has $(\theta_2,\theta_3;n_+,n_-)=(b-1,b-1;1,1)$, $Y-\theta_1=3$, $Y=k+b+4$. Use $b=6+2m$ and Coxeter number $g=3,4,6$. We show that its invariant diagonal data are a common Weyl polynomial plus diagonals of closed block products in right-spin zero for
$$
 Y\ge3b-1\quad(g=3),\qquad
 Y\ge gb,\quad Y\ \text{even}\quad(g=4,6).
$$
The assertion at $b=8$ is the linked base calculation. For $g=3$ use the extra pair rule and the omission of dot-symmetric rows allowed in that proof at every length, even where the stronger test without them passed. For even $g$ only the three original pair rules are used.

## Species and Taylor data

Separate the ordinary first scalar and ordinary field strength, with multiplicities $D,r$ respectively. The other species lists are unchanged as $b$ increases by two, and $r$ increases by two. Indeed excluding the field strength, at most two copies of the diagonal odd species $x_{12}$, three slots without the first index and two dotted slots can contribute to the second charge. The same is true of the third. At $b=8$ both charges already equal seven. Deleting the two additional copies therefore gives a bijection. In comparing the limiting lengths, $D$ increases by $2g-2$.

Use the [same triangular product reductions](../su3_lower_20261224/WALLS.md) at every $b$. In particular the replacement by a leading pair at fixed nonscalar count is triangular in the exceptional dotted species and singleton counts. The additional copies of the ordinary field strength are even. They change neither this order nor the nonvanishing leading coefficients.

On the Cartan plane at a given wall use the local scalar ratio $z=$ traceless divided by central, and field-strength ratio $y=$ central divided by traceless. In orthonormal frames the graph of the orthogonal direction is $y+z=0$. For each fixed monomial in the other slots let $p$ be its traceless count and $P(l)$ the maximum number of disjoint eligible pairs after adding $l$ traceless ordinary field strengths. Central field strengths cannot pair in this rule. Put
$$
 A_l=p+l-2P(l),\qquad M_l=\max(0,A_l-1).
$$
A coefficient of $y^i$ has $l=r-i$. We must prescribe its $z^d$ coefficients for $d<A_l$ with $d+p+l$ even. Equivalently the orders are $d<M_l$ in this parity. The rest can be supplied by block products. Omitted spin rows have no prescriptions for any $l$. At the base, $D\ge n-2$ for $n$ the number of nonscalar slots including ordinary field strengths, so the indicated powers of $z$ are available. This remains true at every step.

As $P(l)$ is nondecreasing,
$$
 A_l\le A_{l-1}+1,\qquad M_l\le M_{l-1}+1 .
$$
On restriction to the graph all jets of order less than $M_r$ are determined by the prescriptions, since $M_r\le i+M_{r-i}$. Conversely arbitrary compatible graph jets through this order are possible in local data by using only $i=0$. Compatibility means the reflection parity and transport by the Weyl group, including any determinant factors. In particular the induction hypothesis for the full data implies surjectivity onto the graph jets at the preceding $r$.

## Lifting along the graph

A polynomial in the two plane variables of bidegree $(D,r)$ restricts on the graph to a binary form of degree $D+r$ with determinant character to the power $r$, with coefficients in the remaining species. Indeed rotate the scalar through a right angle to obtain the field-strength variable along the graph. A reflection anticommutes with this rotation. Every binary form of this degree lifts by splitting monomials, then averaging over the Weyl group. The kernel consists of multiples of the invariant pairing of the two variables, of bidegree $(1,1)$.

Let $J$ be the product of the $g$ positive roots on the scalar plane. It has the determinant character, degree $g$ and a simple zero at each of the $g$ projective walls. Let $N=D+r$ at the preceding excitation and any allowed length $Y$. We lift the new prescriptions at $Y+2g$ by three steps.

1. The new graph degree is $N+2g$ and the new field-strength degree is $r+2$. Interpolate the first two Taylor orders at every wall. Any unspecified orders among these may be chosen compatibly. Degree at least $2g-1$ suffices by interpolation on the projective line followed by averaging. The remaining required jets divide by $J^2$ and require at most the old orders, since $M_{r+2}\le M_r+2$. Use the old graph surjectivity at $Y$, multiply by $J^2$ and lift the resulting graph form.
2. Subtract the lift. The residual data can be divided locally by the pairing, giving data of field-strength degree $r+1$. Their graph degree is $N+2g-2$. Interpolate order zero, then divide the remaining required graph jets by $J$. Now the determinant character is that for $r$ and the graph degree is $N+g-2$. These data lift by the old graph surjectivity at $Y+g-2$ since $M_{r+1}\le M_r+1$. This is an allowed old length also at $g=3$. Multiply by $J$, lift and restore the pairing.
3. Divide the residual once more by the pairing. The remaining field-strength degree is $r$ and the length is $Y+2g-4$. This is again an allowed old length. Use the **full** induction hypothesis and multiply by the square of the pairing.

Here the length in the induction hypothesis can always be increased by adding first scalar powers. The base assertions hold at every allowed length by the original matrix tests and triangular multiplication by the invariant quadratic in each parity.

## Local division check

To justify each division, represent the residual at a wall by a polynomial in $y$ with formal coefficients in $z$. Its graph value vanishes to the required order $M_s$ at the current field-strength degree $s$. Subtract that graph value as a series in $z$ in the $y^0$ row. This does not change a prescribed coefficient. The result is divisible by $y+z$ as a polynomial in $y$, with quotient of degree at most $s-1$. Local trivializations of the pairing can be chosen to give exactly this formula. If another quotient agrees on the required rows for degree $s-1$, multiplication by $y$ preserves $l$ and multiplication by $z$ increases $l$ by one. The bound $M_l\le M_{l-1}+1$ ensures equality on every required row of the product. The omitted rows are unchanged since the other species are fixed. All steps respect reflection parity and can be transported to the other walls. Only jets are prescribed locally. The lifted polynomials themselves are global and require no scalar denominators.

This proves the diagonal decomposition by induction. The spin projection and the triangular eliminations are those of the base calculation. The proof works with arbitrary first corrections.

## Independent wall checks

[Integral frame calculation](frames.py) constructs simultaneous Weyl averages directly at the first two excitations. The three species lists tested contain both dotted orders and, respectively, two differentiated scalars, the paired first derivatives of the first scalar, and one differentiated scalar with a doubled odd species. They are listed in the script. In simple coroot coordinates average the monomials over rotations
$$
 (x,y)\mapsto(y-x,\lfloor g/2\rfloor(y-x)-y).
$$
For each chosen wall the reflected terms agree on the prescribed rows, so the rotation sum computes the projected entries up to a common factor. The wall direction and its simple coroot give the two columns of the integral frame. Every doubled odd species contributes a nonzero frame determinant common to that block. Use the same global monomials at both wall types. The following ranks use only a deterministic subset of these columns. Every row is independent modulo $1000003$ and therefore in characteristic zero.

| $g$ | $m=1$ | $m=2$ |
|---|---|---|
| 3 | 64, 112, 64 | 120, 216, 120 |
| 4 | 144, 448, 144 | 264, 864, 264 |
| 6 | 144, 448, 144 | 264, 864, 264 |

[Local division test](graph.py) enumerates the 726 original lists and checks the graphs and multiplication by the pairing in each local polynomial degree for the first two increases in excitation. It uses exact integer rank and includes the three- and six-wall endpoints. The induction above supplies the general result.
