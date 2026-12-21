# Lower relations and a quartic current

[Product ranks](README.md) · [Division test](REMAINDERS.md) · [Two-field ranks](planes/receipt.txt)

A liftable leading relation is the constant term of a series of marked inputs evaluating to zero in regular cohomology modulo torsion. The corrections can differ between the two groups. Work at each charge over $\mathbb Q[[\hbar]]$. By the [filtration calculation](../so9_sp4_33_20261221/PRODUCTS.md#mixed-relations) a leading relation lifts if there is no possible positive increase on its Taylor type. This follows also by diagonalizing the map over the power series ring. Only a nonzero elementary divisor of positive valuation can prevent a lift.

## Acting on a lift

Use the [relative dressed bracket and its two-insertion identity](../so_sp_product_map_20261221/SHEAR.md#the-current-and-its-first-moment), the [linear Taylor actions](../so7_sp3_window_20261221/MOMENTS.md), and the protected single traces in the same conventions. With $C$ the odd superfield, $\theta_k$ a flavour coordinate and $\partial_{\theta_k}$ its left derivative, take the moving insertion
$$
\frac14\int d^3\theta\,\operatorname{Tr}\!\left(C(\partial_{\theta_k} C)^3\right).
$$
We also use the same integrand multiplied on the left by $\theta_h$ for $h\ne k$. Only the first field can supply $\theta_k$. Its integration leaves the corresponding translated component of $\operatorname{Tr}((\partial_{\theta_k} C)^4)/4$ with the exterior orientation sign. There is no undifferentiated ghost. These insertions are closed by the single-trace identity. The bracket with either is a regular chain operation. The relative argument applies since each remaining current slot is differentiated and a cubic survivor without positive dotted degree gives a zero current form. The bracket specializes with the trace identities.

In the universal complex, marked products span regular cohomology. Indeed their reductions form a basis of classical cohomology and each has a closed lift. At each order remove the corresponding products and a boundary, then divide the remaining cochain by $\hbar$ and iterate. The same reduction on a possible primitive removes leading closed terms, excluding torsion. Thus applying the bracket to a lifted relation again gives a lifted relation after expansion in universal products. For a common leading relation the two expansions can have different positive coefficients. Their **reductions** are given by the same tree action: the product of three equal differentiated fields lies in the adjoint because its form transpose is its negative. There is no dimension-dependent trace subtraction. Any overall nonzero colour-form factor leaves the resulting space unchanged. No rule for separate positive contact coefficients is needed.

## Tree action

Vary the first field or any of the other three fields. Moving the odd derivative onto the first field by parts gives the same term, since its square and its derivative on $\theta_h$ vanish. Cyclicity cancels the factor $1/4$. The two field variations are $(\partial_{\theta_k} C)^3$ and $\theta_h(\partial_{\theta_k} C)^3$ with the common insertion orientation understood.

On one diagonal plane let $X_i,B_{ij},C_{ijk}$ be the coefficients of $\theta_i,\theta_i\theta_j,\theta_i\theta_j\theta_k$ in $C$, in the indicated order with alternating extension. The first variation is odd. Passing it through the exterior coordinates gives
$$
\delta X_i=3X_k^2 B_{ik},\qquad
\delta B_{ij}=3X_k^2 C_{ijk}-6 X_k B_{ik}B_{jk}.
$$
In the second variation, denoted here by its action on the slots containing $h$, one gets
$$
\delta X_h=X_k^3,\quad
\delta B_{hi}=3X_k^2 B_{ki},\quad
\delta C_{hij}=3X_k^2 C_{kij}-6X_k B_{ki}B_{kj}.
$$
The minus six comes from the two ordered linear factors, each with an odd coefficient, in the exterior quadratic term of the cube. [variation.cpp](planes/variation.cpp) uses the first two formulas with their common factor three removed. [moment.cpp](planes/moment.cpp) selects one of four slots on two doubles, or one of three slots on a triple, before the exterior projection. The three weights are $4\cdot3=12$, $3\cdot3=9$, $3\cdot(-6)=-18$.

For $HDAA_{12}\to GECA_{14}$ use $A=1,B=2,\ldots$ for the transposed row sizes and the subscript for the length. Deleting one slot from $HDAA$ to fit inside $GECA$ forces $GDAA$. Appending three symmetric slots gives a horizontal strip. The input has $213-198=15$ common leading relations, all liftable since the third row has length one.

Here is why the restriction $h\ne k$ allows that projection. Polarize the three inserted slots after Taylor transposition. The tensor of the operation is a symmetric cube and a dual slot. The linear Taylor actions preserve the spaces of liftable reductions. They generate the orbit of the off-diagonal operation, hence the span of $v^3$ with a functional annihilating $v$, for an even Taylor vector $v$ with arbitrary exterior parameters in the odd directions. To check the span, pair with a vector-valued homogeneous cubic. Its value on $v$ must be parallel to $v$. In polynomial coordinates, localize at any nonzero even coordinate and divide its component by that coordinate. The ratios agree on overlaps. Two independent even coordinates are relatively prime on each exterior coefficient, so the common ratio is a polynomial of degree two. The annihilator consists exactly of the multiples of the identity vector by quadratics. Thus only the contraction to a symmetric square is missing. This contraction would add two boxes to $HDAA$ without a deletion, impossible since $HDAA$ is not contained in $GECA$. The projected operation therefore tests an actual combination of liftable relations.

## Seven and four planes

[assembly.py](planes/assembly.py) uses signed permutations of $n=7,4$ planes. A conjugacy class is specified by the lengths of its positive and negative cycles. On the defining representation a cycle of length $k$ and sign $\epsilon$ contributes $k\epsilon^{j/k}$ to the trace of the $j$-th power when $k$ divides $j$, zero otherwise. The program uses the two rim-hook recursions for the signed permutation characters, weighting a removal in the second partition by the sign of the cycle. It verifies the complete character Gram matrix and the tensor edges. A step moves one box between the two diagrams of a bitableau shape. For a fixed last plane the inclusion replaces the last box and preserves the common prefix. Conjugating by the transposition of the last two planes gives the penultimate-plane operation. By permutation covariance equality and inequality of two plane labels exhaust the exchange equations. The program solves them on every different two-box suffix and checks full column rank.

For a step between shapes $i,j$ let $D_j$ count standard bitableaux of shape $j$ and $h$ count common prefixes of length $n-1$. The composition with the reverse step summed over the $n$ planes commutes with the group and has trace $nh$. Its value on $j$ is $nh/D_j$. This gives both required diagonal tensors.

* For a polarized power fix the final plane and use the prefix of the trivial representation. The reverse projection contributes $D_j/n$ at each step. Summing the last plane multiplies the trivial output by $n$. The even defining trace counts the two paired eigenlines. The common factor two per scalar trace is implicit in the recipe coordinates on both plane sets.
* To replace one plane slot by three copies on the same plane, resolve the path $i\to q\to r\to j$. For the last plane the three forward steps agree with the direct step exactly on the prefixes common to all four shapes. If absent the coefficient is zero. Otherwise the trace of both extra forward-reverse projections gives $D_qD_r/(nh)^2$. Indeed a step with both endpoint shapes fixed has just one common prefix **shape**, so all $h$ tableaux at that shape contribute together.

[planes.cpp](planes/planes.cpp) constructs identical product and translation recipes in both systems. At seven planes the selected columns reach the universal dimensions of every input used, so their evaluations determine universal coordinates. At four planes these columns reach the recorded diagonal dimensions. Where the diagonal rank equals both leading ranks the nullspace is the actual common leading kernel by containment. [span.py](planes/span.py) imports that entire kernel only when the [shift table](../so9_sp4_33_20261221/data/marked-shifts.csv) is empty on the input. Otherwise it propagates already lifted relations. It checks the four-plane vanishing of each propagated column separately. In particular the lower $EDDA,EED,FDD$ rows of length twelve give $9,6,5$ independent columns. All linear solves use unit minors of the known ranks, so the propagated nonzero minors are rational lower bounds.

| Type | Input | Four-plane kernel | Products and translations | Including quartic | Including the $HDAA$ operation |
|---|---:|---:|---:|---:|---:|
| $DCCBB_{12}$ | 15 | 7 | 7 | 7 | 7 |
| $EEEA_{14}$ | 44 | 18 | 17 | 17 | 17 |
| $FEE_{14}$ | 66 | 31 | 28 | 29 | 29 |
| $GFC_{14}$ | 259 | 91 | 89 | 90 | 90 |
| $GECA_{14}$ | 615 | 192 | 188 | 190 | 191 |
| $FFCA_{14}$ | 254 | 85 | 82 | 83 | 83 |

At $FEE_{14}$ both leading kernels have dimension 30. The two nonzero [remainders](REMAINDERS.md) each use at least one of these directions. The 29 independent common lifts exhaust what remains. In particular no third-order increase to $CBBBBB_{11}$ is possible. The direct first increase there from $DCCBB_{12}$ is excluded by the seven columns of the first row. At $FFCA_{14}$ these columns alone leave one dimension untested.
