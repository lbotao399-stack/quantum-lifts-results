# Recovering the coefficients and checking them independently

[Calculation](TENSOR.md) · [Decision](README.md) · [Exact basis change](exact/basis.py) · [Independent comparison](exact/compare_bases.py)

## Testing the commuting symbol

In the universal trace complex pass to graded commuting letters **inside** each cyclic trace. The classical differential splits a letter into a graded commutator, so every boundary vanishes here. Retain two double letters and ordinary singletons, the rows called `BB` in [the matching calculation](scalar.hpp). The two doubles carry their simultaneous antisymmetric projector. First put **all** the colours, including those of the doubles, into a common scalar permutation diagram. A Taylor path through the two exterior packets and a path through the two colour additions label the resulting row. Projection to a scalar trace profile is last.

At length ten or twelve use a prefix of quadratics followed by zero, one or two quartics. The three possible partitions at twelve are
$$
(2^6),\qquad(4,2^4),\qquad(4,4,2,2).
$$
This discards a sextic family. We check the exact information lost below. In the colour matching frame [the test](../so_sp_magnetic_20261223/profiles.cpp) permutes the endpoints of each cycle by one and applies successive adjoints of matching-edge insertion. On the scalar side [the other test](exact/probe.hpp) uses a basis of power sums on six signed planes. It separates the two colour additions by the ordinary Taylor path matrices and selects the same scalar profile. For two quartics it adds the paths obtained by exchanging the quartics, using the full eight-slot exchange. This functional is checked on every column of the scalar product table, including the dependent ones.

Here are the factors relating these operations. Write $Y$ for the number of colours, $u$ for their final permutation diagram, $f^u$ for its tableau dimension, $r$ for the even quadratic prefix of size $2m$, and $k$ for the number of quartics. Plane power sums evaluate to half of the corresponding even defining trace since each nonzero eigenvalue has a partner of opposite sign. With $e_r$ the coefficient of the row-reading tableau in its average over exchanges of the $m$ quadratic pairs, the matching row on a plane column is the plane functional just described times
$$
\frac{f^u}{2^Y Y!}\,e_r\, m!(-2)^m(-4)^k .
$$

To see the factor, project a labelled matching simultaneously on the two endpoints of each colour and the permutations of colours. There are $2^Y Y!$ terms in the average. Matrix-unit projection to the chosen tableau of $u$ contributes $f^u$ by orthogonality. On a connected cycle of length $j$ the retained matching has $j$ rotations and two orientations, also for $j=2$ where these are four endpoint operations. Reversing an even trace preserves its sign. A shift by one endpoint is odd. In the orthogonal frame the sign twist gives a minus. In the symplectic frame the signed list of ordered alternating pairs gives the same minus relative to the oriented defining trace. Each cycle expressed as a plane power includes the factor $1/2$, hence contributes $-j$. The $m!$ permutations of equal quadratic blocks contribute the indicated diagonal average. The two possible orders of the quartics have already been added. Final colour additions are paired with their dual embeddings, so no branching dimension factors remain there. This argument also computes the factor at ten by dropping one quadratic.

The canonical quadratic tableau comes from adding its horizontal pairs row by row. [The rational recursion](exact/factors.py) keeps pair tableaux and uses the two diagonal entries of each adjacent pair exchange to find the ratio of their weights. The invariant vector is supported on pair paths. Indeed at every prefix of $j$ pairs the shape must contain a vector fixed by the group permuting the pairs and swapping the two slots of each pair. Its constituent diagrams have even rows, by the decomposition of the permutation representation on matchings. The invariant line at the final diagram has multiplicity one.

Hold the other pairs fixed. When two orders are admissible, compress their exchange to these two paths. Intermediate tableaux in the four adjacent transpositions are unrestricted. For diagonal entries $a,b$, the compression fixes both the invariant column and the dual row on these two paths. Hence the two entries in the diagonal of their outer product have ratio $(1-b):(1-a)$, by the two equations for the eigenvalue one. The recursion multiplies the first weight by $(1-a)/(1-b)$ to obtain the second. The required denominators are tested by exact division. All pair tableaux are connected by swapping adjacent incomparable pairs, as for linear extensions of the diagram with halved rows. Normalizing the trace to one gives $e_r$.

[An independent average](exact/average.py) starts with the actual row-reading tableau, with no restriction on the intermediate tableaux. Insert each new pair at all earlier positions by the four adjacent transpositions interchanging two pairs. Divide the coefficient of the initial tableau by $m!$. All 19 cases agree. For example $e_{DDBB}=2/27$, $e_{FDB}=28/675$ and $e_{HBB}=3/35$.

In [the coordinate code](exact/coordinates.py) the common denominator $2^Y Y!$ is omitted **only** from the test matrix. The matrix for actual multiplication by $L$ from length ten to twelve must therefore carry the factor
$$
2\,\frac{2^{10}10!}{2^{12}12!}=\frac1{264}.
$$
The first factor of two converts the new plane power to $L$. At the output multiply the two raw product columns by $2^{12}12!=1\,961\,990\,553\,600$. The columns generated entirely in plane coordinates are already in the marked basis.

## No loss on the required quotient

At length ten one may test a cochain before it is closed, as the scalar projection and multiplication by an extra quadratic factor through the graded symmetric colour tensor. The actual row matrix on the full plane space has rank 38 on 44 columns. For each output the corresponding matrix after multiplication still has rank 38 and kills its entire six-dimensional kernel. The matching rows of the orthogonal input admit an exact preimage. Thus every choice of the preimage gives the same multiplication test. The independent matching calculation below performs the multiplication directly.

At twelve all columns of the universal cycle spaces used here are represented by the indicated [marked expressions](exact/results/recipes.json). The six-plane ranks equal the independent universal dimensions 69 and 77. Evaluation at three planes has ranks 12 and 18. In each type form three sets of columns.

* Propagate the lower constant relations under scalar multiplication, simultaneous translation and the [quartic current](../so7_sp3_29_20261221/RING.md#why-the-quartic-current-preserves-constant-relations). At $FCC_{10}$ only the nine propagated constant relations are used, excluding the tenth diagonal relation. At the other required parents use the entire diagonal kernel. The [common kernel bound](../so7_window_20261221/level30/RING.md#full-common-kernel) proves exhaustion.
* Multiply the 13 universal $DCCB_{10}$ columns by the quadratic plane power.
* Take **all** relations of the three-plane evaluation at the output.

The ranks of the nested spans obtained by adding each set in order are

| $T$ | Constant | With changes of lift | With all diagonal relations | After the row projection |
|---|---:|---:|---:|---|
| EDCB | 55 | 61 | 63 | $55,61,63$ |
| FCCB | 57 | 63 | 65 | $55,61,63$ |

Here the kernel of the three-plane evaluation has dimension 57 or 59 and contains the constant kernel. The change-of-lift columns have six independent restrictions because the six low diagonal columns remain independent after multiplication in each channel. Both ranks can also be read by reducing their matrix modulo the entire diagonal kernel. The last two columns in each quotient are the explicit [EDCB](exact/results/EDCB.last) and [FCCB](exact/results/FCCB.last) relations in the universal basis.

The symplectic expression is a relation at leading order. On the orthogonal side the input has only six possible diagonal components and all six are restrictions of the low marked columns. Thus its leading product belongs to the sum of the last two sets. The extra closed ideal column has zero restriction as well. Both outputs are therefore in the span being tested. Projection loses precisely zero or two dimensions, already lost **on the constant kernel**. It is injective on the eight needed quotient coordinates in each case. Pivot selection uses 251. All linear combinations, nullspaces and span inclusions are then checked by substitution over the rationals with every row kept.

## Independent finite-field calculation

Run [the full solver](products.cpp) on both sides at both primes. It builds the entire incidence matrices at $T_{12}$ and $V_{11}$, uses arbitrary free entries in the inhomogeneous solve and tests 69 homogeneous columns. The characteristic-zero computation instead constructs cochains by hooks, variations and scalar products. The second calculation also uses the full annihilator of the universal incoming map for each intermediate shape. It tests the split of the source, the split of its product and the consistency of the first equation. The intervening finite ranks are fixed by the [level-30 bounds](../so7_window_20261221/level30/RANKS.md).

First keep the extra trace profiles. For EDCB, FCCB the orthogonal and symplectic homogeneous images have dimensions 56, 58 separately. Their kernels under the first map give **the same** subspaces of dimensions 55, 57. The joint homogeneous image has dimensions 57, 59. Adjoining the 16 sampled source cycles at the orthogonal end gives 13 independent universal source symbols and six new directions in each output modulo the common kernel. The mixed column adds one direction beyond these six at each end. Combining both ends still adds one. In [the simultaneous test](tensor.py) the rank of the stacked changes is six and the rank with both mixed columns is seven. These lower bounds reach the dimensions fixed above.

Next compare to the rational plane coordinates. The two prefix frames use opposite orders at 239. [A common matrix of 31 independent tests](frame.cpp) contracts the same ordered colour branches on the symplectic source at both orders. It is invertible in all three calculations. Pass to the quotient by the actual incoming columns **before** taking the relative scalar. It is 1 at 251 and 22 at 239, determined on the source alone and shared by the two channels. The comparison checks

1. equality of the projected constant subspaces, the change-of-lift spans, and the spans of all diagonal relations,
2. multiplication on the orthogonal input and all 16 sampled homogeneous columns by an independent matching insertion, including the factor 264,
3. equality of both reduced product columns on all 501 and 465 projected rows, using the scalar from the source.

The exact upper bounds come from the rational calculations and cohomology arguments. The two modular solves test different choices of representatives and supply independent lower bounds. The [receipt](receipt.txt) also records the full reconstruction from the finite and universal colour tables.
