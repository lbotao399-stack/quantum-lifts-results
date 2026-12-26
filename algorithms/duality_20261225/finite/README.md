# A composite becomes a generator after gauging rotations

[Question](../FINITE_TEST.md) · [Generators from all scalar degrees](generators/README.md) · [Parent spectrum](../level34/README.md) · [State lifts in three colours](TWO.md) · [All gaugings](data/overview.csv) · [By level](data/levels.csv) · [By spin](data/charges.csv.gz)

Consider undeformed four-dimensional $\mathcal N=4$ Yang–Mills with $SO(9)$ and $Sp(4)=USp(8)$. Gauge the octahedral rotations of the three scalar flavours. This preserves $\mathcal N=1$. The ten components of the parent quantum fortuitous primitive at level 30 have **no invariant vector**. Precisely one linear combination of its 45 quotient products with a quadratic scalar survives. At
$$
 (j,E,J_L,J_R)=(34,16,1,0),\qquad j=2(E+J_L),
$$
it gives a new quantum fortuitous generator in each daughter. Here $E$ is radial energy and $J_L,J_R$ are the two spins at the chosen top. The result uses the formal [ordered cohomology](../../n4_d2_20261219/WARD.md) over Laurent series in the loop parameter. The weak physical version assumes the [rank-four conditions](../level34/WEAK.md) and the finite gauging below.

## The operator

Use the symmetric polarization $P_{ijk}$ of the [level-30 primitive](../support/README.md) and the defining trace $L_{jk}=\operatorname{Tr}(x_j x_k)$ of scalar flavours. Subscripts here list the chosen input polarizations in a real Cartesian flavour frame. Use the quantum product. The following combination is fixed by all determinant-one signed permutations of the axes:
$$
 (P_{122}-P_{133})L_{23}
 +(P_{233}-P_{211})L_{31}
 +(P_{311}-P_{322})L_{12}.
$$
Each term has odd power in each axis. The differences change sign under an odd permutation, cancelling the product of axis signs.

Let $V$ be the flavour triplet. In the quotient by the marked image, the parent product has domain $S^3V\otimes S^2V$ and kernel of shape $(3,2)$ by the [mixed calculation](../mixed/README.md). Its two other irreducibles have dimensions 21 and 24. The [restriction](../scalar/README.md#a-coefficient-that-detects-products-at-every-rank) to three interacting planes and one scalar plane detects the quotient product as
$$
 v^3\otimes q\longmapsto v\otimes v^2 q
 \quad\text{in }V\otimes S^4V ,
$$
up to the same nonzero rank descent coefficient and defining-trace factor. Here $q$ is a symmetric quadratic polarization. The second term in the derivative of the cubic cancels cyclically in the displayed operator. Writing $x,y,z$ for the three spectator coordinates, its detected vector after these common factors is
$$
 \frac13\big(yz(y^2-z^2),\ zx(z^2-x^2),\ xy(x^2-y^2)\big)\ne0 .
$$
[mixed.py](mixed.py) tests all 24 elements and independently sums the orbit of each of the 60 basis products. Both the invariant input and its image have rank one.

There are no unmarked states through 29. The least positive level is four and has just the six parent quadratic scalars. A product of two positive-level states contributing outside the marked subalgebra at 34 therefore requires an unmarked state at 30. The rotational projection removes the entire ten. Moreover a holomorphic spacetime derivative raises $2J_L$ by one. All lower unmarked states have $2J_L\ge2$, so no total derivative can supply the displayed direction. It is independent modulo the marked subspace, **all** proper products in the daughter and total spacetime derivatives. This test does not remove every supersymmetry descendant.

## The local comparison

In the parent $SU(3)$ flavour symmetry fixing $Q^4_-$ take the following finite groups. We use an ordinary direct product gauging on spin spacetime, with no additional defects or background higher-form fields.

* For cyclic groups $C_n$ and the binary dihedral and binary polyhedral groups use a determinant-one complex doublet plus a trivial line. Two Weyl supercharges survive for nontrivial groups. The continuous flavour $SU(2)$ has no cubic anomaly. Its doublet has multiplicity the adjoint colour dimension, 36 at signed rank four and eight in the three-colour example. This cancels the mod-two [doublet anomaly](https://doi.org/10.1016/0370-2693(82)90728-6). There is no perturbative mixed anomaly since each simple generator is traceless. For the direct product there is no additional mixed degree-five spin bordism class involving this $SU(2)$ factor. The reduced product of its classifying space with the connected colour group's classifying space starts in dimension $4+2=6$. Restrict the anomaly-free continuous action to the finite subgroup. For the signed extension use even ranks as a cofinal sequence. The trivial case retains all four Weyl supercharges.
* Use the real rotation triplet for the orientation-preserving dihedral $D_n$ of order $2n$ ($n\ge2$), tetrahedral $T$, octahedral $O$ and icosahedral $I$ groups. The triplet has no common fixed vector. Exactly one Weyl supercharge survives. The triplet tensored with the real colour adjoint admits an invariant symmetric mass pairing, as does the singlet. This gives a symmetry-preserving fermion regulator for these gauge symmetries. No invariance of that mass under additional chiral symmetries is required.

A linking $S^3$ has no nontrivial flat finite bundle. The complex of local operators is the invariant subcomplex. Over characteristic zero averaging is an exact projection. It commutes with the page maps and with taking the torsion-free and Laurent images. The [corrected rank restriction](../../centralizer_20261222/RANK.md#two-independent-scalar-directions) on cohomology is independent of the scalar direction. In particular it is flavour-equivariant even in the absence of a fixed scalar direction. At cochain level average the conjugate restrictions. The order-zero block restriction is unchanged and remains surjective on invariants by averaging preimages. At stable rank it is invertible. Strictness between consecutive retained ranks follows by taking the product over the orbit of a scalar characteristic coefficient vanishing at the lower rank but nonzero generically at the higher rank. This invariant has nonzero diagonal value upstairs.

If $H_{\rm fr}$ denotes the regular cohomology modulo torsion and $M$ its [image from stable colour](../../quantum_fortuity_20261224/RANK.md), then for the finite group $\Gamma$,
$$
 H_{\rm fr}^{\rm gauged}=(H_{\rm fr})^\Gamma,\qquad
 M_{\rm gauged}=M^\Gamma,\qquad
 (H_{\rm fr}/M)^\Gamma=(H_{\rm fr})^\Gamma/M^\Gamma .
$$
The superscripts mean invariants. An invariant product of charged traces extends. Keeping just products of invariant single traces would already give a wrong answer at [level eight](../../quantum_fortuity_20261224/GAUGING.md#a-wrong-answer-from-invariant-single-traces). The test for **proper products of local states** instead multiplies invariant factors only. In the mixed quotient the two ranks being compared are therefore
$$
 \dim (V\otimes S^4V)^\Gamma,\qquad
 \operatorname{rank}\big((S^3 V)^\Gamma\otimes(S^2V)^\Gamma
                 \longrightarrow (V\otimes S^4V)^\Gamma\big).
$$

## The local product constraint

The [parent isomorphism](../mixed/orthogonal/README.md) through level 34 restricts to every ordinary finite gauging here. Among all nontrivial finite subgroups of the flavour triplet only the [involution](line/README.md) retains a kernel for the product of two invariant factors modulo marked expressions. Its one relation forces a [simple zero on three primitive components](line/ORDERS.md) of the comparison, even allowing arbitrary marked changes of lift.

## Results

The following are cumulative through 34 including descendants and the unit. $B$ denotes $SO(9)$ and $C$ denotes $Sp(4)$. An order counts independent directions first recovered at that order of product division. Both groups have the same survivors, the same marked rank and the same quotient. The last three columns refer to the 45-dimensional parent product in that quotient at level 34.

| Group | Survivors | $B$ order one | $B$ order two | $C$ order one | Outside marked | Invariant products of parent | Products of invariants | New generators |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Trivial | 198,308,979 | 15 | 89 | 14,561 | 2,645 | 45 | 45 | 0 |
| $C_2$ | 99,154,255 | 7 | 45 | 7,267 | 1,309 | 21 | 15 | 6 |
| $T$ | 16,527,249 | 1 | 9 | 1,208 | 217 | 3 | 1 | 2 |
| $O$ | 8,281,079 | 0 | 8 | 615 | 109 | 1 | 0 | 1 |
| $I$ | 3,423,091 | 0 | 8 | 269 | 43 | 0 | 0 | 0 |
| $2T$ | 9,122,695 | 1 | 21 | 638 | 151 | 2 | 1 | 1 |
| $2O$ | 6,368,176 | 1 | 21 | 418 | 147 | 2 | 1 | 1 |
| $2I$ | 5,670,249 | 1 | 21 | 404 | 147 | 2 | 1 | 1 |

For the octahedral case the dimension tests are
$$
 \begin{aligned}
 8\,292\,707-2(5\,814)&=8\,281\,079,\\
 8\,280\,962+8&=8\,280\,355+615=8\,280\,970,\\
 8\,281\,079-8\,280\,970&=109 .
 \end{aligned}
$$
The double product zeros occur four times at 33 and four at 34. At $(j,2J_L,2J_R)=(34,2,0)$ there are $128\,271-128\,269=2$ unmarked directions. One is the displayed product in the parent. These are consequences of projection of the computed parent comparison, not independent measurements of a putative duality or statements about line operators.

## Checks

Run `python3 -BSu verify.py` here with Python 3.11 or later, assertions enabled and the [parent tables](../level34/CHECKS.md#tables). Each script is compared with its own text receipt.

1. [characters.py](characters.py) first takes magnetic exponents $R_1-R_2$ on all 91,327 physical rows. The three eigenvalues are $z,1,z^{-1}$. Average the exponent character over the group, pairing opposite weights and combining the two fivefold angle classes. Remove the adjacent right-spin weight to obtain each right-spin multiplicity.
2. Independently take the [compact characters](../level34/review34.py). In [groups.py](groups.py) specialize the three-flavour Weyl formula, branch by subtracting adjacent spins, and count binary invariants. For the doublet the Hilbert series is $(1+t^h)/((1-t^a)(1-t^b))$ with $(a,b,h)$ equal to $(2,n,n)$ for cyclic, $(4,2n,2n+2)$ for binary dihedral of order $4n$, and $(6,8,12),(8,12,18),(12,20,30)$ for the three exceptional binary groups. For rotations use twice the spin in this formula. Every coefficient used is also checked by the eigenvalue average. The largest magnetic exponent is at most 17, so the cyclic, ordinary dihedral and binary dihedral rows stabilize for $n\ge18,18,9$ respectively.
3. [mixed.py](mixed.py) builds invariant bases and applies the polarized map by rational elimination. Its [receipt](mixed.txt) lists the factors, kernel, both outputs and their rank on local products. [fan.py](fan.py) and [walls.py](walls.py) check the separate [second differential](TWO.md).

The [49 rows](data/overview.csv) include the trivial group. The [1,548 level rows](data/levels.csv) sum the right-spin dimensions. The [27,188 spin rows](data/charges.csv.gz) give multiplicities at fixed $j,2J_L,2J_R$, where the last entry is the highest right weight. Remaining flavour charges have been summed. `mixed_parent` counts all invariant parent mixed outputs, `mixed_local` counts the span from invariant factors, and `extra` is the difference. `outside_all_parent` and `outside_all` subtract the two different spans from `outside`. In those counts descendants are retained. Only the difference has the new-generator interpretation just proved.
