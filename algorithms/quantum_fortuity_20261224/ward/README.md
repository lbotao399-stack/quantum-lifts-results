# A two-loop obstruction with a separated construction

[Which states are fortuitous?](../README.md) · [Operators](OPERATORS.md) · [Physical argument](PHYSICAL.md) · [Current](CURRENT.md) · [Rank checks](CHECKS.md) · [Transcript](receipt.txt)

Consider four-dimensional $\mathcal N=1$ theory with gauge group $SU(4)$, three adjoint chirals and $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$. Take the states of energy $E=8$, left weight $J_L=1$, right spin $J_R=0$, $R$-charge $r=-4$. The [operator $x$](OPERATORS.md#the-product) is a sum of products of short operators. It has a higher-colour realization at tree level and through the first equation. **Every higher-colour realization of that leading class fails the second equation.**

The distinction can be seen by following its supercharge partner.

| Test on the same partner | Before colour identities | Four colours |
|---|---|---|
| Nonzero in tree cohomology modulo translations | Yes | Yes |
| Already an image at first order | No | Yes |
| Available to pair with the source at second order | Yes | No |

The crucial four-colour identity enters the **choice of first correction**. Even allowing identities on the final output only gives no solution. On these sources the direct term $Q_2$ vanishes. The second differential $d_2$ comes from the first action on a correction. This differs from the [three-colour example requiring the direct term](../THREE.md).

## What is established

* The [trace calculation](CHECKS.md) is exact in the ordered complex. In the symmetric negative-transpose undotted projection of perturbative phase $(1,1,1)$, 16 dimensions survive. Ten extend through the first step, seven through the second and all further steps. After including proper products, the corresponding dimensions are 15 and 13. Three [nested integrals](OPERATORS.md#two-nested-integrals) span the final three-dimensional quotient there.
* The [separated Ward argument](PHYSICAL.md#survival-at-four-colours) gives physical BPS continuations of $x$ and the three nested columns at a unitary weak cusp under the stated spectral, symmetry and continuity hypotheses. Their four leading classes are independent modulo translations. The index alone at this energy cannot establish this.
* With the [current inputs](CURRENT.md) and a [regular comparison](PHYSICAL.md#exclusion-of-higher-colour-ancestors), all four directions lie outside the physical higher-colour image. This permits mixing of the three perturbative phase sectors and arbitrarily singular coefficients in linear combinations of ancestors.
* In the connected theory $x$ is a proper product combination. After [finite flavour gauging](PHYSICAL.md#after-finite-gauging), it becomes primitive under the specified product comparison. All four directions are then primitive. This quotient removes products adding the charges and spacetime translations. It retains residues of descendants and supersymmetry descendants.

The physical result is local to the weak branch. It does not require S-duality or assert a global identification of BPS spaces at different ranks. The second-order statement concerns the **leading class** with all homogeneous corrections allowed. Demanding agreement of a prescribed finite and a universal correction term by term is a [different test](../filtration/MATCH.md).
