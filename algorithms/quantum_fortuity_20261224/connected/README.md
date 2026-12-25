# Three primitive states in the connected theory

[Definition](../README.md) · [Four explicit states](../ward/OPERATORS.md) · [Higher-colour basis](BASIS.md) · [All lower products](PRODUCTS.md) · [Radial distances](GRAM.md) · [Replay](CHECKS.md)

Consider four-dimensional $\mathcal N=1$ superconformal $SU(N)$ with $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$. Keep $(E,J_L,J_R,r)=(8,1,0,-4)$, negative charge conjugation and the singlet under flavour permutations and determinant-one cube-root phases. Here $E$ is radial energy, $J_L$ the highest left weight, $J_R$ the right spin and $r$ the superconformal $R$-charge. Remove spacetime translations throughout. There is **no discrete gauging** in this calculation.

At a unitary weak cusp under the [physical inputs below](#scope), three [nested sphere integrals](../ward/OPERATORS.md#two-nested-integrals) give primitive quantum fortuitous states at four colours. The proof allows every product of lower local BPS operators, even when a factor exists only at four colours. A fourth nested integral gives the unique primitive direction at sufficiently large colour number. It **extends** to four colours.

| Physical space in this symmetry sector | Sufficiently large colour number | Four colours |
|---|---:|---:|
| BPS conformal primaries | 17 | 29 to 41 |
| Span of proper products modulo translations | 16 | $25,27,29$ or $31$ |
| Outside the higher-colour image | — | At least 12 |
| Outside even after adding proper products | — | At least 3 |

The comparison supplying the table identifies explicit recipes on a basis of the full higher-colour primary space at these charges. The four-colour lower bounds also hold for the regular comparisons specified in [the basis argument](BASIS.md#the-comparison). The dimensions count independent cosets and allow supersymmetry descendants.

## What two-point functions distinguish

In this one sector primitivity and failure of extension give all four possibilities.

| State at four colours | Proper product combination | Extends for the displayed comparison |
|---|---|---|
| Any of the [sixteen common products](BASIS.md#sixteen-additive-products) | Yes | Yes |
| [The additional common sphere integral](BASIS.md#the-seventeenth-state) | No | Yes |
| [The exceptional product $x$](../ward/OPERATORS.md#the-product) | Yes | No, first obstruction at order two |
| Each of [the three nested states](../ward/OPERATORS.md#two-nested-integrals) | No | No |

The squared distance of $x$ from the allowed higher-colour image is zero at the first leading-ancestor test. With the second equation imposed the [matter-only minimization](GRAM.md) already leaves more than $1/10$ of its free polynomial norm squared. For every nonzero linear combination of the three nested states more than $1/91$ remains in the weak limit even after allowing all products. These inequalities concern projections in the BPS space. They assign no positive anomalous dimension to the four-colour states.

## Scope

The finite matrices, ordinary free residues, identities, signed indices and Wick contractions are rational calculations. The physical conclusions assume the [finite spectral windows, nonsingular metric, exact symmetries, separated Ward identities and weak limits](../ward/PHYSICAL.md#survival-at-four-colours) and the [local current hypotheses](../ward/CURRENT.md) through the indicated orders at both ranks. Use the same conditions for the lower insertions. The operations on cohomology are the additive local product and first-descendant residues. Require the usual associative, graded-commutative product, translation Leibniz rule, and their ordinary separated weak limits. Products add the charges. The residues have a different charge shift and are retained in the primitive test.

The rank comparison is constructed in this sector. The result requires no identification of the full theories at different ranks or assumption that the individual perturbative phase triples remain exact symmetries. No common neighbourhood of the cusp for infinitely many ranks is used.
