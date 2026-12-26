# What restores agreement under S-duality?

[Calculation catalogue](../README.md) · [Charge conventions](../../guide/duality.md) · [State tables](level34/CHECKS.md#tables) · [Instanton calculation](fourpoint/README.md)

In four-dimensional $\mathcal N=4$ Yang–Mills there are three different comparisons. The supercharge can remove pairs of classical states. Products of protected traces can vanish to positive order and become independent after division. Instantons contribute Fourier modes of correlation functions. The following calculations separate these effects.

## Local operators

Take $Sp(r)=USp(2r)$ and compare it with $SO(2r+1)$. Use level $j=2(E+J_L)$, with radial energy $E$ and left spin weight $J_L$. In the [ordered relative complex](../n4_d2_20261219/WARD.md) retain every allowed derivative and homogeneous correction. Mark the defining protected traces, their simultaneous translations and all their products. Remove state torsion and allow division by the formal loop parameter $\hbar$.

| All physical charges through the stated level | Charge positions | Survivors at either end | Marked at either end | Outside |
|---|---:|---:|---:|---:|
| [Rank three through 30](../so7_sp3_mixed_20261223/README.md) | 51,784 | 20,623,082 | 20,622,212 | 870 |
| [Rank four through 34](level34/README.md) | 91,327 | 198,308,979 | 198,306,334 | 2,645 |

At rank four the first state differential removes $136\,563$ pairs on the orthogonal side. The number of unequal state dimensions goes from $5\,188$ to zero. On the surviving states there are $1\,542$ mismatches of leading product rank. [Simple zeros](level34/MARKED.md) leave 47, and double zeros remove the last 47. These counts refer to charge positions. The dimensions in the table count components including descendants. Neither count measures the number of generators.

The two marked algebras have the same $16\,121\,453$ relations through 34. Of the 60 products of the first unmarked multiplet with the six quadratic scalars, [45 survive outside](mixed/README.md), and 15 lie inside the marked algebra. The fifteen products select the same rational line $(940,-609)$ by the [orthogonal](mixed/orthogonal/README.md) and [symplectic](mixed/symplectic/README.md) calculations in a common [two-dimensional chart](mixed/line/README.md). The [extension criterion](mixed/RIGID.md) then gives an isomorphism of the **full formal local algebras** through level 34 after division. At rank three [both multiplication tensors](../so7_sp3_mixed_20261223/TENSOR.md) are known over the rationals.

## Beyond a fixed level

* At every $r\ge3$, let $(a,b,c)$ be the decreasing compact highest triple of the three $R_i+J_L$, where $R_i$ are internal charges. Through $4r+14$ with $b+c\le8$, the [all-spin calculation](window/README.md) gives equal state dimensions and equal marked kernels after division. Only one unmarked multiplet occurs. Its top has $(a,b,c)=(2r-1,4,4)$, $J_L=1$ and right spin zero. Its dimension is $(r-2)(2r-3)$. [Earlier boundary at $4r+12$](FAMILY.md) · [Reproduction](window/CHECKS.md).
* Its [Cartan restriction](support/README.md) can be set to zero to every order. [Removing one plane](descent/README.md) recovers the previous rank. At four the scalar module modulo marked products is [supported on three zero triples](scalar/LOCUS.md). For both [$SO(9)$](scalar/dressing/orthogonal/README.md) and [$Sp(4)$](scalar/dressing/README.md) the exact dimension at level $30+4k$ is $3\binom{2k+4}{2}$ for every $k\ge1$. From rank six on, [all polynomial dressings by the quadratics](scalar/README.md) are independent in this quotient.
* For $SU(3)$ the [second differentials at 68 and 70](diagonal/README.md) have [rank one including both signs](diagonal/ORDINARY.md) and give 66 and 78 images under flavour rotation. The [new first correction](diagonal/REGULAR.md) lies outside the span of quadratic products. The [least central power](diagonal/RESIDUE.md) for a pure block primary with $m$ excitations and $\ell$ first gravitons is $3+4m+\ell$. One scalar earlier the adjustment at 68 is $-11/729$. The [level-38 fifteen-plet](diagonal/FIFTEEN.md) contributes a surviving product at level 68. A [first-order Cartan test](diagonal/THRESHOLD.md) detects finite-rank classes invisible at tree level. The [factored construction at 72](finite/TWO.md) also requires the direct second action. At 76 a second independently polarized scalar gives a space of 546 products on which the induced second differential is injective. The direct $Q_2$ term is required for closure even when a detector kills its contribution separately.

## Nonperturbative comparison

[57 index tests](interior/INDEX.md) compare the alternating counts with direct gauge integrals. Opposite signs can cancel. To draw conclusions about the **unsigned** spectrum at real couplings see the [weak-ray conditions](level34/WEAK.md) and the additional [analytic assumptions for generic inverse couplings](interior/README.md). They allow jumps at special interior points.

For an independent physical observable use the [integrated stress-tensor four-point function](fourpoint/README.md). Starting with the sphere localization measures, the [unitary residue argument](fourpoint/UNITARY.md) and [orthogonal and symplectic contours](fourpoint/ALL.md) give the root lattice sum at every finite classical rank and instanton number. The sums exchange under root–coroot duality. The perturbative zero mode alone fails the coupling transformation. For exceptional algebras the [zero mode](fourpoint/ZERO.md) and a [conditional all-charge comparison](fourpoint/GEOMETRY.md) are available. This observable gives no instanton matrix element of the local supercharge.

With [a minuscule line and two mass insertions](defect/README.md), Fourier transformation of the same pole integrals produces the magnetic equator term. The electric and magnetic responses agree at all couplings for the classical pairs. For a product of lines [unitary fixed points](defect/FIXED.md) recover the screened coefficients independently. [The three-colour cube](defect/CUBIC.md) shows how the final midpoint contour loses a residue. [Every nontrivial minuscule cube](defect/LIMIT.md) has a strictly negative leading correction to that prescription on the imaginary weak magnetic ray. The composed contour includes it.

## Less supersymmetry

The full local isomorphism restricts to the ordinary anomaly-free finite flavour gaugings. Only the [involution](finite/line/README.md) among nontrivial finite groups retains a constraint on the product line from invariant factors. It forces a [simple zero](finite/line/ORDERS.md) on three invariant primitive components, compared with ten in the parent.

An [octahedral flavour gauging](finite/README.md) removes the primitive at level 30. Its scalar products give exactly three generators in each daughter at 34, 38 and 42. The [all-degree calculation](finite/generators/README.md) also gives two at 86 for the binary icosahedral subgroup and unbounded levels as the cyclic and dihedral orders vary. In a separate, connected $\mathcal N=1$ four-colour theory with three adjoints and a sum-of-cubes potential, [three nested integrals](../quantum_fortuity_20261224/connected/README.md) detect primitive states outside the higher-colour image under the stated weak-cusp hypotheses. A fourth extends.
