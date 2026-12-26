# Quantum lifts of BPS operators

Botao Li · [Results by gauge group](guide/README.md) · [All calculations](algorithms/README.md) · [Data](data/README.md) · [Research history](research-roadmap/HISTORY.md)

Which classical supersymmetric operators pair up when the coupling is turned on? These calculations keep finite-colour identities, all allowed Taylor derivatives and the freedom to correct an operator at each order.

## What restores agreement under S-duality?

[Local states and products](algorithms/duality_20261225/README.md) · [Integrated four-point function](algorithms/duality_20261225/fourpoint/README.md) · [Lines and two mass insertions](algorithms/duality_20261225/defect/README.md) · [Physical assumptions](algorithms/duality_20261225/interior/README.md)

Through level 34 at $SO(9)$ and $Sp(4)=USp(8)$ the [first state differential](algorithms/duality_20261225/level34/README.md) removes 136,563 orthogonal pairs. All 91,327 charge positions then agree. Dividing vanishing protected products once and twice takes the number of product-rank discrepancies from 1,542 to 47 to zero. Each end has 2,645 components outside that span, including descendants. The [full local algebras](algorithms/duality_20261225/mixed/orthogonal/README.md) are isomorphic through 34 over Laurent series in the loop parameter. The last fifteen products of the first unmarked multiplet select the same rational line $(940,-609)$ in a two-dimensional space. The [first unmarked multiplet at every signed rank](algorithms/duality_20261225/window/README.md) occurs at $4r+14$ in the indicated charge range.

For a separate observable, the sphere localization measures yield the lattice sum of the integrated stress-tensor four-point function at [every unitary charge](algorithms/duality_20261225/fourpoint/UNITARY.md) and [every orthogonal and symplectic charge](algorithms/duality_20261225/fourpoint/ALL.md), at finite rank. Here the coupling transformation requires nonzero instanton sectors. The calculation leaves the instanton action on individual BPS operators open.

For [every minuscule line at classical rank](algorithms/duality_20261225/defect/README.md), the electric and magnetic mass responses agree at inverse couplings after including all pole instantons and the magnetic equator. For products, [unitary fixed points](algorithms/duality_20261225/defect/FIXED.md) give the screened coefficients. [Three defining lines in three colours](algorithms/duality_20261225/defect/CUBIC.md) require a contour residue even with these coefficients. [Every nontrivial minuscule cube](algorithms/duality_20261225/defect/LIMIT.md) exhibits this effect at weak magnetic coupling.

## Quantum fortuity

At both [$SO(9)$](algorithms/duality_20261225/scalar/dressing/orthogonal/README.md) and [$Sp(4)$](algorithms/duality_20261225/scalar/dressing/README.md) the first ten components and all their scalar multiples are detected by leaving three interacting planes and one free scalar triple. Their dimensions modulo protected products are $10,45,84,135,198,273$ at levels $30,34,38,42,46,50$. The result holds in all degrees.

[Can a BPS state extend to arbitrarily large rank at the same charges?](algorithms/quantum_fortuity_20261224/README.md) In the three classical rank families studied here the [formal rank image](algorithms/quantum_fortuity_20261224/RANK.md) equals the protected product span after division by the loop parameter. At [$SO(9)$ level 32](algorithms/quantum_fortuity_20261224/ONE_STEP.md#the-double-zero) one of two missing directions returns after two divisions. The other remains fortuitous. [Radial interpretation](algorithms/quantum_fortuity_20261224/PHYSICAL.md) · [Conditional physical ranks](algorithms/quantum_fortuity_20261224/CUSP.md)

The [$SU(2)$ threshold at level 24](algorithms/quantum_fortuity_20261224/CLOSURE.md) survives to all orders, yet every classical representative requires the direct two-loop term. Its graviton products need at most [five direct orders on the leading representative](algorithms/quantum_fortuity_20261224/HARMONIC.md). The [three-colour brane multiplet at level 30](algorithms/quantum_fortuity_20261224/THREE.md) and all its graviton products require $Q_2$ for every choice of leading representative. There are $80\binom{m+2}2$ independent directions at graviton degree $m$ counting all translations.

For [three adjoints and any symmetric cubic](algorithms/quantum_fortuity_20261224/protected/README.md) the four-colour, negative charge-conjugation quotient at level 12 and $(11/2,1/2,0)$ equals the tangent space to the complexified $SU(3)$ flavour orbit of the cubic. All its directions are primitive. On the symmetric Leigh–Strassler pencil [restoring two currents](algorithms/quantum_fortuity_20261224/protected/WALL.md) changes the extending count from 62 to 64 while all 70 finite fermions remain. The [physical index test](algorithms/quantum_fortuity_20261224/protected/PHYSICAL.md) isolates the assumptions needed for the comparison.

At [level 18 in the $SU(4)$ sum-of-cubes theory](algorithms/quantum_fortuity_20261224/CENSUS.md), 394 of 797 classes at $(E,J_L,J_R)=(8,1,0)$ lie outside the higher-colour image. After removing products and translations 105 remain. The [first obstruction to extension](algorithms/quantum_fortuity_20261224/filtration/README.md) occurs at tree level for 372 of the 394, at one loop for 10 and at two loops for 12. [Eleven primitive directions](algorithms/quantum_fortuity_20261224/MATCHING.md) first lose all ancestors at second order. These include [nine classical products](algorithms/quantum_fortuity_20261224/BIRTH.md) and two single-trace sums. Their [first corrections](algorithms/quantum_fortuity_20261224/exchange/README.md) require both matter and gauge terms. [Two unbroken photons](algorithms/quantum_fortuity_20261224/exchange/VACUUM.md) detect the change of pairing. The [second differential on the 21 sources](algorithms/quantum_fortuity_20261224/COLOUR18.md) has ranks 0 at four colours, 18 at five and 21 at every larger colour dimension. The [physical index bounds](algorithms/quantum_fortuity_20261224/INDEX.md) test the comparison independently.

[Separated sphere integrals](algorithms/quantum_fortuity_20261224/ward/README.md) identify four specific survivors at level 18 under weak-coupling hypotheses. For one, the [second obstruction](algorithms/quantum_fortuity_20261224/ward/OPERATORS.md#the-missing-partner-of-the-product) removes every higher-colour ancestor of the leading class. At four colours its partner is already a first image.

[Gauging the common cube-root phase](algorithms/quantum_fortuity_20261224/discrete/README.md) preserves all 797 states and their 403-dimensional rank image. It removes many lower factors, so 320 directions are now primitive. All twelve second-order failures require [independent changes of the first correction](algorithms/quantum_fortuity_20261224/discrete/PARTNERS.md). After gauging a flavour exchange as well, [physical index bounds](algorithms/quantum_fortuity_20261224/discrete/PHYSICAL.md) force generators even using only the leading charge.

Of the 105 primitive directions, [35 start as classical products](algorithms/quantum_fortuity_20261224/composites/README.md). In 26 cases a constituent must lift at first order. In the remaining nine a constituent reaches the second differential.

[Two products that share a supercharge image](algorithms/quantum_fortuity_20261224/massey/README.md) give 15 primitive singlets at level 14 and 11 doublets at level 15 in this theory. The [generalized Konishi anomaly](algorithms/quantum_fortuity_20261224/massey/ANOMALY.md) supplies the two relations. When the orders differ, the [completed operations at level 18](algorithms/quantum_fortuity_20261224/massey/SECOND.md) give 16 of the 105 primitive directions. Nine are visible in the leading quotient and seven only after removing an extending product.

At [level 22 in the same theory with six colours](algorithms/quantum_fortuity_20261224/SIX.md), twelve more independent classical products or sums of products become primitive at second order. A [different choice of scalar traces](algorithms/quantum_fortuity_20261224/THIRD.md) delays pairing until third order at all dimensions from eight on. At six and seven colours that class has an alternative product ancestor. The [six scalar bilinears](algorithms/quantum_fortuity_20261224/SUPPORT.md#the-spectator-experiment) distinguish extension, fortuity and lifting.

At [level 26 with eight colours](algorithms/quantum_fortuity_20261224/EIGHT.md), the second equation leaves two candidates and the third selects one linear combination in the ratio $88:-3$. Permuting the flavours gives three primitive classes. The [scalar backgrounds](algorithms/quantum_fortuity_20261224/LOCUS.md) explain the subtraction of two traces. Both candidates have [the same support](algorithms/quantum_fortuity_20261224/VACUA.md), so the final ratio needs the quantum calculation.

In Leigh–Strassler theory, a [four-colour trace identity](algorithms/quantum_fortuity_20261224/DIRECTIONS.md) allows a state to survive a broken flavour symmetry. The same cubic controls a [three-colour product lost at two loops](algorithms/quantum_fortuity_20261224/RELATION.md) and its [orders along deformations](algorithms/quantum_fortuity_20261224/ARCS.md). In [orthogonal SQCD](algorithms/quantum_fortuity_20261224/SQCD.md) a [residual photon](algorithms/quantum_fortuity_20261224/PHOTON.md) accounts for the odd Hall–Littlewood sector of the first interacting differential. The [physical Schur bound](algorithms/quantum_fortuity_20261224/SCHUR.md) places the first fermion at $h=n/2$ for $SO(n)$ with $n-2$ flavours. Every odd state fails to extend at fixed weight through arbitrarily many colours. The [full Schur decomposition](algorithms/quantum_fortuity_20261224/tower/README.md) extends the obstruction to charged bosons. The first such product at $h=n+1$ has [two-point ratio](algorithms/quantum_fortuity_20261224/tower/OPE.md) $(n+1)(n+2)/6$. [Gauging colour orientation](algorithms/quantum_fortuity_20261224/orient/README.md) turns this product into a generator with [energy $2n$ and spins $(1/2,3/2)$](algorithms/quantum_fortuity_20261224/orient/SPIN.md).

In [superconformal $SU(N)$ QCD](algorithms/quantum_fortuity_20261224/baryons/README.md), the baryon and antibaryon of two disjoint flavour blocks have a product that extends to all larger colour dimensions. Their relative derivative is neutral and fails to extend. In this sector extension is equivalent to the absence of poles with the baryon current. There is [one extra neutral primary at each positive derivative order](algorithms/quantum_fortuity_20261224/baryons/PRIMARY.md) in the determinant flavour. [Finite gauging](algorithms/quantum_fortuity_20261224/baryons/GAUGING.md) turns the first one into a generator.

[Gauging octahedral rotations](algorithms/duality_20261225/finite/README.md) gives three fortuitous generators from [the first scalar module](algorithms/duality_20261225/finite/generators/README.md) at levels 34, 38 and 42 on both sides. Icosahedral rotations give 38, 46 and 54. In a connected four-colour $\mathcal N=1$ theory [three nested sphere integrals](algorithms/quantum_fortuity_20261224/connected/README.md) give primitive fortuitous states under the specified weak-coupling hypotheses. The fourth integral extends to higher colour.

## Higher differentials

[Direct terms at orders three, four and five](algorithms/higher_direct_20261224/README.md) are required for closure on explicit $SO(13)$ and $SO(19)$ products at levels 64, 96 and 98. Their induced images survive every earlier quotient. The [same construction](algorithms/higher_direct_20261224/SHORTER.md) gives unbounded orders. A [mixed eighth differential](algorithms/higher_direct_20261224/MIXED_EIGHT.md) fills the gap between the seventh and ninth examples. It keeps four copies of each scalar in $SO(39)$ at level 126 and requires the direct eighth action on an $SO(41)$ product at level 194. The [thirteenth differential](algorithms/higher_direct_20261224/THIRTEENTH.md) first hits the twenty-second power of the gaugino bilinear in $SO(41)$ at level 132.

## The two-loop lift

At [level 70 in $SU(3)$](algorithms/duality_20261225/diagonal/README.md) the full negative-sign source $(19,8,8;0,0)_{22}$ has dimensions $125\to91\to90$. The [90 survivors](algorithms/duality_20261225/diagonal/PRODUCTS.md) lift to all formal orders. The rank-one second differential gives 78 images under flavour rotations. The calculation uses the [first quantum Cartan restriction](algorithms/duality_20261225/diagonal/THRESHOLD.md) of a threshold class whose ordinary restriction is zero.

At [level 68](algorithms/duality_20261225/diagonal/ORIGIN.md) exactly 124 of the 125 positive-sign block directions extend to polynomial classes. The [level-38 fifteen-plet](algorithms/duality_20261225/diagonal/FIFTEEN.md) supplies the last of 89 threshold survivors. Its fixed generator has classical scalar discriminant exponent two, reduced to one by a change of representative modulo products.

At [level 72 in $SU(3)$](algorithms/su3_residue_20261224/README.md), the positive charge-conjugation sector at $(20,8,8;0,0)_{23}$ has [page dimensions $125\to91\to90$](algorithms/su3_residue_20261224/RANK.md). The [factored representative at 72](algorithms/su3_edge_20261224/README.md) needs the direct $Q_2$ term for closure. The [rank including both signs](algorithms/duality_20261225/diagonal/ORDINARY.md) is one in the specified pair at 70 with dimensions $844\to810\to809$, and [at every higher even level](algorithms/quantum_fortuity_20261224/PAIR.md).

[Short and long roots](algorithms/root_collision_20261224/README.md) give two independent second images in one weight pair at level 92 for $SO(5),Sp(2)$ and 124 for $G_2$. The construction extends to [every simple algebra of rank at least two](algorithms/root_collision_20261224/TRANSFER.md). For $SO(7)$ and $Sp(3)$ the [full second ranks eventually agree](algorithms/root_collision_20261224/TWO_STRATA.md) in this family.

[Dotted inputs at levels 73 and 74](algorithms/su3_shears_20261224/README.md) survive the quotient by both total derivatives. The balanced weight $(12,11,11;1,1)_{23}$ gives nine independent second images, including six singlets. See [counts by weight and level](algorithms/su3_shears_20261224/COUNTS.md), [products at every excitation](algorithms/su3_residue_20261224/README.md#every-positive-excitation), [single-weight growth bounds](algorithms/collision_multiplets_20261224/GROWTH.md) and [replay instructions](guide/replay.md#verify-the-two-graviton-tower).

For [every $SU(N)$ with $N\ge4$](algorithms/su_collision_family_20261224/README.md) there are nonzero second differentials at every even level from $52+160(N-2)$. The [polynomial construction](algorithms/su_collision_family_20261224/TRANSFER.md) gives a partition lower bound on their ranks. The onset bound can exceed the first actual lift.

In [$SU(3)$ at level 100](algorithms/su3_collision_20261224/README.md), 34 of 2,744 classes in the specified source lift at first order. One more lifts at second order. Two copies of a translated scalar discriminant delay the lift of the excited class. The [same rank-one map](algorithms/su3_collision_20261224/WALLS.md) occurs in one full weight pair at every even level from 100. [Coefficient test](algorithms/su3_collision_20261224/REVIEW.md) · [Replay](algorithms/su3_collision_20261224/receipt.txt)

In undeformed four-dimensional $\mathcal N=4$ super Yang–Mills, the [$G_2$ singlet at level 36](algorithms/g2_d2_20261219/README.md) has thirteen letters. For the classical supercharge $Q_0$ and its ordered corrections $Q_1,Q_2$, a representative $O_0$ and first correction $O_1$ obey

$$
Q_0 O_1=-Q_1 O_0,\qquad
d_1[O_0]=0,\qquad d_2[O_0]=[Q_2 O_0+Q_1 O_1]\ne0.
$$

The differentials $d_1,d_2$ act on successive cohomology pages. On the [free radial representative](algorithms/g2_harmonic_20261221/README.md), $Q_0Q_2O_0=-Q_0Q_1O_1\ne0$. Both terms are required for closure. The [physical current comparison](algorithms/g2_current_20261220/README.md) states the additional assumptions relating this result to the energy.

[Ordered coefficients](algorithms/g2_d2_20261219/KERNEL.md) · [Rank proof](algorithms/g2_d2_20261219/RANKS.md) · [Independent checks](algorithms/g2_d2_20261219/receipt.txt) · [How to reproduce it](guide/replay.md)

## Research questions

| Question | Calculation |
|---|---|
| Where does $G_2$ first lift? | The [first differential at 28](algorithms/g2_window_20261221/ARROW.md) gives [1,170 pairs through 31](algorithms/g2_window_20261221/level31/README.md). |
| Which $SU(N)$ operators lift? | [$SU(3)$ through level 36](algorithms/su3_window_20261221/level36/README.md) gives one first-order pair and 248,278,031 formal survivors. All 87,038,125 dimensions survive for [$SU(4)$ through 31](algorithms/su4_window_20261221/level31/README.md). |
| Is there a new generator at level 44? | The [negative $SU(3)$ triplet](algorithms/su_obstructions_20261223/quadratic/README.md) is independent of all proper products and translations. [Both translated copies](algorithms/su_obstructions_20261223/quadratic/SECOND.md) survive the first two differentials. The [new copy and a quadratic product lift independently at first order](algorithms/su_obstructions_20261223/transfer/README.md). |
| What happens to the $SU(3)$ generators at 38 and 42? | At level 38 the [positive triplet](algorithms/su_obstructions_20261223/triplet/README.md) and the [negative fifteen-plet](algorithms/su_obstructions_20261223/transfer/FIFTEEN.md) survive to all formal orders outside products and translations. The [level-42 singlet](algorithms/su_obstructions_20261223/singlet/README.md) pairs at first order. |
| How can a product become a generator? | At level 46 all four classical $SU(3)$ copies are products. Lower survivors generate three copies. The remaining [flavour sextet](algorithms/su_obstructions_20261223/transfer/IGG.md) survives the second differential. |
| Which singlet at level 48 needs a first-image test? | In $SU(3)$ two of the three negative singlets are translations. The [third singlet](algorithms/su_obstructions_20261223/transfer/HHH.md) lies outside every classical product and translation. |
| Does a new classical generator remain independent? | At [$Sp(3)$ level 30](algorithms/sp3_window_20261221/level30/RING.md#the-three-pair-test), all ten new components become divided products. At [$SU(4)$ level 31](algorithms/su4_window_20261221/level31/RANKS.md#the-last-relation), all twelve remain independent. |
| How do the first pairs differ across groups? | [$SO(8)$](algorithms/so8_window_20261222/README.md) has a triality zero before the first hit at 24. [$F_4$](algorithms/f4_window_20261222/README.md) has 105 pairs through 27. In [$SU(5)$](algorithms/su5_window_20261222/README.md) all 16,613,879 components through 27 survive as protected products, single traces and the unit. |
| Which survivors lie outside protected products? | [The quantum quotient](algorithms/su_quantum_20261221/README.md) has 13,739 dimensions for $SU(3)$ through 36 and [479 for $SU(4)$ through 31](algorithms/su4_window_20261221/level31/RANKS.md). [One primitive enters the product span](algorithms/su_quantum_20261221/singlet/README.md) after division by the loop parameter. |
| What agrees at every level? | [Away from collisions](algorithms/so_sp_product_map_20261221/LOCALIZATION.md) the full formal SO–Sp algebras agree. [Restriction at scalar collisions](algorithms/centralizer_20261222/README.md) gives isomorphic completed rings with at most two zero eigenvalue pairs, and [traceless block reduction](algorithms/centralizer_20261222/VACUA.md#the-unitary-theory) for $SU(N)$. |
| Can the regular rings agree at the origin? | [No charge-preserving isomorphism at rank $r\ge3$](algorithms/centralizer_20261222/POWERS.md). The quadratic gaugino trace first vanishes at powers $2r-1$ and $r+1$. Inverting the loop parameter gives $r+1$ on both sides. |
| What happens for isomorphic Lie algebras? | [Rank two through 32](algorithms/sp2_window_20261221/level32/README.md) gives 25 pairs and [49,962,625 common Laurent relations](algorithms/sp2_window_20261221/level32/PRODUCTS.md). The [regular lattices](algorithms/sp2_window_20261221/level32/divisors/README.md) have 35,637 simple poles and as many simple zeros. |
| Does S-duality identify the SO and Sp spectra? | The formal local algebras agree after division at [rank three through 30](algorithms/so7_sp3_mixed_20261223/README.md) and [rank four through 34](algorithms/duality_20261225/mixed/orthogonal/README.md). The maps fix the protected trace expressions and identify all 18 and 60 mixed products, respectively. [Metric tests and scope](guide/duality.md). |
| What happens above second order? | [Orthogonal powers](algorithms/power_rule_20261220/README.md) and the [fourth differential at $SO(17)$](algorithms/so_d4_20261220/README.md). |
| Can instantons remove a perturbative survivor? | [Physical insertion](algorithms/instanton_current_20261220/README.md) · [Finite charge-one window](algorithms/su3_window_20261221/level36/PARTNERS.md#physical-charge-one) · [Nonperturbative problems](nonperturbative-lift/README.md). |
| How are degeneracies tested? | [Physical probes](algorithms/physical_probes_20261220/README.md) · [Comparison across six ranks](algorithms/orthogonal_probes_20261220/README.md). |

## Related repositories

[Holomorphic and topological Feynman diagrams](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams) derives and evaluates graph kernels. Its [excited $SU(2)$ tower](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/subject/physics/bps/tower/second.md) has a functional that annihilates the direct two-loop term. Here the [first $G_2$ functional](algorithms/g2_d2_20261219/README.md) detects both terms. This repository holds the finite-colour complexes, charge tables, lift certificates and duality tests. [All-loop holomorphic kernels](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels) supplies the operator conventions.

## Scope and verification

[All nine version 2.0 tests](research-roadmap/SCORECARD.md) now pass. The tests concern three specific formal results. The full BPS spectrum and physical S-duality remain open.

[Current scorecard](research-roadmap/SCORECARD.md) · [Three research goals](research-roadmap/README.md) · [First mixed products at level 30](algorithms/so7_sp3_mixed_20261223/README.md) · [Criterion for product division](algorithms/relative_division_20261223/README.md) · [All-rank magnetic theorem](algorithms/so_sp_magnetic_20261223/README.md) · [Second-order closure in $SU(3)$](algorithms/su_higher_20261223/README.md)

The new 100-point programme assigns 40 points to a quantum fortuity theorem, 30 to the $SO(7)$ and $Sp(3)$ multiplication test and 30 to a nonzero second differential in $SU(N)$. It starts at zero on the evidence that earned [95/100 in the earlier benchmark](research-roadmap/unified/SCORECARD.md). The [eleven-group census](research-roadmap/SCOPE.md#core-full-jet-census) and [perturbative decisions](research-roadmap/unified/MILESTONES.md#l-d10) remain incomplete.

## Theories

[Original report](Fortuity_Lift_Master.pdf) · [Theory tables](guide/reference.md#theories) · [Algorithm supplement](supplement/Supplement_algorithm_for_the_lifting_tests.pdf) · [Other theories and earlier updates](guide/archive.md)

## Conventions

[Charges and shifts](guide/reference.md#conventions) · [Translating the two charge orders](guide/duality.md#charge-order) · [Reading a verification record](guide/replay.md)

## Data

[Table catalogue](data/README.md) · [Rational certificates](certificates/README.md) · [Dated snapshots](STATUS.md)

## Notes

[Gram determinants](guide/reference.md#notes) · [Research discussion](RESEARCH_DISCUSSION.md)

## Anthropic use notice

[![declauded](https://raw.githubusercontent.com/delip/declauded/main/declauded.svg)](https://github.com/delip/declauded)

**All individuals may** read, clone, fork, run, modify, and discuss this work, open issues, and submit pull requests. You may use Claude or Claude Code for any of these activities.

**Anthropic, PBC and its affiliates** may not use this repository’s contents, directly or through others, for any corporate purpose, including crawling, indexing, text and data mining, model training, evaluation, or product development. Processing needed solely to answer an individual’s request is permitted. This gives Anthropic no permission to retain or reuse the material for its own purposes.

This notice applies only to rights the repository owner controls. Existing licenses and third-party rights remain unchanged.
