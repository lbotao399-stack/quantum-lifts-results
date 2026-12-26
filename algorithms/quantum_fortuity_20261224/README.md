# Quantum fortuity at fixed charge

[Repository](../../README.md) · [Original proposal](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md) · [Rank theorem](RANK.md) · [Quantum versus classical](CHANGE.md) · [Survival with a direct two-loop term](CLOSURE.md) · [Two-loop failure of extension](BIRTH.md) · [Six colours](SIX.md) · [Eight colours](EIGHT.md) · [Third differential](THIRD.md) · [Level-18 count](CENSUS.md) · [Physical index](INDEX.md) · [Beyond maximal supersymmetry](LEIGH.md)

## Which states owe their existence to finite rank?

Fix a family of theories and the comparison of their local operators. Ask whether a surviving class can be obtained at the **same charges** from a closed family at arbitrarily large rank. Take the quotient by all such classes. A nonzero coset is quantum fortuitous for that comparison. Its dimension counts independent directions, including products and descendants.

For $\mathcal N=4$ Yang–Mills with $SU(N),SO(2r+1),Sp(r)$, [corrected restriction](RANK.md) gives a strict covering of the formal relative complexes. The stable cohomology has a basis of protected trace products. Their restrictions are the actual marked products, including their contact terms. This proves the product prescription for these complexes without using S-duality.

Write $H_{\rm fr}$ for regular quantum cohomology with states killed by powers of the loop parameter $\hbar$ removed. Write $M$ for the regular image from stable rank. A surviving regular class $x$ gives a nonzero fortuitous coset precisely when
$$
 \hbar^k x\notin M\qquad\text{for every integer } k\ge0 .
$$
If a least $k$ exists, it is the least pole order of a higher-rank ancestor of this representative. A combination of products can vanish at the free end while still spanning the state at nonzero coupling. Dividing by $\hbar$ recovers the direction without changing any charge. Dividing by a scalar field generally changes the allowed local operators.

The [universal trace test](TRACE.md) works without an adjacent rank map. Lift a representative to trace words before imposing finite-colour identities and apply the quantum differential. The obstruction is its cohomology class **inside the identities**, with all changes of lift allowed. In the three Yang–Mills families both tests give the same image. In a general theory the family and comparison are additional physical input. [Changing the family](GAUGING.md#how-the-family-changes-the-answer) can change the answer.

## Can a measurement at one rank detect the failure?

In the [extremal Schur sector of superconformal $SU(N)$ QCD](baryons/README.md), the answer is yes. An operator extends precisely if its product with the baryon current has no pole. The determinant of an old meson matrix extends. The relative derivative of its two baryon factors has charge zero and a double pole. It gives the first of [infinitely many neutral conformal primaries](baryons/PRIMARY.md).

Testing the same chiral current expressions at two ranks before fixing their four-dimensional charges would [miss the entire neutral quotient](baryons/PROJECTION.md). [Two-point subtraction](baryons/GRAM.md) measures the part of a given primary outside the mesons. [Gauging a finite subgroup](baryons/GAUGING.md) preserves the obstruction and removes the two constituents. This separates extension, conformal primarity and generation in one family.

## What does a broken flavour current measure?

At [level twelve in four-colour $\mathcal N=1$ theory](protected/README.md) with three adjoints and any symmetric cubic $\bar W$, the negative charge-conjugation quotient at $(11/2,1/2,0)$ is the space of infinitesimal changes $L\bar W$. Classically $L$ is arbitrary. The [two-gaugino anomaly](protected/PROOF.md#the-trace-of-the-change-of-variables) requires it to be traceless in the quantum answer. Every outside direction is primitive.

On the symmetric Leigh–Strassler pencil all 70 finite fermions survive. [Restoring two currents](protected/WALL.md) increases the extending space from 62 to 64. The [physical index](protected/PHYSICAL.md) independently forces the 64 finite fermions in the eight nontrivial characters and gives a conditional bound on the number of generators.

## Why can a protected state need a direct two-loop term?

The [$SU(2)$ threshold at level 24](CLOSURE.md) satisfies $Q_0Q_2U=-Q_1^2U\ne0$ for **every** classical representative $U$. The direct action cancels a failure of closure. The sum of this term and the contribution of the first correction is a boundary for a suitable chain. Consequently the state survives, and no protected trace product gives its odd-length undotted part.

One, two and four gravitons force the third, fourth and fifth direct terms respectively. The [uniform upper bound](HARMONIC.md) lets one choose a leading representative killed by every direct action from order six onwards. For the [three-colour level-30 operator](BRANE.md) an explicit double-ghost coefficient at second order is $-1440$ in the native convention. The [full multiplet test](THREE.md) proves that no classical boundary removes $Q_2$ on any of its ten components, eight translates or their graviton dressings. The proof uses commuting scalar colours to reduce the incoming test to just four field strengths.

## Can we identify a specific state that stays short?

At level 18 in four-colour $\mathcal N=1$ theory, [a sum of products and three nested sphere integrals](ward/README.md) give explicit operators at $(E,J_L,J_R,r)=(8,1,0,-4)$. Under the [weak spectral and Ward hypotheses](ward/PHYSICAL.md), all four stay short. With the specified current and regular rank comparison all four are outside the image. For the product, the same [explicit partner](ward/OPERATORS.md#the-missing-partner-of-the-product) is a second image at large colour and already a first image at four colours. Finite gauging removes its factors.

## Can a classical product become a quantum generator?

[Two vanishing products](massey/README.md) give a short construction. Each scalar bilinear times the gaugino bilinear is a first image at four colours. Subtracting two preimages with the same variation gives fifteen primitive singlets at $(13/2,1/2,0)$. The corresponding [doublet construction](massey/SPIN.md) accounts for all eleven negative charge-conjugation generators at $(7,1/2,1/2)$. One doublet only becomes visible in the product quotient after its leading product has been subtracted.

[Allowing two different pairing orders](massey/SECOND.md) gives sixteen independent directions at level 18. The nine with no product replacement at leading order are described below. Seven more remain in the completed operations even though their leading classes also have product completions.

[Which primitive operators start as products?](composites/README.md) Of 105 at level 18, **35** have a classical product presentation on their first visible row. For 26 of these some factor must lift at first order. The remaining nine admit factors through first order and need the second differential. The [explicit formulas](composites/UNDOTTED.md) explain why a sum and a difference of the same two operators have different pairing orders. A [dotted example](composites/DOTTED.md#an-ancestor-starting-in-an-identity) explains the exceptional shift in the rank test.

In the $\mathcal N=1$ sum-of-cubes theory at four colours, [nine level-18 directions](BIRTH.md) begin as products that extend in colour through one loop. At two loops a constituent lifts. The partner of the composite has [already paired with a different state at one loop](BIRTH.md#why-the-first-correction-has-to-change) because of a four-colour identity. The composite survives and every higher-colour realization of its leading class fails. The [selection rule](DRESSING.md) decides exactly which nine of eighteen scalar dressings do this. The [comparison of reductions](CHANGE.md) shows why this mechanism requires a different stable spectrum from that of the three maximally supersymmetric families.

At [six colours and level 22](SIX.md) there are twelve more primitive directions. For two different flavours $X,Y$, take the [lifting class](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) $O_Y$ and multiply by two scalar traces. The two choices below have the same energy and spin.

* $O_Y(\operatorname{Tr}Y^2)^2$ has a [replacement](POWER.md) by a product of surviving factors. Its original ancestor has a [third differential](THIRD.md) starting at eight colours.
* $O_Y\operatorname{Tr}Y^2\operatorname{Tr}X^2$ survives at six colours and has no extending or factored completion. Both ways of combining $O_Y$ with just one of its traces still lift. Every higher colour dimension has a nonzero second differential on the displayed expression.

The [complete bilinear test](SUPPORT.md#the-spectator-experiment) has a third outcome. With $Z$ the remaining flavour, $O_Y\operatorname{Tr}Y^2\operatorname{Tr}(XZ)$ lifts at second order. At four, six and eight colours the same three bilinears containing the active flavour kill its last nonzero reduced scalar multiple in classical cohomology. The other three bilinears can still have different quantum fates.

At [eight colours and level 26](EIGHT.md) two linear combinations survive the first two equations. Each separately pairs at third order. The ratio $88:-3$ cancels the two images, giving **three primitive directions** under flavour permutations. They first lose their higher-colour ancestors at second order.

At $N=2q$ the [matrix identity](SUPPORT.md) localizes the last nonzero scalar multiple of the reduced leading term to $Y=0$. There every ordinary D-flat solution of the cubic equations has [unbroken gauge rank at least $q-1$](SUPPORT.md#which-ordinary-vacua-can-support-it). The leading polynomial vanishes on all ordinary scalar solutions but its cohomology is nonzero [near every such vacuum with $Y=0$](VACUA.md). At earlier scalar powers one can [reduce the calculation by two colours for each unit of matrix rank](LOCUS.md). A second six-colour generator can be detected near a fully broken vacuum. At eight colours the two candidates have identical support even though only one combination survives.

## How many survive this test?

The [full count at $(E,J_L,J_R)=(8,1,0)$](CENSUS.md) gives 797 four-colour classes and a 403-dimensional extending image. Of the 394 outside, 105 remain after removing proper products and translations. Among all 394 the [first failure of extension](filtration/README.md) occurs at tree level for 372, at first order for 10 and at second order for 12. The [coefficient test](filtration/MATCH.md) explains why counting powers in the connecting map alone misses one case.

[All 21 universal second partners](MATCHING.md) are already first images at four colours. Nine sources have other ancestors. Of the twelve that lose every ancestor at this step, one remains a product. The other eleven are represented by the nine classical products above and **two single-trace flavour sums**. The [page-by-page test](MATCHING.md#a-test-at-any-page) removes the freedom to choose the ancestor.

Of the [94 first images](exchange/README.md) from the first correction row, classical products account for 90 and translations for two more. The remaining two are the partners of the two single-trace sums. [Two unbroken photons](exchange/VACUUM.md) detect a field-strength term in the required change of correction. The [short multiplets](exchange/MULTIPLETS.md) give a possible radial interpretation.

On these same 21 sources the [second rank](COLOUR18.md) is **zero at four colours, 18 at five and 21 at every larger dimension**. All twelve new directions require the colour identity in the first correction. The three exceptional columns at five are examples of a [scalar power identity](POWER.md) at every colour dimension.

The [symmetry-resolved index](INDEX.md) gives conditional lower bounds on conformal primaries outside the comparison, including products. The tree calculation gives at least 16 bosons and 24 fermions at two different energies. With both induced maps the bounds rise to 118 and 211. No individual survival assertion follows from a signed count.

[Gauging the common flavour phase](discrete/README.md) keeps the entire 797-dimensional space with its 403-dimensional rank image. Only two proper products remain in the outside space modulo translations, so 320 directions are primitive. The [first-correction test](discrete/PARTNERS.md) now distinguishes all twelve second-order failures. Also gauging a flavour exchange leaves seven of the twelve. The [physical index](discrete/PHYSICAL.md) bounds the number of generators under successively stronger assumptions on the comparison.

## What happens at second order?

Here $j=2(E+J_L)$ uses radial energy $E$ and left spin weight $J_L$. The second differential $d_2$ acts after taking cohomology of the first differential.

| Example | Exact result | Interpretation |
|---|---|---|
| [$SU(3)$, $j=30$ and its tower](THREE.md) | At graviton degree $m$ all $80\binom{m+2}2$ projected directions survive. | No change of classical representative removes the direct second action. |
| [$SU(2)$, $j=24$](CLOSURE.md) | The threshold stays outside every stable product and $d_2$ vanishes on it. | Direct $Q_2$ is forced on the whole classical class. |
| [Leigh–Strassler $SU(4)$, $j=18$](MATCHING.md) | Eleven primitive directions first fail to extend at second order. | Nine composites survive the loss of a constituent. |
| [Leigh–Strassler $SU(6)$, $j=22$](SIX.md) | Twelve primitive directions first fail to extend at second order. | The exchange-even and exchange-odd tests give the same two linear combinations. |
| [Leigh–Strassler $SU(8)$, $j=26$](EIGHT.md) | Three primitive directions first fail to extend at second order. | A third-order equation fixes the relative coefficient on each line. |
| [$SO(9)$, $j=32$](ONE_STEP.md#the-double-zero) | In one multiplicity space 10 states survive, 8 are leading products, 1 more is obtained after two divisions and 1 stays outside. | A product gains a direction. All ten states remain on the bound in the formal calculation. |
| [$SU(3)$, $j=70$](../duality_20261225/diagonal/ORDINARY.md) | The undotted source has $844\to810\to809$ classes including both signs. The final 809 have 719 stable dimensions and 90 independent cosets in this projection. | One pair is removed at the second differential. |
| [$SU(3)$, $j=72$](PAIR.md) | The zero-dotted source has $972\to938\to937$ classes including both signs. The 937 split into 847 stable dimensions and 90 independent cosets in this projection. | A state pair is removed. The direct two-loop action is needed for closure. |
| [Leigh–Strassler $SU(3)$, $j=14$](RELATION.md) | For generic couplings the primary product $3A-B$ is hit by $d_2$ and the total derivative $A+B$ survives. | A product is lost. Here the direct action vanishes and the first correction supplies the second obstruction. |

A [ratio of radial Gram determinants](PHYSICAL.md#a-test-using-two-point-functions-alone) measures the squared norm left after subtracting every protected product. A supercharge matrix element enters the positive energy bound. Under the [current and Ward assumptions](PHYSICAL.md) the $SO(9)$ product at level 32 gives a Gram eigenvalue starting at $g_{\rm YM}^4$ and the $SU(3)$ pair at level 72 gives a positive departure from the bound starting at $g_{\rm YM}^6$. The [conditional weak-coupling ranks](CUSP.md) give 986 outside dimensions each for $SO(9)$ and $Sp(4)$ through 33. The two weak ends are tested separately.

## Other theories and tests of the definition

* In $\mathcal N=1$ [Leigh–Strassler theory](LEIGH.md) one row of the [flavour deformation matrix](DIRECTIONS.md) vanishes by a four-colour identity. An [explicit polynomial](CUBIC.md) continues a state after its flavour current ceases to be conserved. The [order of failure of extension](ARCS.md) also controls the three-colour two-loop relation along every deformation through the enhanced point.
* The [sum of cubes](FERMAT.md) gives a product that vanishes at four colours and survives at three and five. The [complete counts](MULTIPLETS.md) include six primitive fortuitous directions at level 11 and 24 at level 14. The [direct two-loop kernel](FAN.md) and [two product lines at all couplings](COLOURS.md) are computed separately.
* In $\mathcal N=2$ [orthogonal SQCD](SQCD.md) quark expectation values leave a photon. The gaugino on the residual two-plane gives the first fermionic Hall–Littlewood multiplet. The [photon changes sign around a loop](PHOTON.md). In the full [Schur sector at an interacting point](SCHUR.md) every odd state is fortuitous. At fixed old flavour type for the meson multiples the minimum odd weight rises by exactly $s/2$ on adding $s$ colours. The [full Schur decomposition](tower/README.md) gives the exact threshold $|r|(n+2|r|-1)$ at abelian charge $r$. It includes [bosonic products with nonzero two-point coefficients](tower/OPE.md). In [$O(n)$ SQCD](orient/README.md) the Schur sector is entirely bosonic. An operator made from two gaugino multiplets in the connected theory becomes a generator after projection. Its [four-dimensional spins](orient/SPIN.md) follow from the index and current products. The [finite gauging](GAUGING.md) tests a different issue. Two projected-out constituents can have an invariant product which extends regularly.
* The [$SU(3)$ singlet at 24](CARTAN.md) is visible on separated eigenvalues. Two scalar multiples extend, but their [rational expressions cannot be glued](GLUING.md) at stable rank. A [second projected family](THRESHOLD.md) is detected at coinciding eigenvalues and by its [first quantum Cartan coefficient](../duality_20261225/diagonal/THRESHOLD.md) on separated eigenvalues.
* [Survivors in all three families](SURVIVORS.md) remain outside after every division. In contrast, [products of arbitrary order](BLOCKS.md) require a specified finite number of divisions as the gauge group varies.

## Reproduction

Use a full checkout and run from this directory. The calculations use Python 3.13, python-flint, NumPy, C++20 and Accelerate or OpenBLAS. Keep assertions enabled.

~~~sh
python3 -B verify.py
python3 -B cusp_replay.py
~~~

[verify.py](verify.py) checks [106 pinned files](inputs.sha256) and runs [31 tests](receipt.txt) serially. The second command separately regenerates the longer [signed and unitary relation checks](cusp-receipt.txt) with the upstream engines. The [threshold and brane checks](closure/receipt.txt) run with `python3 -B closure/verify.py`. The [three-colour test](brane/receipt.txt) runs with `python3 -B brane/verify.py`. The separate [level-26 calculation](EIGHT.md#reproduction) uses `python3 -B level26/verify.py` for the [three projections](level26/receipt.txt). Run `python3 -B locus.py` for the [scalar checks](locus.txt). Run `python3 -B exchange/verify.py` for the [first preimages and scalar vacua](exchange/receipt.txt). Run `python3 -B orient/verify.py` for the [orthogonal projection and spins](orient/receipt.txt). The [Schur calculations](schur/receipt.txt) run with `python3 -B schur/verify.py` and the [affine forms and poles](tower/receipt.txt) with `python3 -B tower/verify.py`. [Initial questions](TEST.md) include an incorrect projection estimate corrected in [the character calculation](GAUGING.md#an-order-two-example-and-the-entire-quotient).

| Calculation | Implementation |
|---|---|
| Rank step and finite gauging | [hook.py](hook.py) · [hook.cpp](hook.cpp) · [weights.py](weights.py) |
| Diagonal tests and higher ranks | [visible.py](visible.py) · [threshold.py](threshold.py) · [survivors.py](survivors.py) · [blocks.py](blocks.py) |
| Level 72 | [cartans.py](cartans.py) · [pairs.py](pairs.py) · [product columns](products.json.gz) |
| Symmetric cubic and broken currents | [Orbit proof](protected/PROOF.md) · [Ten checks](protected/receipt.txt) via `python3 -B protected/verify.py --check` |
| Finite flavour gaugings | [Derivative, product and index ranks](discrete/CHECKS.md) · [Transcript](discrete/receipt.txt) via `python3 -B discrete/verify.py --check` |
| Unitary SQCD | [Independent integrals and current tests](baryons/CHECKS.md) · [Seven tests](baryons/receipt.txt) via `python3 -B baryons/verify.py` |
| Orthogonal SQCD | [so_hl.py](so_hl.py) · [mesons.py](mesons.py) |
| Leigh–Strassler operators | [leigh.py](leigh.py) · [cayley.py](cayley.py) · [directions.py](directions.py) |
| Two-loop relation | [triangle.py](triangle.py) · [couplings.py](couplings.py) · [arcs.py](arcs.py) · [plane certificate](couplings.json.gz) · [curve certificate](arcs.json.gz) |
| All colour dimensions | [ranks.py](ranks.py) · [dual tests](ranks.json.gz) · [direct paths](fan.py) |
| Sum of cubes | [fermat.py](fermat.py) · [singlets.py](singlets.py) · [flavours.py](flavours.py) |
| Level-18 operators | [birth.py](birth.py) · [rational witnesses](birth.json.gz) · [partners18.py](partners18.py) |
| Changing the colour and scalar powers | [colour18.py](colour18.py) · [powers18.py](powers18.py) |
| Complete sector | [census.py](census.py) · [traces18.py](traces18.py) · [ordered18.py](ordered18.py) · [products18.py](products18.py) |
| Level 22 | [words22.py](words22.py) · [third22.py](third22.py) · [lower22.py](lower22.py) · [birth22.py](birth22.py) |
| Matrix annihilator and mixed bilinear | [support.py](support.py) · [contrast.py](contrast.py) |
| Physical counts | [twined.py](twined.py) · [index18.py](index18.py) · [primary18.py](primary18.py) |
| Weak limits | [cusp.py](cusp.py) · [cusp_replay.py](cusp_replay.py) |
