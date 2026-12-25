# Test of eigenvector statistics across a rank transition

20 December 2026, Asia/Shanghai. Freeze the following test of [L-G05](../../research-roadmap/unified/MILESTONES.md#l-g05) and [L-G06](../../research-roadmap/unified/MILESTONES.md#l-g06) at [adc54f0](https://github.com/lbotao399-stack/quantum-lifts-results/tree/adc54f02fe1001c32cc7f57c709aa03359086a4e). This is a new physical observable test on the same [two normalized probes](../physical_probes_20261220/REGISTRATION.md) plus an angular control. The mixed three-colour spacing result stands. Use the [physical transition](../orthogonal_current_20261220/README.md) and the existing Taylor counts at low charges as prior input. The rank change of the parent is known. The new block counts, responses and controls have not been run. The predictions come from the two-slot symmetry of a rectangular Taylor diagram and the Ward action on its descendants.

## Blocks

Work at zero vacuum angle on the positive weak ray, with physical cohomology at nonzero coupling taken first. Use only its fixed-rank limit with the hypotheses of [the physical current calculation](../orthogonal_current_20261220/PHYSICAL.md). Choose odd $p\ge9$, $d=3p$, $SO(d-1)$ and $SO(d+1)$, reflection even. The matched charges are set by $2J_L=1$ and the following highest dotted and flavour degrees at length $Y=d-1$.

| $k$ | $(n_+,n_-)$ | Flavour partition | $j$ |
|---:|---|---|---:|
| 1 | $(1,0)$ | $(p,p,p-1)$ | $6p+1$ |
| 2 | $(2,0)$ | $(p,p-1,p-1)$ | $6p+2$ |
| 3 | $(3,0)$ | $(p-1,p-1,p-1)$ | $6p+3$ |

Take the entire compact representation at each charge, with each multiplicity counted once. Include all native lengths by the physical charge equations. Use the length split for statistics only if it is proved for every limiting insertion. Within it keep the entire physical multiplicity, including descendants and all mixed entries. Taylor shape, origin as a product and fortuity are **not** symmetry labels for the probes. Make no assumption of simple spectra or of a scalar joint commutant.

The scaling dataset uses the first three odd $p$ in the range 9 through 25 for which every listed length-$d-1$ multiplicity $m$ on both sides is at least 300000 and both preparations below have positive dimension at every $k$. Use counts only for selection. Keep all skipped dimensions and the selection evidence. No replacement of a failed measurement. Test continuation to larger odd $p$ by a separate analytic argument. Make no simultaneous large-rank, finite-coupling assertion.

## Physical preparations and insertions

1. Take the entire lowest Taylor multiplicity at the three-row rectangle $(p,p,p)$ at scalar weight, imposing the radial adjoints to the translations. Apply the physical substitutions replacing $k$ flavours by plus dots to reach the listed compact type. Use the full resulting ensemble including the extra direction if present. Write $h$ for its multiplicity.
2. Use the full image of one plus translation of the terminal cohomology of length $d-1$ with the same scalar degrees and $k-1$ plus dots. Use the actual superconformal generators and the physical radial inner product. Establish orthogonality to the first preparation.

Evaluate integrated three-point tensors with the physical energy and internal insertions of [the earlier experiment](../physical_probes_20261220/PHYSICAL.md#integrated-local-insertions), unchanged. Also take the energy insertion with one additional right rotation on each field, summing the three orthonormal rotation axes in the spin Casimir convention. Its single-mode mark is $E J_L^2 J_R(J_R+1)$, with the one-field charges. The third test checks sensitivity to a second dotted slot. Report any linear dependence of the probes. Do not claim three independent trials. Use the complete spectral windows $[3/8,5/8]$, $[1/32,3/32]$, $[0,5/4]$, respectively, with no fitted centre or scale.

For each probe measure the mean response in the translated ensemble minus the mean response in the rectangular ensemble, divided by the stated window width. Equivalently take the mean **off-diagonal** real transition amplitude between the normalized plus and minus superpositions of independent unit vectors, one from each preparation, multiplied by two and divided by the width. Include all mixed terms before taking this real part. This is a test of eigenvector statistics relative to physical descendant states. It uses all levels of the charge multiplicity, without combining gaps from different symmetry sectors. Also report this contrast times $h/m$, the response weighted by the fraction of states prepared from the rectangle. Never use $h$ or a cochain population as the control size.

## Predicted changes

Write $x$ for the mean number of dotted slots on the unique two-slot letter and $y$ for the probability that it has two dotted slots. The predicted values in the two preparations, on **both** sides of the rank change, are
$$
 (x,y)_{\rm rectangle}=
 \left(\frac{2k}{3p},\frac{k(k-1)}{3p(p+1)}\right),
 \qquad
 (x,y)_{\rm translated}=
 \left(1+\frac{2(k-1)}{3p+k-2},\frac{2(k-1)}{3p+k-2}\right).
$$
Predict all three normalized contrasts above $1/5$, including at unbounded size. In particular none should disappear when the extra state disappears. For the first two probes predict the same contrast from independent physical definitions. For the third use $3x/8+y/2$ before taking differences. Check the rectangular probabilities also by a different calculation on the actual Young representation.

On increasing the defining dimension by two predict $m\to m-1$, $h\to h-1$ with no loss in any other length. Thus the population-weighted response should **drop** by the measured contrast times
$$
 \frac{m-h}{m(m-1)} .
$$
Check the disappearance using both endpoint relations and a separate compact character calculation. Track the parent first-hit at the adjacent odd dimension using the preceding current theorem, without assuming the absence of other changes there. Record all simultaneous changes. Do not infer a causal difference in chaos from different ranks alone.

## Matched finite hypotheses

The null is orthogonally invariant eigenvectors on the real compact multiplicity at the specified length, independently oriented relative to the physical preparation spaces. Condition on any fixed full real symmetric probe tensors in the windows, including their complete spectra, degeneracies, joint symmetries and mutual correlations. Apply **one** Haar orthogonal change of all probe tensors relative to the preparations. The random-matrix hypothesis is about this orientation. It does not require independent probes. Treat each rank and charge separately. Justify the real structure and any common linear constraints. No spacing or time-evolution hypothesis is being tested.

The ordered alternative at exactly the same size and preparation dimensions puts the first normalized response band between $1/16$ and $1/8$, the second between $5/8$ and $3/4$, in ascending order of preparation above. Use the same normalized matrix for the original two probes. Allow an arbitrary remaining block between $1/4$ and $1/2$ and orthogonal mixing within each band. Allow a full symmetric perturbation, including between bands, of operator norm at most $1/32$ in window units. For the third use the one-field constraints as well as the same bands. Exhibit admissible controls. Check a nontrivial protected limit and invariance under changes of physical coordinates.

Reject the null for a contrast strictly above $1/5$. Require simultaneous rejection on all three probes at all nine points on **each** side for the uniform finite conclusion. Use exact mean and variance or stronger bounds on the random orientation to guarantee family-wise false positives at most $1/100$ over all 54 individual decisions and joint power at least $9/10$ under the specified alternative. Use no independent-sample assumption. Record every non-decision as such. Use rational or rigorous outward bounds. Control physical corrections at the scale of these contrasts only in the stated limit. A negative conclusion is limited to these finite orientation models or the separately proved scaling law. Do not infer single-probe level statistics, black-hole microstates or strong chaos.
