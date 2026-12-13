# Seventh F4 glueball: the two composed compatibility rows

This is an unscored, separate witness calculation, not a replacement for the complete third-order augmented membership problem. It uses the original five-column kernel in the published 239-coordinate presentation. The old matter restriction on those five columns has rank three, so its homogeneous kernel has dimension two.

## Product test

Let \(S_0=\sum B^{ab}U_aV_b\) denote the native metric insertion (any fixed nonzero conventional factor in the glueball definition is left untouched). Insert the invariant matter bilinear \(\sum_I B^{ab}\psi_{I,a}\gamma^I_b\) into a first-jet spectator of charges \((4,4;2,2,2)\), where the two-flavour fermion is paired with its complementary scalar, with the dual flavour signs. The product has precisely the original third source charge and length. The native symmetric one-loop colour fan is the symmetrization of \(\sum B^{ij}[e_i,-]\otimes[e_j,-]\), as checked in the first-page input. On the metric pair it is \(-18\) times the metric pair: the total Casimir vanishes on the invariant metric and the two separate adjoint Casimirs are both 18.

When the fermion acts on a spectator scalar instead of the scalar in its own bilinear, the unused scalar and one emitted ghost carry the metric transpose of the bracket. This follows from invariance of the metric, and holds for each of the two ordered fan terms. Such terms are differentiated-scalar classical images, with all other slots as spectators. Every old kernel column annihilates these images. Consequently, on the full homogeneous old kernel, a nonzero metric-pair contraction on the six-scalar spectator space suffices to witness a nonzero composed compatibility row. The coefficient is nonzero because the three complementary-flavour terms of the invariant bilinear have the same signed pairing. No quantum energy or protected physical product is inferred from this formal native test.

The native contraction of a five-ghost highest tensor with the fixed four-ghost lowest word uses the original arrays \(f_a\). Removing the second ghost with the metric gives exactly \(\sum_a\iota^{\mathrm{coord}}_a f_a\), where coordinate interior multiplication removes the matching exterior basis letter with its literal alternating sign. The checker also performs the complete \(2B^{-1}B\) contraction and verifies it gives twice that array. The existing irreducible four-ghost lowest-line presentation makes these legitimate coefficient witnesses. No state-selection operator is used.

## Decisive acceptance

Compute the joint rows of the old matter test and metric contraction on **all five** old kernel columns, in the original scalar-copy/ghost-copy order. The integer kernel is authenticated by its published digest; column gcds are removed only to choose an equivalent rational witness basis. The two original seed primes are used with the published normalization and scales, so the resulting entries are residues of the original rational map. A nonzero joint five-by-five minor at both primes, each independently checked by the Leibniz determinant, gives injectivity of metric contraction on the two-dimensional homogeneous old kernel. This would prove the composed compatibility rows have rank two. A smaller modular rank is not a rational upper bound and is not a zero decision.

The computation is restricted to the existing public F4 packet; no SU3 task is repeated, no score gate changes, and both compatibility rows and both homogeneous directions remain in the third-order solve regardless of the outcome. Run on one serial process per stage with the separate workflow timeout, not as a Pro-budget trial. The script saves every processed type and actual selected minors; it may terminate early only when both primes give full joint rank. The workflow is a checkpoint, not an independently reviewed differential certificate. If the result is not full rank, the other native matter witnesses still have to be tested.

Reproduce:
~~~sh
python3 algorithms/f4_compatibility_20261213/run.py --work /tmp/f4-compatibility
~~~
