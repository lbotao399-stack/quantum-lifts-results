# Multi-copy matter coupling — 2026-12-16

Canonical main remains 76/100. This checkpoint advances the full ten-type fixed-output 1006 affine calculation in COUPLED_1006_AFFINE.md; it does not claim a new scoring gate.

## Complete missing incident matter campaign

The eight still unsolved incident types and their full scalar x ghost multiplicities are 0006 (37 x 2), 0015 (44 x 1), 0024 (39 x 3), 0104 (118 x 1), 1014 (100 x 3), 1015 (16 x 1), 1104 (51 x 2), 2004 (113 x 3). These account for 1110 paired coordinates; the two previously solved types account for the other seven. All sixteen ghost columns are scheduled in [run 49887747410](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49887747410). The authenticated native plan passed. The run is not yet accepted. Four one-core jobs run concurrently, with 120-minute per-job limits and an extended nonbenchmark computational profile. No already solved matter type is scheduled again. The complete-review script tests the joint five-old-coordinate constraints against the exact three-parameter family, preserving the prescribed scale and both homogeneous freedoms.

## Actual exact multi-copy pairing

A literal matter contraction with a ghost kernel basis column is not an individual paired coefficient when the ghost multiplicity exceeds one. In the full archived ghost basis the complete contravariant Gram matrices are

    1104:
    745976/15   1736504/45
    1736504/45  4376696/135

    0024:
    (1/3025) * [
      [16564752, 5691204, 4680396],
      [5691204, 6893433, 170667],
      [4680396, 170667, 44291583]
    ]

Their exact determinants are respectively 615960576/5 and 34578595554048/275. Both matrices are positive definite by all leading principal minors. The one-copy controls 0008 and 2006 reproduce 35 and 10 exactly.

An independent JS implementation reconstructed the complete ghost kernels from all 1198 and 2151 native pair words and 2855 and 5614 original equations, respectively, using sparse integer elimination. It checked every raw and normalized kernel residual and every archived seed column. Including both controls it performed 45386 exact residual checks and 26918 exterior determinant pair checks. The Python sparse metric-expansion implementation and independent determinant evaluation both agree entrywise with the independent JS matrices, minors and pair counts. Both computations authenticate the same native and ghost archives; they are distinct arithmetic implementations, not an independent derivation of those inputs.

- [Independent implementation](paired_ghost_gram_independent.js)
- [Independent executed receipt](paired-ghost-gram-independent.json)
- [Python workflow, all four jobs passed](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49888157038)
- [Exact cross-implementation acceptance](paired-ghost-gram-accepted-receipt.json)

## Complete coupling prescription

For each type let G be its full ghost Gram matrix; let Y contain the unknown scalar coefficients in the complete paired basis. The complete contraction matrix is S=YG. For every ghost column j, the literal matter solve gives a homogeneous scalar basis H_j, an old-particular scalar matrix P_j and the corresponding five-row old-coordinate basis B_j. Let F be the original five-by-three prescribed family matrix. Impose the original linear equations

    (YG)[:,j] = H_j z_j + P_j u_j
    B_j u_j = F v

simultaneously for every j, with the same v (scale and both old homogeneous parameters), and retain every z_j and u_j. Since G is invertible this identification is bijective on the full ghost multiplicity space. Off-diagonal entries must not be discarded; dividing each column by its own diagonal norm is not correct. This is a full coordinate identification, not a projection. The generalized bridge_contracted_review.py preserves the original row and factor checks without diagonal normalization or prematurely demanding that a particular old lift exist. It has been published but not yet executed on the new multi-copy matter receipts.

Next: collect and authenticate all sixteen literal matter receipts; verify and transport every column with the full scalar kernels; compute complete Gram matrices for the remaining incident types; impose all differentiated-scalar equations and both composed compatibility rows on the common original coordinates. A local failure may not be interpreted as an obstruction until the full allowed homogeneous family is accounted for. Global augmented membership and the fourth-order chain remain undecided. The completed SU3 level-29 chain on PR22 is not repeated. No projections, scoring changes, ledger credit or merge.
