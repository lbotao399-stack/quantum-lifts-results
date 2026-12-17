# Shared native Ward recovery — December 17, 2026 (UTC)

Canonical main remains **76/100**, 46/67 gates. No gate credit.

## Accepted three-matter coupled system

The independently implemented integer review of the complete fixed-output
1006 system with three accepted matter types passed in
[run 49985433491](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49985433491)
(artifact 17084758112). The [accepted receipt](1006-three-independent-accepted-receipt.json)
records the nonzero rank-176 minor at prime 1000037, residue 264832, all
562992 original integer kernel residuals, all 1776 particular residuals,
the 951-dimensional fixed-old kernel and old constraint rank zero.
All 1117 native paired coordinates, ten local homogeneous coordinates and
the three old affine coordinates remain, including the two old homogeneous
dual directions. The independent implementation shares the authenticated
coefficient archives. This is not full third-order augmented membership.

## Exact failure diagnosis and recovery

Run [49968991086](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49968991086)
timed out in all three 0015/0, 1014/0 and 1014/1 jobs at the 180-minute
step cap, before producing an RHS artifact. The 1014/1 log specifically
reached 122000 processed Ward rows and rank 91754 in natural-index exact
elimination; changing the subsequent Casimir evaluator alone cannot
remove this bottleneck. Run 49953637179 also timed out on 0024/2 in the
old factor evaluator. The four routed jobs in 49985265836 are separate;
do not duplicate 1104/0–1 or 0024/0–1 while those are active.

The new exact incidence-ordered elimination selects a live row of minimum
support, then a nonzero column of minimum current incidence. Divide by
the selected coefficient, and subtract the appropriate multiple of this
row from every other row containing that column. These are invertible
row operations over Q. Retain the normalized pivot equation and its
actual elimination order. The remaining rows never contain an eliminated
column. Hence reverse elimination order reconstructs each pivot value
uniquely from the original free coordinates and the later pivot values.
The resulting equations have exactly the original solution space; no
projection or cochain restriction is introduced. Every original literal
Ward row is evaluated on the reconstructed covector before any actual
RHS is accepted. Original finite-colour straightening, all literal
ordered matter rows, all five old coefficients and native scalar unknowns
are unchanged.

The cached triangular system includes a SHA-256 over the full ordered
native Ward equations. Its dependency graph and rank are verified on
readback. A single full presentation for 1014 is reused by both ghost
columns, rather than repeating its elimination.

The previously independently certified complete character inventory
requires the following full systems (targets, not computed ranks):

| Type | Standard native columns | Ward rows | Expected exact rank | Free coordinates | Original ordered matter rows |
|---|---:|---:|---:|---:|---:|
| 0015 | 142379 | 315401 | 142287 | 92 | 483850 |
| 1014 | 93751 | 190148 | 93564 | 187 | 312444 |
| 0024 | 18384 | 37107 | 18328 | 56 | 57674 |

A separate local Python Fraction replay of the incidence algorithm on
480 deterministic sparse rational systems passed 480 independent
natural-index rank comparisons, including 409 nonmonotone pivot orders,
and reconstructed all 2643 kernel vectors with 19565 exact original
row residual checks. This is a generic algorithm control, not evidence
of the large native ranks. The committed module includes its own
deterministic rank, reconstruction and cache round-trip controls.

The new [execution 50002973773](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50002973773)
combines these controls, a full archived 0008 RHS comparison, the three
shared complete native presentations, four actual routed RHS recoveries,
full affine solves and independent native review. The workflow is a
separate nonbenchmark resource profile (250-minute presentation job,
360-minute recovery jobs, four concurrent single-core RHS workers).
It does not alter an original benchmark or claim a measured speedup.
At registration the archive control was still executing; no native
result from this workflow is yet accepted.

Reproduction of the generic control:
```sh
python3 -m pip install python-flint==0.8.0
python3 -B algorithms/f4_spectator_syzygy_20261213/ward_sparse_native.py
```

The remaining seven incident matter types, global 30112-coordinate
coupling, both composed compatibility rows and the full fourth-order
chain remain unresolved. The old registered SU3 level-29 chain was
already decided zero; do not repeat it. No ledger changes, projections,
new gate points or merge.

## Accepted archive control

The new workflow's archive-control job 154133505096 passed: 320 independent exact rank comparisons and 20,000 exact original-row checks in the committed control, followed by the complete native 0008 Ward rank 546 (3,941 row updates, maximum active support eight) and all 7,495 archived original RHS comparisons. The authenticated prior receipt SHA-256 is `830a4eb22110254307661d03e6bdcebfa66e96328623f90e1bd440d2e2d4771e`. [Control artifact 17092481480](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50002973773/artifacts/17092481480). The three larger native Ward jobs have started; none has yet produced an accepted result. No score credit.
