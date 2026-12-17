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


## Continuation checkpoint — 2026-12-17 09:50 UTC

All three previously pending complete Ward presentations finished.
[Independent native review run 50023190754](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50023190754)
regenerates the complete literal rows, verifies their ordered SHA-256,
and independently establishes the modular lower bounds at 1000037
against the full character upper bounds. Exact rational ranks and
kernel dimensions are thus established for these native Ward domains:

| Type | Native Ward rows | Exact rank | Free coordinates | Original-row residual checks |
|---|---:|---:|---:|---:|
| 0015 | 315401 | 142287 | 92 | 1577005 |
| 1014 | 190148 | 93564 | 187 | 950740 |
| 0024 | 37107 | 18328 | 56 | 185535 |
| Total | 542656 | 254179 | 335 | 2713280 |

The independent C++ integer implementation differs from the producer
in arithmetic, storage and pivot tie order, but shares the native row
generator and character inventory. Its 480 generic rank comparisons
passed. The complete ordered rows contain 2404256 nonzero coefficients.
All hashes, artifacts and job references are pinned in
[the completed receipt](shared-native-ward-completed-receipt.json).
These results replace the prospective numbers above, but do not
establish the actual matter RHS or a higher differential.

The [seven-column campaign](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50022505944)
covers the remaining previously unstarted literal ghost columns:
1014/2, 2004/0–2, 0104/0 and 0006/0–1. It reuses the 1014 Ward
archive and shares one presentation between columns of each new type.
The 0006 producer completed: 655728 native columns, 1553204 Ward rows,
rank 655647, 81 free coordinates, 2293386 ordered matter rows and
7766020 exact original-row residual checks. Its separate modular
review is still outstanding. The 0104 elimination failed at the
12 GiB address-space limit during incidence insertion after pivot
410000; no complete archive was produced. The 2004 presentation and
1014/2 RHS remained active at this checkpoint. The four RHS workers of
50002973773 also remained active. Do not duplicate those jobs.
The four workers of 49985265836 (1104/0–1 and 0024/0–1) reached the
14400-second factor-evaluation cap; their partial archives are not
accepted RHS. The first five old blocks were zero, but no nonzero
active block was completed. Do not repeat the same recurrence profile
without a mathematical or algorithmic change.

## Complete-coordinate multi-copy affine assembler

The new coupled_1006_all_affine.py keeps all 1117 original coordinates.
For every incident literal ghost column it uses the full ghost Gram
contraction on the scalar-copy coordinates, including all off-diagonal
entries. It adjoins all local homogeneous coordinates and the complete
local admissible old-coordinate basis. Five exact equations for each
column equate its old-coordinate vector with the same global
three-parameter prescribed affine family, retaining both original
homogeneous directions. No local particular old solution is frozen.
The --require-complete flag rejects a manifest missing any of the 18
incident columns. This is an invertible-coordinate and equation
presentation, not a restriction of the native domain.

[Run 50024202513](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50024202513)
passed all 32 synthetic controls across the eight actual full Gram
matrices (784 particular and 1064 homogeneous residual checks).
Controls include obstruction of the prescribed scale, restriction of
one homogeneous direction, and complete old obstruction.
The actual existing three accepted matter bridges were then assembled
with 25 auxiliary coordinates (10 homogeneous, 15 old basis), all
1117 native coordinates, three global old parameters and 607 rows.
The producer and separately implemented integer reviewer agree:
fixed and augmented rank 191, fixed-old kernel dimension 951, old
admissibility dimension three. All 577257 homogeneous and 1821
old-parametric integer residuals vanished. The rank increase
191-176=15 is exactly the added local-old identification variables,
not a new scientific rank or lift. Independent arithmetic uses the
same authenticated coefficient archives. The complete original
three-column result is recovered without choosing either homogeneous
direction. Actual multi-ghost bridges are still missing, so the
32 synthetic controls do not certify their scientific RHS.

Next: recover the actual nonzero RHS blocks, address 0104 incidence
fill with a different exact ordering or storage strategy, reuse the
accepted Ward archives, and feed complete independently reviewed
column receipts into the all-column assembler. Keep both composed
compatibility rows in the eventual global augmented solve. The
already completed SU3 level-29/30 zero chain in PR22 must not be
repeated. No ledger change or gate credit; canonical main 76/100.


## Continuation — December 17, 2026, 11:40 UTC

Both additional complete native Ward producers in run
[50022505944](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50022505944)
now finished. Their exact rational triangular presentations and original-row
checks were emitted before artifact upload:

| Type | Native columns | Ward rows | Producer rank | Free | Original-row checks | Ordered matter rows |
|---|---:|---:|---:|---:|---:|---:|
| 0006 | 655728 | 1553204 | 655647 | 81 | 7766020 | 2293386 |
| 2004 | 291599 | 602546 | 291348 | 251 | 3012730 | 987329 |
| Total | 947327 | 2155750 | 946995 | 332 | 10778750 | 3280715 |

Full ordered row digests:
- 0006: `67b67cccd8c78305c1ccaec225c7630bace21aaaaba3efb8434275df3cd0e1ff`
  ([artifact 17102061089](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50022505944/artifacts/17102061089),
  zip SHA256 `4e0810dc69814d2db8f87a6629d89815a10df31c4abcba848281e3ec2f6bdd46`).
- 2004: `af31a60257e193520ac9641a479fa2a0c87c328054f436e22191ad92cfc0bcdc`
  ([artifact 17102398742](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50022505944/artifacts/17102398742),
  zip SHA256 `6e50c0170d935b3846f83f0439ec948ff3cc0873accbfa7b93c4021f39ab38ea`).

The 0104 producer failed at 410000 pivots, 404983 active rows and
peak row support 555. Its peak resident memory was 12503300 KiB.
Character accounting requires all 438860 native columns, 981527
Ward equations, 318 free coordinates (rank 438542), and 1511316
ordered matter rows. These are prospective checks, not a computed rank.

### Exact streaming tail

The new `ward_stream_tail.py` takes the complete incidence-elimination
prefix through 390000 pivots, then frees the incidence data structure.
Every remaining row is processed exactly once, reducing it in the
actual insertion order of the newly stored pivots. A nonzero residual
is normalized at an uneliminated column and stored as a new pivot.
A zero residual is discarded only after exact elimination. Thus at
every step the span of the retained pivot equations and unprocessed
residual equations equals the original row space over the rationals.
The new pivot has zero coefficients at every prior pivot column,
so reverse insertion order reconstructs every original unknown from
the original free coordinates. This is exact row equivalence and
never a restriction of the native domain. Every original Ward row
is subsequently checked by the existing native reconstruction.

Only one residual row at a time is allowed to acquire new fill in
the tail. The original residual rows are released as they are read.
This removes the simultaneous live-row incidence fill responsible
for the previous failure. It does not bound coefficient bit growth,
the number of rational operations, or the size of the retained
pivots; a resource failure remains possible.

The exact control job in [run 50044001628](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50044001628)
passed 1140 independent exact rank comparisons and 85500 exact
original-row residual checks at four different switching boundaries
([artifact 17109458409](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50044001628/artifacts/17109458409)).
A separate local Fraction implementation of the same algorithm,
checked against dense rational elimination, passed 1104 rank
comparisons, including 394 cases with both a nonempty prefix and
tail, and reconstructed all 3832 free-coordinate unit kernel vectors
with 39028 exact original-row residuals. The reproduction driver
`review_stream_tail_dense.py` checks those counts against the committed
producer; this driver has not separately run in CI yet.

The separate nonbenchmark workflow runs the independent integer
rank review on 0006 and 2004 using the ordered digests above, and
the complete 0104 recovery after the successful control. At this
checkpoint those three native jobs remain active. No completed
actual RHS from them is asserted. The other active RHS jobs are
not duplicated; four earlier capped 1104/0024 columns still need
a different factor-evaluation method.

PR22 already reports the independently reviewed zero decision
for all 21 SU3 second-order rotation orbits through level 30,
including the old level-29 charge chain. It remains open and
stacked below this branch; no duplicate SU3 calculation, merge
or additional positive-differential claim is made.

Canonical score 76/100. Full actual affine membership across all
18 incident columns, the 30112-coordinate global system, both old
homogeneous dual directions and both composed compatibility rows,
and the fourth-order decision remain mandatory. No gate or ledger
change.


## Continuation — December 17, 2026, 13:37 UTC

Both independent native modular reviews passed in [run 50044001628](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50044001628). The [accepted receipt](ward-0006-2004-independent-accepted.json) pins both ordered row digests and review artifacts. At prime 1000037, the independent ranks equal the complete character upper bounds: 655647 and 291348. The exact rational ranks follow, retaining all 81 and 251 homogeneous directions. Together the reviews replay 2155750 equations, 10134871 nonzero coefficients and 76272545 modular row updates. The producer checked 10778750 original-row rational residuals. The independent arithmetic shares the authenticated native row generator and character inventory. The 0104 streaming recovery remains active.

All four RHS workers in run 50002973773 failed at the step or factor cap. In particular 0024/2 exhausted 14469.03 CPU seconds with peak RSS 471208 KiB, without completing a nonzero-support old block. Block 0006 has 61 mark nodes and 284 transitions. Failed archive 17111769159 retains the five completed zero blocks and exact input. This failure does not establish an obstruction. Do not duplicate active 1014/2, 2004 or 0006 workers in run 50022505944.

### Exact sparse exterior metric join

For an ordered exterior word, its pairing with a second word is the determinant of their native metric submatrix. Enumerate the nonzero entries of each first-word row, choosing distinct second indices. On appending an index, multiply by minus one for each previously selected index larger than it. Sum all products at the same second-word mask. This is the complete Leibniz determinant grouped by mask; a mask without a matching has identically zero determinant. The F4 native metric has a unique opposite-root partner for every non-Cartan root and a four-dimensional Cartan block.

The new evaluator replaces the terminal seed scan by this exact matching join and retains every seed coefficient. At every nonterminal inner Casimir node, the original integral root coefficients multiply child values, which are summed before division by the common denominator. The recurrence is unchanged over Q. Bounded partial memo eviction replaces simultaneous cache clearing, with larger entry caps and the same external memory limit. No speedup or bounded coefficient growth is claimed.

The independent BigInt [generic determinant control](review_indexed_metric.js) passed 108224 exact comparisons against a recursive Laplace determinant on 32 deterministic sparse seven-by-seven matrices, including 16144 nonzero pairings and 507 cancellations, at all exterior degrees zero through five. The C++ native control registers all 22100 triple words and 20000 deterministic quintuple words, with all possible Cartan completions and complete opposite-root support.

[Run 50066937958](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50066937958) first compares the complete archived 0008 RHS and additive block sums, then runs the native metric control, then attempts the previously failed 0024/2 full RHS, affine solve and independent native review using the certified Ward archive. All 57674 original rows and five old values (288370 rational RHS entries) remain. This is a separate nonbenchmark profile with the original 12 GiB address-space cap, one production core and the same factor cap. At this checkpoint the archive control is executing; the C++ control and full RHS are not yet accepted.

PR22 already reports the complete negative level-29/30 SU3 second-order window including the original specified charge chain. Do not duplicate it or count it as a positive differential. Canonical main remains 76/100. Full ten-type affine assembly, global 30112 native coordinates, both homogeneous dual directions, both composed compatibility rows and fourth-order membership remain mandatory. No projections, ledger changes, merges or gate credit.

## Continuation — December 17, 2026, 15:42 UTC

The [weightwise integer transport checkpoint](INTEGER_WEIGHT_TRANSPORT.md) records the exact replacement for inner rational Casimir evaluation, independent full exterior-weight and generic rational controls, and the successful actual archived native replay. The new [0015/0 recovery](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/50091463093) is executing after the control passed. The existing 0024/2 indexed recovery remains separate. No score change; do not duplicate these jobs or the completed SU3 chain.
