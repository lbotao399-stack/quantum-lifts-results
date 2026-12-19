# Full native highest-ghost transport (2026-12-16)

## Exact recurrence and completeness

The archived irreducible four-ghost bracket kernel has highest weight
`0021`, Casimir 72, highest exterior word (19,29,45,46), and lowest
exterior word (11,12,18,42). The literal highest/lowest metric pairing
is 2. We reuse the authenticated complete seed certificate, not a new
ghost search.

For a highest tensor of total weight λ, write its literal coordinates
by the first exterior leg's weight μ, retaining the entire second leg
of weight λ−μ. In the native normalization the quadratic Casimir on the
first leg is the Cartan contribution (μ,μ+2ρ) plus the sum of
2 B^{e,−e} F_e E_e over the positive roots. The highest-tensor Ward
identity E_e^(1)T = −E_e^(2)T therefore yields

    (72 − (μ,μ+2ρ)) T_μ
        = − sum_{e>0} 2 B^{e,−e} F_e^(1) E_e^(2) T_{μ+e}.

Here B is the original invariant metric, E_e and F_e are the native
positive and negative root actions, and ρ is half the sum of positive
roots. The contravariant positive form on the irreducible first leg
makes the Casimir difference strictly positive at every non-highest
weight of that leg: it is a sum of squared raising norms, and a vector
annihilated by all raising operators belongs to the unique highest line.
The top coordinates are the literal highest word times the archived
seed divided by 2. All remaining coordinates are determined by the
descending recurrence. This is a complete tensor reconstruction, not
a cochain projection. In particular the code enumerates every native
pair word at total weight λ, asserts that every nonzero recurrence
numerator has a strictly positive denominator away from the highest
line, and checks every reconstructed tensor against the complete
literal equations and the archived seed.

## Completed calculations

All eight outstanding incident types of output 1006, with all sixteen
ghost columns, have been reconstructed. There are 257312 literal
pair words summed across the eight types, or 481756 column coordinates
including multiplicities. The executed rational calculation retained
449316 nonzero tensor coefficients, performed 12579696 recurrence
updates, checked 6379212 literal row contributions (all residuals
zero), and performed 1632128 independent exterior determinant pair
checks.

The two Gram contractions (sparse dual-row expansion and independent
full exterior determinants) agree entrywise. Every leading principal
minor is strictly positive. The complete 1015, 1104, and 0024 Gram
matrices also agree with direct independent integer native row
elimination; the large types are checked by the full equations and
the complete seed isomorphism. This verifies the complete Gram data,
not the matter RHS or the higher-order obstruction.

| Type | Ghost columns | Exact Gram determinant |
|---|---:|---:|
| 1015 | 1 | 1575/2 |
| 1104 | 2 | 615960576/5 |
| 0024 | 3 | 34578595554048/275 |
| 1014 | 3 | 91907251465516200000000/8708401 |
| 0015 | 1 | 2029200/11 |
| 2004 | 3 | 47260481062418505649152000000000/850290961743001 |
| 0104 | 1 | 114094116864/326059 |
| 0006 | 2 | 9275211840636000/1849 |

Reproduce from the repository root using Node.js:

    node algorithms/f4_spectator_syzygy_20261213/full_ghost_weight_transport.js 1015 1104 0024 1014 0015 2004 0104 0006

Add `--tensor` to export every nonzero literal coordinate. The CLI
authenticates both compressed native inputs by their pinned SHA-256
digests. The executed receipt records the exact input and source blob
identities; the sandbox execution checked compressed input CRCs.
See [full receipt](full-ghost-weight-transport-receipt.json).

## Recovery and remaining obligations

The original 1015 job in [49887747410](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49887747410)
completed its left system (15511 native scalar coordinates, Ward rank
15495, 32851 Ward equations and 8438 matter equations), but the literal
old RHS evaluator aborted with SIGABRT after 2424.35 s, peak RSS
12578604 KiB. Its exact cause is not established. The left-only
artifact 17044008779 is retained. The new [recovery run
49912365540](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49912365540) uses the
complete ghost-factor RHS, then reconstructs every native affine
witness and independently checks the original sparse modular rank.
Its results are not accepted until completion. Cancelled jobs of the
original campaign are not counted as successful.

The reconstruction eliminates the full ghost-row elimination step
for the outstanding matter types; it does not eliminate the literal
matter equations. All five old columns and both homogeneous
directions, all 1117 coordinates of output 1006, global differentiated
scalar coupling, and both composed compatibility equations remain
mandatory. The fourth-order chain is not decided. The previously
completed SU3 second-order chain is not repeated. No score credit,
no change to the canonical ledger, no merge.
