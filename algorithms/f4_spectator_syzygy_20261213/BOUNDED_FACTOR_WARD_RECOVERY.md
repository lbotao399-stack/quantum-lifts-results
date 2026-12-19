# Bounded native matter continuation — December 16–17, 2026

Canonical main remains 76/100 (46/67). The level-29 SU3 chain and the later
second-order window have already been decided zero in the stacked public
continuations. Do not duplicate them. F4 global third-order membership and
the fourth-order chain remain open.

## Actual failed executions (preserved)

Run [49933637280](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49933637280)
failed in all four RHS jobs before producing an actual RHS receipt. The exact
logged peak RSS values (KiB) were 12579872, 12579876, 12579772 and 12579728
for 0024/0, 1104/0, 0024/1, 1104/1 respectively. Their wall times were
43:03.95, 32:18.04, 42:49.54 and 32:55.92. Two logs explicitly show
bad_alloc; all four report SIGABRT and are at the registered 12582912 KiB
address-space cap. The downstream missing-file failures are not mathematical
obstructions. The 1015 RHS is already complete (run 49912365540, artifact
17053081682); its subsequent affine calculation reached Ward rank 15495
but timed out during redundant elimination. No complete affine witness
was produced by that attempt.

## Exact block-streaming and directed support

In the inherited scalar/marked-ghost Casimir recurrence, each nonterminal
step raises one of the two marked adjoint letters. The complete highest
ghost tensor is annihilated by all 24 positive roots. Hence, for any old
block of highest weight b and ghost tensor of weight l, the terminal
evaluation can only occur at a pair of marks of weights u,v satisfying
l+u+v=b. If there is no directed path from the current pair of marks to any
such terminal pair, the recurrence gives zero, by induction on the
strictly decreasing scalar recurrence height. The directed graph uses
every nonzero native positive-root bracket, acting on either mark.
The implementation verifies that every terminal is retained and that
no omitted mark pair has an outgoing edge into the retained set.

This is an exact zero test for an evaluation of a fixed covector, not
a restriction of the original cochain space. All 35 old blocks and 239
old coordinates are retained, including both original homogeneous freedoms.
Compute the sum of all block evaluations one block at a time; clear only
disposable memo tables between blocks. Exact zero values are stored
compactly; bounded memo clearing changes no recurrence coefficient.

Independent direct enumeration of the 48 roots and simple-reflection
orbits of size 24 each, with all four zero-weight Cartan letters, gives
315 matching direct ordered-pair and weighted convolution counts.
The pinned full.txt Git blob is 6c6123996df074cfe71ecb45e2d44d147fa96ba4.

| Ghost type | Possible old blocks of 35 | Old coordinates that can occur of 239 | Terminal mark pairs |
|---|---:|---:|---:|
| 0008 | 2 | 5 | 8 |
| 1015 | 6 | 21 | 23 |
| 1104 | 13 | 61 | 89 |
| 0024 | 11 | 56 | 58 |
| 0015 | 15 | 72 | 104 |
| 1014 | 20 | 91 | 158 |
| 2004 | 25 | 138 | 236 |
| 0104 | 24 | 141 | 248 |
| 0006 | 13 | 77 | 139 |

These are necessary evaluation supports, not ranks or lift decisions.
For 0008 the independent root calculation predicts precisely blocks 0006
and 2004; the native archived control reproduces this support. The native
backward-reachable mark counts in those blocks are 28 and 49.
The new bounded evaluator's archive-control job (153971355679 in
[49953637179](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49953637179))
successfully compared all 7,495 original RHS coefficients to the earlier
accepted exact archive; the 1,260 factor-expansion terms and all 24
positive-root highest tests also passed. The evaluator reported peak
424616 KiB and no cache resets on this small control. This is not a
large-type memory or performance certificate. Both implementations
share the authenticated old coefficient archives.

## Complete Ward kernel by modular reconstruction

For the full literal Ward matrix with N native columns, find a modular
minor of rank r. Its nonzero reduction proves rational rank at least r.
Reconstruct all N entries of each of N-r candidate kernel vectors by
integer CRT and rational reconstruction, retaining their common identity
minor on free coordinates. Check every original Ward row exactly over Q
against every vector. Then the independent exact vectors prove rank at
most r, and equality certifies the complete rational kernel. No cochain
is projected, and every original matter row is imposed on the full
kernel together with all five old variables. The code refuses to certify
a result if reconstruction or any residual fails. It does not assume
that coefficients satisfy an unverified size bound.

The executable four-coordinate control passed all six original residuals,
including the redundant tail, with the nonintegral exact kernel and a
rank-two modular minor at 998244353. The full 1015 continuation
[49953116717](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49953116717)
reuses the immutable actual RHS and applies this method to every one of
15511 scalar coordinates and 32851 Ward rows, then all 8438 matter rows.
The independent final native review remains required.

The bounded RHS recovery [49953637179](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49953637179)
covers the two canceled 1104 columns and all three canceled 0024 columns;
it has passed its archived control and its target jobs are running.
The new 180-minute nonbenchmark profile and 10200-second inner evaluator
timeout are separate from all original benchmark rules. The old failed
runs remain immutable. Do not rerun already active 2004, 0104, 1014/2,
or 0006 jobs. Additional canceled 0015 and 1014/0–1 need coordination.

Reproduce the independent count:
```sh
node algorithms/f4_spectator_syzygy_20261213/mark_terminal_support.js
python3 algorithms/f4_spectator_syzygy_20261213/ward_kernel_reconstruct.py
```

All actual target affine decisions, remaining matter types, global
differentiated-scalar coupling, both composed compatibility rows, and
complete third/fourth-order membership remain outstanding. No new
gate credit, policy changes or ledger changes.
