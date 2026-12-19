# Complete packet recovery and memory-bounded rational residual verification

December 14/15, 2026. Canonical main is still **76/100**, 46/67 gates.
No new gate is claimed.

## Actual native work completed

[Run 49439691891](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49439691891)
completed sixteen additional full output packets. All 27 previously completed
packets were restored by their original literal row labels and receipt counts.
Four jobs succeeded, seven were cancelled, and one failed; the final
combiner was skipped. In the failed job, the dense inverse/product route
terminated with FLINT allocation error, signal 6 / exit 134, at
12,396,956 KiB maximum RSS. These failed conclusions are retained.

| Complete packet records | Prior | New | Total |
|---|---:|---:|---:|
| Output labels | 27 | 16 | 43 |
| Spectator records | 1325 | 788 | 2113 |
| Original equations with copies | 966212 | 692261 | 1658473 |
| Selected literal equations with copies | 224365 | 172401 | 396766 |
| Exact reconstruction comparisons recorded by producer | 247301668 | 209704166 | 457005834 |

The [recovery manifest](second-recovery-manifest.json) was reconstructed
directly from all twelve original job logs, the earlier 27-packet
manifest and the GitHub archive IDs, sizes and SHA-256 digests.
For a cancelled/failed job, the final output in the log is conservatively
excluded, even if some of its spectators were finished. Successful-job
receipts authenticate their final packets as well. All 72 output labels
appear in the manifest, with 43 disjoint completed and 29 unfinished.
The preceding native calculations did perform exact residual checks;
full packet restoration and independent coverage acceptance are still
pending the new combiner. The selected literal row counts are **not** a
global rank after scalar transfer.

## Exact replacement for the full inverse

For a literal rational matrix M, use the same positive row denominators
to form an integer matrix R. Select original rows S and columns J of
a square minor C using a prime-field proposal. Retain every original
row and column. Write I and K for the complementary row and column
indices. Since C is invertible, the exact rational row-space identity
is equivalent to the single complete residual equation

    R[I,J] C^{-1} R[S,K] = R[I,K].

For selected rows the identity is tautological; on pivot columns it
follows from the defining solve. The rank lower bound follows from the
exact nonzero determinant of C. The full complementary identity supplies
the upper bound.

If the number of complementary columns is smaller, solve in batches:

    C X = d R[S,K_batch],
    R[I_batch,J] X = d R[I_batch,K_batch].

Here X is the integer numerator of the rational solve and d is its
positive common denominator. Independently verify both integer equations.
Otherwise solve the transposed system in batches of complementary rows:

    C^T X = d R[I_batch,J]^T,
    X^T R[S,K_batch] = d R[I_batch,K_batch].

All complementary indices are covered exactly once by the rectangular
batches. The checks are equivalent, not statistical, and do not project
out any native coordinate. If either orientation finds a failed residual,
reject the modular proposal; try the next fixed prime. If none passes,
fail closed. Unlike the previous driver, there is no fallback to a dense
inverse. The reported determinant for M is det(C) divided by the product
of the original selected row denominators. No cochain is projected and
no equation or homogeneous parameter is deleted.

The [production driver](block_raw_row_equations.py) uses at most 16
right-hand sides per exact solve and batches the residual multiplication
over 64 complementary indices. This avoids materializing the full
rational inverse or its full integer product; it does not guarantee a
given peak RSS or runtime. Its own FLINT rational comparison controls
are required before native execution.

An independent [BigInt Bareiss/cofactor implementation](blocked_row_control.js)
was actually executed on 88 matrices, including very large integer
row scalings, two exceptional-prime cases and 62 deliberately altered
complementary coefficients. Both orientations reject all 62 alterations.
It checked 4,155 solve positions and 4,105 complementary positions
and agreed with independent fraction-free rank computations.
[Receipt](blocked-row-control.json). These are algebraic controls,
not a native F4 differential rank or a measured speedup.

## Next complete calculation

[Run 49456479145](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49456479145)
has passed independent control/coverage preparation. Only the 29
unfinished output labels are scheduled, each in a separate 95-minute,
one-core job with the previous 12 GiB virtual-memory and 2 GiB file cap
and at most eight concurrent jobs. This changes the aggregate nonbenchmark
resource profile; it does not alter an original benchmark or earn a
performance point.

The [coverage combiner](combine_block_raw.py) requires the exact
original ZIP digests, matches each old packet to all its recorded
spectator counts, checks every complete gzip packet and its receipt,
and accepts only successful new worker receipts. It requires 72 distinct
outputs and exactly 6,818,346 factor rows. If another output fails,
retain its failure and any other complete packets, and continue only the
unfinished data. Do not rerun the 43 completed outputs.

Once the complete raw equation packets are accepted, impose the exact
scalar transfer from PR22 and the coupled matter RHS, retaining all
30,112 original paired variables, both old homogeneous directions and
both composed compatibility rows from PR23. Decide augmented membership;
only if the target survives, proceed through the complete fourth-order
source. The old SU3 level-29 chain and the 21 candidate second-order
rotation orbits through level 30 are already closed by PR22 and must
not be repeated. No differential, physical instanton or chaos claim,
score change, or merge is justified by this checkpoint.
