# Exact integer reconstruction and recovery of the coupled native equations

Canonical main remains **76/100**, 46/67 gates. No score change or merge.

## Actual results and interruption

[Run 49421613032](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49421613032) reached its original 95-minute job cap in all four jobs. The original job conclusions remain cancelled. In each job the next output's first spectator log is emitted only after the preceding output's entire equation archive has closed and its receipt has been written. The independently extracted [recovery manifest](raw-row-recovery-manifest.json) enumerates the 27 such completed outputs, all 1,325 spectator records, and the four interrupted outputs separately. It pins each uploaded artifact ID, byte count, and GitHub archive digest.

The completed-output log records sum to:

| Quantity | Count |
|---|---:|
| Complete output labels | 27 of 72 |
| Spectator records | 1325 |
| Original literal equations (with spectator copies) | 966212 |
| Selected independent literal equations (with spectator copies) | 224365 |
| Exact reconstruction coefficient comparisons | 247301668 |

These counts are **not** a global rank: the selected rows from different output weights can have common original paired variables after the scalar transfer. The ten-input output (1,0,0,6) is among the completed packets; it contains 41 spectator records, 2163 literal equations, 569 selected literal equations and 398199 checked coefficient positions before transfer. These are raw equations, not the final coupled equations in the 1117 paired variables. The four incomplete output packets are excluded from the completed totals.

The new recovery driver requires every archived output receipt, compares every spectator count to the original successful log records, checks the complete gzip digest and reads the entire archived packet. Missing, truncated or conflicting packets fail closed. No unfinished packet is accepted. Recovery is in progress; the manifest itself is not a new independent replay of the native coefficients.

## Exact row-space acceleration

For each complete original rational equation matrix M, multiply row i by its positive common denominator d_i, giving the integer matrix R. This is an invertible row rescaling. Candidate independent original rows S and a square minor with column set J are located over a prime field; no cochain is projected or discarded.

Let B be the literal selected rows of R and C = B[:,J]. Compute the integer numerator A and positive denominator d of C^{-1}, with the exact certificate C A = d I. For every original row of R, verify the integer identity

    R[:,J] A B = d R.

The verified identity proves the upper rank over Q, and the nonzero minor proves the lower rank. Dividing by the original row denominators restores precisely the original literal rational equations. In particular the returned selected rows belong to M, not R. Their minor determinant is exactly det(C) divided by the product of the selected row denominators.

If a prime misses any rational row direction, the integer identity cannot hold. Reject that proposal, try the next fixed prime, and fall back to the original exact rational algorithm if necessary. Neither a modular rank nor a failed verification is accepted. The inverse numerator times B is computed once and reused for every complete batch; no per-entry rational reconstruction is required in the decisive multiplication. No measured speed improvement is yet claimed.

The [production driver](resume_raw_row_equations.py) preserves the original factored archive and all input routes, spectator copies, ghost multiplicities and unknowns. Independent [BigInt Bareiss/cofactor controls](integer_row_control.js) passed on 76 matrices, comparing 4329 exact positions, rejecting two deliberately exceptional prime proposals and all 38 injected corruptions. [Control receipt](integer-row-control.json). The independent rank calculation uses fraction-free elimination rather than FLINT. The production driver additionally runs its own rational comparison controls; these and the complete native run are not yet accepted.

## Remaining complete calculation

[Run 49439691891](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49439691891), source commit bb3639fa096d835255fbb1bd80644d15d117ecf5, is the separate nonbenchmark recovery profile: 12 jobs, each with the same 95-minute, one-core, 12 GiB virtual-memory and 2 GiB file cap. The aggregate profile differs from the failed four-job attempt, which remains recorded; no original benchmark is redefined and no timing or performance point is claimed. The 27 old packets are restored once and only the 45 remaining outputs are computed, with no repetition of completed native equations. The final coverage combiner requires all 72 distinct outputs and all 6,818,346 factored input rows with matching hashes.

The complete raw equation space still has to be imposed using the full scalar transfer from PR22, the matter RHS for the original five old dual columns, and both composed compatibility rows from PR23. Both homogeneous old directions remain unrestricted. The augmented membership decision and the fourth-order chain are not yet established. PR22 already closes the registered level-29 SU3 chain and all 21 second-order rotation orbits through level 30; do not redo those. No projections, incomplete lift credit, changes to the ledger, or physical instanton/chaos claims.
