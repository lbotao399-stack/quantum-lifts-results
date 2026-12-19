# Complete literal Ward reconstruction of the actual matter RHS — 2026-12-15

Canonical main remains **76/100**, 46/67 gates. No original gate is
newly satisfied. The registered old SU3 chain and the complete
through-level-30 negative second-order window on PR22 are not repeated.

## Three more actual inhomogeneous systems

The preceding [eight-type campaign](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49654199365)
finished three complete types with independent original-row rational
residuals and fresh modular rank checks. Five types were interrupted:
0041 and 0114 received runner shutdown signals; 1202, 1121 and 1210
were cancelled. The 1202 and 1121 partial archives are preserved and
are not counted as completed. See [log accounting](nine-type-matter-log-audit.json).

| Type | Native scalar coordinates | Ward rows | Matter rows | Left and augmented rank | Scalar homogeneous directions | Exact residual checks |
|---|---:|---:|---:|---:|---:|---:|
| 1113 | 4997 | 9713 | 1824 | 4986 | 11 | 184592 |
| 0033 | 7411 | 16248 | 3146 | 7405 | 6 | 213334 |
| 0008 | 5046 | 11704 | 1499 | 5045 | 1 | 79218 |
| Total | 17454 | 37665 | 6469 | 17436 | 18 | 477144 |

All five shared old parameters extend in each system. With the preceding
six complete types, the exact matter-only kernel has 44 independent
scalar homogeneous directions and five shared old directions, dimension
49. The independent reviewer verifies the original rows, exact kernel
basis and fresh modular rank; it shares the producer's old-word transport.

## New exact evaluation method

Let the old invariant covector be any of its five original columns.
The literal matter fan is a colour-equivariant linear map on the entire
matter source and the two four-ghost exterior factors. The emitted
colour pair is a symmetric sum of brackets contracted against the
invariant inverse metric. The six spectator replacements are the
ordinary derivation action on the two determinant factors. Both
constructions commute with the colour action; the factor of three on
the same-column term is a scalar and does not affect equivariance.
The action on the two determinant factors preserves all their polynomial
relations.

Fix a complete native highest ghost tensor. For each simple raising
operator e, the exact matter RHS on e times any source word equals
the negative old covector evaluated on the fan with e acting on the
ghost tensor. The latter is zero. This identity applies to all five
old columns, with no choice of their coefficients. It is an identity
for a known scalar-valued functional, not a restriction of the unknown
cochain space.

Use the full weight space of the two commuting determinant factors
and the ordered marked pair. Straighten only the determinant
polynomial relations. Enumerate every standard source word at the
opposite ghost weight, and every complete simple-root predecessor
space. Construct the literal action on each of the four factors
(including both marked colours). Exact row elimination produces
identities with unit leading coefficient. Evaluate the known RHS on
the remaining literal source words, then recover every other value
by triangular substitution and undo standard-monomial straightening
for every original ordered row. Check every Ward row on all five
reconstructed columns. Compare two direct fan evaluations on every
literal evaluation word. Finally solve the original full scalar and
matter equations, checking every original row on every kernel
witness. No cochain projector is formed; no scalar unknown, old
parameter, native equation, or homogeneous correction is removed.

The new implementation is [matter_rhs_ward.py](matter_rhs_ward.py).
The original solver retains all native rows and now also reuses the
already computed Ward echelon rows when imposing the inhomogeneous
matter equations. This is an exact row-operation reuse, not a new
assumption. The receipt distinguishes directly evaluated generator
words from the reconstructed full ordered RHS.

## Independent complete character control

The two-determinant standard source has character
s_(222) = e_3^2 - e_2 e_4, where e_k is the full k-th exterior
character of the 52-dimensional adjoint. The ordered pair has
character e_1^2. Direct root enumeration, exterior-character
convolution and shifted Weyl alternation were executed in independent
JavaScript arithmetic, with safe-integer checks on every operation.
The full standard matter source has dimension 349975069600; the raw
ordered source has dimension 1320660640000. The highest decomposition
has 160 types and 50674 copies, agreeing with the earlier independent
full homogeneous matter-source census. Every one of the 160 highest
multiplicities and every literal weight/predecessor count is stored
in [matter-ward-character-control.json](matter-ward-character-control.json).
Reproduce with:

```sh
node algorithms/f4_spectator_syzygy_20261213/matter_ward_character_control.js
```

| Type | Original ordered rows | Standard source words | Exact highest multiplicity |
|---|---:|---:|---:|
| 1113 | 1824 | 669 | 20 |
| 0033 | 3146 | 1120 | 11 |
| 0008 | 1499 | 548 | 2 |
| 0041 | 6346 | 2269 | 19 |
| 0114 | 5172 | 1766 | 16 |
| 1202 | 4814 | 1789 | 36 |
| 1121 | 3666 | 1341 | 34 |
| 1210 | 6388 | 2294 | 17 |

For the three complete archived systems, only 33 literal source values
per column should determine all 6469 original ordered RHS rows.
For the five interrupted types, 122 values per column should
determine all 26386 rows. These are exact representation-theoretic
counts, not measured speedups. The independent native Ward row
construction and coefficient comparison must confirm them.

## Registered recovery and remaining obligations

[Run 49675334835](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49675334835)
first verifies all native fan covariance identities (four simple
raising operators times 2704 ordered marked pairs), then compares
the reconstructed RHS with every coefficient of the three complete
direct archives. Only if this passes does it execute the five
interrupted types, with independent complete original-row residual
and fresh-prime rank verification. The separately recorded
nonbenchmark profile is four concurrent workers, 90 minutes per
worker, 12 GiB address-space cap, 2 GiB file cap. The plan and native archive control both passed. All 10816 native
fan covariance identities, 4100 Ward rows and 32345 independently
archived original RHS coefficient comparisons passed. All three
native standard source, predecessor and highest multiplicity counts
agree with the independent character receipt; the 33 directly
specified source values per column reproduce all 6469 original rows.
See [accepted control](matter-ward-archive-accepted.json) and the
[authenticated artifact](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49675334835/artifacts/16941314403).
The five production recovery jobs are running or queued, not yet
accepted. The comparison uses previously directly evaluated values
on the 33 generator words, rather than re-evaluating the old transport.

If the partial 1202 or 1121 artifacts contain an assembled RHS, use
them for a second full original-row comparison, not as independent
completed solves. No completed actual type is scheduled again.

Remaining: all other actual matter types, any RHS compatibility outside
the terminal ghost domain, the complete differentiated-scalar coupling,
both composed compatibility rows, both old homogeneous directions and
the full augmented membership. Only after the third-order decision
permits survival can the complete fourth-order chain be decided.
No score or performance credit, ledger change, instanton or chaos
claim. The score stopping target remains 80.
