# Literal minor columns of a complete native map

The registered calculation constructs and certifies the complete native
source basis before choosing which matrix entries to evaluate. At length
eight the complete source and target dimensions remain `6006` and `2832`.
The `3180` selected source coordinates are columns of a determinant
certificate for that unchanged full map.

The [registration](MINOR_COLUMNS_REGISTRATION.json) fixes every selected
full source index before executing either length-eight calculation.
The selection contains all `1608` pivot indices in its pinned planning
snapshot and a deterministic spread across every one of the twelve
complete source skeletons. The planning snapshot is used only to choose
candidate columns; it supplies no new rank claim by itself. All complete
source generators remain constructed and present in memory.

Before any large selected-column execution, the full-column attempt
finished at its fixed cap and retained a certified `2174`-rank minor.
The [separately registered final-pivot version](MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json)
therefore retains all `2174` of those full source columns and every source
skeleton of dimension at most `149` in full, still selecting `3180`
columns total. Its exact indices are fixed in
[the final-pivot selection plan](minor_column_inputs/selection-plan-final-pivots.json).
The original planning selection and its control are retained unchanged.
The native C++ code is byte-identical between versions; the wrapper changes
only the registered input filenames. The exact small control passed again.

The native source construction, generator checks and random state match
the frozen full-column driver. Copying previously constructed generators
consumes no random numbers. The target probes, skeletons and literal
`q0_rows` evaluator are unchanged. Each selected matrix entry therefore
is an entry of the original native map at the same source generator and
target functional. Selected column labels are sorted full-source indices;
the determinant sign is unchanged when local positions are serialized
with those labels.

A nonzero selected minor proves a lower bound on the rank of the complete
original map. Every kernel bound continues to use the full independently
certified cochain dimension. In particular a witnessed outgoing rank
`2180`, incoming rank `3820`, and the six independent closed Cartan images
would give

`6006 - 3820 - 2180 = 6`.

The count `3180` never enters this cohomology-dimension equation. If a
selected-column experiment misses its rank goal, its smaller valid minor
is retained only as a lower bound.

## Exact unchanged-input control

The complete length-three source has dimension `44`. Its control evaluates
`36` already constructed original columns, including all `21` pivot
columns of the frozen reference, with the same seed `1070910198` and the
same `52` target functionals. The resulting full-coordinate minor has

`rank = 21`, `determinant modulo 1000003 = 341572`.

Every outgoing mathematical field equals the full-column reference,
including all selected rows and full source column indices, the total
complete dimensions, target-skeleton counts and stopping stage. The
[control receipt](data/minor-columns-control/attempt-001.json) retains the
exact comparison and all source, selection, input and binary hashes.

The [independent decisive review](review_minor_columns.json) captures the
full `52` by `44` matrix and compares every one of the `1872` entries in
the selected `52` by `36` matrix with its corresponding full-map entry.
All entries agree. Integer Bareiss elimination of the independently
captured `21` by `21` minor again gives `341572` modulo `1000003`.

## Prospective resource profile

The new scientific calculations use one core, `1760` native CPU seconds,
`1800` native elapsed seconds and `6442450944` bytes of address space.
Compilation elapsed time and total wrapper elapsed time are recorded
separately. These are the additional scientific-run limits of the
versioned extended profile. All original failed attempts and their caps
remain unchanged; this method earns no timed-discovery, optimization or
other score credit.

The two length-eight prime cases are separately registered. Rational
rank saturation, two-prime replay and independent full-map acceptance
remain distinct conditions.

```sh
python -B algorithms/su3_remaining_orbits_20261213/run_minor_columns_final_pivots.py \
  --repository /path/to/public-native-checkout \
  --output /path/to/fresh-output \
  --case length-8-prime1000033
```
