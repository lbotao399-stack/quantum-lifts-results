# A second SO(11) solver with bounded coefficient storage

This freezes the replacement **candidate** for both comparisons in the [original three-task panel](../full_panel_timing_20261212/README.md). Use the [complete source lock](../structural_lock_20261212/README.md) and the original counters, references and output requirements. All three repetitions must start after this registration and run in fresh directories. The two other tasks are unchanged. The [first candidate](../quick_orthogonal_20261212/README.md) and its three receipts remain in the record. Its largest peak of 31207424 bytes missed the strict sufficient comparison against a 246779904-byte individual observation of the reusable driver, despite a larger simultaneous reference peak. No original implementation or acceptance threshold is being replaced.

The mathematical derivation and independent verifier are those of the [first implementation](../quick_orthogonal_20261212/README.md). The only changes concern representation and lifetime. Every determinant, full incidence list and relation, correction, and the end-to-end verification are still constructed in each timed execution. This version has the same native output format. Compare every certificate and orbit file byte for byte across both versions after the run. A profiled development copy with per-stage memory logging reproduced both files and reported a kernel peak of 20908 KiB. This pilot supplies no comparison time.

## Why the smaller representation is exact

* Each orthogonal letter in this calculation lies in the integer alphabet from zero to seven. Use the low three bits of a nibble for it and the high bit for a trace ending. With at most fifteen letters the whole word uses at most sixty bits. The top nonempty nibble always has its end flag. Reading from the least significant nibble reconstructs all letters, order and trace boundaries, including any zero labels. Every entering parent is reconstructed and checked before its forward test.
* Use 8192 coefficient cache slots. A hit requires equality of the entire word key. A collision always recomputes the coefficient. Compact assignment masks use fifteen bits each. No spin configuration is pruned by the caching rule. Release the full parent list and test weights before constructing the spin sums, retaining all nonzero combined weights.
* In the original determinant cube, the three terms chosen from the determinant each have one occurrence in every row and column. Thus the three-by-three exponent array has every row and column sum equal to three. The final row is fixed by the first two, column by column. In each surviving binary spin word, five steps are diagonal and the other ten are transitions in closed walks, five in either direction. Each of the two alternating ghost triples consumes one step of each type. Thus each step type occurs in exactly three of the nine scalar positions. The reduced lookup uses only the first two rows of two-bit counts. All three column identities are checked before each lookup. The determinant generator still uses the original full array, signs and factorials before projecting to the table. The table shrinks from 262144 to 4096 entries with no aliasing on the allowed domain.
* Clear completed canonicalization buffers and give unused allocator pages back to the operating system between phases. The collector and allocator costs are inside the whole-process stopwatch. The full scientific certificate is independently read back and verified after the producer releases its objects.

## Reproduction

The [source hashes](build.sha256) include both translated libraries on the original system. Compile in this directory with `sh build.sh`. From the root, use the following for repetitions 1 through 3, with a different empty destination each time. The supplied CPU is one free core. Set SEALED to the absolute supplementary checkout path.

~~~sh
python3 -B algorithms/structural_lock_20261212/measure.py \
    "$SEALED" candidate SO11 "$REP" "$CPU" "$NEW" \
    --candidate algorithms/packed_orthogonal_20261212/solve.py
~~~

Only these three complete new runs enter the two SO(11) candidate tests. Their median CPU time and largest single-process peak must meet the same inequalities against all the previously fixed references, including the conservative individual-observation memory test. Earlier results and failed references remain disclosed.
