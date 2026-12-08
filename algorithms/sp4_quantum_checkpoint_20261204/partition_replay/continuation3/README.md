# Continuation of the uncomputed native replay tail

The original second partition stopped at a clean soft CPU boundary after
verifying global rows `[122,145)`. Its 23 rows, 532.554158322 CPU seconds,
and complete worker receipt are preserved byte for byte in
`../checkpoint-part1-stage01.json`. No completed row is reassigned to a
new verifier.

The unchanged remaining arithmetic is scheduled as follows:

| Global interval | Verification source | Execution |
| --- | --- | --- |
| `[0,49)` | Original normalized verifier | Frozen adopted prefix |
| `[49,122)` | Original partition worker | Continues on CPU 6 |
| `[122,145)` | Original partition worker | Frozen adopted prefix |
| `[145,170)` | Continuation worker 0 | CPU 7 |
| `[170,195)` | Continuation worker 1 | CPU 8 |

The continuation worker differs from the frozen original worker only in two
directory-depth expressions. It retains the independent 945-matching
Pfaffian expansion, full native projector, full native differential, all
384 image values, and all 16 Cartan values. The separately pinned plan was
reviewed before either new process started. Each process has a 500-second
soft CPU limit, a 600-second hard CPU limit, one CPU, and 3 GiB address-space
limit. The recorded process receipts retain every actual command and exit.

The final standard-library `join.py` checks all five intervals, every
completed-row checksum, each recipe and polynomial digest, all dependency
pins, and the selected order-195 determinant `919103 mod 1000003`. The
aggregate is written to `../../independent-extended-partitioned.json`,
with explicit verifier and plan paths. Its conclusion is rank at least 195;
the original construction goal 196 remains unmet.

The separately audited boundary-rank-116 packet and complete character
deficit 311 are combined only by the complete-basis exporter and the root
exact-sequence proof. The continuation itself makes no additional
cohomology or score claim.
