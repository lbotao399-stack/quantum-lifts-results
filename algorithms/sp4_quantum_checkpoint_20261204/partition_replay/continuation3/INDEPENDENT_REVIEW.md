# Independent review of the remaining-tail split

Date: 2026-12-04. Prospective scheduling review only; the complete rank-195
replay is not asserted finished by this note.

The frozen plan SHA-256 is
`7111b2fbe61950ef82746a34cee5d4f24c3111a51a0ed32a89f59ab6ea98d1af`.
The reviewer authenticated the worker, joiner, launcher, original partition
plan and adopted 23-row checkpoint against its pins. The new worker differs
from the previously reviewed frozen worker only in two packet-path depths.
Its full native arithmetic, source selection and all 400 comparisons are
identical.

The joiner was read in full. It separately authenticates the old normalized
prefix `[0,49)`, completed original job `[49,122)`, and the explicitly adopted
clean original stage `[122,145)`. The original incomplete worker remains
labelled incomplete and attributed to its original plan. Only its uncomputed
tail is assigned to new jobs `[145,170)` and `[170,195)`. All five intervals
must be complete and contain every global index exactly once before the
join accepts. Every source, method, recipe, row checksum, polynomial digest,
entry count, completed-status field and recorded affinity is checked against
the applicable old or new plan. The original 195-by-195 determinant is
recomputed independently and must equal 919103 modulo 1000003.

CPU accounting includes each completed stage once. Overlapping wall times
remain separate; the maximum per-process RSS is explicitly identified as
such. The new plan changes scheduling only. It preserves the unmet original
construction goal 196. The separate rank-116 boundary and complete dimension
certificates are required for the final finite-source cohomology decision.
