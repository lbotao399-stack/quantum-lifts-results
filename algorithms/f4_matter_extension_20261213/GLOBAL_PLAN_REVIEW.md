# Independent complete global planning audit

`review_global_plan.py` independently verifies every one of the frozen
global plan's **190 input records and 190 output records**. It reads the
pinned native Lie bracket, constructs all adjoint weights and simple-root
reflections, and imports no native highest-vector solver or producer code.

The complete exterior characters count distinct native colour indices,
including all four zero weights. Their dimensions are

```
exterior square: 1326
exterior cube:   22100
exterior fourth: 270725
```

The full spectator character is the product of two exterior-cube
characters minus the exterior-square/fourth product. Its exact dimension is

```
22100 * 22100 - 1326 * 270725 = 129428650.
```

Independent reflection reduction gives all **53 irreducible types and
202 multiplicity copies**. For each type, the same character identity
decomposes its product with the entire exterior cube. It reflects each
shifted weight into the dominant chamber, keeping the reflection sign and
discarding only identically zero alternating numerators on Weyl walls.
This implements the Weyl numerator identity directly. The producer instead
uses a 1152-term alternant for each target and native highest equations for
the adjoint couplings.

Every input's raw seed count, full highest multiplicity, largest weight
space, used spectator types and largest coupling agree. Summing the saved
independently computed rows gives:

| Complete input set | Raw cube seeds | Coupled highest coordinates |
|---|---:|---:|
| All 190 scalar types | 748700 | 159737 |
| All 97 types with nonzero ghost multiplicity | 523867 | 126002 |

The independent adjoint tensor products give all **1897 input/output
pairs and 2029 coupling multiplicities**. Literal exterior-fourth weight
counts vanish at 93 possible outputs. The other 97 retain **1330 pairs
and 1428 coupling multiplicities**. The complete spectator-coordinate
capacity also agrees at every output.

These are construction dimensions and possible incidences. A feasible
weight need not have a nonzero ghost factor; none of these counts is a
rank of the missing scalar/matter differential. The audit supplies no
dual extension, page decision or score point.

The independent run completed in 8886328214 elapsed nanoseconds and
4381889015 process-CPU nanoseconds, within its prospective fixed cap.
Those timings describe this planning audit only.

```sh
python -B algorithms/f4_matter_extension_20261213/review_global_plan.py \
  --output /path/to/new-global-planning-review.json
```

The registration pins the complete source, original Lie input and frozen
planning receipt. Every computed input and output row is retained in
`review_global_plan.json`.
