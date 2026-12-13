# Independent review of the selected literal minors

The registered driver constructs the same complete native source as
`streamed_cartan_minor_goal.cpp`. The source-building loop and `RowProfile`
insertion arithmetic agree exactly. Only after that construction does the
driver copy the registered original generators for coefficient evaluation.
The complete source and all original generators remain available.

The pinned native `q0_rows` routine evaluates each generator separately.
Its column offsets depend on the number of stored generators, while each
coefficient depends on the unchanged generator, source skeleton, target
skeleton and target probe. It does not use the source's `exact` field or
reconstruct a new source basis. Therefore every evaluated entry is an entry
of the original full map with the explicitly recorded original column label.
The column-label map is strictly increasing. Its use in determinant
serialization preserves the original determinant sign.

`review_minor_columns.py` instruments a temporary copy of the frozen driver.
It compares every control entry with the full matrix independently captured
by `review_minor_goal.py`, then computes the actual selected determinant by
integer Bareiss elimination.

| Control quantity | Exact result |
|---|---:|
| Complete source dimension | 44 |
| Complete target dimension | 488 |
| Evaluated original source columns | 36 |
| Literal target functional rows | 52 |
| Entries independently compared | 1872 |
| Mismatched entries | 0 |
| Witnessed rank | 21 |
| Determinant modulo 1000003 | 341572 |

All outgoing mathematical fields, including the original row and column
labels, agree with the frozen full-column control. The integer determinant
has the same SHA256 as the earlier independent calculation:
`ac132da84c2f3520320e39fd83bb7814f19d7c672c72e37e11442d3e589fe613`.

The prospective length-eight selection was checked separately. Its complete
source dimension is 6006, partitioned into all 12 original source skeletons.
Its 3180 explicitly listed original columns include the 1608 columns of the
pinned earlier pivot snapshot, and every source skeleton has evaluated
columns. The snapshot determines a prospective selection; it is not accepted
as a new rank certificate.

A nonzero selected determinant gives a lower bound on the rank of the full
native map. Subsequent cohomology calculations must retain source dimension
6006 and target dimension 2832. The 3180 evaluated columns never replace
either complete dimension. The full-map acceptance requirement of two
registered primes remains unchanged. This review awards no score points.
