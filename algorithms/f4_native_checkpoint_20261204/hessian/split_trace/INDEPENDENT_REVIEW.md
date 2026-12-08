# Independent review of the separated odd-trace contraction

Date: 2026-12-04, Asia/Shanghai. **Accepted as an exact recipe-level
algorithm with complete finite control matrices. Zero new score points.**

## Algebra and exact arithmetic

I reviewed `contraction.py`, the original ordered native trace evaluator,
the preceding one-opening and row-opening interfaces, and `PROOF.md`.
Each marked factor contains exactly one odd second jet. Moving even
spectator factors and cyclically moving that odd letter past even letters
adds no exterior sign. The original labelled Taylor-slot sign is recomputed
for the reordered trace list. Every full Taylor division is retained.

In the product of the two marked factors, the coefficient of the ordered
two exterior parameters is the first partial gradient times the second,
minus their reverse product. The implemented outer product minus its
transpose therefore returns every one of the 312-by-312 coefficients.
The untouched even spectator factors multiply this integer identity.
There is no division by two, change of generator basis or normalization,
and no assumption that trace recipes span the invariant space.

The two split enumerations cover the first marked trace, the second
marked trace and all remaining factors exactly as the original evaluator.
The partial-gradient cache depends only on its fixed first jets, word and
Taylor mask; it contains no varying odd coordinate. For both registered
primes the unreduced native matrix products, generator contractions and
spectator-weighted outer products obey the stated signed-int64 bounds.
The proof applies to the full polynomial identity over the integers;
the finite prime comparisons validate its implementation.

## Complete retained controls and independent checks

I authenticated every one of the 13 initial manifest entries, the frozen
registration and its dependencies, and reran the standard-library receipt
checker. All four complete matrices, their raw and compressed hashes,
field residues, nonzero counts, 48516 off-diagonal skew pairs and 312
diagonals per case pass. All four generic source contractions agree.
The recorded scientific checksum is
`026030cd3395cd7fb7decb3627bcd851ea1287eacd5ee3b78fb41b9a29c0614d`.

The comparison covers `4*312*312=389376` entries. Two cases are exact
comparisons with the previously frozen full matrices. The two remaining
cases freshly reconstruct all 312 rows using the earlier scalar-row
algorithm. Their matrix hashes are respectively
`85ee90720e6911a058c4182289eb841acc07bce9904d1ff68f586d04b7114403`
and
`2ad97ade5b1b55fe29059cd129fcd680a41318dc8baff0443dcecaf1a987e2c9`.
These separate reference scopes are preserved; historical comparison
matrices are not represented as fresh reconstructions.

The producer additionally retains 256 original literal scalar comparisons.
I ran `review_scalar_controls.py` on six newly selected coordinate pairs
in each of the four cases. All 24 fresh comparisons pass and all 24 values
are nonzero. This check calls the original literal scalar evaluator and
does not call the factorized or batched contraction. Its full coordinates,
values, source hashes and resource receipt are retained in
`independent-scalar-controls.json`.

The producer's deliberate interruption and restart completed with
68.492448787 CPU seconds and 46444544 bytes peak RSS. The fresh review
controls used 2104233375 CPU nanoseconds and 34504704 bytes peak RSS.
The review does not claim another complete native reconstruction.

## Precise scope

The algebraic improvement eliminates repeated fixed-colour propagation
when the odd jets lie in different trace factors; connected two-odd traces
continue to use the general evaluator. The retained phase timings concern
these fixed contraction controls. They do not establish a cold end-to-end
production speed ratio, complete invariant basis, full differential solve
or Pro-budget discovery. The full F4 basis and unchanged L-C04 gate remain
open; no score or acceptance condition changes.
