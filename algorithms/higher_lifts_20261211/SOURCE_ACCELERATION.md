# Exact source reuse and authenticated continuation

This changes the evaluation schedule of the original SO(19) source. The
native Pfaffian coefficient, tensor-natural primitive, quantum pair rule,
orthogonal reconnections, and every inverse-parent contribution are retained.
The complete first-image result remains pending until all 109393 parent
orbits and all 152 exact frame coordinates have been evaluated.

## Source coefficients

The fixed source is the empty-pattern `CyclicDressedRelation`, with
`PfaffianCoefficient(5,2)`, Pfaffian degree 23 and first-jet length 25.
Its scalar and dotted determinant characters are `(5,5)`, as proved in the
independent source-covariance review.

For every complete canonical first-jet word, `coefficient_orbit(word,5,5)`
retains the ordinary canonicalization sign and the fifth powers of the two
determinant characters. A repeated representative therefore has the exact
same scalar coefficient after restoring that sign. Conflicting stabilizer
signs give twice the coefficient equal to zero over the rationals. No state
is averaged and no cochain is replaced by a component selected from a larger
space.

`SourceCoefficientCache` uses two per-instance least-recently-used caches,
each bounded to 32768 entries: the complete input word and the signed
representative. Cached values are the final exact `Fraction` values of the
unchanged native coefficient. The fixed relation object is never mutated;
clearing its intermediate memoization tables changes no coefficient.

## Complete quantum pair support

Each parent in this source weight has 24 letters, exactly one scalar
second jet containing two distinct flavours, and five first jets of the
complementary scalar flavour. The original pair rule contains the scalar
epsilon tensor. Every pair of first jets has fewer than three scalar slots,
and every noncomplementary partner repeats a scalar flavour. All these
native rules are exactly zero.

Consequently the full pair inventory is

\[
\frac{24\cdot23}{2}=276=271+5,
\]

with 271 zero rules and five potentially nonzero rules. The specialized
enumerator preserves the original increasing pair order, parity exponent,
remaining-letter order, `pair_terms`, every `_fierz` reconnection, and every
SO(19) colour factor. Inputs outside this declared support use the original
complete `Q1d_multi` function.

## Fixed control

`so19-source-acceleration-control.json.gz` authenticates the immutable
5501-orbit checkpoint and recomputes the first 1000 retained contraction
rows. It compares every parent source coefficient and the entire native
quantum-action dictionary, including every output word and coefficient.

| Exact quantity | Result |
|---|---:|
| Recomputed parent source coefficients | 1000 |
| Complete quantum-action dictionaries compared | 1000 |
| Source mismatches | 0 |
| Quantum-action mismatches | 0 |
| First-jet coefficient requests | 26597 |
| Complete-word cache hits | 14268 |
| Complete-word cache misses | 12329 |
| Additional representative cache hits | 4727 |
| Literal native coefficient evaluations | 7602 |
| Negative-stabilizer queries | 0 |

These counts are from the first actual traversal. No deliberate repeated
pass is included. The control used 91.670777767 processor seconds and
182452 KiB peak resident memory, including the full original quantum-action
comparisons. It is not an end-to-end timing comparison or a performance
gate result.

The control receipt has SHA-256
`4f0ebf8f017dc5e786a668cdcf127132f66b6f8326fdda06c54f5d433dcfee7e`.
The independently audited acceleration source has SHA-256
`a9fa80b17bbc185d601010bb6f8b5ef722cea7e2bbeccaeb522f812e49e17c59`.
The support and covariance arguments apply to the whole declared domain;
the finite control is a separate normalization check.

## Preserved source segment

The original native producer completed 10501 orbits and saved 7059
contraction rows, of which 6883 have nonzero source coefficients. Its
immutable checkpoint is `so19-source-prefix-native-10501.json.gz`, with
SHA-256
`6d297a3c27321f37d9d2738182f82291ebac2423e737bb748ad2ce1f83de08cf`.
The original output and full process log remain retained. The writer
acknowledged a cooperative pause after that checkpoint and exited with
code 130 before the continuation was launched. The switch receipt records
the saved resource measurements and does not represent uncheckpointed
work as completed work.

`resume_first_image.py` has independently reviewed SHA-256
`d4339c4c442bed62a75eb7e7fb9ecbafa5c60362e2f516989d9567dddc845bb9`.
It writes a new output file, reconstructs all 268443 inverse parents and
all 109393 orbit transformation lists, and authenticates their complete
hashes. It recomputes every saved prefix quantum-action weight and all 152
accumulated coordinates before evaluating any new source coefficient.

The 1000 fixed control coefficients were recomputed. The other saved
prefix source coefficients remain authenticated outputs of the original
native calculation; they are not described as an independent source
replay. Each continuation records its exact orbit interval, original
checkpoint, source version, control receipt and before/after hashes. Each
historical checkpoint must contain exactly the preceding interval history.
Every save rechecks the immutable inputs and all source hashes. Output
paths cannot overwrite an input, a source, a prior segment or an existing
output.

Intermediate memoization is cleared every 128 new orbits. The two final
coefficient caches have the entry bounds stated above. The full grouping
table, growing contraction rows and serialization buffers also consume
memory; cache bounds alone do not prove a total resident-memory bound.
The continuation separately enforces the same 6442450944-byte address-space
limit as the original producer.

The active output is
`so19-complete-first-image-continuation-1.json.gz`. Only status
`complete_native_first_image`, followed by the independent full inventory,
arithmetic and 59169-coordinate reconstruction checks, permits a complete
first-image claim. Neither this control nor a complete first image alone
decides the higher differential or the final fate of `S^10`.
