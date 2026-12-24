# Uniform algebraic review of the native source acceleration

**Verdict: the two accelerations preserve the exact native calculation on
the declared source domain.** This is a static algebraic and source review.
The reviewer performed no numerical source evaluation, quantum-action
calculation or performance trial, and did not modify the implementation.

## Exact source reviewed

The reviewed file is
[`source_acceleration.py`](../../../../algorithms/higher_lifts_20261211/source_acceleration.py).
Its SHA-256 is

`a9fa80b17bbc185d601010bb6f8b5ef722cea7e2bbeccaeb522f812e49e17c59`.

The source-coefficient verdict applies to canonical first-jet trace words
and the fixed empty-pattern `CyclicDressedRelation` instantiated with
`PfaffianCoefficient(5, 2)`, all six single ghost markers, two unmarked
mixed-ghost paths, no marked paths, `letters == 25`, and
`pf_degree == 23`. Its catalog and determinant weights must remain fixed
throughout the lifetime of a `SourceCoefficientCache`. The metadata
assertions alone are not a theorem about arbitrary replacement relation
objects with different catalogs or coefficient definitions.

The quantum-action verdict applies to valid native multitraces. The fast
path requires exactly one second jet, every other letter a first jet, a
purely two-flavour second jet, 24 total letters, and five occurrences of
the complementary scalar first jet. Other inputs are delegated to the
original `Q1d_multi` with the same orthogonal group and matrix dimension.

## Determinant characters and coefficient signs

The [source covariance proof](SOURCE_COVARIANCE.md) identifies the complete
source tensor before taking its classical primitive. The fifth determinant
of scalar markers has scalar determinant character five. The full six-ghost
marker coefficient has dotted determinant character three; each unmarked
mixed-ghost path contributes one further dotted determinant character.
The two paths therefore give dotted determinant character `3 + 2 = 5`.

`coefficient_orbit(word, 5, 5)` visits all six scalar permutations and both
dotted exchanges. For each transformation it includes the native
canonicalization orientation and the two determinant characters. Its
returned sign consequently satisfies its documented identity: the original
word's coefficient equals that sign times the representative's coefficient.
The sign also accounts for trace reversal, cyclic normalization, Grassmann
reordering between traces and the native ordering of flavour indices.

Renaming is a bijection on trace factors. It preserves equal-factor
multiplicities and hence the factorial denominator in
`DressedRelation.coefficient`. No extra orbit-size or factorial factor is
required when transporting the coefficient.

If two transformations give the same canonical word with opposite signs,
the source coefficient equals its own negative. It is exactly zero over
the rationals. Returning `Fraction()` in that case is therefore valid for
every word in the stated domain, independently of a finite control.

The complete-word cache and representative cache store only these exact
scalar values. Evicting an entry causes recomputation by the same fixed
coefficient function. It changes neither the result nor the homotopy
multiplicities supplied by `natural_leading_terms`. No averaged cochain
or projection is constructed by this reuse.

## Exhaustive quantum-pair selection

The original `pair_rule` requires one copy of each of the three flavour
slots across the two input letters: its loop chooses a subset on the first
letter and its complement on the second. Two first jets together have at
most two flavour slots, so every first-jet/first-jet pair has empty rule.

The unique second jet in the specialized domain contains two distinct
flavours and no dotted degree. It can supply the three required flavours
only when paired with the missing scalar flavour. A ghost first jet or a
scalar already present in the second jet leaves a required flavour absent.
Thus the five selected complementary scalar occurrences exhaust every
potentially nonzero pair. Of the `24 * 23 / 2 = 276` unordered pairs,
the other 271 have exactly zero pair rule.

For each retained pair, `native_source_action` preserves:

- The original `i < j` ordering and the original trace/position locations.
- The complete original parity list and the identical prefix-parity
  exponent used by `Q1d_multi`.
- The ascending original order of every remaining letter.
- The unchanged `pair_terms`, including its exact rational coefficients.
- The unchanged `_fierz` with matrix dimension 19 and group `SO_odd`,
  including every ordinary and twisted reconnection, transposition sign
  and empty-trace dimension factor.
- Exact accumulation and removal of coefficients only after they sum to
  zero.

The only deleted operations are evaluations of pair rules proved to be
empty. No colour reconnection or native output coordinate is omitted.

## Supporting source identities

The following hashes pin the supporting implementations read for this
review. They are file identities, not a complete execution-environment
manifest.

| Supporting file | SHA-256 |
|---|---|
| `native_solver_20261204/so11_algebra.py` | `14f30319584c1c590cc7ccbad6ed86373b2ec62a7b029d1b48aa61683f50b54e` |
| `structural_reduction_20261204/dressed_relations.py` | `10d03e22966cefbd9d0eee9b9f6235c61d3eeb7192395318bd5f9df52ea63cb2` |
| `structural_reduction_20261204/cyclic_relations.py` | `3382b643ea79c19da54bacd1b9f1c7c47fe4239d24a6b879b3b3f408f9a5682f` |
| `orthogonal_extremal_first_20261203/native_inputs/orthogonal_glueball_first_pair.py` | `eeb6d6d3acb94df435bbac3424c695abcd82156c569e2c9aa37be5676f553033` |
| `q1d_exact.py` in the independent-prime `so8-protected` runtime | `ff16e187f31f63888550ad2e2caabc81bf2b6c96a6046b093430da84c643e739` |
| `fortuity/full/q1.py` in the independent-prime `so8-bmn` runtime | `cdcb3b6cef93c8253f65ffe17b3f129a3abba320eae8d881055635c3cae05acb` |

All paths in the table are under `algorithms/`. The two runtime files are
under `su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/`;
the latter uses `so8-bmn/vendor/fortuity/full/q1.py`.

## Acceptance scope

The producer's separate 1,000-row control is supplementary execution
evidence; this uniform argument does not infer correctness from that
finite comparison. This review establishes equivalence of the two
accelerated operations on their stated domains. It does not certify that
the complete first-image calculation has finished, establish a higher
differential or lift, validate restart provenance, or prove a total-memory
bound. It makes no performance-ratio or performance-gate claim and awards
no score credit.
