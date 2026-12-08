# Independent review of the native F4 exterior matrix

Date: 2026-12-04. Verdict: **accepted as a complete coefficient oracle for each
supplied two-second-jet recipe, with the reporting erratum below; zero new
score points.** This review does not certify a complete invariant basis or a
complete obstruction solve.

## Mathematical audit

I checked the two opening placements against the original native literal
trace evaluator. Opening the first odd occurrence supplies the second
exterior parameter before the first and hence the minus sign. Opening the
second supplies them in their original order and hence the plus sign. The
same `-1,+1` rule applies to two separate odd traces because their original
trace-factor order is retained. After extracting the exterior parameters,
the remaining coefficient matrices have ordinary commuting entries, so
cyclic rotation adds no further exterior sign. The original fourteen-slot
epsilon alternation is retained. There is no factor of one half and no new
normalization.

Every row fixes one of the six Taylor pairs and one of the 52 native colour
coordinates. The two opening terms recover all 312 coordinates of the
other odd input. Batching all 52 colours of a fixed Taylor pair distributes
the same matrix products over a single extra array axis. The fixed odd
occurrence lies in either the opened word or its spectator factors; the
batch axis therefore does not introduce products between unrelated colour
choices. All six pairs are retained. Caches depending on that fixed odd
input are cleared between rows or batches, while caches containing only
the fixed even inputs may persist.

The action applies the original graded differential to both odd
occurrences, retaining all four commutator terms. Its 312 coefficients use
the already reviewed one-second-jet opening. The two surviving terms in a
second application cancel as literal integer trace words before finite
evaluation. This algebraic cancellation, rather than sampled zeros,
justifies nilpotence. The matrix multiplication and native-colour
contraction bounds are valid at both registered primes.

## Frozen sources and complete stored output

I authenticated the registration, plan and all registered source hashes,
including the original native generators, epsilon evaluator and literal
trace evaluator. The principal frozen hashes are:

| Item | SHA-256 |
| --- | --- |
| `opened_hessian.py` | `9c755ef7d1de4597d4ba2c60bb5d4ef3b0377a7aec7f56fc8ef01e2e04162215` |
| `run.py` | `707431937c77c89568f5f96b3682fa4f6635039cca9cab2ebf4b0c00cac0d021` |
| `plan.json` | `73de682dd6d4d546e1e567b763a611c9ef402336d67119b765929ea490d5b213` |
| `PROOF.md` | `1b62d4b00be04893a46ae975b346474643c4cef1e0da97f07790ef111090019e` |
| complete receipt | `8bc6e56791d7d655347d5faeb4c91ed4dbdbccab03996afc11dffa24d002ecde` |
| scientific payload | `6095c4050ceace7ee5cd7264c632948ffde7493b37da0981852bca245c1048a5` |

The four cases are recipes 0 and 9 at primes 1009 and 1013, with the
registered seed 202612042. Recipe 9 tests the split odd-trace sign directly.
All 24 compressed matrices were authenticated, decompressed and checked
against their raw hashes and exact dimensions. Each block has
`52 * 312 * 2 = 32448` raw bytes. All residues lie in the registered field.
The four assembled matrices contain
`4 * 312 * 312 = 389376` exterior coefficients; the complete actions contain
`4 * 312 = 1248` coefficients.

The expected checkpoint schedule has exactly
`24 + 1248 + 256 + 336 + 4 = 1868` units. I reconstructed and checked this
schedule, every complete-row hash, all 256 retained scalar-entry comparisons
and all 336 retained scalar-action comparisons. I also independently
contracted the saved matrices and action vectors against the registered
generic inputs, and checked all four matrices for exact skew symmetry and
zero diagonal. The producer reports eight generic comparisons and two
literal nilpotence identities. Its deliberate interruption and resumed
completion report CPU time 187.208277631 seconds and peak resident memory
175562752 bytes.

The new standard-library `verify.py` passed separately and reproduced the
same payload checksum and counts. Its role is authentication and exact
arithmetic checking of the retained output; it does not reconstruct the
native matrix coefficients by itself.

## Fresh independent checks and erratum

Using the original literal scalar evaluator, I freshly recomputed source
entries `(0,101)`, `(17,203)`, `(53,311)` and `(157,52)`, and action entries
`0`, `17`, `53` and `157`, in each of the four cases. All 32 comparisons
passed. All 16 freshly checked source entries were nonzero. This review
does not claim a second complete native reconstruction of all matrices:
the producer's complete batch-versus-row reconstruction is retained, while
the independent sign audit, full stored-output checks and fresh literal
checks have the separate scopes stated here.

**Reporting erratum:** the frozen producer labels its skew count as 48672.
The number of distinct off-diagonal pairs in a 312-by-312 matrix is exactly
`312 * 311 / 2 = 48516`, with 312 additional diagonal entries. The producer
actually checks all `312 * 312 = 97344` ordered entries of the sum with its
transpose. The independent checker counts the 48516 pairs and 312 diagonal
entries explicitly. The incorrect label omits no mathematical coefficient
or check; retaining the frozen source and recording this correction is
appropriate.

## Scope and next gate

The termwise proof applies to supplied native two-second-jet recipes; the
four finite cases test its implementation. They neither prove completeness
of the 9103 incoming recipes nor construct the full F4 invariant basis,
injective evaluation frame, differential matrices or affine obstruction
solve. The earlier deferred sixteen-matrix trial is not reclassified as
complete. `L-C04`, its dependent gates and the score remain unchanged.
