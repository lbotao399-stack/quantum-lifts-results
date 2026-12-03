# One exact certificate format for three gauge families

This package supplies the format, three native adapters, and the **same exact
verifier** for the three designated public imports below. Its principal
acceptance test is [unified L-C03](../../research-roadmap/unified/MILESTONES.md#l-c03).
The imported physical results already belong to the baseline. New credit concerns
the common complete format and the previously missing independent G2 source-entry
reconstruction. It does not concern a new fortuitous class or quantum lift.

| Import | Complete scope | Ordered finite dimensions | Native map ranks |
|---|---|---|---|
| SU3 | The complete three-length classical block of the published j=30 generator | 1169, 1896, 1588 | 825, 1037 |
| SO11 | The complete scalar-(5,5,5) **relation-ideal** complex at j=30 | 21, 17 | 16 |
| G2 | The entire BMN (5,5,5), j=30 column, spins 0 through 9 | 85, 416, 1300, 2843, 3834, 3030, 1387, 393, 82, 10 | 0, 85, 331, 969, 1874, 1960, 1066, 321, 72, 10 |

The SO11 import is not a basis of the complete post-return j=36 singlet complex.
The SU3 import does not by itself rebuild the historical proper-factor census.
These scope distinctions are stored inside the certificates, including the fact
that the orthogonal complex consists of actual finite-colour identities.

## Mathematical content

Every space carries its complete ordered native basis, its grading, an independently
computed character dimension, and a digest binding the field, gauge group, native
conventions, grading, basis order, referenced word/product dictionaries and pinned
native input fingerprints. Every differential contains **one row for
every source basis vector**, including zero rows. A sparse entry is the existing
convention `[target index, numerator, denominator]`. Denominators are positive,
fractions are reduced, duplicate coordinates and explicit zero entries are rejected.

The coefficient field of the complex is the rationals. A prime-field minor is a
rank witness for rational vectors with denominators regular at that prime; it does
not replace the complex by a positive-characteristic physical calculation. The
native differential and defining traces are unchanged.

The common verifier checks every minor, all coordinate bindings and every supplied
complete dimension proof. For SU3 it additionally checks all 7,082 equations
intertwining the complete stable maps with the finite-colour quotient maps. Exact
nilpotence on all 2,091 stable predecessor rows therefore proves nilpotence on the
complete finite quotient. Both finite differential ranks are recomputed directly
over the rationals. All finite identities are represented by a full surjective
coordinate table: each nonbasis ambient vector minus its finite coordinates is an
actual relation, and every formal vector is covered.

For SO11 the complete source and target are literal projected Gram identities.
The adapter transports the native map through the complete 17-by-17 rational frame.
Its six-coordinate ambient dual is transported through that same full frame.
The archived determinants 681334 and 263827 refer to **integer numerator frames**,
with common denominator 2257403904000000. In the actual rational basis their
determinants modulo 1000003 are 444668 and 833569. The adapter checks the exact
denominator-power conversion; it does not rescale a physical cochain.

For G2 the rational basis consists of outgoing source recipes, literal `Q0` images
of next-spin recipes, and four closed product representatives. The proof is in
[the complete reconstruction package](../algorithm_attack_20261204/README.md).
Applying `Q0` to a putative linear relation first eliminates the outgoing recipe
coefficients using their independent image minor. The incoming/product minor then
eliminates the remaining coefficients. The resulting counts saturate the exact
characters at all ten spins. Thus the complete differential in this basis has
literal unit rows and zero rows; it includes every cochain direction.

The four G2 duals are rational coordinate functionals on this **complete rational
basis**, not integer lifts of modular dual vectors. On an arbitrary native cochain,
first solve its outgoing coefficients by evaluating its `Q0` image in the source
minor; subtract those literal source recipes, then solve the closed remainder in
the incoming/product frame. Selecting the final four coordinates gives the same
full functionals. The rational evaluation matrices are specified by their integer
matrix/exterior recipes; their nonzero modular minors prove the rational inverses
exist. No colour restriction is substituted for the full complex.

Cycles are exact native chains with all outgoing residuals checked. Every dual
must list **every** incoming map to its space; the verifier checks every incoming
row and every declared cycle pairing. The current imports are classical chain
certificates. They make no independent assertion about a higher quantum page.

## Fresh reconstruction and provenance

Adapters refuse unfinished source replays. They consume the complete regenerated
payloads and retain the source-replay receipts, input hashes and native conventions.
The independent G2 reconstruction accounts for all nine source minors, four
augmented minors, supplemental source columns and all known-product values. An
interrupted run cannot create its completion receipt.

The scientific correctness of a native recipe is established by its source
reconstruction, character calculation and structural proof. The common linear
algebra verifier then checks the entire imported presentation. A hash or a positive
metadata flag alone is not a mathematical proof.

Ten deliberately corrupted compact packages are rejected: the field, map frame,
grading, source-row coverage, basis coverage, target coordinate, native convention,
dual frame, native recipe dictionary and source fingerprint. The literal-image
proof also binds each incoming recipe to the adjacent source, each unit map to
its declared image block, and every selected product to its augmented minor.
These checks test concrete interoperability failures; they are not
a substitute for the full scientific replay.

## Recorded complete checks

All three complete imports passed the same verifier, with SHA-256
`60bc6add898390667a8a3caab95a64d6a6fc34586dbf3c861e5f2e7345bda0e4`.
The receipts bind the exact generated certificate bytes and native source inputs.

| Import and receipt | Complete basis vectors | Complete native map rows | Entries checked across all minor arrays | Full dual/boundary pairings |
|---|---:|---:|---:|---:|
| [SU3](receipts/su3-verification.json) | 4,653 | 3,065 | 873,523 | 1,170 |
| [SO11](receipts/so11-verification.json) | 38 | 21 | 730 | 22 |
| [G2](receipts/g2-verification.json) | 13,380 | 13,295 | 14,425,425 | 5,564 |

Minor arrays can share entries; the table counts the complete array checks,
not distinct newly evaluated coordinates. The G2 native reconstruction separately
records all 9,653,904 primary source entries, 4,264 supplemental source entries
and 246,078 fresh product coordinates. Its 4,771,521 augmented-minor entries
are assembled from those fresh values. All 13 determinants are nonzero.
The common G2 replay also checks all 12,879 consecutive-map nilpotence rows.

The G2 generated package has SHA-256
`0fca5527de3856195a2fe1eab5bd701225a5b23e7ef23b498d283abc89d4c6c2`.
Its [native completion receipt](../algorithm_attack_20261204/receipts/complete-certificate.json)
has SHA-256
`3818be0fde8eac3727a17eff4382b598c49d8d63597dccf0713f4d8f66360404`.
The [independent completion review](../../research-roadmap/unified/reviews/2026-12-04-g2-completion-review.md)
checks the complete assembly and native/common input binding.

## Reproduce

Use Python, NumPy, SciPy and python-flint, and the native C++17/Node dependencies
of the published source replay. Keep BLAS single threaded.

1. Run the full source builders in
   [SU3](../su3_generator_20261124/README.md),
   [SO11](../fortuitous_duals_20261123/so11/README.md), and
   [G2](../algorithm_attack_20261204/README.md) into separate work directories.
2. Adapt the resulting data; no source answer is supplied to the common verifier:

```bash
python algorithms/common_certificates_20261204/adapters.py su3 \
  --work /tmp/su3-native --output /tmp/common/su3.json.gz
python algorithms/common_certificates_20261204/adapters.py so11 \
  --work /tmp/so11-native --output /tmp/common/so11.json.gz
python algorithms/common_certificates_20261204/adapters.py g2 \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --work /tmp/g2-native --output /tmp/common/g2.json.gz
```

3. Run the **same** verifier for each complete certificate:

```bash
python algorithms/common_certificates_20261204/verify.py /tmp/common/su3.json.gz \
  --receipt /tmp/common/su3-verification.json
python algorithms/common_certificates_20261204/verify.py /tmp/common/so11.json.gz \
  --receipt /tmp/common/so11-verification.json --mutation-tests
python algorithms/common_certificates_20261204/verify.py /tmp/common/g2.json.gz \
  --receipt /tmp/common/g2-verification.json
```

The generated large packages contain deterministic mathematical views of existing
native payloads. Execution metadata is preserved and may differ between fresh
runs, so byte hashes are attached to the particular recorded run. Their digests
and complete verification receipts are published;
the source recipes and commands reproduce every entry. No additional score is
awarded merely for archiving the same arrays in a different container.
