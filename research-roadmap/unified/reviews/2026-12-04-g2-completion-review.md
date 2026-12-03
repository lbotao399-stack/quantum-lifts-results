# Independent acceptance of the completed G2 reconstruction

Assessment date: **2026-12-04, Asia/Shanghai**. This review was written
only after both the native completion certificate and common G2 verifier
reported their full successful states. No checkpoint or running-range
receipt is treated as a completed calculation. No policy or ledger is
changed by this document.

**Verdict: the remaining L-C03 reconstruction requirement is now met.
L-C09's L-C03 dependency is consequently satisfied.** These findings
support the existing C03/C09 awards; they do not add duplicate points.

## Frozen test and input boundary

The acceptance tests originate at
`cde4e5b59cc3a3af8224fe38805447a410c0d26a` and remain frozen in the unified
policy at `ae0b6e5dad68d84df171d93af43ca415e302dba2`.
The current `source-tests.json` was checked byte-for-byte against the
unified-policy version. L-C03 explicitly requires the remaining G2 source
entries; that requirement has been completed, not narrowed.

The public G2 inputs are pinned to
`2f268a0fb47a7b17119cda86a95f2fac574648cf`. All **60 native source files**
and **19 certificate payloads** match their authenticated hashes.
The scratch source-manifest serialization differs in formatting from the
public file, but all 60 path/hash pairs are exactly identical:

| Source-manifest serialization | SHA-256 |
|---|---|
| Public pinned file | `8e3944618e4c5f834a643cb055eac7a09e55b942f9185e8f1d4b3d7501a230ed` |
| Recorded execution file | `10a1e5fcdd50afd65398b7e1b73f7d7899dd71973f4591970cc6d46846e06492` |

The payload hash manifest is byte-identical to the pinned public version,
with SHA-256
`d5e724cdf734d4a22215a8c9d098d00792a8763f9710e556ee3404b47278db01`.

## Every source row has authenticated, unique provenance

The independent review loaded the final arrays, every admitted prefix and
all 45 interval arrays. It checked their array/file/receipt digests and
compared every prefix and interval slice to its final assembled slice.
Every interval has `status=complete_range`, matching start/stop/next-row
counts, source and code hashes, backend sources and compiled-library pin.
The intervals and prefixes cover each source from row zero to its rank
without gaps, overlaps or unused intervals.

All **17 nested prefix-lineage records** retain recognized preserved
driver versions and monotone completed-row bounds. Earlier NumPy, first
C++, later C++ and derived-factor computations remain distinguishable.
The discarded initial cache prototype contributes no admitted rows.
Historical prefix receipts can correctly retain `running` status: only
their authenticated, already checked completed rows are admitted.

| Source spin | Rank | Prefix rows | New rows | New intervals | Nonzero determinant modulo 1000003 |
|---:|---:|---:|---:|---:|---:|
| 1 | 85 | 68 | 17 | 3 | 960813 |
| 2 | 331 | 96 | 235 | 6 | 957197 |
| 3 | 969 | 642 | 327 | 9 | 332513 |
| 4 | 1874 | 1174 | 700 | 18 | 308423 |
| 5 | 1960 | 1606 | 354 | 9 | 749803 |
| 6 | 1066 | 1066 | 0 | 0 | 1330 |
| 7 | 321 | 321 | 0 | 0 | 803191 |
| 8 | 72 | 72 | 0 | 0 | 770071 |
| 9 | 10 | 10 | 0 | 0 | 935153 |
| **Total** | **6688** | **5055** | **1633** | **45** | **9 nonzero** |

All **9,653,904 primary source entries** agree with the pinned comparison
minors after independent reconstruction. The four additional spin-six
columns supply **4,264 supplemental entries**. Archived numeric minor
entries are comparison targets, not construction inputs.

The review also authenticated all fresh product arrays and independently
assembled each augmented array from the regenerated source/product arrays:

| Product spin | Rank | Entries | Nonzero determinant modulo 1000003 |
|---:|---:|---:|---:|
| 1 | 331 | 109561 | 957197 |
| 3 | 1874 | 3511876 | 308423 |
| 5 | 1070 | 1144900 | 255595 |
| 7 | 72 | 5184 | 770071 |
| **Total** | | **4,771,521** | **4 nonzero** |

All **246,078 product coordinates**, augmented-array hashes and pinned
comparison values agree. The expensive native evaluations and determinant
calculations were not rerun by this reviewer: the full completion drivers
and common verifier performed them, while this review separately checked
their code, complete coverage, array contents and cross-bound receipts.

## Characteristic-zero completeness and full duals

The complex is over the rationals. The existing rational projector has
elementary denominators `power*(shift+power)`, with `power<=15` and shifts
`1,2,1`; each is at most 255 and invertible at 1000003. The nonzero modular
minors therefore give valid rational independence witnesses.

At every spin, the explicit rational basis consists of projected outgoing
recipes, literal `Q0` images from the next spin, and four closed product
representatives at spin five. Applying `Q0` to a proposed relation first
eliminates all outgoing coefficients using the source minor. The
incoming/product minor eliminates the remaining coefficients. The resulting
counts saturate the freshly computed exact characters at all ten spins.
The native grading bounds spin by 10, and the exact spin-10 character is
zero, so no higher cochain space is omitted.

The four product rows `0,2,3,8` are integer lifts followed by rational
projection. They are not assumed to be unchanged rational lifts of modular
kernel vectors. The modular raising checks imply that projection fixes
their reductions. All 185 product generators are exactly closed; this
review additionally checked that all 2,180 coefficients copied into the
common generator dictionary are integral, so the adapter's integer
conversion changes none of them.

The completion certificate verifies seven free-letter `Q0^2` identities,
42 free-letter flavour-root commutators, 97 modular highest-weight product
rows, and 27 rational source controls with 1,308 probe coordinates.
The integral G2 realization, all 6,688 recipe gradings and the complete
character dimensions are retained.

The four duals are coordinate functionals on the **complete rational
basis**, not integer lifts of modular duals. They annihilate every complete
incoming row and have the full four-by-four identity pairing with the
closed representatives. The literal-image basis makes the unit differential
entries exact without changing the native normalization.

## Same complete verifier across all three imports

The common verifier binds conventions, gradings, ordered bases, recipe
dictionaries and native-input fingerprints; checks full source-row coverage;
and checks the literal source/image correspondence, unit-map placement,
finite quotients, exact ranks, nilpotence and all dual pairings.

| Import | Complete basis vectors | Complete map rows | Minor entries checked | Nonzero minors | Full dual pairings |
|---|---:|---:|---:|---:|---:|
| SU3, full three-length classical block | 4653 | 3065 | 873523 | 54 | 1170 |
| SO11, full scalar relation-ideal complex | 38 | 21 | 730 | 2 | 22 |
| G2, full BMN (5,5,5) column | 13380 | 13295 | 14425425 | 13 | 5564 |

The new G2 receipt additionally checks **12,879 exact nilpotence rows**
and **four cycles**. The SU3 receipt checks 7,082 complete quotient
intertwining rows and 2,091 nilpotence rows. SO11's ten deliberately
corrupted packages are rejected. All three receipts name the same current
verifier source hash.

The common G2 certificate's three input pins were separately extracted
and matched to the actual completed native, source-assembly and
product-reconstruction receipts. Thus the final common verification is
bound to this complete reconstruction, rather than an earlier checkpoint.

## Final receipt bindings

| Artifact | SHA-256 |
|---|---|
| Native completion certificate | `3818be0fde8eac3727a17eff4382b598c49d8d63597dccf0713f4d8f66360404` |
| Source reconstruction receipt | `124a85a4e58f47a930fdf74e7073c2b64929f422539b3b169d926dfc345509d3` |
| Product reconstruction receipt | `7bd2373fbe2a478a2203f0b2791c2561acb8d699d0865ea9695644fffad3dbe5` |
| Native completion verifier source | `8e17523a93977d42aea816da260487877d25919c330bed965b476feeec7184b4` |
| Common G2 certificate | `0fca5527de3856195a2fe1eab5bd701225a5b23e7ef23b498d283abc89d4c6c2` |
| Common G2 verification receipt | `154a1a6bdd48c982586bdce90bd56c2c131a3107b0f179f11f2bb1df743fc6af` |
| Common verifier source | `60bc6add898390667a8a3caab95a64d6a6fc34586dbf3c861e5f2e7345bda0e4` |

The native status is
`complete_G2_source_and_augmented_minor_reconstruction`, with all three
source/augmented/product reconstruction flags true. The common receipt has
`passed=true`. All counts and hashes above were checked directly.

## Gate assignment and limits

L-C03 now meets the unchanged three-import requirement, including its
explicit larger-G2-source clause. The separate L-C09 engine was already
independently replayed in
`da1fa85f5c6856a4f687c330f1ccaf21072888fd`; its
[three-group scope review](../../../algorithms/common_native_matrix_engine_20261204/checks/ROOT_REPLAY_REVIEW.md)
certifies its own complete nontrivial classical blocks. With L-C03 now
complete, its remaining dependency is closed.

Retain those two existing awards. The independently completed F-B03 panel
is the separate new one-point award; the orthogonal theorem strengthens
existing D03/D05 evidence without duplicate credit. This reconstruction
adds no new fortuitous family, quantum differential, complete level frontier,
measured speedup or Pro-budget result. No native field or differential is
rescaled.
