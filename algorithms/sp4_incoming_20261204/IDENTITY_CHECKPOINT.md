# Exact finite-identity checkpoint

This packet retains the bounded work on the complete Sp(4) incoming source
with dotted-first weight `(0,0,8,3,3)`. It does **not** establish finite
incoming vanishing or the parent class's outgoing quantum survival.

| Length | Full identity dimension | Retained projected Pfaffian rows | Certified Q0 image lower rank |
|---:|---:|---:|---:|
| 10 | 16 | 16, complete | 16 |
| 11 | 132 | 125 | 115 |
| 12 | 311 | 107 | 106 |

At length11, adjoining the16 independent, literally closed Q0 images from
length10 gives a131-dimensional subspace of the132-dimensional identity
space. Its nonzero integer-functional minor has determinant573549 modulo
1000003. The image minor has order115 and determinant367050. The length12
image minor has order106 and determinant293530. No zero functional vector
or dependent functional vector is used as an upper-rank certificate.

The complete identity complex consequently satisfies

```text
dim H12(I) <= 311 - 115 - 106 = 90.
```

The independently verified universal middle cohomology is zero. The long
exact sequence therefore injects finite incoming H11 into H12(I), yielding
the same upper bound90 for the finite incoming source. Its vanishing remains
open. Exactness would follow from identity-map ranks summing to311; neither
the formerly targeted116/195 split nor any alternative split is assumed.

## Deterministic support result

The earlier614 random recipes in the three-fermion block placed all three
fermions on the distinguished Pfaffian path only at attempts394,504,604,
each for the same content. A frozen screen covers all ten contents, all
distinct orders of the three fermions on positions0,10,1, and all distinct
unordered scalar-pair multisets. All53 registered recipes completed in
20.207547879 CPU seconds. One additional full source row raised the domain
union from130 to131 and the image lower rank from114 to115. The independent
review reconstructed all2736 source terms and all11447 image terms, matching
their exact coefficient hashes and integer functionals.

All new source directions are retained even when their image functionals
are dependent. A literal Q0-zero statement requires the full image to vanish.
The full source/image vectors, recipes, failed candidates, and nonzero minors
are in the compressed receipts.

## Lossless scientific restoration

The three `identity_checkpoint/identities-Y*.json.gz` files contain every
accepted recipe, the existing primitive-integer sign convention, a SHA256
digest of every source coefficient, a digest of every coefficient of its
full literal Q0 image, and all512 signed integer functionals. The packer
recomputed each full image and checked all functionals against the saved
action data. No monomial was removed before forming the functionals.

The digest serialization is explicitly specified inside every packet.
Restoration is coefficient-identical; it does not claim byte-identical
restoration of Python pickle containers. Historical pickle hashes remain
in the provenance records.

Use an empty work directory. Each invocation has a600-CPU-second and3-GiB
limit and checkpoints after every completed row. Repeat an unfinished
invocation to continue. A current-version generator checkpoint is emitted
only after every restored source and image hash has passed.

```bash
python -B algorithms/sp4_incoming_20261204/compact_identities.py replay --packet algorithms/sp4_incoming_20261204/identity_checkpoint --work RESTORED_WORK --length 10
python -B algorithms/sp4_incoming_20261204/compact_identities.py replay --packet algorithms/sp4_incoming_20261204/identity_checkpoint --work RESTORED_WORK --length 11
python -B algorithms/sp4_incoming_20261204/compact_identities.py replay --packet algorithms/sp4_incoming_20261204/identity_checkpoint --work RESTORED_WORK --length 12
```

The restored state can be passed to the fixed `relations.py` generator.
`identity_features.py` reconstructs the full image-functional receipts from
the restored cochains. Historical selection metadata and generator RNG
states are retained; the deterministic support row does not consume a
random-generator attempt.

## Source versions and resource accounting

`source_snapshots/executed_versions.json` pins the actually executed v1
sources. The current maintenance repair fixes an unused coefficient/word
decoder reversal and requires every original scientific dependency to match
before an image-extension resume. The old versions are archived unchanged.
The regression receipt verifies the native export/decode contract and an
intentionally corrupted Q0-source hash being rejected. Existing historical
checkpoints are not silently repinned by a resume.

The deterministic screen's registration omitted two transitive helper hashes;
the exact helper sources were preserved after the run and before editing.
This is recorded explicitly, and no prospective performance claim is made.

All original bounded phases, the capped projector-control attempt, the
unavailable timing-command attempt, and the interrupted Y11 extension are
retained in receipts/logs. The interrupted phase's exact process CPU was not
available; its212.458550428-second last-checkpoint lower bound is labelled
as such. Packaging, validation and failed attempts are not excluded from
the audit trail. This packet awards no score and makes no Pro/performance
claim.
