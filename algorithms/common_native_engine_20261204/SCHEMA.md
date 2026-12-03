# Common exact complex certificate, version1

The top-level field `schema` is `common-exact-complex-v1`. The coefficient
field is always `Q`. A modular rank witness is explicitly labeled by its
prime and never changes the certificate field.

## Native spaces

Each of the three adjacent spaces has a unique `id`, exact `dimension`,
existing native `grade`, and `frame_id`. `complete` must be true. A basis is
either empty or a content-addressed native polynomial/recipe dictionary,
with an explicit pointer and ordered basis indices where required. The
supported codecs preserve the original representation:

- signed Gram determinant recipes;
- exact images plus the specified Gram cycle;
- divided full-jet oriented traces;
- rational BMN traces.

The codec is a data decoder. It does not select a different linear solver.
The supplied exact character/completeness argument and injective coordinate
frame fix the actual native space, including every finite-colour identity.

## Maps and coefficients

Every map identifies both native spaces, both coordinate frames, and both
grades. `row_ids` must equal the full ordered range of source coordinates.
There is exactly one sparse row for every source basis element, including
zero rows. Rows may be stored inline or through `rows_reference`: an exact
repository path, SHA256, and JSON pointer into the hash-verified complete
native payload. Exactly one representation is allowed. The generic verifier
resolves and parses every referenced row before its exact checks; pointers
do not replace row-coverage checks. Finite frame blocks use the same mechanism
in `frames_reference`. Both mechanisms avoid duplicating existing large native
arrays without omitting any entries.

A row is a list of `[column,numerator,denominator]` with distinct
valid columns, a nonzero numerator, a positive denominator, and coprime
numerator/denominator. Zero coordinates are omitted.

The generic verifier rejects a different field, a frame or grade mismatch,
missing/duplicate rows, or invalid rational coordinates. It computes the
full exact adjacent ranks and composition. Modular matrices can provide
additional rank lower witnesses, but cannot replace rational equality tests.

## Relations and completeness

`finite_identity_frames` represents either a complete invertible rational
coordinate frame or complete rational specialization tables for every stable
cochain, accompanied by nonzero native frame minors and exact character
dimensions. Every stable coordinate must occur exactly once. Native basis
coordinates must restrict to the identity matrix.

For a character-complete native polynomial basis, the relation oracle is:
evaluate a highest-weight polynomial exactly at the stored rational frame,
then multiply by its exact inverse. Since the frame is injective on the
entire native space, the zero coordinate vector is equivalent to a genuine
finite-colour identity. A modular-zero vector does not satisfy this oracle.

## Distinguished cohomology

`distinguished` names the middle native space. `cycles` and `full_duals` are
complete lists in its full coordinate frame, in the same sparse rational
format. The verifier checks every cycle under the entire outgoing map,
every dual against every incoming cochain, and the entire identity pairing
matrix. The number of cycles and duals must equal native dimension minus
the two exact ranks. This proves both the lower and upper cohomology bounds.

The empty list is the complete cycle/dual answer only when that dimension is
zero. `quantum_chains` is empty in these classical imports; no later-order
correction parameters or quantum conclusions are inferred from it.

## Provenance and native reconstruction

All external dictionaries, native reconstruction receipts, and relevant
payloads carry SHA256 hashes. `native_regeneration` records the corresponding
fresh reconstruction and whether every required native minor entry was
rebuilt. Hash and matrix checks alone do not establish this last scientific
claim; the reproducible native driver and independent decisive calculation
are part of the evidence contract. The declared import scope must explicitly
list excluded larger blocks and historical dependencies.

`independent_native_checks` pins the separate native-entry reconstruction
receipts and their required coverage fields. Every declared independent
receipt is mandatory. The SU(3) large-payload references resolve to files
reassembled from the already published immutable chunks; `verify_common.py`
assembles those three files when absent, verifying every chunk and final hash.
