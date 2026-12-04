# Sp4 complete descendant and product certificate

This packet supplies the complete degree-twelve predecessor calculation
for the registered degree-thirteen, length-eleven parent. The proof of
the complete product/descendant inventory is
[`../PRIMITIVE_EXCLUSION.md`](../PRIMITIVE_EXCLUSION.md). No quantum-lift
or finite Cartan-restriction-isomorphism claim is used.

| Predecessor coordinate diagram | Highest native weight | Terminal identity multiplicity | Identity differential rank | Independent stable complement | Fortuitous predecessor multiplicity |
| --- | --- | ---: | ---: | ---: | ---: |
| `(4,3,1,1,1,1,1)` | `(1,0,7,2,2)` | 9 | 8 | 1 | 0 |
| `(4,4,1,1,1,1)` | `(1,1,6,2,2)` | 13 | 10 | 3 | 0 |

The exact differential minor determinants are `-497664` and
`2548039680`. The first stable complement has literal Cartan pairing
`-4339200`. The second complement consists of the six-trace witness
and cubic Pfaffian rows 1 and 2, with separator determinant
`-212726807662952448`. Its combined thirteen-functionals determinant
is `-542036346924930903457136640`.

The originally expected second rank of twelve was incorrect. The
twelve-dimensional complete highest source has differential rank ten.
The exact computation and the successful `10+3=13` proof supersede the
initial `12+1` expectation. The earlier transport failures remain in
`../descendant_attempts.json`. The unused cubic row 0 is retained in the
packet; its tested Cartan coefficients are zero and it is not counted
as a stable separator.

## Contents

* `a/` contains eight decisive highest source polynomials and their full
  images, the complete original fifty-row transported input, the original
  certified Pfaffian-ideal input blocks, exact transport/combination
  replay, and an independent complete native differential/minor replay.
* `b/` contains all 1,524 direct Pfaffian source polynomials and their
  explicit graded-commutator recipes, all nine sequential kernel recipes,
  all twelve final highest polynomials and their complete images, the
  actual rank-ten minor, and the independent provenance/minor receipts.
* `stable_a/` and `stable_b/` contain the full 1,414-term and 7,974-term
  terminal identities and their original receipts.
* `cubic_b/` contains the full decorated-domain recipes, all three native
  polynomial outputs, and the two used stable complement directions of
  20,054 and 20,008 terms.
* `representation-inventory.json` supplies the complete covariant Pieri
  lists, exact finite-identity multiplicities, and the first-identity
  character calculation used in the product proof.
* `saturation.json` records the actual integer matrices and hashes for
  the `8+1=9` and `10+3=13` equalities.

Some historical receipts retain the absolute path used during their
original run. Replay scripts accept explicit paths; the `a` provenance
checker resolves original input basenames within `a/identity_inputs/`
and verifies their full SHA256 values. No historical scratch directory
is required.

## Portable replay

Run these commands from the repository root, with the parent directory's
`requirements.txt` installed. They write fresh receipts to a temporary
directory and leave the published certificate files intact.

```bash
sp4_audit_tmp=$(mktemp -d)
python -B algorithms/sp4_discovery_20261204/stable_separation.py \
  --directory algorithms/sp4_discovery_20261204/descendant_certificates \
  --output "$sp4_audit_tmp/saturation.json"
python -B algorithms/sp4_discovery_20261204/verify_descendant_minor.py \
  --highest algorithms/sp4_discovery_20261204/descendant_certificates/a/highest.json.gz \
  --out "$sp4_audit_tmp/a_minor.json"
python -B algorithms/sp4_discovery_20261204/verify_descendant_minor.py \
  --highest algorithms/sp4_discovery_20261204/descendant_certificates/b/highest.json.gz \
  --out "$sp4_audit_tmp/b_minor.json"
python -B algorithms/sp4_discovery_20261204/verify_descendant_provenance.py \
  --directory algorithms/sp4_discovery_20261204/descendant_certificates/a \
  --output "$sp4_audit_tmp/a_provenance.json"
python -B algorithms/sp4_discovery_20261204/verify_pfaffian_provenance.py \
  --source algorithms/sp4_discovery_20261204/descendant_certificates/b/source.json.gz \
  --highest algorithms/sp4_discovery_20261204/descendant_certificates/b/highest.json.gz \
  --out "$sp4_audit_tmp/b_provenance.json"
python -B algorithms/sp4_discovery_20261204/verify_stable_witnesses.py \
  --a algorithms/sp4_discovery_20261204/descendant_certificates/stable_a \
  --b algorithms/sp4_discovery_20261204/descendant_certificates/stable_b \
  --out "$sp4_audit_tmp/stable_witnesses.json"
python -B algorithms/sp4_discovery_20261204/verify_cubic_stable_witnesses.py \
  --cubic algorithms/sp4_discovery_20261204/descendant_certificates/cubic_b \
  --stable-b algorithms/sp4_discovery_20261204/descendant_certificates/stable_b \
  --prior-stable-check "$sp4_audit_tmp/stable_witnesses.json" \
  --out "$sp4_audit_tmp/cubic_stable.json"
```

The original native bounded-CRT evaluations of the `a` input identities
are checked in the complete omega certificate. This packet's provenance
replay checks the exact transported polynomials and all combinations;
it does not substitute reading a `passed` flag for that original native
finite-colour verification.

## Fresh construction

The complete source construction does not need an archived cohomology
representative. A fresh direct second-predecessor run is

```bash
python -B algorithms/sp4_discovery_20261204/pfaffian_source_relations.py \
  --kind b --output "$sp4_audit_tmp/fresh_b"
```

To replay only its exact highest-kernel and differential stage from the
explicit universal-identity checkpoint, copy that checkpoint to a fresh
directory first:

```bash
mkdir -p "$sp4_audit_tmp/replay_b"
cp algorithms/sp4_discovery_20261204/descendant_certificates/b/source.json.gz \
  "$sp4_audit_tmp/replay_b/source.json.gz"
python -B algorithms/sp4_discovery_20261204/pfaffian_source_relations.py \
  --kind b --output "$sp4_audit_tmp/replay_b" --resume
```

The exact witness constructions are

```bash
python -B algorithms/sp4_discovery_20261204/translation_stable_witness.py \
  --output "$sp4_audit_tmp/stable_a"
python -B algorithms/sp4_discovery_20261204/minimal_relation_witness.py \
  --output "$sp4_audit_tmp/stable_b"
python -B algorithms/sp4_discovery_20261204/cubic_relation_witness.py \
  --output "$sp4_audit_tmp/cubic_b"
```

Every finite-identity step uses the original defining trace. Primitive
integer coefficient vectors only select a convenient basis for the
linear relation space; no field or trace normalization is changed.
