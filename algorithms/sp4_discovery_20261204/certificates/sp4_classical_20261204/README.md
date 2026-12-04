# Complete classical Sp(4) omega certificate

This packet contains the complete native classical calculation for the
registered dotted-first weight `(3,3,7,0,0)`, length 11, level 32.

| Length | Complete formal cochains | Complete Sp(4) cochains |
|---:|---:|---:|
| 10 | 11419 | 11352 |
| 11 | 11627 | 11439 |
| 12 | 5699 | 5516 |

The formal incoming and outgoing ranks are 6940 and 4687. All 188 finite
source identities are explicitly certified. Their classical images have
rational rank 121, giving finite incoming rank 6873. The finite outgoing
rank is 4565. The complete classical fortuitous quotient has dimension

```text
11439 - 6873 - 4565 = 1.
```

`quotient.json.gz` supplies the 6171-term native trace representative,
its 1191 source-basis coefficients, all 188 source identities in complete
basis coordinates, and the exact 55-word separating functional. The
representative's full finite closure and every rational dual pairing are
checked in the accompanying proof files.

The twelve core files are listed with exact byte counts and SHA256 hashes
in `PACKET_MANIFEST.json`. `receipt.json` pins all eleven mathematical
artifacts and 28 constructor source files. Its historical
`independent_verification_pending` flag records the state when construction
finished; the independent verifier records its result separately.

## Independent replay

From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/verify_complete.py --workdir algorithms/sp4_discovery_20261204/certificates/sp4_classical_20261204
```

To regenerate all task-dependent construction artifacts and then perform a
fresh independent replay, choose an empty work directory:

```bash
python -B algorithms/sp4_discovery_20261204/run_complete.py --workdir EMPTY_WORK_DIRECTORY
```

The separate classical-method, integer-word-proof and coordinate-storage
documents explain completeness, exact finite closure and the native-word
dual conversion. Primitive-family, descendant and quantum-lifting results
are separate from this classical packet.

## Supplemental provenance

`construction-provenance.tar.gz` retains logs, process resource endpoints,
the interrupted original native-frame attempt, the SIGKILLed initial
quotient attempt and its source/input pins, positive and deliberate-error
controls, and all five exact source-identity checkpoints. Its internal
`ARCHIVE_MANIFEST.json` authenticates each member. Resource records make
no speedup or Pro-budget claim and identify missing final OS accounting
for interrupted or killed invocations.
