# Independent symplectic identities and complete classical quotients

This package checks the direct symplectic Pfaffian construction without importing
the production canonicalizer, Pfaffian expansion, character code, differential,
projector, linear-combination routine, or rank assembly. It preserves the
repository's native Taylor letters, trace convention, and differential.

The audited inputs and complete rational certificates are included in `inputs/`.
`MANIFEST.json` fixes their bytes. Run Python without `-O`; the quotient checks use
`python-flint` for finite-field matrix arithmetic. All other mathematical routines
in this directory are implemented independently.

## Complete identity spaces

The weight is the native `(n_plus,n_minus,theta_1,theta_2,theta_3)` tuple. The Sp(3)
weight is `(3,3,5,0,0)`; the Sp(4) weight is `(3,3,7,0,0)`.

| Group | Length | Stable dimension | Finite dimension | Complete identities | Independently rebuilt terms | Minor modulo 1000003 |
|---|---:|---:|---:|---:|---:|---:|
| Sp(3) | 8 | 2624 | 2559 | 65 | 24684 | 249501 |
| Sp(3) | 9 | 2870 | 2689 | 181 | 75068 | 944495 |
| Sp(3) | 10 | 1455 | 1281 | 174 | 57548 | 712250 |
| Sp(4) | 10 | 11419 | 11352 | 67 | 89793 | 499002 |
| Sp(4) | 11 | 11627 | 11439 | 188 | 295374 | 277681 |
| Sp(4) | 12 | 5699 | 5516 | 183 | 222522 | 391829 |

These are the final blocked Sp(3) banks and the complete Sp(4) banks. Three earlier
Sp(3) bases were also rebuilt independently; their distinct coefficients and
minors are retained in `results/sp3-y*.json` and `inputs/sp3-original/`.

Every stored recipe has the prescribed charge and native letter inventory. Every
projected coefficient agrees, every raising residual is zero, and every displayed
minor is nonzero. Independent characters saturate the identity-space dimensions.
The proof in [PROOF.md](PROOF.md) explains why these are exact finite-colour zeros.

## Complete quotient checks

`verify_quotient.py` checks the expanded Sp(3) packet, including all 5494 native
differential rows, all 117 intersection preimages, all 174 projection equations,
and the exact non-exactness detector. It obtains

\[
1672+1198=2870,\qquad
1198+174-1255=117,\qquad
\dim H^9=117-116=1.
\]

The representative has 3361 terms. `verify_compressed.py` proves that the compressed
Sp(3) packet retains all 117 kernel directions and all 181 homogeneous identity
images, has exactly the same kernel coordinates and representative, and has both
dual forms correct on every identity. It checks Sp(4) by the same complete method;
its final exact receipt is `results/sp4-complete-quotient.json`:

\[
6940+4687=11627,\qquad
4687+183-4748=122,\qquad
\dim H^{11}=122-121=1.
\]

The Sp(4) representative has 14487 terms and its finite identity defect has
12378 terms. All 122 kernel vectors, all 188 homogeneous identity-image vectors,
all 183 exact projection equations, and both dual forms are checked. The final
intersection proof independently checks injectivity of the outgoing pivot
coordinates and zero residuals on those coordinates, then ranks the complete
residual map. It retains its 61-dimensional image.

`verify_injective.py` independently obtains rank 67 over the rationals on the
complete Sp(4) length-10 identity bank and checks every squared differential.
`tensor_controls.py` adds 30 exact integer-matrix/exterior-sign checks and rejects
30 individual coefficient corruptions. These controls supplement the tensor
proof; finite evaluations alone are not the proof of an identity.

## Reproduce

From the repository root:

```bash
python3 algorithms/symplectic_independent_20261204/audit_archive.py

python3 algorithms/symplectic_independent_20261204/verify.py \
  --source algorithms/symplectic_independent_20261204/inputs/sp4/identities-11.json.gz \
  --out /tmp/sp4-identities-independent.json

python3 algorithms/symplectic_independent_20261204/verify_quotient.py \
  --directory algorithms/symplectic_independent_20261204/inputs/sp3-final \
  --out /tmp/sp3-quotient-independent.json

python3 algorithms/symplectic_independent_20261204/verify_compressed.py \
  --directory algorithms/symplectic_independent_20261204/inputs/sp4 \
  --packet algorithms/symplectic_independent_20261204/inputs/sp4/quotient/compressed-certificate.pkl.gz \
  --centre 11 --out /tmp/sp4-quotient-independent.json

python3 algorithms/symplectic_independent_20261204/verify_injective.py \
  --source algorithms/symplectic_independent_20261204/inputs/sp4/identities-10.json.gz \
  --out /tmp/sp4-injective-independent.json

python3 algorithms/symplectic_independent_20261204/tensor_controls.py \
  --out /tmp/symplectic-tensor-controls.json
```

For another identity bank, use its archived path with `verify.py`. The independent
character implementation uses literal connected rim strips, with hook-length and
transpose-sign controls, instead of the production beta-number algorithm.

Scope: complete classical finite cohomology in the stated sectors. Primitive-family
classification, descendant transport, quantum lifts, physical normal products,
and performance milestones require their separate certificates. Verification
timings in the receipts are provenance, not a speedup claim. This package makes
no score changes.

Two earlier Sp(4) verification processes exited with code 137. Their observed
progress and the subsequent memory reductions are preserved in
`reproduction-ledger.json`. The successful final quotient run explicitly reuses
the independently completed formal stage, including its source snapshot and
input hashes. Omitting `--formal-receipt`, as in the command above, recomputes the
entire formal stage. No failed attempt supplies a finite-cohomology conclusion.
