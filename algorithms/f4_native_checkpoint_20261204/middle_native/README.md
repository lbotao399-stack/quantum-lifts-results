# Compiled exact native F4 opening: correctness checkpoint

**All 41,600 complete native-coordinate comparisons pass.** The C++ kernel
returns every native colour coefficient for a literal middle cochain, every
first-jet derivative of a terminal cochain, and every derivative of the
middle cochain's classical image. It retains the exact 14 labelled Taylor
slots, the original 52-generator F4 representation and all epsilon signs.

This package is a bounded implementation control for the next permitted
native invariant-bank calculation. **It does not provide a complete
3720-cochain basis or the complete incoming/outgoing maps. L-C04 remains
open, and this checkpoint earns zero score points.** No production speed
ratio or algorithm-performance gate is claimed.

## Exact control result

The frozen [plan](plan.json), [registration](registration.json) and
[proof](PROOF.md) precede the full control run. The already observed
development controls are disclosed in the plan. The finite suite uses
primes 1009 and 1013 and first-jet seeds 202612042 and 202612043.

| Cases | Complete coordinates per case | Total compared |
|---|---:|---:|
| 40 middle recipes, including three and four trace factors | 312 | 12,480 |
| 24 terminal recipes, opening all fourteen occurrences | 208 | 4,992 |
| 8 differentiated classical middle images | 208 | 1,664 |
| 8 middle recipes with forced cache eviction | 312 | 2,496 |
| 64 exact Taylor-submask partial gradients | 312 | 19,968 |
| **144 cases** | | **41,600** |

Every case has a nonzero coefficient vector. An additional **288** selected
native coordinates are evaluated by the original scalar exterior or
first-derivative implementation. Complete generic scalar source and action
comparisons, and degree-fourteen Euler identities, also pass. The full
vectors and every scalar control are retained in [receipt.json](receipt.json).

The run intentionally stopped after two cases, saved
[recovery-checkpoint.json](recovery-checkpoint.json), then resumed without
changing the source or numerical prefix. The recorded cumulative process
CPU, including compiler children, is **56.262025134 seconds**; peak resident
memory is **140,009,472 bytes**. The registered caps are 600 cumulative CPU
seconds, one numerical worker and 2,147,483,648 bytes address space. These
are correctness-control resources, not an end-to-end production benchmark.

Scientific SHA-256:

```
2b1496e34fcf93ad17fa23634201f3f8502471aa23818701ff600f360745431d
```

## Independent checks

The stdlib-only [verifier](verify.py) authenticates every frozen input,
registered case, coordinate vector and scalar control. It separately
constructs the six first-jet commutators and all gauge tangents. Recovering
their native coefficients is followed by reconstruction of **all 676 matrix
entries** of each commutator; no native direction is dropped. Across the
four assignments this checks **578,656 matrix entries**.

The same independent calculation checks 48 complete middle source
contractions, 48 classical image contractions, 32 Euler identities,
416 flavour identities and 1,664 gauge identities. Its exact result is
[verification.json](verification.json). This verifier does not pretend to
repeat every trace opening; the producer's complete coordinate comparisons
and the independently reconstructed action identities have distinct roles.

The [checkpoint controls](checkpoint-controls.json) reject a changed
coefficient, a rechecksummed incorrect schedule, a rechecksummed incorrect
vector, and a completed receipt. Each rejection leaves the tested file
unchanged and occurs before creating a numerical build directory.

The C++ and Python numerical recursions are separate implementations. They
share the pinned native generators and original labelled-slot validator.
This shared input/convention limitation is explicit. The package also has
an [independent review](INDEPENDENT_REVIEW.md).

## Reproduce

From the repository root, with NumPy installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 algorithms/f4_native_checkpoint_20261204/middle_native/run.py \
  --output /tmp/f4-native-control.json \
  --build-directory /tmp/f4-native-build --max-cases 2

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 algorithms/f4_native_checkpoint_20261204/middle_native/run.py \
  --output /tmp/f4-native-control.json \
  --build-directory /tmp/f4-native-build

python3 algorithms/f4_native_checkpoint_20261204/middle_native/verify.py \
  /tmp/f4-native-control.json --out /tmp/f4-native-verification.json

python3 algorithms/f4_native_checkpoint_20261204/middle_native/check_checkpoint.py \
  --out /tmp/f4-native-checkpoint-controls.json
```

The compiler command and version, immutable source SHA and resulting binary
SHA are retained in the receipt. The binary is built outside the publication
packet with a source-hash filename. Cache eviction changes only performance.
All finite-field operations in the compiled kernel are integer operations.

The next scientific calculation must register an actual permitted recipe
bank, preserve failed and dependent candidates, and test native frame rank.
This evaluator alone establishes neither trace-bank saturation nor the
absence of independent literal Albert tensors.
