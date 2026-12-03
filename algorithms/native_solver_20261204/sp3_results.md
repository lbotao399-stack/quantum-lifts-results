# Sp3 complete panel result

The clean common entry point completed the registered `Sp3` task with no
supplied source vector, frame, rank, finite-relation basis or detector. The
mathematical output is the complete rational fortuity quotient of the known
omega sector. This is the Sp3 component of F-B03; acceptance of the whole
gate also requires the other two registered tasks and the independent review.

Registration: `56ea74f238757e8cd3126c2ea1393026aebd4ec1`.

## Exact output

Native weight: `(3,3,5,0,0)`, ordered as the two dotted Taylor degrees followed
by the three odd-coordinate degrees. Centre length: nine. Existing level:
`j=28`. All derivative distributions and all finite-colour relations are
retained.

| Length | Complete formal dimension | Complete Sp3 dimension | Retained jet-type blocks |
|---:|---:|---:|---:|
| 8 | 2624 | 2559 | 9 |
| 9 | 2870 | 2689 | 5 |
| 10 | 1455 | 1281 | 2 |

The exact formal and finite calculations give

```
formal cohomology = 2870 - 1672 - 1198 = 0;
complete centre identity dimension = 2870 - 2689 = 181;
rank Q0 on all centre identities = 116;
finite incoming rank = 1672 - (181 - 116) = 1607;
finite outgoing rank = 1081;
complete finite cohomology = 2689 - 1607 - 1081 = 1;
complete fortuity quotient = 1198 - 116 - 1081 = 1.
```

The solver generates a representative with 588 coefficients in the generated
formal basis and 3180 native trace terms. The common coefficient denominator
is 864. These are different representative coordinates from the archived
omega; no archived omega coefficient is read. Its finite closure is proved
on the entire following-degree frame. A newly solved rational detector has
40 supported native trace coordinates, annihilates the derivatives of all
181 centre identities, and pairs to the generated representative derivative
with value one.

All source-identity integer coordinate bounds are at most
`26822106842923008`; their three-prime modulus is
`1000073001431003663`. The generated representative's cleared derivative
has bound `8230704946631147520` and is certified with four primes. One failed
single-prime rational reconstruction is preserved before the successful
two-prime candidate reconstruction. Reconstruction is a search; the exact
bounded-integer checks and complete frame injectivity supply the proof.

## Complete independent verification

The separate literal Taylor splitter and graded dihedral canonicalizer
check every one of the 5494 generated classical input rows and every
nilpotence equation. There are 51012 highest-weight word occurrences checked.
The verifier reconstructs the complete native frame minors and repeats all
1465251 exact CRT zero-coordinate checks, followed by every rational detector
annihilation and representative pairing.

The complete three-frame matrices have 16296101 logical coordinates. Their
lossless jet-type direct-sum blocks contain 4710773 evaluated block coordinates;
the other entries are exact zeros fixed by the multigrading. Every block is
retained. The full character dimensions and reconstructed global nonzero
minors prove injectivity on the whole native spaces. These counts do not
claim that structurally zero cross-block entries were separately contracted.

The clean run's process-tree CPU observation is `410.16466099999997` seconds
from completed child processes, plus `0.005877415` seconds in the dispatcher.
Its wall time is `411.113808742` seconds. This is one complete correctness
run, including the independent verifier. It is **not** a three-run performance
median and establishes no tenfold or hundredfold score.

## Files and reproduction

The complete bundle is
[`certificates/sp3/complete_certificate.tar.gz`](certificates/sp3/complete_certificate.tar.gz),
901296 bytes, SHA256
`a8237b0f8757e9d57dd155e28af322a31540b1aa411900b45fec998665420c3d`.
Its [manifest](certificates/sp3/manifest.json) authenticates the twelve
original files. It includes every generated formal basis and classical
image, complete native frame definitions, rational source identities,
representative coefficients, detector coordinates, exact proofs, and
generator/common-entry/independent-verification receipts. Compact receipts
are retained beside the bundle.

From the repository root, use an empty output directory:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B algorithms/native_solver_20261204/solver.py \
  --group Sp3 \
  --charges '{"theta":[5,0,0],"dotted":[3,3],"length":9,"dotted_spin":0,"flavour_highest_weight":[5,0]}' \
  --output complete-fortuity-quotient \
  --mode optimized \
  --workdir /tmp/sp3-complete-fresh
```

The generator and independent checker run in the same measured subprocess.
`baseline` and `baseline-reduced` are candidate-free reference adapters;
their original source inventory and remaining performance qualifications are
in [sp3_reference_inventory.json](sp3_reference_inventory.json). No reference
median is inferred from old candidate-dependent replay timings.

The rejected fixed-rank F-B08 proposal is explicitly preserved in
[sp3_structural_assessment.json](sp3_structural_assessment.json): its credit
is zero because an original uniform Sp4 theorem already supplies constant
cost in the larger rank. No Sp6 or Sp7 run was needed for this Sp3 result.
No new BPS family, positive quantum differential, physical norm, instanton
statement or chaos observable is claimed.
