# Complete native exterior matrices for the two-second-jet predecessor

**Result:** four literal native cochains now have their complete312-by312
exterior coefficient matrices and full312-coordinate classical actions
constructed and verified. This is a contraction oracle for each supplied
cochain in the9103-dimensional predecessor summand. It does not certify a
complete9103-dimensional invariant basis; **L-C04 remains open, zero points**.

The two public pilot recipes cover a connected trace and a product with
one odd second jet in each trace. Both are evaluated at primes1009 and1013,
with every one of the52 native F4 colours retained for all six second-jet
pairs. The coefficient matrix is exactly the original `epsilon1*epsilon2`
coefficient, without a factor1/2. The all14-slot Taylor alternation and
native generator normalization are unchanged.

[PROOF.md](PROOF.md) derives the two exterior signs, the complete classical
action, literal nilpotence, cache validity and integer bounds.
[plan.json](plan.json) fixes the four-matrix correctness control separately
from the previously published conditional sixteen-matrix trial. That earlier
file and its condition are unchanged. The complete input/source hashes are
in [registration.json](registration.json).

## Completed verification

| Exact checked quantity | Result |
|---|---:|
| Complete exterior coefficients | 389376 |
| Coefficients independently compared between batched and individual-row implementations | 389376 |
| Complete classical-action coefficients | 1248 |
| Original literal scalar exterior-coordinate comparisons | 256 passed |
| Original literal scalar action-coordinate comparisons | 336 passed |
| Full generic source/action comparisons | 8 passed |
| Integer trace-word nilpotence checks before evaluation | 2 passed |
| Diagonal equations per matrix | 312 |
| Independent off-diagonal skew equations per matrix | 48516 |
| Atomic work units | 1868 |
| Deliberate interruptions followed by successful resume | 1 |
| Total restarted process CPU seconds | 187.208277631 |
| Peak resident memory, bytes | 175562752 |

Every source is reconstructed by contracting the full exterior matrix with
the two original312-component odd-input arrays. The whole result agrees
with the original scalar evaluator. The full classical action is expanded
into all four one-second-jet terms; all312 resulting action coordinates are
compared independently for the first case, with eight fixed coordinates in
each remaining case.

The batched and scalar-row implementations share the mathematical opening
formula. Their full comparison checks batching and cache reuse; the literal
scalar comparisons and the termwise proof separately check that formula's
signs. The packet does not present the two implementations as independent
constructions of the complete F4 representation theory.

The complete residue data are the24 authenticated52-row blocks in `results/`.
Their uncompressed total size is778752 bytes. No numerical entry is omitted.
The scientific SHA256 is
`6095c4050ceace7ee5cd7264c632948ffde7493b37da0981852bca245c1048a5`.
[verification.json](verification.json) records the independent stdlib audit
of every block, recorded comparison, scalar reconstruction and skew equation.

### Preserved metadata erratum

The executed producer plan and its aggregate receipt used the number48672
for the skew-equation label. That is half of97344 ordered matrix entries;
it is not the number of independent off-diagonal pairs. The correct counts
are

```text
312*311/2 = 48516 independent off-diagonal pairs;
312 diagonal entries;
312*312 = 97344 ordered entries checked by the producer's H+H.T test.
```

The producer actually checks the full97344-entry array and all312 diagonal
entries, so this was a reporting error, not a missing numerical check.
The frozen executed source, plan and receipt are preserved. The separate
stdlib verifier recounts and checks all48516 pairs and312 diagonal entries
explicitly and documents the correction. No scientific coefficient changed.

## Reproduce and resume

Only Python and NumPy are required. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/hessian/run.py \
  --output /tmp/f4-native-exterior --max-units 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/hessian/run.py \
  --output /tmp/f4-native-exterior
python3 -B algorithms/f4_native_checkpoint_20261204/hessian/verify.py \
  /tmp/f4-native-exterior
```

Each52-row block is atomically stored before its receipt update. On resume,
the runner checks the exact schedule prefix, every saved binary hash and
all source/input pins. The restarted process total includes Python imports
and is bounded by600CPU seconds; address space is bounded by2GiB with one
worker. A completed receipt is immutable.

`check_checkpoint.py` verifies rejection of a corrupted receipt and of a
corrupted binary block. All25 attempted input files remain unchanged in
both controls. [checkpoint-controls.json](checkpoint-controls.json) retains
the results. These memory and timing numbers describe only this bounded
correctness run, not a performance gate or a full-basis cost estimate.

## Complete-space work still required

The two independent predecessor contents have dimensions904 and9103; their
images overlap in the same complete3720-dimensional middle space. The
terminal space has dimension704. None of these complete bases or their full
incoming action is supplied by four cochain controls. A complete frame must
be proved injective by its full character dimension and a nonzero minor;
sampled zero identities are insufficient. All homogeneous correction freedom
must still be retained.
