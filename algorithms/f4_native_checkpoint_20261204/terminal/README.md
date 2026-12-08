# Complete native terminal gradients

**Result:** each supplied fourteen-first-jet trace recipe now has all
`4 * 52 = 208` native coordinate derivatives. The four registered controls
passed every scalar-coordinate comparison, with the original native
normalization retained. **No complete 704-dimensional basis is claimed;
L-C04 remains open and this packet earns zero points.**

The exact cyclic differentiation in [opened_terminal.py](opened_terminal.py)
opens every one of the fourteen occurrences and retains all 52 native
generators. [PROOF.md](PROOF.md) explains the complete epsilon sum, the Euler
identity, gauge identities and highest-weight identities. Only actual full26
trace products are accepted by this interface. A complete invariant bank may
also require literal metric, bracket and Albert-cubic networks; their absence
cannot be replaced by an assumed spanning claim for traces.

## Complete controls

The frozen [plan](plan.json) and [source registration](registration.json)
retain the disclosed eight development-coordinate checks. The complete run
uses existing first-only recipes 0 and 1, primes 1009 and 1013, and seed
202612042. Both a connected trace and two separate traces are present.

| Check | Exact count |
| --- | ---: |
| Complete first-jet derivatives | `4 * 208 = 832` |
| Direct original scalar-coordinate comparisons | 832 |
| Original scalar source comparisons | 4 |
| Degree-fourteen Euler identities | 4 |
| Separate flavour homogeneity and highest-weight identities | `4 * 13 = 52` |
| Native gauge-tangent contractions | `4 * 52 = 208` |
| Scheduled checkpoint units | `4 * (1 + 208 + 1) = 840` |

All 832 retained derivative entries are nonzero at these registered inputs.
This is a correctness control, not a requirement imposed on other recipes.
The complete [receipt](receipt.json) has scientific SHA-256
`7194e55d2c2d64d6bf66fb80607ed1ae36fc2ca89c31ceb574ee55475a78404e`
and full-receipt SHA-256
`efdc22172e5cca5aa97dd21d4578dd4c3457200f85b6fe2dee236f5ae04020c5`.

The run deliberately stopped after the first two units, then resumed through
all 840. Total recorded process CPU time is 121.54685834000001 seconds; peak
resident memory is 59293696 bytes. Each process had a hard 600-second CPU
limit and 2147483648-byte address-space limit, with one worker and one BLAS
thread. The final checkpoint timing excludes its own final serialization and
console output; the process limits still cover those operations. These
measurements do not establish an end-to-end performance ratio.

## Independent arithmetic and frame limitations

[verify.py](verify.py) imports only the Python standard library. It
authenticates all frozen sources, complete schedule, stored coefficients and
literal comparisons, then separately reconstructs the 52-by-4 native gauge
commutators from the pinned integral generator entries. It checks all
`52 * 4 * 676 = 140608` full matrix entries per case before contracting the
independently recovered native coefficients with the saved derivatives.
It also reconstructs all flavour contractions from the original integer
coordinate assignment. [verification.json](verification.json) records success.

This check reveals the useful bound on a future frame. At the registered
assignment, the 52 gauge tangent relations have rank 52. The nine
off-diagonal flavour relations and three independent relations among the
four flavour Euler equations raise the combined relation rank to 64, at
both primes. Thus the derivative functionals at this point have rank at
most

```text
208 - 64 = 144.
```

The nonzero relation minor also certifies the same independent relations
over the rationals at this integer assignment, with the native basis
minor denominators invertible at the registered primes. Independence of
that minor persists on a nonempty generic set. Four generic assignments
of this kind provide at most `4 * 144 = 576` directions; they cannot span
704. Five provide at most 720 and are only a possible starting frame.
Actual native basis saturation must still be measured and certified.

This is an upper bound on independent derivative functionals, not a lower
bound on the rank of an invariant bank. No candidate recipe is accepted as
independent from its nonzero derivative alone, and no evaluated zero is
promoted to a polynomial identity. The 904, 9103 and 3720 adjacent spaces,
their complete native maps and all homogeneous correction freedoms remain
separate obligations.

## Replay and restart

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/terminal/run.py \
  --output /tmp/f4-terminal.json --max-units 2

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/terminal/run.py \
  --output /tmp/f4-terminal.json

python3 -B algorithms/f4_native_checkpoint_20261204/terminal/verify.py \
  /tmp/f4-terminal.json --out /tmp/f4-terminal-check.json

python3 -B algorithms/f4_native_checkpoint_20261204/terminal/check_checkpoint.py
```

Checkpoint corruption controls retain the original complete receipt and
operate on temporary copies. A changed coefficient with an invalid checksum
and an invalid schedule with a recomputed checksum must both fail before
scientific evaluation, leaving the damaged copies unchanged. A completed
receipt cannot be resumed or overwritten by the runner.
