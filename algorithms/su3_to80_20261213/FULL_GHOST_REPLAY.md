# Independent complete pure-ghost replay

The missing complete independent replay described in PR18 is now supplied by `full_ghost_independent.js`. It imports no producer implementation and reproduces the entire literal pure-ghost complex at dotted degree `(3,2)`.

| Ghost length | Complete colour-polynomial dimension | Exact outgoing rational rank |
|---:|---:|---:|
| 3 | 2208 | 1881 |
| 4 | 4032 | 1568 |
| 5 | 1568 | 0 |

The middle cohomology dimension is exactly `4032−1881−1568=583`. Its full weight character contains exactly one colour singlet. Both outgoing maps were eliminated over the rationals in all 55 torus-weight blocks; two separate modular eliminations at 1000003 and 1000033 agree in every block. These finite-prime checks supplement, rather than replace, the exact rational elimination.

The independent implementation uses the six root matrices in reverse order and the Cartan matrices `diag(1,−1,0)` and `diag(0,1,−1)`. The change from the original Cartan basis is integral with determinant one. Defining-matrix multiplication constructs every bracket coefficient. Every ordered nonzero jet split is included, and the full ordered sum is divided by two, with exact divisibility checked. This differs from the producer's unordered-split construction.

Complete monomial spaces are generated from every allowed species-occupancy profile, followed by every exterior colour choice. Exterior multiplication uses bit-crossing signs. The odd Leibniz rule supplies the complete differential. Exact BigInt Bareiss elimination operates on the full rectangular matrix in each weight and checks every exact division. No cochain projector, parity restriction, Cartan restriction, or chosen correction is constructed.

All 6240 squared-differential columns vanish: the 2208 length-three columns and the 4032 length-four columns. Every one of the 1568 terminal differential columns vanishes separately. Native charge conjugation is checked as minus transpose on each adjoint letter, including exterior reordering. Its involution and commutation with the differential hold on all 7808 cochain columns. Thus both conjugation parities remain in the calculation.

The first run used one processor and a five-minute elapsed cap. It completed in 5697535134 elapsed nanoseconds and 2182007 processor microseconds, with peak resident memory 138174464 bytes. These are resource receipts, not a performance-gate claim.

The JSON contains every per-weight source dimension, target dimension and rational rank, the complete cohomology character, all map hashes and the unchanged producer hashes. The producer files are vendored verbatim in `inputs/pr18` with their original paths and immutable commit provenance. They are read only to verify their hashes and are never imported. The original `complete_ghost_su3.py` and its helper remain unchanged. Reproduction does not require the draft PR18 directory. The first-run receipt is preserved in `full_ghost_independent_first_run.json`; `full_ghost_independent.json` records the final self-contained implementation.

Reproduce from the repository root on Linux:

```sh
python -B - <<'PY'
import os
import subprocess
os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
subprocess.run([
    'node',
    'algorithms/su3_to80_20261213/full_ghost_independent.js',
    'algorithms/su3_to80_20261213/full_ghost_independent.json',
], check=True, timeout=300)
PY
```

This closes the reproducibility gap for the complete pure-ghost factor. It does not establish the full marked-scalar target cohomology, a positive second differential, or a new scoring gate. Score change: zero.
