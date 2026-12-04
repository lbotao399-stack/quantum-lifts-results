# Sparse modular and exact rational rank for native fortuitous discovery

This package replaces dense support-component rank calculation by sparse
elimination while retaining every original native row and target word. It
includes a direct **rational** backend: exact zero residuals certify rank
upper bounds without assuming that the stable complex is acyclic.

The input maps are complete published native controls. Rebuilding their
ranks is an algorithmic validation, not a new fortuitous class, lift, frontier,
or score. The existing scientific conventions and normalizations are
unchanged.

## Interfaces

From the repository root, using the existing Python/NumPy/SciPy/python-flint
runtime and a C++17 compiler:

```python
import sys
from pathlib import Path
sys.path.insert(0, "algorithms/discovery_core_20261205")
import exact_rank
import sparse_rank

work = Path("/tmp/native-rank-work")
work.mkdir(exist_ok=True)

# rows: every original native differential image, as an integer dictionary.
exact, matrix, words = exact_rank.formal_rank(rows, workdir=work)
assert exact["completed"]
rational_rank = exact["rank"]

modular, matrix, words = sparse_rank.formal_rank(rows, 1000003, workdir=work)
# modular["rank"] is only a rational lower bound without an additional upper proof.
```

The exact backend additionally requires the system GMP C++ development
library (`gmpxx.h`, `-lgmpxx -lgmp`). It returns the rank, selected original
row/column lists, nonzero integer minor determinant, full component receipts,
and the literal-zero residual conclusion. No target rank is an input.
An exceeded coefficient-bit guard is explicitly incomplete and does not
return an exact rank.

The input coefficient range is the existing native signed-int64 contract;
all subsequent exact elimination uses unbounded GMP integers and rationals.
Noninteger inputs are rejected. The default direct original-minor check is
modulo 1,000,003; it is separate from the rational upper proof.

## Complete native-map controls

The five complete matrices are:

| Group | Source length | Source dimension | Literal target words | Rational rank |
|---|---:|---:|---:|---:|
| Sp3 | 8 | 2624 | 12538 | 1672 |
| Sp3 | 9 | 2870 | 6020 | 1198 |
| Sp4 | 10 | 11419 | 50128 | 6940 |
| Sp4 | 11 | 11627 | 23468 | 4687 |
| Sp4 | 12 | 5699 | 3866 | 937 |

Every entry of each map is retained. The exact backend uses no dense map
bank on these controls. Independent FLINT computations check all original
selected component minors. Small complete-matrix controls also compare both
the exact rational rank and the exact integer determinant, including a
pivot divisible by the modular backend's prime.
The independent verifier materializes the selected square minors; its time
and memory are included in the receipts. Zero dense **map** entries does not
mean that verification stores no dense square minor.

The complete fresh-process receipts, original-coordinate minors and executed
source snapshot are in [certificates/exact](certificates/exact/REPLAY.json).
The maximum intermediate coefficient bit lengths in the five exact runs
are respectively **11, 7, 12, 8, 4**. This bounds the observed integer
coefficients in these runs, not future sectors or the size of the full
minor determinant.

Reconstruct all five exact control certificates in fresh processes:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  algorithms/discovery_core_20261205/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  algorithms/discovery_core_20261205/check_exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  algorithms/discovery_core_20261205/replay_controls.py \
  --output /tmp/native-rank-five-map-replay
```

`replay_controls.py` pins the executed source files and requires the same
hashes at completion. The known ranks are used only for regression checks;
the subprocess solver is given group, source length and the complete input
map, never the expected rank.

## Why this helps discovery

The previous rank calculation first divided the complete sparse map into
its exact support components, then made each component dense. For the
complete Sp4 length-ten map this initialized **65,591,494** dense entries,
although the entire map contains **434,873** nonzero entries. Sparse Schur
elimination avoids those initialized zero banks. Primitive integral
elimination additionally supplies a direct rational upper bound, which is
needed for generic fortuity quotients when stable acyclicity is unavailable.

The exact row-operation and determinant proofs are in [METHOD.md](METHOD.md).
Neither sparse fill nor a fixed speed ratio is guaranteed for every future
sector. The optional modular work cap retains the entire residual core and
hands it to FLINT.

## Performance claim boundary

`REGISTER.json` records the planned known-control matrix tasks before the
implementation. The Sp3 task's complete basis lengths are 8/9/10; its two
required differential maps have source lengths 8/9. The Sp4 map sources are
10/11/12. This is a matrix-stage campaign, not a Pro-budget discovery trial.

`campaign.py` records five alternating fresh-process pairs for Sp3 length
eight and Sp4 length ten. The primary process-tree totals include input
decoding, complete rank/certificate work, independent original-minor checks,
startup and output serialization. The task-independent C++ build is recorded
separately. Matrix-core timings are supplementary and must not be reported
as whole-discovery speedups. The two tasks are in the same gauge family, so
they cannot satisfy the legacy different-family performance gate.

All twenty registered fresh-process runs completed and all original-minor
checks passed. The measured medians are:

| Complete matrix task | Baseline process-tree CPU, seconds | Sparse process-tree CPU, seconds | Baseline rank-stage CPU, seconds | Sparse rank-stage CPU, seconds |
|---|---:|---:|---:|---:|
| Sp3, source length 8 | 9.255866 | 5.888075 | 4.564526234 | 1.082620083 |
| Sp4, source length 10 | 134.275767 | 29.047567 | 117.653546101 | 12.032953581 |

The exact ratios, every individual timing, execution command, scientific
certificate and executed source snapshot are in
[certificates/modular-timing](certificates/modular-timing/SUMMARY.json).
Even the Sp4 rank-stage median is strictly less than a tenfold speedup.
The process totals include the unchanged large JSON decoding step and the
independent dense selected-minor verification. The median Sp4 parent peak
RSS changes from **1,946,644 KiB** to **1,319,868 KiB**. No tenfold CPU or
memory gate is claimed. The shared machine also ran other authorized work;
no exclusive-machine timing condition was assumed.

The independent review's rejected narrow-integer dtype path is retained in
`REJECTED_DTYPE_REVIEW.json`. It did not affect the native int64 production
maps. The final wrapper promotes signed input before modular reduction,
reduces unsigned input before casting, and sums duplicates only after every
entry is a safe int64 residue. The final independent pure-Python checker
passes **241** complete rank/minor comparisons, including **24** duplicate
and integer-dtype cases and **6** invalid-input rejections. The independent
exact rational checker uses Python `Fraction` and supplies **181** further
comparisons, including **76** correctly unfinished resource-guard cases.
See [INDEPENDENT_MODULAR_REVIEW.json](INDEPENDENT_MODULAR_REVIEW.json) and
[INDEPENDENT_EXACT_REVIEW.json](INDEPENDENT_EXACT_REVIEW.json).

The paired timing and five-map exact replay archives preserve the precise
executed wrapper before this generic input guard was repaired. Their native
int64 computations are unchanged. Final-source independent reviews cover
the repaired wrapper. Failed development paths and their source hashes
remain available.
