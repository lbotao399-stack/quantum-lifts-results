# Complete G2 certificate reconstruction

This work targets the remaining reconstruction gap in the public G2 BMN
`(5,5,5)` certificate at `j=30`. The previous replay reconstructed 27 rational
source probes and all known-product values, while source minors outside those
probes remained production data. The new source driver reconstructs **every
entry of all nine source minors** from the saved integer recipes, the prescribed
rational extremal projector, symbolic `Q0`, and literal seven-dimensional G2
matrix/exterior products. The accelerated path uses a separately written exact
integer C++ trace kernel. The final implementation keeps the original Python
projector and applies the graded `Q0` rule with literal matrix commutators
left unexpanded.
The completion driver then rebuilds all four augmented
minors from those regenerated source values and fresh product values.

The authoritative completion condition is
`complete-certificate.json` with both
`all_source_minor_entries_independently_reconstructed=true` and
`all_augmented_minor_entries_independently_reconstructed=true`.
An interrupted or budget-limited source run cannot create that completion file.

This is an audit and complete native basis construction for the existing
classical column. It adds no new fortuitous class and computes no quantum
differential beyond `Q0`.

## Completed verification — 2026-12-04

The [native completion receipt](receipts/complete-certificate.json) and the
[common-format verification receipt](../common_certificates_20261204/receipts/g2-verification.json)
both passed. All 45 final row intervals are complete; the assembler admitted
every source row exactly once, together with the authenticated earlier
prefixes. The complete source receipt is retained as
[raw JSON](receipts/reconstruction.json), including nested execution provenance.

| Checked quantity | Exact count |
|---|---:|
| Independently reconstructed primary source entries | 9,653,904 |
| Supplementary source-6 entries | 4,264 |
| Independently regenerated known-product coordinates | 246,078 |
| Reconstructed augmented-minor entries | 4,771,521 |
| Nonzero complete determinants | 13 |
| Complete rational cochains | 13,380 |
| Complete native map rows in the common format | 13,295 |
| Exact consecutive-map nilpotence rows checked | 12,879 |
| Full dual boundary/cycle pairings checked | 5,564 |

The native pass also checked all 6,688 recipe gradings, 27 rational source
probes with 1,308 evaluation coordinates, seven free-letter nilpotence
identities, 42 flavour-root commutator identities, 185 exactly closed product
generators, 97 modular highest-weight product rows and the zero spin-10
character. The complete cohomology has four known-product representatives
at spin 5 and zero dimensions at the other spins.

The final native verification took 461.495504772 wall seconds and
460.347652836 CPU seconds, with a recorded process peak of 1,879,796 KiB.
The common verifier took 21.135880798 seconds. These are verification-stage
measurements; the earlier reconstruction epochs and the final 1,633-row
parallel pass are recorded separately. They are not an end-to-end search
benchmark and receive no performance-gate claim.

## Frozen inputs and exact coverage

Inputs are the public
[`bmn_rank_certificates_20261117`](../bmn_rank_certificates_20261117/README.md)
payloads frozen at commit
`2f268a0fb47a7b17119cda86a95f2fac574648cf`.
The driver authenticates all 60 runtime source files against their frozen
`SOURCE_MANIFEST.json`; certificate files are authenticated before unpickling.
It never calls the production C++ projector, direct matrix-derivation evaluator,
production scheduler, or cluster guard.

All arithmetic uses the existing prime `1000003` and the existing physical
`Q0` normalization. Each saved integer recipe has at most 15 letters. In the
existing projector prescription, the root shifts are `1,2,1`, the weight
differences are zero, and every denominator has the form
`power*(shift+power)` with `power<=15`. Every elementary denominator is at most
`15*17=255` and is invertible at `1000003`. Reduction of the rational projector
commutes with the integer symbolic `Q0` and evaluation operations.
Products and cancellations can give final rational coefficients with larger
denominators; their prime factors still come only from these invertible steps.

| Source minor | Rank | Entries reconstructed | Determinant modulo 1000003 |
|---|---:|---:|---:|
| `s1.pkl` | 85 | 7,225 | 960,813 |
| `s2.pkl` | 331 | 109,561 | 957,197 |
| `s3.pkl` | 969 | 938,961 | 332,513 |
| `s4.pkl` | 1,874 | 3,511,876 | 308,423 |
| `s5.pkl` | 1,960 | 3,841,600 | 749,803 |
| `s6.pkl` | 1,066 | 1,136,356 | 1,330 |
| `s7.pkl` | 321 | 103,041 | 803,191 |
| `s8.pkl` | 72 | 5,184 | 770,071 |
| `s9.pkl` | 10 | 100 | 935,153 |
| **Total** | **6,688 recipes** | **9,653,904** | **9 nonzero determinants** |

The augmented minors are `products_s1.pkl`, `products_s3.pkl`,
`products_s5.pkl`, and `products_s7.pkl`, with respective ranks
`331,1874,1070,72` and determinants `957197,308423,255595,770071`.
Their **4,771,521 entries** are assembled entirely from fresh source and product
values. The first, second and fourth use only columns already reconstructed in
the corresponding source minor. The spin-five augmented minor additionally
needs original frame columns `983,984,985,2196`, hence exactly
`1066*4=4264` extra source entries. The source driver explicitly reconstructs
and compares these entries as well.

The known-product pass regenerates all `246078` archived generic evaluation
coordinates, checks all `185` distinct generators are exactly `Q0`-closed,
and checks both raising equations for all `97` formal highest-weight rows.
The completion pass retains the original `27` rational projected source
controls, checks their exact raising and nilpotence identities, and regenerates
their `1308` saved probe coordinates. It also verifies `Q0^2=0` on all seven
free associative letters, and commutation of `Q0` with all six flavour root
actions on those seven letters: `6*7=42` exact identities before trace relations.

## Complete rational cochain basis and native action

The exact character dimensions are recomputed using integer Weyl constant
terms. They are not copied from the rank result. The complete basis consists,
at each spin, of the following explicit recipe constructors in this order:

1. Every rationally projected recipe saved in `s<spin>.pkl`.
2. The literal symbolic `Q0` image of every rationally projected recipe saved
   in `s<spin+1>.pkl`.
3. At spin five, the four known-product rows `0,2,3,8` from
   `family_s5.pkl`, with their integer-lifted kernel coefficients and the same
   rational extremal projection. There are no such rows at any other spin.

Boundary spins omit the absent source file. The four product row indices are
the rows actually selected by `products_s5.pkl`, after subtracting the incoming
rank `1066` from its row selectors. No search or row choice is performed during
completion.

| Spin | Complete character dimension | Projected source recipes | Literal incoming `Q0` images | Closed product representatives |
|---:|---:|---:|---:|---:|
| 0 | 85 | 0 | 85 | 0 |
| 1 | 416 | 85 | 331 | 0 |
| 2 | 1,300 | 331 | 969 | 0 |
| 3 | 2,843 | 969 | 1,874 | 0 |
| 4 | 3,834 | 1,874 | 1,960 | 0 |
| 5 | 3,030 | 1,960 | 1,066 | 4 |
| 6 | 1,387 | 1,066 | 321 | 0 |
| 7 | 393 | 321 | 72 | 0 |
| 8 | 82 | 72 | 10 | 0 |
| 9 | 10 | 10 | 0 | 0 |
| **Total** | **13,380** | **6,688** | **6,688** | **4** |

### Proof of independence and completeness

Apply `Q0` to any rational linear relation among these three blocks.
The second block vanishes by the exact free-letter nilpotence identity.
The third block vanishes because its generators are exactly closed and `Q0`
commutes with the rational projector. The first block's images have the
nonzero source determinant in the table. All coefficients of the first block
therefore vanish.

The remaining relation involves incoming images and closed products. At spin
five the fresh `1070*1070` augmented minor has determinant `255595` modulo
`1000003`; at the other spins the incoming source minors already have full
rank. All remaining coefficients therefore vanish. The number of these
independent rational cochains equals the complete character dimension at every
spin, so there are no omitted finite-colour cochains.

For the product rows, the archived kernel coefficients are residues, so their
integer lifts are explicitly projected over the rationals. The checked modular
raising equations mean the same projector is the identity on their reductions.
The rationally projected product minor thus reduces to precisely the fresh
minor used above. Its nonzero determinant proves rational independence without
assuming that an arbitrary modular kernel vector lifts unchanged.

In this basis the complete native `Q0` action is explicit: each vector in the
first block maps to the corresponding vector in the second block of the next
lower spin; every vector in the other blocks maps to zero. These are literal
`Q0` images, with no rescaling of `Q0`. All entries of this full differential
are therefore determined by the recipe construction and the exact identities.
The four spin-five product representatives exhaust the classical cohomology.

This uses the literal G2 Lie algebra in seven-dimensional matrices. All trace
and finite-colour identities hold in those matrices. Nonzero minors certify
independence in that quotient, and exact character saturation certifies full
coverage of the finite-colour invariant space.

## Computational method and reproducibility

The new evaluation reduction changes only which requested functionals are
computed. For each frozen frame the driver first reproduces the complete
original random letter matrices using the original seed, then retains just
the point indices touched by the minor's selected columns. It preserves the
original Grassmann component indexing and records both original and retained
indices in the receipt. No colour projector, cochain subspace, Cartan
restriction or Taylor truncation is introduced.

Scalar trace values are cached with a fixed per-frame memory budget. The
cache snapshots every value needed in the current request before evicting
entries; eviction can affect future reuse only. Every selected entry is
compared against the frozen certificate only **after** fresh reconstruction.
Completed batches are checkpointed, and a restart requires identical driver
and input hashes. Each spin runs in a fresh worker process.

The accelerated kernel evaluates the final letter of each necklace by direct
trace contraction. For an even final letter this sums `7*7=49` products instead
of forming all `7*7*7=343` products of the full matrix multiplication. Odd final
letters use the same contraction separately for each disjoint exterior split,
with the exact permutation sign. The prefix matrices are retained only when
another requested trace needs them. All matrix, exterior and final-trace sums
are bounded by `12*49*(1000003-1)^2 < 2^63`; the computation uses signed integer
arithmetic throughout. Systematic controls compare every coordinate against
NumPy in all 26 original frames, including every exterior degree from zero to
the frame's generator count. Source-entry equality is additionally checked on
every completed certificate row.

The final accelerated driver additionally keeps the literal matrix commutators
`Q0(psi_i)` and `Q0(f)` as single evaluator factors. The graded Leibniz rule
still visits every source-letter position, with the original preceding-fermion
sign. It therefore computes exactly the same `Q0` polynomial while avoiding
the expansion of each `Q0(f)` into six longer trace words. The four temporary
matrix slots are evaluator data, not new physical fields. Their matrices lie
in the same G2 Lie algebra, so graded trace rotation and reversal remain exact.

For every requested necklace, `trace_values_derived.cpp` caches the two matrix
halves and contracts their trace. Shared prefixes and shared suffixes can both
be reused. The cache is evaluated in point chunks selected from a 32 MiB
half-matrix budget. Grassmann components use all disjoint ordered partitions,
including their permutation signs. At most `binomial(12,6)=924` partitions
contribute, and the signed integer bound is

```text
49*924*(1000003-1)^2 = 45276181104181104 < 9223372036854775808 = 2^63.
```

The independent controls in
[`receipts/derived-backend-controls.json`](receipts/derived-backend-controls.json)
cover all 26 frames, 20,636 matrix/exterior coordinates, 402 graded trace
identities, and every one of the original 27 source probes and their 1,308
coordinates. The latter compare against the original fully expanded symbolic
`Q0` and NumPy matrix evaluator. The complete source run additionally checks
every selected entry against the frozen minors.

Interrupted NumPy prefixes and prefixes produced before the final-contraction
optimization retain their original code, backend and data hashes. The prior
C++ implementation is archived in `versions/cpp_full_multiply/`. The historical
receipt field `imported_numpy_prefix` records both types, with explicit
predecessor provenance. It never relabels an earlier row as newly computed by
a different backend. From-scratch reproduction requires no imported prefix.

Run from the repository root, with NumPy, SciPy and python-flint available:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/rebuild_g2_source_minors.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --output /tmp/g2-complete-reconstruction \
  --workers 2 --batch-size 4 --seconds-per-spin 7200

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/verify_g2_complete_certificate.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --reconstruction /tmp/g2-complete-reconstruction
```

The optional `--products-only` flag runs and stores the independent product
pass while the source pass is still running. It cannot emit a complete
certificate. The final pass authenticates those product outputs before use.

Generated matrices are reproducible working outputs; the committed receipts
record their exact SHA-256 digests and complete entry counts. The large frozen
input minors remain the comparison data in the original certificate directory.
This work does not claim a production search speedup or a new physical level.

For accelerated source reconstruction, build and test the independent kernel,
then use the accelerated driver in place of the NumPy source command:

```bash
g++ -O3 -std=c++17 -fPIC -shared \
  algorithms/algorithm_attack_20261204/trace_values_independent.cpp \
  -o /tmp/g2-independent-traces.so

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/verify_trace_backend.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --library /tmp/g2-independent-traces.so --out /tmp/g2-trace-controls.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/rebuild_g2_source_minors_cpp.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --output /tmp/g2-complete-reconstruction \
  --library /tmp/g2-independent-traces.so --controls /tmp/g2-trace-controls.json \
  --workers 3 --batch-size 1 --cache-mib 96 --seconds-per-spin 14400
```

The recommended final implementation uses literal derived factors and cached
trace halves. It preserves the same output layout and completion verifier:

```bash
g++ -O3 -std=c++17 -fPIC -shared \
  algorithms/algorithm_attack_20261204/trace_values_derived.cpp \
  -o /tmp/g2-derived-traces.so

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/verify_derived_backend.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --library /tmp/g2-derived-traces.so --out /tmp/g2-derived-controls.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/rebuild_g2_source_minors_derived.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --output /tmp/g2-complete-reconstruction \
  --library /tmp/g2-derived-traces.so --controls /tmp/g2-derived-controls.json \
  --workers 2 --batch-size 1 --cache-mib 64 --seconds-per-spin 14400

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/algorithm_attack_20261204/verify_g2_complete_certificate.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --reconstruction /tmp/g2-complete-reconstruction
```

### Disjoint row scheduling

The complete source construction can also be divided into explicit half-open
row intervals with `rebuild_g2_source_rows.py`. This scheduling variant uses
the same original Python projector, literal matrix commutators, independently
checked half-trace backend and selected evaluation columns. A range receipt
states its first row, exclusive stop row, every selected column, code and
input hashes, and the reconstructed array digest. It makes no complete-minor
claim by itself.

The range evaluator also bounds the dense monomial-by-coordinate array.
Each call contains at most 4096 monomials and at most 32 MiB of that dense
array. The evaluated chunks are added modulo 1000003. Linearity of native
polynomial evaluation makes their sum exactly the original full-row value;
each intermediate addition is below 2000006, so it introduces no integer
overflow. This changes allocation and scheduling, not the rational recipe
or any selected coordinate. Two explicit source-3 control rows, including
the expensive row 533, were checked in all 969 coordinates before scheduling
the remaining rows. The complete source run checks every further row.

`assemble_g2_source_rows.py` accepts authenticated completed prefixes and
completed interval receipts. For every spin it requires that the prefix and
intervals form a gap-free, nonoverlapping partition of all source rows. It
checks all input-array hashes, independently evaluated coordinates, supplemental
columns and full determinants before emitting `reconstruction.json`. Every
source row retains its original construction receipt and predecessor lineage.
The total must be exactly 9,653,904 primary source entries and 4,264
supplemental source entries. Parallel scheduling does not change the native
cochains, the rational projector or the mathematical certificate.

The interrupted whole-spin driver remains unchanged when this scheduling
variant is used. Its completed prefix is frozen after the workers exit.
Only the missing rows are assigned to range workers; the original numerical
minor remains solely a comparison target. Per-part wall times overlap, so
their sum is explicitly not reported as end-to-end wall time. No performance
milestone is claimed for this scheduling change.

`schedule_g2_rows.py` writes the explicit interval plan before starting any
worker. It interleaves spins to distribute the remaining work and stores
every interval's execution receipt. The separately written assembler checks
the resulting mathematical row coverage rather than trusting scheduler
completion metadata.

The assembler also checks the native charge and spin of every one of the
6688 source recipes and freshly computes the spin-10 character as zero.
The existing letter grades give `3*spin <= 2*theta_degree = 30`; equality
allows only five field strengths. Therefore no omitted cochain space lies
above spin 9. The integer G2 matrix construction is checked over the
rationals: stabilizer-constraint rank 7, dimension 14, fourteen exact
three-form identities and ninety-one exact bracket-closure identities.

### Reproduce the assembled workflow from scratch

No historical scratch arrays are required. The first prefix command below
creates **empty** prefixes: zero reconstructed entries are admitted. Every
source row is then generated by the bounded-memory range evaluator. Use
fresh output directories. This block can be run from the repository root
after installing the stated Python dependencies.
The [execution environment](receipts/environment.json) records the tested
Python, NumPy, SciPy, python-flint and C++ compiler versions and build flags.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

g++ -O3 -std=c++17 -fPIC -shared \
  algorithms/algorithm_attack_20261204/trace_values_derived.cpp \
  -o /tmp/g2-cold-derived-traces.so

python algorithms/algorithm_attack_20261204/verify_derived_backend.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --library /tmp/g2-cold-derived-traces.so \
  --out /tmp/g2-cold-derived-controls.json

python algorithms/algorithm_attack_20261204/prepare_g2_prefixes.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --output /tmp/g2-cold-prefixes

python algorithms/algorithm_attack_20261204/schedule_g2_rows.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --prefixes /tmp/g2-cold-prefixes \
  --output /tmp/g2-cold-ranges \
  --library /tmp/g2-cold-derived-traces.so \
  --controls /tmp/g2-cold-derived-controls.json \
  --workers 6 --rows 40 --cache-mib 64

python algorithms/algorithm_attack_20261204/assemble_g2_source_rows.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --prefixes /tmp/g2-cold-prefixes \
  --ranges /tmp/g2-cold-ranges \
  --output /tmp/g2-cold-complete \
  --controls /tmp/g2-cold-derived-controls.json

python algorithms/algorithm_attack_20261204/verify_g2_complete_certificate.py \
  --inputs algorithms/bmn_rank_certificates_20261117 \
  --reconstruction /tmp/g2-cold-complete
```

This cold replay reconstructs every source row. It then regenerates the
known-product arrays and checks all thirteen complete minors. The mathematical
array digests and determinants must agree with the published receipt; elapsed
times, compiler-binary digests, execution-partition receipts and corresponding
receipt-file digests can differ across machines and schedules. A lower worker
count changes only scheduling.

### Execution history and source authentication

The [attempt log](receipts/attempts.json) records the discarded initial cache
prototype, the retained corrected NumPy and C++ prefixes, the observed
`BrokenProcessPool` termination of a later worker, and the deliberate switch
from whole-spin jobs to disjoint bounded-memory intervals. The cause of the
abrupt worker termination was not exposed; no unverified row from a failed
or interrupted computation is admitted. The initial prototype's cache error
was identified before acceptance and all its rows were discarded.
The separate `projection_with_witness.cpp` and `checked_projection.py`
experiment is retained as exploratory code; it was not used for any accepted
source row. All accepted projectors use the original Python prescription.

Every retained prefix has its original driver digest, completed-row digest,
full-array digest and nested predecessor receipt. Every interval has its
explicit row bounds, all selected columns, native-input and backend hashes,
and an independently checked array digest. The assembler requires that these
pieces cover each source row exactly once. The native source and frozen
payload file hashes are listed in [the input inventory](receipts/native-inputs.json).
The downloaded native source manifest was locally serialized with different
JSON formatting. Its sixty path/hash pairs are identical to the pinned public
manifest; both serialization hashes are recorded in that inventory. The
payload hash manifest is byte-identical to the public file. No native source
file was changed by this serialization step.
The large rebuilt arrays are reproducible working files; their contents are
bound by the published receipts rather than duplicated in this package.
