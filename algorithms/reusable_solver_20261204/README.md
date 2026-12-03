# One native group/charge/output solver

This package implements the three tasks already fixed by the unified **F-B03**
test. The registration is inherited from the immutable
[merged protocol](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ae0b6e5dad68d84df171d93af43ca415e302dba2/research-roadmap/unified/milestones.json),
published before these autonomous runs. [REGISTER.json](REGISTER.json) records
that provenance and makes the exact input contract explicit; its own creation
date is not presented as a new prospective trial.

The entry point accepts the gauge group, the existing five native charges in
dotted-first order, the requested output and an empty work directory. It creates
the required source, finite spaces, maps, quotient, corrections and certificates.
Only mathematical formulas and versioned source code are supplied. No saved
answer vector, kernel, rank, dual or proper-product recipe is an input.

| Input | Complete requested output | Exact result |
|---|---|---|
| `SU3`, `[4,4,3,0,0]`, `primitive_generator` | Full classical block at lengths 6,7,8; complete proper-product quotient; explicit generator and full dual | `1896 - 825 - 1037 = 34`, `34 - 33 = 1` |
| `Sp3`, `[3,3,5,0,0]`, `fortuitous_quotient` | Full finite classical block at lengths 8,9,10; complete fortuitous quotient; explicit representative and exact detector | `2689 - 1607 - 1081 = 1`, `1198 - 1081 - 116 = 1` |
| `SO11`, `[6,6,0,0,0]`, `third_differential` | Construct the source, solve all finite corrections, certify every lower-page target ambiguity and the third differential | `-17280 + 25920 = 8640`, in the original native convention |

The SU3 task uses the complete scalar highest weight `(3,0,0)`, dotted spin zero
and odd charge conjugation, as in the registered j=30 generator sector. The Sp3
task uses its complete native highest-weight block. The SO11 task requests the
scalar/flavour singlet mapping to the sixth glueball target; its source charge
`[3,3,3,3,3]` and length 14 are derived from the target and page. These are the
fixed panel tasks, not a claim that every arbitrary input is supported.

## SU3: reconstruct the proper quotient as well as the class

The native source builder regenerates the stable bases, all finite frames, every
map, all 3,095 source and 5,021 target finite-colour relations, and the full dual.
The independent verifier expands the 12,224-term representative and checks its
entire 1,588-coordinate target over exact integers. The dual annihilates every
incoming column and every proper product and pairs to one with the class.

`proper_factors.py` closes a previously inherited input dependency. It enumerates
56 potential native-parity factor pairs and 112 factor sectors from the charges,
generates 114 complete native maps and 192,519 minor entries, and compares exact
character upper bounds with independent closed-product lower bounds. A Cartan
evaluation is used only as an independence witness for genuine native closed
products; it never substitutes for the full cochain space.

`parity_channels.py` separately enumerates all 65 raw nonzero charge pairs and
both charge-conjugation assignments. Of the 130 assignments, 104 have a factor
with zero complete cohomology upper bound. All 26 surviving assignments are
covered by the factor classification. Every proper partition of source length
seven has a factor of length two or three because one-letter adjoint traces
vanish; equal dotted spins are necessary for a singlet. This exhausts proper
products without importing the answer.

`proper_products.py` constructs the actual products, solves their dotted-raising
equations and checks native closure. The weight-space difference is
`176 - 143 = 33`. The exact Cartan rank selects 33 independent representatives.
The complete finite quotient then gives

```text
classical cohomology:       1896 - 825 - 1037 = 34
proper-product quotient:   34 - 33 = 1
relation quotient:         2311 - 2310 = 1
```

The published cold SU3 receipt predates insertion of the inexpensive parity
audit into the coordinator. The parity audit was executed separately against
that run's fresh factor outputs; its complete receipt is retained unchanged.
The current coordinator runs it immediately after factor construction. This
ordering change does not alter any scientific source, map or extracted vector.
No claim is made that the final coordinator bytes produced an earlier receipt.

The inherited exact verifier labels its input as an archived certificate and
reports `source_rebuilt: false`: that flag describes that verifier's operation.
The preceding construction stages in `su3-task.json` generated the directory
it verified. Their hashes and commands establish fresh source reconstruction.

## Sp3: construct the full fortuitous quotient

The independent [Sp3 implementation](../autonomous_sp3_20261204/README.md)
generates every formal and finite cochain from the native charges. It reconstructs
all 181 source relations, solves for the representative and detector, and proves
exact zero identities with bounded CRT reconstruction. The separate verifier
reimplements the differential and matrix/exterior evaluation: it checks all 6,949
native differential/nilpotence rows and all 1,281 target coordinates.

```text
stable cohomology:          2870 - 1672 - 1198 = 0
finite cohomology:          2689 - 1607 - 1081 = 1
fortuitous quotient:        1198 - 1081 - 116 = 1
detector pairing:           1
```

The representative has 819 basis coefficients and 4,264 trace coefficients. A
comparison to the earlier published representative occurs only after autonomous
construction and verification. All 4,264 coefficients agree exactly in the
existing normalization. This is reconstruction of the known sector, not an
additional primitive family.

## SO11: construct and correct a source

The [orthogonal implementation](../orthogonal_extremal_first_20261203/README.md)
derives the first polarized-Pfaffian path stratum from the target charges, then
solves the full 1,000-monomial flavour-raising problem. Its rank 999 and
one-dimensional kernel are outputs. The source determinant coefficients are
generated by this kernel computation, not supplied as a candidate vector.

The native contraction is computed before finite correction. All finite path
recipes, their complete relation span and homogeneous freedoms are generated.
The full first-image verification covers every one of the 257 target coordinates;
the ten-probe reconstruction is retained as an independently compared method,
not used as an unsupported omission theorem. The terminal homotopy check covers
every allowed word. The higher bare-kernel vanishing argument applies only to
the explicitly declared one-second-jet chain.

The canonical-word reversal primitive is not assumed to be flavour/dotted
equivariant. The final output applies the explicit finite
[whole-chain singlet projector](../orthogonal_extremal_first_20261203/SINGLET_CHAIN_PROJECTION.md)
to all four generated coefficients. Its complete partition inventory covers
every allowed representation, its native action is executable, it commutes with
the differential, and it fixes `S^6`. This specifies a concrete representative
change while preserving the target coefficient 8640. Equality to the unprojected
leading cohomology class is not asserted.

The published [raw construction receipt](receipts/so11-raw-construction.json)
predates the exhaustive first-image check and this projection. Its early
singlet metadata was an unsupported inference from the source relation and is
explicitly corrected in the
[final construction receipt](receipts/so11-construction.json). The final receipt
combines the original five successful construction stages with the separately
completed direct check and explicit projection. Their actual versions and times
are retained. The current coordinator requires both supplementary stages in
every fresh run.

The required positive result is one constructive nonzero third differential
with the complete lower-page target quotient. It does not classify all source
classes at that ancestor charge. The physical comparison to undeformed N4 SYM
is stated separately from the native page-order certificate.

## Complete acceptance bundle

[complete-panel.json](receipts/complete-panel.json) binds all three completed
tasks, the exact supplementary checks, the source versions and the independent
reviews. Recheck the assembled bundle with:

```sh
python3 algorithms/reusable_solver_20261204/verify_panel.py
```

The [panel review](INDEPENDENT_PANEL_REVIEW.md) identifies each decisive
independent operation and its scope. This assembly check verifies the recorded
mathematical results and provenance; it does not claim to be another native
differential implementation.

## Run

Use the repository's Python/NumPy/SciPy, `python-flint==0.9.0`, C++17 compiler and
native runtime dependencies. Set BLAS to one thread. Missing SU3 formula sources
are downloaded only from the fixed public commit in
[SU3_FACTOR_SOURCE_MANIFEST.json](SU3_FACTOR_SOURCE_MANIFEST.json) and hash-checked.
Sp3 has its own pinned source-only bootstrap. SO11 uses the bundled public
mathematical source files and the repository native trace runtime.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B \
  algorithms/reusable_solver_20261204/solve.py \
  --group SU3 --charges '[4,4,3,0,0]' --output primitive_generator \
  --work /tmp/native-su3

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B \
  algorithms/reusable_solver_20261204/solve.py \
  --group Sp3 --charges '[3,3,5,0,0]' --output fortuitous_quotient \
  --work /tmp/native-sp3

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B \
  algorithms/reusable_solver_20261204/solve.py \
  --group SO11 --charges '[6,6,0,0,0]' --output third_differential \
  --sources . --work /tmp/native-so11
```

Each work directory must be empty. The published receipts preserve the actual
stage versions, source hashes and execution metadata. The existing result values
in old verification assertions serve as post-computation controls, not inputs
to a source, rank, kernel or dual solve. Exact native normalization is retained.

This package claims only F-B03's complete reusable solver. Its single cold runs
do not establish a fixed-panel performance gain, a Pro-budget result, a frontier
extension, a new fortuitous family, or a positive d2/d4 lift.
