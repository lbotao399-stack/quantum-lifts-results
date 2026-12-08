# Independent integration review of L-C04 and L-C05

**Scientific decision: accept both gates on their unchanged tests.** The reviewed
branch is `5d25d68cb6f429dbe7dd91bab70d427ce432848e`. This review neither changes
the score nor adds a scientific claim. The existing public verification job has
a separate publication-inventory failure, identified below.

The review reads only public source and certificates. All original proof
programs, scientific data, archived hashes and timing packets remain unchanged.
The new files are confined to this review directory.

## L-C04: complete native F4 source and action

The character dimensions, native basis witnesses, complete action formulas and
rational cohomology argument are in
[SOURCE.md](../f4_exterior_covariants_20261205/SOURCE.md),
[MIDDLE.md](../f4_third_jet_injection_20261205/MIDDLE.md),
[RIGHT_INVERSE.md](../f4_terminal_saturation_20261205/RIGHT_INVERSE.md) and
[RATIONAL.md](../f4_exterior_covariants_20261205/RATIONAL.md).

| Native predecessor family | Complete dimension |
|---|---:|
| third-3332 | 234 |
| third-4331 | 670 |
| 3322-sym | 714 |
| 4222-alt | 858 |
| 433-sym | 604 |
| 442-alt | 749 |
| 3331-alt | 649 |
| 3331-sym | 656 |
| 4321-alt | 2417 |
| 4321-sym | 2456 |
| **Total** | **10007** |

The two middle banks have dimensions 1851 and 1869. Their common frame is
injective; the full predecessor frame has order 10007 and determinant
558 modulo 1009. Nonzero native minors attain the independently computed
character dimensions. The classical action is defined on every native recipe
by its original commutator substitution and derivation signs. The identity
that two successive classical actions vanish follows from the Jacobi identity
and odd-jet antisymmetry. A single numerical evaluation is not used as a
polynomial identity test.

The outgoing rank is exactly 703: the 703 explicit terminal primitives give
the lower bound, and the nonzero Cartan functional gives the upper bound in
the 704-dimensional terminal space. The incoming minor has order 3016 and
determinant 207 modulo 1009. The complete rational functional annihilates all
10007 predecessor images and takes value 243/2 on the original closed
87-term product. Consequently,

\[
3016\leq\operatorname{rank}_{\mathbb Q}Q_{0,\mathrm{in}}
\leq3720-703-1=3016,
\qquad3720-703-3016=1.
\]

These statements address the complete incoming and outgoing maps, including
all source families. The complete matrix-action formulas and injective frames
meet the gate's oracle alternative.

### Fresh decisive arithmetic

`review_rational.py --replay-product` passed. It recomputed the literal original
product, its closure and all 1851 product evaluations. It paired every stored
integer incoming row with the exact functional: 15,180,051 integer entries on
8201 rows, plus 1806 rows that vanish by their exact native flavour coupling.
The resulting value was exactly **243/2**, and all **10007** predecessor
pairings were zero. The 1851-square middle determinant was recomputed modulo
1009 and equals 756.

`homogeneous.py` freshly solved for every one of the 6991 free predecessor
directions and checked its full 3720-coordinate image. All **26,006,520**
residual entries were zero. Its 21,084,856 coefficient entries reproduced the
published digest, and its native minor was 207.

`review_receipts.py` and `review_integral.py` passed. They authenticated the
published independent native reconstruction coverage: 3,426,201 first-bank
middle entries; 15,180,051 first-bank predecessor entries; 4,179,084
second-bank middle entries; and 19,350,344 nonzero-coupling second-bank
predecessor entries. The remaining 1353 predecessor rows vanish identically
in that second bank. These two commands authenticate the earlier full native
reconstruction receipts; this review does **not** claim to have regenerated all
those native tables again.

## L-C05: complete streamed solution families

### F4, over the rationals

The reviewed algorithm uses all 10007 original variables. Selecting 3016
independent image evaluations and the same number of predecessor pivots
provides an exact rational solve for arbitrary values of the other 6991
coordinates. The full incoming rank proves that this describes the entire
homogeneous family.

The fresh run rebuilt the image frame from both complete integral banks:
1845 first-bank evaluations and 1171 second-bank evaluations; its determinant
was 121 modulo 1009. It then accumulated all 6991 prescribed free coefficients
and solved all 3016 rational pivot equations. Every one of the resulting
10007 coefficients was nonzero, with a 2090-bit common denominator. Independent
direct contraction gave zero on all 1851 first-bank evaluations, all 2236
second-bank evaluations, and all 3720 original modular coordinates.
[Fresh direct receipt](f4-fresh-fibre.json)

The original closed-product decomposition also replayed successfully: product
coefficient 1, closed, not a boundary, zero residual on both complete integral
frames, and all 6991 free predecessor coordinates retained. The decompressed
result was byte-for-byte identical to the original published decomposition.

The unchanged cost verifier passed after the review. It authenticates the
historical 106 successful serial stages, 16 additional independent passes and
one failed attempt. The charged CPU time is **29625.73 seconds**; maximum
individual process resident memory is **1627586560 bytes**. These are the
published measured construction-and-verification costs, not a new benchmark.
[Cost verification](f4-costs.json)

### SU(3), at the original prime 1000033

The full production system retains 28311 first-correction and 49328
second-correction variables:

\[
28311+49328=77639,\qquad
18003+32144=50147,\qquad
77639-50147=27492.
\]

The original rational rank proof and native recipes are discussed in
[the coupled solver](../su3_coupled_rank_20261205/README.md). The explicit
complete production solve audited here is over the field with 1000033
elements; it is not represented as a fresh reconstruction of every rational
correction coefficient.

The implementation has two separate elimination paths. `stream_elimination.py`
discovers the pivot variables without a supplied rank. `native_stages.py`
also recovers the original pivot convention from a newly selected native
evaluation minor and checks every omitted evaluation and column. Its
backward substitution accepts arbitrary values on all 27492 free variables.
The original-coordinate checker reads all source rows, not just pivot rows.
Restart checkpoints authenticate the normalized arrays against their frozen
original digests.

The new [50-stage audit](audit_su3_50.py) independently reads the original
archives at `c778cd7c3ceb72ad8082d791b2aee5f0df082164`. It checks every stage in
both published elimination receipts, both normalized-array digests per stage,
all 50147 distinct native pivots, both complete original free-coordinate lists,
and the original particular-solution digest. It checks all 378 source/target
incidences, 1,739,328,032 original matrix entries and 100307 evaluations in the
coverage inventory. The product of the native stage minors is 926115 modulo
1000033. The separate source-amplitude minor is 179826 modulo 1000033.
[Complete audit receipt](su3-50-stage-audit.json)

The archived complete direct check has 401228 zero residuals. Each elimination
path has 4,889,240,847 reduced-entry checks. This review authenticates their
complete receipts and source logic; it does **not** rerun the two entire
eliminations or regenerate the 378 action matrices.

The original rank-profile replay and unchanged native-cost verifier both
passed. The latter covers all 50 targets and 123 measured invocations,
including construction, restarts, failures, both eliminations, direct residuals
and dual certificates: **122733.06 CPU seconds**, with maximum individual
process resident memory **7782006784 bytes**.
[Cost verification](su3-costs.json)

## Exact gzip compatibility adapter

On the current Python 3.12 runtime, the original writer emits gzip OS byte 3.
The frozen archive uses 255. The other header bytes, entire deflate stream,
trailer and decompressed JSON are identical. The mathematics therefore
replays, while a compressed-byte comparison fails.

The new [adapter](normalize_fibre_gzip.py) is restricted to the published
all-free example. It checks the original writer hash, zero modification time,
expected header, complete plaintext and complete archived deflate stream;
then it changes only byte 9 and updates the fresh solve receipt's compressed
file digest. It requires exact equality to the existing archived compressed
SHA-256. It never edits the original writer, archived certificate, historical
timing packet, or any frozen pin.

The adapter was applied to the already computed original solution, followed
by the original direct checker. The resulting `f4-fresh-fibre.json` equals the
published `data/integral/review-fibre.json` exactly. No numerical solve was
repeated for this compatibility repair. [Header and payload receipt](gzip-portability.json)

Run the existing frame, solve, direct and decomposition stages as follows from
the repository root. `work` must be an absolute writable directory.

```sh
python -B algorithms/f4_exterior_covariants_20261205/integral_solutions.py frame \
  --second algorithms/f4_exterior_covariants_20261205/data/integral --points 43 \
  --out "$work/frame"
python -B algorithms/f4_exterior_covariants_20261205/solve_fibre.py \
  --frame "$work/frame" --free algorithms/f4_exterior_covariants_20261205/data/integral/all-free.json \
  --out "$work/solved"
python -B algorithms/pr8_c04_c05_audit_20261208/normalize_fibre_gzip.py --solved "$work/solved"
python -B algorithms/f4_exterior_covariants_20261205/check_fibre.py \
  --free algorithms/f4_exterior_covariants_20261205/data/integral/all-free.json \
  --solved "$work/solved" --second algorithms/f4_exterior_covariants_20261205/data/integral \
  --second-record algorithms/f4_exterior_covariants_20261205/data/integral/transport-4332.json \
  --write "$work/direct.json"
cmp "$work/direct.json" algorithms/f4_exterior_covariants_20261205/data/integral/review-fibre.json
python -B algorithms/f4_exterior_covariants_20261205/middle_coordinates.py decompose \
  --frame "$work/frame" --middle algorithms/f4_exterior_covariants_20261205/data/integral/product-coordinates.json.gz \
  --out "$work/product-decomposition.json.gz"
```

The four scientific commands above are the existing `frame`, `solve`, `direct`
and `closed-middle` stages of `replay_fibre.py`; the only added operation is the
explicit header adapter between the solve and direct check. For a whole native
regeneration on a runtime emitting OS byte 3, invoke the listed stages with
the adapter before the final byte-comparison gate. The original single-command
full replay remains unchanged and requires a runtime producing the frozen
canonical gzip header. The adapter makes no new performance claim.

## Separate publication failure

The frozen 62-file public manifest at
`52a3cf5abfe0decd9d88fd12784b05582e18f82a` authenticates exactly. At the reviewed
head there are **24 additional tracked public files** and **four changed
original files**. A complete checkout therefore fails the old exact allowlist
before it reaches the four stale hashes. The changed files are
`D04_STATUS.md`, `seventh_minimal_scalar.py`, `seventh_mixed_dual.py` and
`seventh_mixed_square.py`.

[publication-drift.json](publication-drift.json) records every frozen/current
hash, byte count and source revision commit. The 100 original public-input
pins and the frozen manifest remain unchanged. This is a release inventory
repair, separate from the scientific L-C04/L-C05 decisions. A versioned
supplement can authenticate the additions and revisions while preserving the
original release pins. No blind manifest rewrite was performed.

The review's standalone inventory checks replay with:

```sh
python -B algorithms/pr8_c04_c05_audit_20261208/audit_su3_50.py
python -B algorithms/pr8_c04_c05_audit_20261208/audit_publication.py
python -B algorithms/f4_exterior_covariants_20261205/resource_costs.py verify \
  algorithms/f4_exterior_covariants_20261205/data/integral/resource-costs.json.gz
```
