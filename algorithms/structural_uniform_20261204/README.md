# A uniform orthogonal third differential and an asymptotic algorithmic improvement

## Exact result

In the unchanged native trace, source and supercharge conventions, for every
integer `p>=6` in `SO(p+5)`,

\[
d_3[O_0]
=\frac{720\,2^{p-6}}{(p-6)!}(p-2)(p^2-7p+9)[S^p]\ne0.
\]

Here `S=Tr_N(lambda_+ lambda_-)`, and `O0` is the existing determinant-cube
Pfaffian source, with its original six single ghost markers and `p-6`
unmarked mixed double paths. Its dotted-first native weight is
`(p-3,p-3;3,3,3)`, its length is `2p+2`, and its level is `j=6p`.
The result includes the complete earlier incoming-target quotient and all
homogeneous continuation freedom. It is a formal native page-three result.

The proof is [UNIFORM_PROOF.md](UNIFORM_PROOF.md), with the complete incidence
and degree argument in [DUAL_PROOF.md](DUAL_PROOF.md). The construction and
full verifier are the unchanged frozen
[structural implementation](../structural_reduction_20261204/README.md).

## What is proved uniformly

The complete finite-relation presentation has 56 rows and 257 ordered
coordinates. All 14,392 coordinate identities and all 56 second-adjoint
pairings are checked symbolically over `Q[p]`. Three rows have determinant
`3(p-5)` on three specified coordinates, proving that the full row rank is
three at every integer `p>=6`. The two complete entering-adjoint banks have
39 and 1,362 columns; every identity is checked over `Q[N]` without
interpolation.

The source's literal spectator extraction gives a proved finite degree
bound. Eight prospectively registered exact native constructions then
certify the entire 257-coordinate first continuation and the third pairing
as polynomial identities. The original source coefficient is never
rescaled. Bookkeeping factors used in the proof are removed in the displayed
result. In particular,

\[
p^2-7p+9=(p-6)(p-1)+3\ge3
\]

proves its nonvanishing throughout the declared family.

| p | Group | j | Exact coefficient of the original `S^p` | Native execution |
|---:|---|---:|---:|---|
| 6 | SO(11) | 36 | 8640 | Full independent verification |
| 7 | SO(12) | 42 | 64800 | Complete exact construction |
| 8 | SO(13) | 48 | 146880 | Complete exact construction |
| 9 | SO(14) | 54 | 181440 | Full independent verification |
| 10 | SO(15) | 60 | 149760 | Full independent verification |
| 11 | SO(16) | 66 | 91584 | Complete exact construction |
| 12 | SO(17) | 72 | 44160 | Complete exact construction |
| 13 | SO(18) | 78 | 122496/7 | Complete exact construction |

The complete runs at p6, p9 and p10 each rejected all seven deliberately
corrupted certificates. Their complete process-tree CPU receipts are
respectively `1157.338607`, `2005.910248`, and `2245.676943` seconds. These
are execution receipts, not a measured tenfold-speedup comparison.

## Asymptotic work comparison

The fixed complete reference enumerates at least `2^p` distinct partition
iterations. The implemented reduction bounds the active native cores
independently of p, retains the entire finite relation quotient, and
computes the remaining pure spectators exactly. Including coefficient bit
lengths, rational arithmetic and complete independent verification, its
proved bit-work upper bound is `2^8192*(p+1)^24`. Hence

\[
\lim_{p\to\infty}\frac{2^{8192}(p+1)^{24}}{2^p}=0.
\]

The common output is an executable native source/correction DAG, complete
quotient coordinates, adjoints and exact page coefficient. Fully expanding
every coefficient of the source polynomial is not the output contract of
either complete implementation. See the frozen
[reference audit](../structural_reduction_20261204/REFERENCE_AUDIT.md) and
[bit-work proof](../structural_reduction_20261204/BIT_COMPLEXITY.md).

This packet supplies F-B08's unbounded-family condition, its fixed panel
member and both predeclared harder tasks. The scoring ledger records the
independent scientific acceptance separately. It adds no claim of a new
primitive family, a positive d2/d4, a complete charge census or a physical
energy coefficient.

## Prospective records and exact artifacts

The full implementation was sealed in commit
`15f62741672b2c62d20fa307c99b9749d9c0502e` before the two harder calculations.
The p6--p13 identity grid and its degree-bound acceptance rule were committed
in `c29c78dfa0dcb580f7572b0162c7ca2e2578fb83` before the new grid calculations.
The implementation's 23 source files and six proof files stayed unchanged
through every full run. This supplement is a separate proof and verifier.

- [Exact uniform certificate](uniform-certificate.json).
- [All symbolic finite rows and pairings](symbolic-relations.json).
- [All symbolic entering adjoints](symbolic-dual.json).
- [Full p6/p9/p10 certificates and construction grid](../structural_reduction_20261204/certificates/).
- [Independent finite-ideal review](../../research-roadmap/unified/reviews/2026-12-04-structural-sft-review.md).
- [Independent literal coefficient review](../../research-roadmap/unified/reviews/2026-12-04-normalized-coefficients-review.md).

The construction-grid archive was made before the final p9/p10 independent
verifications completed, and retains that timestamped status. Their separate
complete archives and execution receipts supersede that pending condition.
Earlier failed implementation attempts remain in the frozen package; the
local polynomial-constructor type error is preserved in
`development-string-coefficient.log`.

## Reproduce

Use the repository's public Python dependencies, including python-flint,
NumPy and SymPy, and a C++17 compiler for the native backend. The light replay
authenticates all four published archives, restores their exact data, and
rechecks every uniform polynomial identity:

```bash
python -B algorithms/structural_uniform_20261204/restore_certificates.py
python -B algorithms/structural_uniform_20261204/check_uniform.py --out /tmp/uniform-replay.json
```

To regenerate the symbolic objects instead of replaying them, execute
`symbolic_dual.py`, `build_relations.py`, then `check_uniform.py` in this
directory. Their exported receipts include timings; a fresh successful run
therefore has a different file hash even when all mathematical entries
are identical.

To regenerate each entire registered task from native definitions, use a
new empty work directory and the published implementation seal:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B algorithms/structural_reduction_20261204/run.py \
  --power 9 --work /tmp/structural-p9-fresh \
  --implementation-registration algorithms/structural_reduction_20261204/IMPLEMENTATION_SEAL_20261204.json
```

Repeat with powers 6 and 10 for the other two complete tasks. The run
includes native construction, complete independent verification and the
seven corruption controls. No previously computed source/correction answer
is imported by that full run.
