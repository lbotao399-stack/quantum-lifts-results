# Exact orthogonal first-image rules and an autonomous SO11 chain

This package contains a new cohomological support rule, its uniform proof,
and a constructive native SO11 third-differential solver. The source template
and native quantum kernel were already public. No new primitive-family,
physical anomalous-dimension, or positive N4 `d2`/`d4` claim is made.
The numerical research score is maintained only in the
[active unified ledger](../../research-roadmap/unified/README.md).

## D03/D05: the exact rule and its domain

Use the original source notation: `N` is the defining dimension of `SO(N)`,
`p` its glueball-grading parameter, `r` the **scalar-marker determinant
order**, and `S=Tr_N(lambda_plus lambda_minus)`. Here `r` is not a spectral
sequence page. All source, trace, jet and kernel normalizations are unchanged.

For odd `r` and `p>=r+3`, the coefficient of

\[
S^{p-r+1}\prod_{i=1}^{3}
\left[\operatorname{Tr}_N((\phi^i)^2)\right]^{(r-1)/2}
\]

in the first differential of the prescribed original source is exactly

\[
\frac{3\,2^{p-r-4}}{(p-r-3)!}
\frac{r!(r+2)!}{6((r-1)/2)!8^{(r-1)/2}}
(2N-3p-3r-1).
\]

The decisive step is a complete finite-relation exclusion: every relation
at the first target weight would require `N<=p+2r`. Therefore the entire
target specialization is injective for `N>=p+2r+1`, and a nonzero displayed
coordinate is a nonzero **complete cohomology class**. This proves first-order
obstruction throughout both unbounded domains:

- `N=p+2r+1`, `p>=r+3`, every odd `r`;
- `N=p+2r+2`, `p>=r+4`, every odd `r`.

The complete nonconstant `r=3` rule extends to `p>=6` at `N=p+7` or `N=p+8`:
the first image is nonzero except at `p=6,N=14`, where **all 257 coordinates
vanish**. This is the support of the specified image family, not the rank of
the entire differential or a classification of all classes in each sector.
See the [uniform proof](UNBOUNDED_SUPPORT_PROOF.md),
[derivation and scope](DERIVATION.md), and
[independent decisive review](INDEPENDENT_PHYSICS_REVIEW.md).

The [training certificate](r3-training-cohomology-certificate.json) contains
twelve complete outcomes across four actual gauge algebra ranks and six
levels. Its coordinate extraction is retained
[term by term](r3-training-coordinate-results.json):

| `p` | Level `6p` | First group; algebra rank | Coordinate | Second group; algebra rank | Coordinate |
|---:|---:|---|---:|---|---:|
| 6 | 36 | SO(13); 6 | -45 | SO(14); 7 | 0, complete image zero |
| 7 | 42 | SO(14); 7 | -135 | SO(15); 7 | -45 |
| 8 | 48 | SO(15); 7 | -180 | SO(16); 8 | -90 |
| 9 | 54 | SO(16); 8 | -150 | SO(17); 8 | -90 |
| 10 | 60 | SO(17); 8 | -90 | SO(18); 9 | -60 |
| 11 | 66 | SO(18); 9 | -42 | SO(19); 9 | -30 |

These are training data. The separately sealed twelve-case registration
concerned selected-coordinate predictions across `r=3,5,7`; it is not
retroactively a complete held-out success, and no F-D04 credit is requested.

## B03: constructive SO11 third-differential certificate

The common entry point takes `SO11`, target charges `[6,6,0,0,0]`, and
`third_differential`. It derives the ancestor charges and generates the
first admissible Pfaffian path stratum. Its 1000 scalar-marker monomials
give raising rank 999; the determinant cube is the resulting kernel,
not a supplied source vector.

The solver generates the lower duals, constructs the first image, solves
all 56 finite correction recipes, and certifies the complete 29-dimensional
ordered lower-relation space. The coefficients `135,-90,-90` and their
row indices are outputs of an exact solve. The complete calculation gives

\[
-17280+25920=8640,\qquad d_3[O_0]=8640[S^6]\ne0.
\]

The short first-image reconstruction is checked by a **fresh direct**
enumeration of all 1972 ordered target words and 181596 inverse parents.
Every one of the 257 coordinates agrees. No covariance of the chosen
canonical-word homotopy is assumed.

The initial canonical-word chain is not assumed literally singlet.
The final output applies the explicit finite flavour/dotted Casimir
projector to **all four chain coefficients**. Its complete partition
inventory, native generator action and finite operator DAG are executable.
The projection fixes the relation derivative and `S^6`, so it preserves the
coefficient 8640. This is a specified change of representatives; equality
of the projected and unprojected leading cohomology classes is not asserted.
The support theorem above continues to concern its prescribed unprojected
source. See [the complete chain proof](SO11_COMPLETE_CHAIN.md) and
[the projected-chain prescription](SINGLET_CHAIN_PROJECTION.md).

| Complete evidence | Receipt |
|---|---|
| Direct first images at SO11 and SO14, all coordinates and parents | [full-first-direct.json](full-first-direct.json) |
| Every block sum, gap-free coverage and whole-vector comparison | [full-first-comparison-receipt.json](full-first-comparison-receipt.json) |
| Fresh lower duals and complete raw third pairings | [native-third-images.json](native-third-images.json) |
| Generated finite correction and all homogeneous lower relations | [native-finite-correction.json](native-finite-correction.json) |
| Explicit finite whole-chain projection and native controls | [singlet-chain-projection-receipt.json](singlet-chain-projection-receipt.json) |

The common-CLI construction and its supplemental direct verification have
distinct run versions and receipts. They are not presented as a single
measured final-version performance run. No speedup benchmark is inferred.

## SO14 and the unresolved questions

The same corner source at SO14 has a nonzero classical class, zero complete
first image, zero entire second-obstruction target quotient, and zero third
pairing. The complete terminal homotopy gives an **exact formal closed
continuation**. The [certificate](so14-formal-closed-lift.json) and
[all terminal columns](so14-terminal-map.json) retain the construction.

This does not exclude incoming differentials or `hbar`-torsion from
jet-excess-two source spaces. A nonzero permanent quantum class, physical
all-order protection, and proper-product independence remain unproved.
At the registered corners `r=5,p=8,N=20` and `r=7,p=10,N=26`, only the selected
coordinate is known to vanish; their complete first images remain unresolved.

## Reproduce

Run from the repository root in an environment with `python-flint`, NumPy
and SciPy. The native runtime remains the pinned public implementation:

```bash
export N4_TRACE_RUNTIME="$PWD/algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"

python algorithms/reusable_solver_20261204/solve.py \
  --group SO11 --charges '[6,6,0,0,0]' \
  --output third_differential --sources "$PWD" \
  --work /tmp/quantum-lifts-so11-fresh
```

The work directory must be new or empty. The final entry point includes
direct first-image verification and the explicit projected-chain output.
The decisive modules can also be run separately:

```bash
python algorithms/orthogonal_extremal_first_20261203/full_first_native.py \
  --drivers algorithms/orthogonal_extremal_first_20261203/native_inputs \
  --colours 11 14 --workers 2 --out /tmp/orthogonal-full-first.json

python algorithms/orthogonal_extremal_first_20261203/singlet_chain_projection.py \
  --drivers algorithms/orthogonal_extremal_first_20261203/native_inputs \
  --out /tmp/orthogonal-singlet-projection.json

python algorithms/orthogonal_extremal_first_20261203/mixed_polynomial_identity.py \
  --out /tmp/orthogonal-uniform-mixed.json

python algorithms/orthogonal_extremal_first_20261203/uniform_r3_review.py \
  --out /tmp/orthogonal-uniform-r3.json
```

The 33 vendored mathematical modules and 39 imported runtime modules are
authenticated in [NATIVE_SOURCE_MANIFEST.json](NATIVE_SOURCE_MANIFEST.json)
and [RUNTIME_SOURCE_MANIFEST.json](RUNTIME_SOURCE_MANIFEST.json), respectively,
against public commit `a90728a6ca04d74f5475adae4bf37c8d94f34ac0`.
Archived result vectors, correction recipes selected by their answers,
duals and ranks are not solver inputs.

## Registration and experiment history

The original [registration](registration.json) remains byte-for-byte unchanged:
SHA256 `2d2f79150e5d3fc5a5d9e65b091e2672ec050727a5ee93feb1ce2c4b1f3201ac`.
Its remote seal precedes the new-case calculations at commit
`ae0b6e5dad68d84df171d93af43ca415e302dba2`.
All twelve original selected-coordinate outcomes remain in
[prospective-coordinate-results.json](prospective-coordinate-results.json).
[EXPERIMENT_LOG.json](EXPERIMENT_LOG.json) retains interrupted optimization
runs, the covariance omission identified in review and its direct resolution,
the withdrawn protection wording, and the explicit whole-chain projection.
