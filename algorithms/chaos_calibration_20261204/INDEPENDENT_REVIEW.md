# Independent scientific review: L-G02

**Decision: accepted under the unchanged L-G02 test.** This accepts the
registered reference calibration and protected physical control, not a
one-sixteenth-BPS target spectrum or any physical-chaos conclusion.

The executed registration is
`d3ebe5f92d9f894bef66c04be552cb4787c9cba7`. Its predecessor registration was
not executed. The only pre-run amendment added durable attempted/completed
records and failure handling; seeds, mathematics, thresholds and resources
did not change. The reviewed result SHA256 is
`65ebaf5ec977853c5e1dace3cb2669bda2e11f562eb0a650857d5eb7347aef6d`.

| Unchanged condition | Independently checked evidence |
|---|---|
| Resolve continuous, discrete and antiunitary symmetries | Each reference family has a certified simple first spectrum and 127 certified coupling edges connecting all128 eigenvectors for its second matrix. All254 edges were freshly checked. The common unitary commutant is scalar; real conjugation fixes the common antiunitary class with square+1. Different matrices' levels are never pooled. |
| Validate residuals, precision, null modes and exact basis covariance | All256 matrices were regenerated from the frozen seeds; every input hash and all32768 saved eigenvalues were reproduced. Every complete residual and orthogonality defect was independently recomputed at higher precision with rigorous error allowances. All resulting polar/Weyl bounds are no larger than the saved bounds. Eight exact nonorthogonal metric changes and alternate-solver controls were rerun, together with the protected physical pencil and the exact null/degeneracy control. |
| Pass prospective false-positive and power thresholds | Exact rational replay checked all32256 gap ratios, all interval classifications and both complete128-trial denominators. The structured reference has1 false positive and the random reference has0 misses. Both frozen integer binomial tests pass. |

## Numerical audit

The original binary64 proof is valid: the certified orthogonality defect
`delta<1` gives distance at most `delta` to the polar orthogonal factor.
The complete ordered spectrum is therefore enclosed with error
`e+(R+l)*delta`. This uses all columns and the Hermitian eigenvalue bound,
not merely one nearby eigenvalue for each residual. Gap and mean-ratio
endpoints are outward-rounded and independently rechecked as rational
inequalities. Exact centering does not change the observable normalization.

For the separate numerical replay, the platform's extended format had
64 significand bits. All binary64 inputs are exactly representable there.
Full residuals and defects were recomputed with that format. Exact rational
entry-error allowances used

```text
16*(n+3)*2^(-64)*(n*max|A|*max|V| + max|Lambda|*max|V| + 1),
16*(n+3)*2^(-64)*(n*max|V|^2 + 1),       n=128.
```

These dominate the dot-product/multiply/subtract rounding bounds. The observed
maxima were rounded upward before addition, then multiplied by128 and passed
through the same proved polar/Weyl inequality using exact rational arithmetic.
Every resulting eigenvalue bound was smaller than the published bound. The
secondary basis tests retain the physical metric; the protected pencil gives
exact levels40 and112 and contributes no spacing triples. The exact null
control has rank3, eigenvalues0,2,2,3 and is refused as a simple-spectrum sample.

## Statistical decision and limits

For each observed error count `k`, the reviewer independently verified

```text
40 * sum_{j=0}^k binomial(128,j) * 19^(128-j) <= 20^128.
```

It passes for the observed `k=1` and `k=0`; its registered threshold rejects
`k>=2`. Under the explicitly stated independent uniform-seed Monte Carlo
model, the two one-sided tests give simultaneous confidence coverage at least
19/20 for false-positive probability at most1/20 and power at least19/20.
This concerns the frozen finite seed ensembles. It is neither a theorem of
independence of SHA256-expanded entries nor a transfer of those probabilities
to a physical target.

The append-only record stream exactly matches all256 final records. No failed
trial or observed error was removed. The independent numerical replay used
6.945943758 process CPU seconds in the final portable-script replay.
`independent_numeric_review.py` preserves the independent implementation;
its result receipt pins SHA256
`df72dcb42ba8a757c440b1c518aa2cd769f8de14ab17f90c00f018720d4b41ad`.
Separate numerical and exact-statistics review
receipts retain its complete scope and result hash. No score ledger was edited
by this reviewer; no later chaos gate is accepted.
