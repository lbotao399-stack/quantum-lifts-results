# Exact physical Konishi probe and the survivor-completeness obstruction

**New result:** the complete leading normalized Konishi three-point tensor
on the inherited USp(4) physical harmonic block is calculated exactly.
The multiplicity space has 23 distinct probe values: 21 algebraic values
with a common irreducible degree-21 polynomial, and two rational values,
all with the common physical factor `1/sqrt(30)`. The full flavour
representation repeats each value three times.

**Score: unchanged at 55/100.** The complete interacting survivor space
has not been identified. This packet advances L-G01 but does not satisfy
its physical-survivor requirement and makes no chaos claim.

The [prospective registration](REGISTER.json) was published at
[`9e34a8844efccbfb967e6f2f689fef9368caf2ad`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/9e34a8844efccbfb967e6f2f689fef9368caf2ad)
before the new probe matrix or spectrum was computed. The fixed physical
input is the complete [USp(4) block](../physical_block_20261124/README.md)
at `f211a54107d2d44128538bf445f293837640762a`.

## 1. Observable and complete domain

The domain has classical energy 9, left spin 1, dotted spin zero and
flavour Dynkin labels `(1,0)`, with highest weight `R=(3,2,2)`.
All four allowed native lengths are retained:

| Native length | Full universal cochains | Complete finite cochains | Finite relations | Physical harmonic multiplicity |
|---:|---:|---:|---:|---:|
| 5 | 35 | 35 | 0 | 0 |
| 6 | 427 | 379 | 48 | 21 |
| 7 | 816 | 605 | 211 | 1 |
| 8 | 261 | 149 | 112 | 1 |
| Total | 1539 | 1168 | 371 | 23 |

The observable is the sphere average on the unit radial cylinder of the
local Konishi scalar, with positive normalization fixed by its unit
vacuum two-point function:

\[
\frac1{2\pi^2}\int_{S^3}d\Omega\,
\frac{64\pi^2}{\sqrt{30}\,g_{\rm YM}^2}
:\!\operatorname{Tr}\sum_{i=1}^{3}\bar\phi_i\phi^i\!:.
\]

For a native scalar Taylor letter `(a,b,{i})`, its exact insertion factor
relative to the ordinary physical radial contraction is

\[
\frac1{\sqrt{30}(a+b+1)}.
\]

This factor is derived from the conformally transformed scalar propagator
and normalized spherical harmonics in
[PHYSICAL_DERIVATION.md](PHYSICAL_DERIVATION.md). It is summed over every
scalar occurrence in every Wick matching, including matchings across
different trace factors. All symmetric spinor derivatives are retained.

The implementation checks all 51,368 monomial occurrences in the 1,539
universal basis rows. Each row has one rational scalar-mode weight, and
every nonzero finite Gram entry pairs rows with the same weight. The
complete finite embedding respects the weights and annihilates every
finite-colour null relation. The directly evaluated three-point form is
then evaluated on the existing explicitly constructed harmonic states.

The packet contains every `23*23=529` multiplicity entry and every
`69*69=4761` full flavour entry. Both outgoing-supercharge and incoming
radial-adjoint equations are checked again on all retained states. A
complete invertible basis change mixes lengths and the fortuitous and
stable directions; the generalized characteristic polynomial and all six
recorded invariant moments are unchanged.

## 2. Exact spectral answer

The table uses `sqrt(30)` times a physical probe value, solely to display
the rational characteristic equation. The physical normalization remains
the one fixed above.

| Native length | Number of distinct values | Exact interval for the scaled value | Algebraic degree |
|---:|---:|---|---:|
| 6 | 21 | Strictly between 0 and 4 | 21 each |
| 7, fortuitous direction | 1 | Strictly between 4 and 6 | 1 |
| 8 | 1 | Strictly between 6 and 7 | 1 |

The two rational scaled values are exactly

\[
\frac{3659145884344300544022785950243631}
{845744049261688538061010855631610},
\]

\[
\frac{1858069164968708107863595310547028908233463087915404501}
{308914541424896845115716568679345938006341893920120610}.
\]

[probe.json](probe.json) contains all coefficients of the degree-21
integer factor and the complete normalized rational characteristic
polynomial. No decimal eigenvalue approximation is needed.
The primitive integer factor reduces modulo 163 to the polynomial with
ascending coefficient list

```text
152, 74, 152, 101, 109, 84, 128, 149, 57, 33, 147,
7, 8, 80, 9, 146, 5, 39, 162, 105, 32, 31.
```

Its leading coefficient is nonzero. Independent finite-field arithmetic
verifies that the twenty-first Frobenius iterate of the indeterminate
returns the indeterminate, and that the degree-seven and degree-three
iterate differences are each coprime to the reduction. Since the prime
divisors of 21 are 3 and 7, these exact checks prove irreducibility over
the prime field and hence over the rationals.

The physical metric has a freshly checked exact positive factorization.
The scalar-mode bounds put all length-six values in `[0,4]`; the
characteristic polynomial is nonzero at both endpoints. Characteristic-zero
separability and the disjoint exact intervals give 23 distinct values.
The full flavour tensor has the required triplet multiplicity three.

These are invariants of a physical three-point tensor at its leading
coefficient. They are not anomalous dimensions. Free oscillator number
explains the `21+1+1` length decomposition; those mixed zeros are not
asserted at nonzero coupling.

## 3. Why this does not yet earn L-G01

The inherited states solve the leading interacting supercharge and its
free radial adjoint. The existing first-quantum physical comparison
concerns a separate quadratic channel and does not identify the complete
interacting operators on this block.

A new complete conserved-charge-line calculation rules out the naive
index-saturation shortcut. With conserved charges `R_i+J_L=(4,3,3)` and
`J_R=0`, all allowed native weights are
`(t,t;4-t,3-t,3-t)` for `t=0,1,2,3`. Every allowed native length is included.
The exact Euler coefficient is

\[
2-28+31-2=3.
\]

Two distinct character constructions agree on all 38 length sectors,
including 11 zero sectors, and all 51 nonzero fermion-refined values.
See [INDEX.md](INDEX.md), [index.json](index.json), and
[index-independent.json](index-independent.json).
This calculation proves that absolute-index saturation cannot certify
survival of all 23 states. It does not prove that any of them lifts.

The next physical task is the complete survival/mixing identification
on this charge line, followed by the same direct correlator on the actual
survivor block. The fixed scoring scope, weights, prerequisites and
acceptance tests remain unchanged.

## 4. Independent verification and reproduction

[verify_probe.py](verify_probe.py) imports neither the construction nor
its matrix-arithmetic backend. It uses standard-library rational sparse
summation, independent signed trace canonicalization, Newton trace
identities and finite-field polynomial arithmetic. It reconstructs all
23 primitive state normalizations and all 69 flavour polynomials, every
metric and probe entry, the full characteristic polynomial, all six
invariant moments, the strict intervals and mixed-basis covariance.
Five altered inputs are rejected.

The inherited complete physical Gram matrices are authenticated inputs
to both implementations. Their colour Wick entries are not presented as
freshly reconstructed in this packet. An additional separate
[length-eight check](independent-y8.json) evaluates all 22,201 finite Gram
entries using standard-library rational arithmetic.

From the repository root, with Python 3.12 and the pinned verification
requirements installed:

```sh
python -B algorithms/physical_block_20261124/assemble_artifacts.py
python -B algorithms/chaos_observable_20261208/build_probe.py
python -B algorithms/chaos_observable_20261208/verify_probe.py
python -B algorithms/chaos_observable_20261208/index.py
python -B algorithms/chaos_observable_20261208/index_independent.py
```

The mathematical probe and index packets are deterministic. Execution
timings are separate receipts and are not performance-gate evidence.
The decisive scientific assessment is
[INDEPENDENT_REVIEW.md](INDEPENDENT_REVIEW.md).
