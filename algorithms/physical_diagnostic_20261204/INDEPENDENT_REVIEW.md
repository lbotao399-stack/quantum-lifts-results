# Independent scientific review: L-G01

**Decision: accepted for the unchanged intrinsic-endomorphism route of
L-G01, and for no later chaos gate.**

The accepted statement uses the packet's explicitly stated ordinary unitary
N=4 SCFT framework: exact superconformal Ward identities, state--operator
correspondence, the radial physical inner product, and a convergent discrete
radial OPE. These are the physical framework already used by the repository,
not an additional conjecture identifying a formal native product with a
physical product. The packet supplies a direct physical definition instead.

The review inspected the gate verbatim, the complete README and registration,
the protected-control proof and all three checkers. It did not edit the score
ledger, use its arithmetic as scientific evidence, read any target spectrum,
or identify the known 69 leading-order states with an exact physical basis.

## 1. Descent is established before taking an adjoint

The quadratic scalar probe is bosonic and obeys the exact Q Ward identity at
separated points. Therefore its insertion obeys

```text
probe × Q chi = Q(probe × chi).
```

The same equality holds after its fixed scalar sphere integral. Consequently
it preserves the kernel and image of Q in the full physical complex before
introducing any inner product. This is an intrinsic cohomology multiplication
map. The map is not defined by compressing an arbitrary non-Q-closed ambient
operator with a harmonic projector.

Taking the adjoint *after* defining the map on physical cohomology is
legitimate. It uses the quotient's physical positive form, which is fixed by
radial quantization. There is no freely chosen coefficient metric. The
harmonic representative theorem supplies this quotient form; it is not an
ambient projection algorithm used to manufacture the observable.

## 2. The separated radial prescription has a finite unambiguous limit

The source has `E=9`, sum of R charges seven, and the specified left magnetic
weight `m_L=J_L=1`. A scalar sphere mode preserves the spin labels and magnetic
weights and increases the sum of R charges by two. Positivity of the exact
supercharge anticommutator therefore gives `E_target >= 9+2=11` in every
surviving angular channel. The OPE powers `r^(E_target-11)` are nonnegative.

Here the left highest magnetic component is essential. The packet correctly
does not declare all other components of a left-spin multiplet to lie in
this chosen Q-cohomology.

The norm-limit argument can be made directly. Fix a radius `r0<1` where the
radial expansion has finite norm. Orthogonality of energy eigenspaces expresses
the squared norm at `r<r0` as a sum of the squared coefficients at `r0`, each
multiplied by `(r/r0)^(2(E_target-11))`. These factors lie in `[0,1]`; every
positive-power factor tends to zero. The summable squared coefficients at
`r0` dominate the series. Thus the limit exists in the physical norm and is
exactly its zero-power term. No negative-power subtraction or finite local
counterterm is introduced.

Every positive-power Q-closed component is Q-exact by applying `Q^dagger`
and dividing by its positive anticommutator eigenvalue. Discreteness at fixed
charges also supplies a positive gap above zero, so this preimage exists for
the norm-convergent expansion, not only term by term formally. The zero-power
term is annihilated by both Q and its radial adjoint by positivity.

This proves the physical product directly. No assumption that a saved
holomorphic/native product equals a physical product is needed.

## 3. Completeness, mixing and Hermiticity

The declared domain is the entire exact USp(4) physical isotypic block at the
stated charges, with all flavour multiplicities, derivatives, native lengths
and completion directions included. Its definition does not select a
fortuitous or stable-image summand. The targets include every exact class in
both flavour representations `(3,0)` and `(1,1)`, not just a candidate image.
The tensor-product dimensions are `3*6=10+8=18`.

The exact source and target dimensions remain uncomputed. That is compatible
with this definition-and-well-definedness gate's intrinsic-map alternative.
It does not complete a numerical block, prove a fortuitous state's exact
survival, supply a spacing sample, or satisfy L-G03. Any future use must
certify those full dimensions and every matrix entry. The SU(3) half-BPS
control is not substituted for the declared genuine 1/16-BPS domain.

The ordered flavour sum retains the unrescaled probes: diagonal weights one
and off-diagonal weights two. Unitarity on each flavour index proves its
SU(3) invariance, and each multiplication followed by its adjoint has zero
total charge shift. Its form is exactly the sum of target physical norms:

```text
<u, O v> = sum_ij <M_ij u, M_ij v>.
```

This proves Hermiticity and positive semidefiniteness on the complete finite
physical block. With source form `G` and target forms `G_ij`, its matrix is
`G^(-1) sum_ij M_ij^* G_ij M_ij`. The coordinate changes stated in the packet
cancel all target changes and give `B^(-1) O B` on the source. All physical
mixing is therefore retained and the spectrum is coordinate-independent.

## 4. Physical simplicity and prospective hypotheses

The observable is fixed by dimension-two single-trace scalar probes, their
scalar sphere mode, and the invariant flavour contraction. None of its
coefficients depends on target eigenvalues or on a fortuitous classification.
Its entries are physical extremal three-point amplitudes and radial two-point
forms. This supplies a physical interpretation for the intrinsic adjoint
construction, rather than an arbitrary Hermitian cohomology matrix.

Its spectrum is a diagnostic of BPS product amplitudes. It is not the BPS
Hamiltonian, an ordinary unseparated local quartic probe, or a proof of
black-hole chaos. The registration fixes structured versus random-matrix
possibilities, exact cohomology at fixed nonzero weak coupling, symmetry
resolution requirements and inconclusive outcomes before inspecting target
spectra. Statistical calibration and physical correction bounds remain
separate unchanged tasks.

## 5. Independent decisive calculation

The reviewer ran `check_radial_algebra.py` and `check_flavour.py` in fresh
processes. The radial implementation imports neither the explicit colour
matrices nor the Wick code. It reconstructs the complete two-dimensional
SU(3) degree-six and degree-eight forms through invariant differentiation
and all 720 contraction pairings. The exact outputs are

```text
G         = [[46080, 1920], [1920, 6800]],
G_product = [[5160960, 215040], [215040, 277760]],
G^(-1) G_product = [[112, 3], [0, 40]],
det G = 309657600,
characteristic polynomial = x^2 - 152 x + 4480,
eigenvalues = 40, 112.
```

As an additional algebraic review of the normalization, the cubic tensor
contraction follows from native completeness without importing either code's
numerical matrices. With `n=3`, the four terms from the two anticommutators
contribute respectively

```text
-delta_AB/n,
(n^2-1) delta_AB/n,
(n^2-1) delta_AB/n,
-delta_AB/n.
```

Subtracting the two trace parts contributes `-4 delta_AB/n`; multiplying the
sum by `1/4` gives `(n^2-4)/(2n) delta_AB = (5/6) delta_AB`.
Summing `A=B` over all eight adjoint colours gives `20/3`. Hence the four
complete contraction classes give

```text
36 + 324 + 324 + 36 = 720,
72*(20/3)^2 + 648*8*(5/6)^2 = 6800.
```

This independently confirms the decisive mixed-block form and its spectrum.
The flavour checker also passed all 36 entries for its exact nontrivial
unitary test and rejected the incorrect equal weighting of all six probes.
The all-unitary result follows from the explicit two-index unitarity proof,
not from treating one test matrix as a theorem.

## Accepted scope

All three conjunctive source conditions of L-G01 are satisfied in its
intrinsic-endomorphism alternative. The acceptance is a physical observable
definition with a well-definedness proof under the ordinary exact SCFT
framework. There is no acceptance of L-G02, L-G03, a target spectrum, higher
perturbative survival, an instanton result, or a chaos conclusion.

The exact reviewed file hashes and fresh checker summaries are recorded in
`independent-review.json`.
